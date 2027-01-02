"""Correction of intact ions and MS/MS transitions for one or more tracers.

The constructor validates the chemical description and organizes atom
positions into label-count states. The matrix() method defines the forward
model and correct() estimates the isotope composition. Both accept
in-memory records independently of the user interface and file formats.

Mass shifts are stored on an exact integer grid. Channel centres and settings
are expressed in m/z, resolving powers are dimensionless and probabilities
are fractions. All correctors use the chemical description and instrument
resolution functions shared by the package.
"""

import re
from collections import defaultdict
from copy import copy, deepcopy
from functools import lru_cache
from fractions import Fraction
from itertools import product
import numpy as np
from isocor.base import LabelledChemical, require, composition, positive, ion_mz
from isocor.acquisition.resolution import RES_FORMULAS, mz, response
from isocor.numerics.isotope_clusters import exact_mass_grid
from isocor.correctors.generalized_matrix import MatrixBuilder, MatrixCache, MATRIX_ENTRIES
from isocor.numerics.resources import check_matrix


from isocor.correctors.composition import CompositionCorrector, _freeze


class GeneralizedMetaboliteCorrector(CompositionCorrector):
    """Describe a single precursor and the fragments observed for that ion.

    Parameters
    ----------
    formula : str
        Ion composition excluding the derivative. Only sites in this moiety
        can incorporate the tracer. Include changes due to ionisation.
    tracers : dict
        Isotope names in the desired output order, e.g. {"13C": {}, "15N": {}}.
        Each value may provide a purity vector in increasing isotope mass
        order and a natural flag (default True) for unlabelled sites.
    fragments : dict, optional
        Product names mapped to their formula, derivative, retained atom IDs
        and analyser settings. Omit for intact MS. IDs are one-based within
        each element in the precursor and shared across all products.
    derivative : str
        Additional atoms at natural abundance, including any inaccessible
        sites of tracer elements. A product can retain a subset of them.
    precursor : dict, optional
        Signed charge, optional calibrated mz, resolution, model, reference
        and transmission profiles. Product settings use the same convention.
    isotopes : dict, optional
        Per-element mass and abundance vectors.
    conditional_fit : str
        With several response groups, 'least_squares' (default) fits data that
        noise prevents from agreeing exactly; the result is then labelled as
        approximate. 'exact' rejects such data.
    max_states, max_peaks : int
        Limits on the number of columns and intermediate isotope peaks.
        Exceeding either limit raises an error without truncating probabilities.

    Notes
    -----
    A state contains label counts in blocks of equivalent positions. It is
    independent of the order of the input measurements. Use the same object
    for successive samples measured with this acquisition method.
    """

    def __init__(
        self,
        formula,
        tracers,
        fragments=None,
        derivative="",
        precursor=None,
        isotopes=None,
        conditional_fit="least_squares",
        max_states=5000,
        max_peaks=200000,
    ):
        # Do not mutate caller-owned configuration or replace calibrated values.
        precursor = deepcopy(precursor or {})
        if fragments is not None:
            fragments = deepcopy(fragments)
        for d in [precursor] + list((fragments or {}).values()):
            if "mz" not in d and "charge" in d:
                d["mz"] = ion_mz(
                    d.get("formula", formula),
                    d["charge"],
                    d.get("derivative", derivative if d is precursor else ""),
                    isotopes,
                )
            require(
                isinstance(d.get("charge", 1), (int, float))
                and not isinstance(d.get("charge", 1), bool)
                and float(d.get("charge", 1)).is_integer()
                and d.get("charge", 1) != 0,
                "Invalid charge",
            )
            if "mz" in d:
                mz(d)
            if "resolution" in d:
                require("mz" in d, "Resolution requires monoisotopic m/z")
                positive(d.get("reference", 200))
                mz(d)
                positive(d["resolution"])
                require(
                    d.get("model", "constant") in RES_FORMULAS,
                    "Unknown resolution model",
                )
        require(
            conditional_fit in ("exact", "least_squares"), "Unknown conditional fit"
        )
        self.conditional_fit = conditional_fit
        # Chemical validation is independent of the measurement coordinates.
        self.chemical = LabelledChemical(formula, tracers=tracers,
                                         derivative_formula=derivative,
                                         data_isotopes=isotopes,
                                         charge=precursor.get("charge"))
        self.parent = self.chemical.formula
        self.deriv = self.chemical.derivative_formula
        self.db = self.chemical.data_isotopes
        self.q = precursor or {}
        self.limit = max_peaks
        # Exact integer shifts preserve the precision of the isotope database.
        self.mass_scale, self.mass = exact_mass_grid(self.parent + self.deriv, self.db)
        self.nominal_mass = {el: tuple(round(Fraction(m, self.mass_scale)) for m in shifts)
                             for el, shifts in self.mass.items()}
        self.nat = {element: tuple(self.db[element]["abundance"])
                    for element in self.parent + self.deriv}
        self.tr = self.chemical.tracer_elements
        self.base = self.nat.copy()
        self.pure, self.delta, self.nominal_delta = {}, {}, {}
        for element, spec in self.chemical.tracer_specs.items():
            size = len(self.mass[element])
            self.pure[element] = spec["purity"]
            self.delta[element] = self.mass[element][spec["index"]]
            self.nominal_delta[element] = self.nominal_mass[element][spec["index"]]
            if not spec["natural"]:
                self.base[element] = (1.0,) + (0.0,) * (size - 1)
        require(fragments is None or fragments, "Missing fragment definitions")
        self.fragments = fragments or {
            "MS": dict(formula=formula, derivative=derivative, **self.q)
        }
        # Reject impossible state spaces before assigning millions of atom IDs.
        minimum = 1
        for element in self.tr:
            minimum *= self.parent[element] + 1
        require(minimum <= max_states, f"Too many states: at least {minimum:,} (max_states={max_states:,}). Check the tracer atom counts or reduce the number of tracer elements.")
        self.parts, self.kept = self.chemical.map_fragments(self.fragments)
        self._enumerate_states(max_states)
        # Cache only within this experiment. Isotope abundances and purities
        # can differ across experiments with identical elemental formulas.
        self.cluster = lru_cache(maxsize=256)(self._cluster)
        self._matrix_cache = MatrixCache()
        self._matrix_token = object()

    def _cluster(self, f, loss, counts, exact):
        """Compute the isotope cluster of one of two complementary moieties.

        Args:
            f: Product name.
            loss: If True, use all precursor atoms absent from the product.
            counts: Intended tracer counts in the chosen moiety.
            exact: Retain mass defects as integer mass shifts when True.

        Returns:
            A mapping from (exact shift, nominal shift) to probability.
            In nominal mode the first coordinate is always zero.

        Start with the empty molecule at shift zero with probability one.
        Add one atom at a time. For each of its isotopes multiply the
        existing probability by the isotope abundance and accumulate
        contributions at the resulting displacement. Thus two equivalent
        ways of producing a peak contribute to the same dictionary entry.
        No small-probability cutoff is used.
        """
        a, b = self.parts[f]
        if loss:
            a, b = self.parent - a, self.deriv - b
        heavy = dict(zip(self.tr, counts))
        dist = {(0, 0): 1.0}
        for e in a + b:
            h = heavy.get(e, 0)
            # Incorporated sites follow the tracer purity distribution. Other
            # accessible sites follow the chosen background. Inaccessible sites
            # always follow natural abundance, even for the same element.
            for num, probs in [
                (h, self.pure.get(e)),
                (a[e] - h, self.base[e]),
                (b[e], self.nat[e]),
            ]:
                for _ in range(num):
                    out = defaultdict(float)
                    for (k, t), p in dist.items():
                        for m, increment, q in zip(self.mass[e], self.nominal_mass[e], probs):
                            if q:
                                # Track nominal shift separately. Rounding a sum of exact
                                # masses need not equal summing nominal isotope shifts.
                                out[(k + m if exact else 0, t + increment)] += (
                                    p * q
                                )
                    require(len(out) <= self.limit, "Isotope cluster exceeds max_peaks")
                    dist = out
        return dist

    def matrix(self, rows):
        """Construct the correction matrix for the requested channels.

        Args:
            rows: Sequence of mappings containing fragment, precursor and
                product channel labels, optionally a calibrated response factor.
                Areas and sample names do not affect the operator.

        Returns:
            A NumPy array with one row per measurement and one column per
            label state in self.states. An entry is the expected signal from
            one unit of that state. Column sums can differ from one if channels
            overlap, are omitted, or refer to several product ions.

        The precursor includes every atom observed in the product. Compute the
        joint probability by conditioning on the product mass and adding the
        isotope shift of the complementary loss. Multiplying two independent
        precursor and product distributions would count retained atoms twice.
        """
        check_matrix(len(rows), len(self.states), limit=MATRIX_ENTRIES)
        self._validate_channels(rows)
        signature = tuple(
            (row["fragment"], row["precursor"], row["product"],
             positive(float(1 if row.get("response") in ("", None)
                            else row["response"])))
            for row in rows
        )
        # The state basis matters for joint fits: a shallow copy can have a
        # different set of positional blocks even with identical channels.
        physics = _freeze((self.q, self.fragments, self.parts, self.mass_scale, self.mass,
                           self.tr, self.nat, self.pure, self.base, self.limit))
        key = (self._matrix_token, tuple(self.blocks), tuple(self.states), physics, signature)
        cached = self._matrix_cache.get(key)
        if cached is not None:
            return cached
        try:
            A = MatrixBuilder(self).build(rows)
        except OverflowError:
            # Very unusual custom isotope tables can exceed the range of
            # dense nominal arrays or integer mass shifts. Retain the
            # general reference evaluator for these cases, rather than
            # imposing an undocumented mass or isotope-spacing restriction.
            A = self._matrix_reference(rows)
        self._matrix_cache.put(key, A)
        return A

    def _template_response(self, rows, composition=None):
        """Generate acquisition support or simulated peak areas efficiently.

        Every atom can be labeled or unlabeled independently in the complete
        state space. For theoretical support take the union of the isotopes
        possible in either case, and propagate *presence*, not tiny numerical
        probabilities. For the editor's independent 50% labeling example,
        average the two isotope distributions at each accessible tracer site.
        This gives the same prediction as multiplying the full correction
        matrix by the product of binomial state distributions, but requires
        only one column. Arbitrary user-supplied populations retain the
        general matrix evaluation in bounded row blocks.
        """
        self._validate_channels(rows)
        for row in rows:
            positive(float(1 if row.get("response") in ("",None) else row["response"]))
        if composition is None or np.array_equal(composition,self.example_composition()):
            model = copy(self)
            model.states = [(0,)*len(self.blocks)]
            model.base = dict(self.base)
            for el in self.tr:
                # In support mode even the smallest representable isotope
                # probability counts. Do not divide a subnormal value by two.
                model.base[el] = tuple(
                    float(p>0 or q>0) if composition is None else (p+q)/2
                    for p,q in zip(self.base[el],self.pure[el]))
            try:
                vector = MatrixBuilder(model,support=composition is None).build(rows)[:,0]
                return vector>0 if composition is None else vector
            except OverflowError:
                # A nonphysical custom mass range uses the independent
                # reference evaluator below, still bounded by row blocks.
                pass
        builder = MatrixBuilder(self)
        batch = max(1,min(MATRIX_ENTRIES,1000000)//len(self.states))
        output = []
        for i in range(0,len(rows),batch):
            block = rows[i:i+batch]
            try:
                A = builder.build(block)
            except OverflowError:
                A = self._matrix_reference(block)
            output.extend(A.any(axis=1) if composition is None else A@composition)
        return np.asarray(output)

    def _matrix_reference(self, rows):
        """Independent, direct evaluation of the same operator for validation."""
        A = np.zeros((len(rows), len(self.states)))
        self._validate_channels(rows)
        # Cache only the physical probability. Different transitions can share
        # a channel and still have different calibrated response factors.
        cache = {}
        for i, row in enumerate(rows):
            fragment = row["fragment"]
            precursor = row["precursor"]
            product = row["product"]
            factor = row.get("response")
            sensitivity = positive(float(1 if factor in ("", None) else factor))
            for j, state in enumerate(self.states):
                retained = self.counts(state, fragment)
                # With complete transmission every isotopic form of the loss
                # contributes. Its probabilities sum to one, so two states
                # differing only in lost labels have exactly the same signal.
                lost = ()
                if precursor != "all":
                    lost = tuple(
                        total - kept
                        for total, kept in zip(self.counts(state), retained)
                    )
                key = (fragment, precursor, product, retained, lost)
                if key not in cache:
                    cache[key] = self._transition_probability(*key)
                A[i, j] = sensitivity * cache[key]
        return A

    def _transition_probability(self, fragment, precursor, product, retained, lost):
        """Return the probability of observing a particular transition.

        Args:
            fragment: Name identifying the retained moiety.
            precursor: Transmission channel of the first analyser.
            product: Recorded channel of the product analyser.
            retained: Label counts remaining in the product.
            lost: Label counts in its complement, unused for complete transmission.

        For example, consider the nominal transition M+2 to M+1. A product
        at M+1 can contribute only if the loss is also at M+1. Both isotope
        clusters include natural abundances and tracer impurities. This is
        why selecting an M+2 ion cannot be equated to selecting a molecule
        containing exactly two tracer atoms.

        With finite resolution the same argument applies to each exact
        isotope mass. Always add shifts in mass units. A precursor and its
        product can have different charges, so their m/z shifts cannot
        generally be added.
        """
        # Even a single exact channel needs the fine structure of the
        # corresponding cluster. For nominal data _cluster can merge all
        # terms sharing a nominal shift at each step of the convolution.
        exact = any(
            label != "all" and not label.startswith("M+")
            for label in (product, precursor)
        )
        scale = self.mass_scale if exact else 1
        ions = self.cluster(fragment, False, retained, exact)
        losses = (
            {(0, 0): 1}
            if precursor == "all"
            else self.cluster(fragment, True, lost, exact)
        )
        total = 0.0
        for (mass, nominal), probability in ions.items():
            detected = response(
                product, mass / scale, nominal, self.fragments[fragment]
            )
            if not detected:
                continue
            # The two isotope clusters are independent conditional on the
            # label state because they refer to disjoint sets of atoms.
            # Q1 nevertheless acts jointly on the product and its loss.
            transmitted = sum(
                abundance
                * response(
                    precursor,
                    (mass + loss_mass) / scale,
                    nominal + loss_nominal,
                    self.q,
                )
                for (loss_mass, loss_nominal), abundance in losses.items()
            )
            total += probability * detected * transmitted
        return total

    def _validate_channels(self, rows):
        """Check channel syntax, required settings and separability by analyser.

        Repeated observations of exactly the same centre are allowed.
        Two different automatically assigned centres must have disjoint
        resolution regions. Otherwise a single underlying isotope peak
        could be attributed to both observations.

        This check applies to each product separately and to Q1 across
        all products. Explicit integration windows can overlap if that
        is how the instrument recorded the data.
        """
        # Distinct @ channels should represent distinct resolution regions.
        regions = defaultdict(set)
        checked = set()
        for row in rows:
            require(row.get("fragment") in self.fragments, "Unknown fragment")
            for label, f in [
                (row["precursor"], None),
                (row["product"], row["fragment"]),
            ]:
                spec = self.q if f is None else self.fragments[f]
                require(isinstance(label, str) and label, "Missing channel")
                # Selected-precursor spectra often repeat each Q1 and product
                # channel many times. Validate each distinct region only once.
                if (f, label) in checked:
                    continue
                checked.add((f, label))
                if label != "all" and not re.fullmatch(r"M\+\d+", label):
                    require("mz" in spec, "Missing monoisotopic m/z")
                    if label.startswith("~"):
                        require(
                            label[1:] in spec.get("profiles", {}),
                            "Unknown transmission profile",
                        )
                    elif label.startswith("@"):
                        require("resolution" in spec, "Missing resolution")
                    else:
                        require(":" in label, "Unknown channel")
                    # Validate even when this particular product has zero probability.
                    response(label, 0, 0, spec)
                if label.startswith("@"):
                    spec = self.q if f is None else self.fragments[f]
                    center = positive(float(label[1:]))
                    width = RES_FORMULAS[spec.get("model", "constant")](
                        center,
                        positive(spec["resolution"]),
                        positive(spec.get("reference", 200)),
                    )
                    regions[f].add((center - width, center + width))
        for windows in regions.values():
            ordered = sorted(windows)
            require(
                all(x[1] < y[0] for x, y in zip(ordered, ordered[1:])),
                "Overlapping @ regions. Use explicit windows.",
            )

    def targets(self, f=None):
        """Generate tracer peak centres for the precursor or product f.

        Default to nominal shifts when no resolving power is specified.
        Conservative overlap checks avoid subdividing an unresolved peak.
        """
        spec = self.q if f is None else self.fragments[f]
        if "resolution" not in spec:
            # Nominal isotope increments are additive. Rounding the sum
            # of exact shifts would give incorrect channels for large ions.
            increments = self.nominal_delta.values()
            shifts = {sum(i * m for i, m in zip(self.counts(s, f), increments))
                      for s in self.states}
            return ["M+" + str(k) for k in sorted(shifts)]
        shifts = sorted(
            {sum(i * m for i, m in zip(self.counts(s, f), self.delta.values())) / self.mass_scale
             for s in self.states}
        )
        m, z = mz(spec)
        # Avoid automatic assignment when resolution neighbourhoods overlap.
        labels = ["@" + repr(float(m + x / z)) for x in shifts]
        for x, y in zip(shifts, shifts[1:]):
            middle = m + (x + y) / (2 * z)
            limit = RES_FORMULAS[spec.get("model", "constant")](
                m + y / z,
                positive(spec["resolution"]),
                positive(spec.get("reference", 200)),
            )
            require(
                (y - x) / z > 2 * limit,
                "Overlapping target regions near %.6f. Specify explicit windows."
                % middle,
            )
        return labels

    def template(self, selected=False):
        """Yield blank measurement records for an acquisition design.

        By default Q1 transmits every mass. For selected precursors, form
        the Cartesian product of precursor and product channels. File writers
        discard combinations whose response vanishes for every state.
        """
        precursors = self.targets() if selected else ["all"]
        for f in self.fragments:
            products = self.targets(f)
            for q in precursors:
                for p in products:
                    yield dict(
                        sample="S1",
                        fragment=f,
                        precursor=q,
                        product=p,
                        area="",
                        group=f,
                        response=1,
                    )

