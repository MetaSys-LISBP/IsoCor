"""Correction of intact ions and MS/MS transitions for one or more tracers.

The public entry point is GeneralizedMetaboliteCorrector. Start with its constructor to see how
atom positions become label counts. Follow matrix() for the forward model
and correct() for inference. Both accept in-memory records and deliberately
know nothing about the GUI, file formats or command line.

Mass shifts are stored as integer nanodaltons. Channel centres and settings
are expressed in m/z, resolving powers are dimensionless and probabilities
are fractions. The classic MS correctors supply isotope data and the same
instrument resolution functions as in IsoCor 2.
"""

import math
import re
from collections import Counter, defaultdict
from copy import copy
from functools import lru_cache
from itertools import product
import numpy as np
from scipy.stats import binom
from .base import LabelledChemical, require, composition, prob, atoms, retained_atoms, positive, ion_mz
from .resolution import RES_FORMULAS, mz, response
from .identifiability import PreparedBounds, space
from .composition_fitting import FitError, require_fit, require_some_corrected, _nnls, informative, fit_groups, fit_within
from .measurements import peak_area
from .least_squares import direct_solution, MAX_FACTOR_ENTRIES
from .response_matrix import MatrixBuilder, MatrixCache, MATRIX_ENTRIES


def _freeze(value):
    """Hashable snapshot of mutable ion and detector settings for matrix reuse."""
    if isinstance(value, dict):
        return tuple(sorted((k, _freeze(v)) for k,v in value.items()))
    if isinstance(value, np.ndarray):
        return _freeze(value.tolist())
    if isinstance(value, (tuple,list)):
        return tuple(_freeze(v) for v in value)
    if isinstance(value, (set,frozenset)):
        return tuple(sorted(_freeze(v) for v in value))
    return value


class GeneralizedMetaboliteCorrector:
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
        Per-element masses and abundances in the v2 database format.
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
        precursor = dict(precursor or {})
        if fragments is not None:
            fragments = {f: dict(d) for f, d in fragments.items()}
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
        self.parent = composition(formula)
        self.deriv = composition(derivative)
        self.q = precursor or {}
        require(isotopes is None or isotopes, "Empty isotope database")
        self.db = isotopes or LabelledChemical.DEFAULT_ISODATA
        self.limit = max_peaks
        require(self.parent and tracers, "Specify formula and tracers")
        self._prepare_isotopes(tracers)
        require(fragments is None or fragments, "Missing fragment definitions")
        self.fragments = fragments or {
            "MS": dict(formula=formula, derivative=derivative, **self.q)
        }
        self._map_fragments()
        self._enumerate_states(max_states)
        # Cache only within this experiment. Isotope abundances and purities
        # can differ across experiments with identical elemental formulas.
        self.cluster = lru_cache(maxsize=256)(self._cluster)
        self._matrix_cache = MatrixCache()
        self._matrix_token = object()

    def _prepare_isotopes(self, tracers):
        """Build distributions for tracer, unlabelled and derivative sites.

        Three probabilities have distinct roles for one tracer element.
        For instance, for a 99% pure 13C substrate the distribution of
        an intended tracer atom is (0.01, 0.99). An unlabelled metabolic
        carbon follows its natural distribution if correction is enabled,
        or (1, 0) otherwise. A derivatisation carbon always follows the
        natural distribution. The same construction applies to elements
        with more than two stable isotopes.

        The tracer dictionary preserves the user-defined element order.
        Use this order consistently for all reported tuples and counts.
        """
        self.mass = {}
        self.nat = {}
        self.pure = {}
        self.tr = {}
        self.delta = {}
        for e in self.parent + self.deriv:
            require(e in self.db, "Missing isotope data for " + e)
            m = list(map(float, self.db[e]["mass"]))
            require(
                m
                and all(math.isfinite(x) and x > 0 for x in m)
                and m == sorted(set(m)),
                "Invalid isotope masses",
            )
            # Use integer keys so equivalent isotope sums coalesce independently
            # of the order of convolution. The lightest isotope defines shift zero.
            self.mass[e] = tuple(round((x - m[0]) * 1e9) for x in m)
            self.nat[e] = prob(self.db[e]["abundance"], len(m))
        # Keep derivative abundances unchanged when correction for natural
        # isotopes of a tracer element is disabled in the metabolite.
        self.base = self.nat.copy()
        for name, cfg in tracers.items():
            match = re.fullmatch(r"(\d+)([A-Z][a-z]*)", name)
            require(
                match
                and set(cfg) <= {"purity", "natural"}
                and isinstance(cfg.get("natural", True), bool),
                "Check tracer definition",
            )
            n, e = match.groups()
            require(
                e in self.parent and e not in self.tr,
                "Use one tracer per accessible element",
            )
            idx = [round(float(m)) for m in self.db[e]["mass"]].index(int(n))
            require(idx > 0, "Use a heavy tracer")
            self.tr[e] = name
            self.delta[e] = self.mass[e][idx]
            size = len(self.mass[e])
            self.pure[e] = prob(
                cfg.get("purity", [float(i == idx) for i in range(size)]), size
            )
            if not cfg.get("natural", True):
                self.base[e] = (1.0,) + (0.0,) * (size - 1)

    def _map_fragments(self):
        """Check atom conservation and assign positions to every product.

        Each formula is split into accessible and inaccessible atoms.
        Check them separately. An excess of carbon in the derivative
        cannot compensate for a missing accessible carbon.

        Only the membership of tracer elements influences the label
        state. Other elements still contribute through their natural
        isotopes, with counts taken from the product formula. Optional
        identifiers for these atoms are checked when provided.

        This model assumes a deterministic atom map. If fragmentation
        proceeds through competing rearrangements, each with a different
        atom map, their contributions cannot be inferred from the
        elemental formula alone.
        """
        self.parts = {}
        self.kept = {}
        for f, d in self.fragments.items():
            a, b = composition(d["formula"]), composition(d.get("derivative", ""))
            require(
                a + b and not (a - self.parent) and not (b - self.deriv),
                "Invalid fragment " + f,
            )
            require(
                f not in ("precursor", "")
                and (f != "MS" or (a == self.parent and b == self.deriv)),
                "Reserved fragment name",
            )
            if "atoms" in d:
                ids = retained_atoms(d["atoms"], self.parent)
                for e in self.parent:
                    mapped = len(set(ids) & atoms({e: self.parent[e]}))
                    require(mapped <= a[e], "Too many mapped atoms of " + e)
                    if e not in self.tr:
                        continue
                    require(
                        len(set(ids) & atoms({e: self.parent[e]})) == a[e],
                        "Inconsistent retained " + e,
                    )
            # For a single fragment any numbering gives the same distribution.
            # With several fragments the intersection of retained sites matters.
            else:
                require(
                    len(self.fragments) == 1 or f == "MS" and a == self.parent,
                    "Map tracer atoms for joint fragments",
                )
                ids = atoms(a)
            self.kept[f] = set(ids)
            self.parts[f] = (a, b)

    def _enumerate_states(self, max_states):
        """Group positions by element and membership in the measured products.

        For fragments C1,C2 and C2,C3, the three carbons have distinct
        memberships. We need three binary counts, giving eight states.
        With only the first fragment, C1 and C2 always travel together.
        Their count takes values 0, 1 or 2 and that of C3 is 0 or 1,
        giving six states. Intact MS alone would need only four states.

        The operator therefore represents all distinguishable position
        classes without assuming independent incorporation across sites.
        The choice of measured channels can reduce the rank further.
        """
        # Equivalent positions have identical membership across all products.
        blocks = Counter()
        for e in self.tr:
            for atom in sorted(atoms({e: self.parent[e]})):
                blocks[
                    e, tuple(sorted(f for f in self.kept if atom in self.kept[f]))
                ] += 1
        self.blocks = sorted(blocks)
        # A block of n indistinguishable positions has n + 1 label counts.
        # Check the product before materialising all combinations.
        count = 1
        for b in self.blocks:
            count *= blocks[b] + 1
        require(
            count <= max_states,
            "Too many states. Split fragments or increase max_states.",
        )
        self.states = list(product(*(range(blocks[b] + 1) for b in self.blocks)))

    def example_composition(self):
        """Independent 50% labeling of each accessible tracer position.

        This is an illustrative population for the method editor, not an
        assumption of the correction. Each equivalent-position block has a
        binomial distribution; multiplying across blocks gives one joint
        population consistent with every measured fragment.
        """
        sizes = [max(state[i] for state in self.states)
                 for i in range(len(self.blocks))]
        weights = [binom.pmf(np.arange(n + 1), n, 0.5) for n in sizes]
        x = np.array([np.prod([w[k] for w, k in zip(weights, state)])
                      for state in self.states])
        return x / positive(x.sum())

    def counts(self, s, f=None):
        """Count incorporated tracer atoms in the precursor or product f.

        The order of the returned tuple is the order of the input tracers,
        independent of how the blocks are sorted internally.
        """
        return tuple(
            sum(
                i
                for i, (el, fs) in zip(s, self.blocks)
                if el == e and (f is None or f in fs)
            )
            for e in self.tr
        )

    def _cluster(self, f, loss, counts, exact):
        """Compute the isotope cluster of one of two complementary moieties.

        Args:
            f: Product name.
            loss: If True, use all precursor atoms absent from the product.
            counts: Intended tracer counts in the chosen moiety.
            exact: Retain mass defects as integer nanodaltons when True.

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
                        for m, q in zip(self.mass[e], probs):
                            if q:
                                # Track nominal shift separately. Rounding a sum of exact
                                # masses need not equal summing nominal isotope shifts.
                                out[(k + m if exact else 0, t + round(m / 1e9))] += (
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
        require(
            len(rows) > 0 and len(rows) * len(self.states) <= MATRIX_ENTRIES,
            "Empty or oversized matrix",
        )
        self._validate_channels(rows)
        signature = tuple(
            (row["fragment"], row["precursor"], row["product"],
             positive(float(1 if row.get("response") in ("", None)
                            else row["response"])))
            for row in rows
        )
        # The state basis matters for joint fits: a shallow copy can have a
        # different set of positional blocks even with identical channels.
        physics = _freeze((self.q, self.fragments, self.parts, self.mass,
                           self.tr, self.nat, self.pure, self.base, self.limit))
        key = (self._matrix_token, tuple(self.blocks), tuple(self.states), physics, signature)
        cached = self._matrix_cache.get(key)
        if cached is not None:
            return cached
        try:
            A = MatrixBuilder(self).build(rows)
        except OverflowError:
            # Very unusual custom isotope tables can exceed the range of
            # dense nominal arrays or integer nanodalton shifts. Retain the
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
        scale = 1e9 if exact else 1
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
        for row in rows:
            require(row.get("fragment") in self.fragments, "Unknown fragment")
            for label, f in [
                (row["precursor"], None),
                (row["product"], row["fragment"]),
            ]:
                spec = self.q if f is None else self.fragments[f]
                require(isinstance(label, str) and label, "Missing channel")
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
        shifts = sorted(
            {
                sum(i * m for i, m in zip(self.counts(s, f), self.delta.values())) / 1e9
                for s in self.states
            }
        )
        if "resolution" not in spec:
            return ["M+" + str(k) for k in sorted(set(map(round, shifts)))]
        m, z = mz(spec)
        # Avoid automatic assignment when resolution neighbourhoods overlap.
        labels = ["@%.10f" % (m + x / z) for x in shifts]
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
        for f in self.fragments:
            for q in self.targets() if selected else ["all"]:
                for p in self.targets(f):
                    yield dict(
                        sample="S1",
                        fragment=f,
                        precursor=q,
                        product=p,
                        area="",
                        group=f,
                        response=1,
                    )

    def _geometry_key(self):
        """Snapshot the state basis, ordering, and isotope-count definitions."""
        return (tuple(map(tuple, self.states)), _freeze(self.blocks),
                tuple(self.tr.items()), tuple(self.delta.items()), tuple(self.fragments))

    def _cached_vectors(self, attr, generator):
        """Reuse only sample-independent vectors, with bounded persistent memory.

        A shallow copy used for a joint fit or a modified state basis cannot
        accidentally reuse another basis. Yield independent arrays so a
        Python caller may modify its result without affecting later samples.
        """
        # Custom subclasses may override count definitions dynamically.
        if getattr(self.counts, "__func__", None) is not GeneralizedMetaboliteCorrector.counts:
            yield from generator()
            return
        key = self._geometry_key()
        cached = getattr(self, attr, None)
        if cached is not None and cached[0] == key:
            if cached[1] is not None:
                for name, *vectors in cached[1]:
                    yield (name, *(v.copy() for v in vectors))
            else:
                yield from generator()
            return
        entries, size = [], 0
        for name, *vectors in generator():
            if entries is not None:
                size += sum(v.nbytes for v in vectors) + len(name) * 4 + 128
                if size <= 1024 * 1024:
                    entries.append((name, *(v.copy() for v in vectors)))
                else:
                    # Do not keep dense state-by-quantity arrays for big ions.
                    entries = None
            yield (name, *vectors)
        setattr(self, attr, (key, entries))

    def quantities(self):
        """Yield a name and a linear weight vector for every corrected quantity."""
        yield from self._cached_vectors("_quantity_vectors", self._iter_quantities)

    def _iter_quantities(self):
        """Yield a name and a linear weight vector for each reported quantity.

        A state contributes one unit to its own isotopologue and to every
        aggregate containing it. For enrichment its contribution is the
        fraction of accessible sites occupied by the tracer. A transition
        constrains both precursor and product counts simultaneously.
        """
        for f in [None] + [k for k in self.fragments if k != "MS"]:
            title = "precursor" if f is None else "fragment/" + f
            c = np.array([self.counts(s, f) for s in self.states])

            def labels(v):
                return ",".join("%s=%d" % t for t in zip(self.tr.values(), v))

            for v in sorted(set(map(tuple, c))):
                yield title + "/" + labels(v), np.all(c == v, axis=1).astype(float)
            nominal = c @ np.rint(np.array(list(self.delta.values())) / 1e9)
            for k in sorted(set(nominal)):
                yield title + "/M+%d" % k, (nominal == k).astype(float)
            for j, name in enumerate(self.tr.values()):
                if c[:, j].max():
                    yield title + "/enrichment/" + name, c[:, j] / c[:, j].max()
                    for k in range(c[:, j].max() + 1):
                        yield title + "/%s=%d marginal" % (name, k), (
                            c[:, j] == k
                        ).astype(float)
            if f is not None and f != "MS":
                pairs = [(self.counts(s), tuple(v)) for s, v in zip(self.states, c)]
                for v in sorted(set(pairs)):
                    yield "transition/" + f + "/" + labels(v[0]) + " -> " + labels(
                        v[1]
                    ), np.array([float(t == v) for t in pairs])

    def _conditional_masks(self):
        """Calculate numerator and denominator masks independently of samples."""
        for f in self.fragments:
            if f == "MS":
                continue
            pairs = [(self.counts(s), self.counts(s, f)) for s in self.states]
            for a, b in sorted(set(pairs)):
                den = np.array([float(i == a) for i, j in pairs])
                num = np.array([float(t == (a, b)) for t in pairs])
                yield f"conditional/{f}/{b} given {a}", num, den

    def _conditionals(self, x):
        """Yield sample-specific ratios and vectors for their identifiability."""
        for name, num, den in self._cached_vectors("_conditional_vectors", self._conditional_masks):
            total = den @ x
            if total < 1e-10:
                continue
            ratio = float((num @ x) / total)
            yield name, ratio, num - ratio * den, den

    def _absolute_space(self, A):
        """Reuse the absolute row space only for an exactly identical operator."""
        cached = getattr(self, "_absolute_space_cache", None)
        if cached is not None and np.array_equal(cached[0], A):
            basis, diag = cached[1:]
        else:
            basis, diag = space(A)
            if A.size <= MAX_FACTOR_ENTRIES:
                self._absolute_space_cache = (A.copy(), basis, diag)
        # The diagnostic dictionary is returned to users, including its
        # mutable list of singular values.
        return basis, dict(diag, singular_values=list(diag["singular_values"]))

    def _group_information(self, A, groups):
        """Cache sample-independent group informativeness, never fitted ratios."""
        key = tuple((name, tuple(indices)) for name, indices in groups.items())
        cached = getattr(self, "_group_information_cache", None)
        if cached is not None and key == cached[0] and np.array_equal(cached[1], A):
            return cached[2]
        result = {name: informative(A[g]) for name, g in groups.items()}
        if A.size <= MAX_FACTOR_ENTRIES:
            self._group_information_cache = (key, A.copy(), result)
        return result

    def correct(self, rows, bounds=False):
        """Correct all channels of one sample for the same precursor.

        Args:
            rows: Records accepted by matrix(), plus area and optionally group.
                Each group has a common response scale. By default, areas are
                comparable across Q1 settings within each fragment.
            bounds: Compute limiting fractions for ambiguous quantities.

        Returns:
            A dictionary with the fitted signals, residuals, matrix diagnostics,
            tracer order and corrected quantities. An ambiguous fraction is None.
            Bounds describe compositions compatible with the fit; they are
            distinct from confidence intervals due to experimental noise.

        Use separate groups for spectra independently normalised at each Q1
        setting. Their total areas no longer encode precursor abundances.
        """
        # A measured zero constrains the fit. An unmeasured channel gives no
        # constraint and must be removed before constructing the operator.
        # Preserve explicitly blank rows for QC; do not treat them as measured zeros.
        rows = list(rows)
        for r in rows:
            require_fit(not r.get("measurement_error"), r.get("measurement_error"))
        missing_channels = [dict(r) for r in rows if not str(r.get("area", "")).strip()]
        rows = [r for r in rows if str(r.get("area", "")).strip()]
        require_fit(rows, "No measured areas")
        try:
            A = self.matrix(rows)
        except (ValueError, KeyError, TypeError) as err:
            raise FitError(f"Invalid measurement channel: {err}") from err
        try:
            y = np.array([peak_area(r["area"]) for r in rows])
        except (ValueError, TypeError, OverflowError) as err:
            raise FitError("Invalid area: enter a finite nonnegative number") from err
        require_fit(np.isfinite(y).all() and min(y) >= 0, "Invalid area")
        groups = defaultdict(list)
        for i, r in enumerate(rows):
            groups[r.get("group") or r["fragment"]].append(i)
        require_fit(all(np.isfinite(y[g].sum()) and y[g].sum() > 0 for g in groups.values()), "Zero or invalid group signal")
        require_fit(
            not np.any((A.max(axis=1) == 0) & (y > 0)), "Signal in impossible channel"
        )
        original = A
        A, x, pred, fit, multiplier, set_aside, internal = self._fit(A, y, groups)
        n = len(x)
        # For a group g, write p for its fitted proportions. Another
        # composition x is observationally equivalent when
        #
        #     A_g x = p * sum(A_g x).
        #
        # Moving the right side to the left gives a linear constraint.
        # Stack all groups and add sum(x) = 1. This also covers a single
        # group whose absolute amount is unknown. Use the fitted proportions
        # because raw measurements with noise need not be exactly feasible.
        H = np.vstack(
            [np.ones(n)]
            + [
                A[g] - np.outer(pred[g] / pred[g].sum(), A[g].sum(axis=0))
                for name, g in groups.items()
                # A spectrum that was excluded, or has no predicted signal,
                # does not constrain the composition.
                if name not in set_aside and name not in internal and pred[g].sum() > 0
            ]
        )
        basis, diag = space(H)
        absolute, rawdiag = self._absolute_space(original)
        # The equivalent composition constraints depend on this sample.
        # Only the absolute space, not H, may be reused across samples.
        limits = None
        quantities = []
        # The solver may have chosen one of many equivalent compositions.
        # Project each requested quantity onto the measured subspace before
        # reporting it. A sum may be unique even if its components are not.
        for name, c in self.quantities():
            identifiable = np.linalg.norm(c - basis.T @ (basis @ c)) < 1e-8 * max(
                1, np.linalg.norm(c)
            )
            out = {
                "quantity": name,
                "fraction": float(c @ x) if identifiable else None,
                "status": "identified" if identifiable else "ambiguous",
            }
            if (
                identifiable
                and len(groups) == 1
                and np.linalg.norm(c - absolute.T @ (absolute @ c)) < 1e-8
            ):
                out["intensity"] = float(c @ x * multiplier)
            # Optimise over nonnegative compositions giving the same fitted
            # proportions. The normalisation row in H fixes their sum to one.
            if bounds and not identifiable:
                if limits is None:
                    limits = PreparedBounds(basis, basis @ x, feasible=x)
                for sign, k in [(1, "lower"), (-1, "upper")]:
                    lowest, quality = limits.minimum(sign * c, details=True)
                    # If no limit can be computed, report the trivial one.
                    # Retain conservative bounds and mark relaxed constraints.
                    trivial = 0.0 if k == "lower" else 1.0
                    value = trivial if lowest is None else float(sign * lowest)
                    # A numerical LP tolerance must never exclude the fit itself.
                    fitted = float(c @ x)
                    value = min(value, fitted) if k == "lower" else max(value, fitted)
                    out[k] = min(1.0, max(0.0, value))
                    out[k + "_status"] = quality
                if (out["upper"] - out["lower"] < 1e-8
                        and out["lower_status"] == out["upper_status"] == "computed"):
                    out["status"] = "constraint-limited"
            quantities.append(out)
        # A conditional transition fraction can be fixed even if the
        # corresponding unconditional precursor abundance varies.
        for quantity, ratio, c, _ in self._conditionals(x):
            if np.linalg.norm(c - basis.T @ (basis @ c)) < 1e-8:
                quantities.append(
                    dict(
                        quantity=quantity,
                        fraction=ratio,
                        status="if precursor present",
                    )
                )
        # A spectrum excluded from the composition can still determine the
        # product labelling of the precursors it observes.
        reported = {q["quantity"] for q in quantities}
        for name, d in internal.items():
            g = groups[name]
            p = A[g] @ d / (A[g] @ d).sum()
            H_own = A[g] - np.outer(p, A[g].sum(axis=0))
            own, _ = space(H_own)
            # Compositions of the observed states that give the same spectrum.
            support = A[g].any(axis=0)
            same, _ = space(np.vstack([np.ones(support.sum()), H_own[:, support]]))
            within_limits = PreparedBounds(same, same @ d[support], feasible=d[support])
            for quantity, ratio, c, precursor in self._conditionals(d):
                if quantity in reported:
                    continue
                # Without other evidence, the spectrum itself must prove that
                # this precursor is present: no composition reproducing it may
                # lack the precursor.
                least = within_limits.minimum(precursor[support])
                if least is None or least < 1e-6:
                    continue
                if np.linalg.norm(c - own.T @ (own @ c)) < 1e-8:
                    reported.add(quantity)
                    quantities.append(
                        dict(
                            quantity=quantity,
                            fraction=ratio,
                            status="within spectrum only",
                            spectrum=name,
                        )
                    )
        # Overall fit status is independent of the legacy solver name. In
        # particular, a separately reconstructed spectrum is not a joint fit.
        worst = max(np.abs(pred[g] - y[g]).max() / y[g].sum()
                    for g in groups.values())
        fit_status = ("partial" if set_aside or internal else
                      "exact" if worst < 1e-7 else "approximate")
        group_information = ({name: True for name in groups} if len(groups) == 1
                             else self._group_information(A, groups))
        group_status = {
            name: ("within spectrum only" if name in internal else
                   "not used" if name in set_aside else
                   "used" if group_information[name]
                   else "no composition information")
            for name, g in groups.items()
        }
        return dict(
            tracer_order=list(self.tr.values()),
            fit=fit, fit_status=fit_status, group_status=group_status,
            matrix=rawdiag,
            composition=diag,
            groups=len(groups),
            set_aside=set_aside,
            internal_only=list(internal),
            quantities=quantities,
            missing_channels=missing_channels,
            channels=[
                dict(r, predicted=float(p), residual=float(v - p))
                for r, p, v in zip(rows, pred, y)
            ],
        )

    def correct_or_report(self, rows, bounds=False):
        """Correct one sample of a batch, recording a failed fit instead of raising.

        Invalid input still raises. A sample that cannot be fitted is returned
        with fit="not corrected", the reason in "error" and no fractions.
        """
        rows = list(rows)
        try:
            return self.correct(rows, bounds)
        except FitError as err:
            missing = [dict(r) for r in rows if not str(r.get("area", "")).strip()]
            return dict(
                tracer_order=list(self.tr.values()),
                fit="not corrected", fit_status="not corrected", group_status={},
                error=str(err),
                matrix={},
                composition={},
                set_aside=[],
                internal_only=[],
                quantities=[
                    dict(quantity=name, fraction=None, status="not corrected")
                    for name, _ in self.quantities()
                ],
                missing_channels=missing,
                channels=[
                    dict(r, area=str(r.get("area", "")), predicted=None, residual=None)
                    for r in rows
                    if str(r.get("area", "")).strip()
                ],
            )

    def correct_samples(self, samples, bounds=False, *, require_success=True):
        """Correct several samples, given as a mapping from names to records."""
        results = {
            name: self.correct_or_report(rows, bounds) for name, rows in samples.items()
        }
        if require_success:
            require_some_corrected(results.values())
        return results

    def _fit(self, A, y, groups):
        """Fit one composition, allowing a distinct scale per acquisition group.

        Return the scaled operator, fractions, fitted areas, fit method and
        absolute intensity multiplier. Only a common scale allows reporting
        an absolute intensity for each component.
        """
        # Normalise each comparable group by one common coefficient, so
        # arbitrary instrument units cannot dominate LP/SVD tolerances.
        multiplier = None
        A = A.copy()
        for g in groups.values():
            unit = positive(A[g].max())
            A[g] /= unit
        n = A.shape[1]
        fit = "nnls"
        set_aside = []
        internal = {}
        if len(groups) == 1:
            raw = direct_solution(self, A, y / y.max())
            if raw is None:
                raw = _nnls(A, y / y.max(), maxiter=100 * n)
            x = raw / positive(raw.sum())
            pred = A @ raw * y.max()
            multiplier = raw.sum() * y.max() / unit
        else:
            x, used, set_aside = fit_groups(A, y, groups, self._group_information(A, groups))
            pred = A @ x
            # A rank-one group cannot constrain ratios, but a positive measured
            # signal still cannot be explained by a composition predicting zero.
            # Include such groups in partial-fit diagnostics, rather than calling
            # the result exact. A tiny *positive* signal remains meaningful.
            for name, g in groups.items():
                if name not in set_aside and (A[g] @ x).sum() <= 0:
                    set_aside.append(name)
            # Excluded spectra that are consistent on their own are kept for
            # the distribution within the states they observe.
            for name in list(set_aside):
                within = fit_within(A[groups[name]], y[groups[name]])
                if within is not None:
                    internal[name] = within
                    set_aside.remove(name)
            # Any excluded spectrum means the data do not agree exactly.
            deviation = np.inf if set_aside or internal else 0.0
            for name, g in groups.items():
                if name in internal:
                    predicted = A[g] @ internal[name]
                    pred[g] = predicted * y[g].sum() / predicted.sum()
                    continue
                total = pred[g].sum()
                if total <= 0:
                    pred[g] = 0.0
                    deviation = np.inf
                    continue
                observed = y[g] / y[g].sum()
                # Even an uninformative rank-one spectrum can have the wrong
                # fixed proportions. Check every group, including those omitted
                # from optimisation. Keep a predicted ratio for excluded groups
                # only as a diagnostic, never as a composition constraint.
                deviation = max(deviation, np.abs(pred[g] / total - observed).max())
                pred[g] = (pred[g] / total) * y[g].sum()
            exact = deviation < 1e-7
            require_fit(
                exact or self.conditional_fit == "least_squares",
                "Inconsistent conditional spectra. Check grouping and calibration.",
            )
            fit = "conditional exact" if exact else "conditional local least squares"
        return A, x, pred, fit, multiplier, set_aside, internal
