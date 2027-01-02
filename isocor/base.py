"""Chemical definitions, isotope validation and the specialized MS interface."""

import re
from collections import Counter
from collections.abc import Mapping
from itertools import product
import math
from decimal import Decimal as D, localcontext
from copy import deepcopy


def _decimal_mass(value):
    """Preserve the exact value of a database mass, including binary floats."""
    if hasattr(value, "item"):
        value = value.item()
    return D.from_float(value) if isinstance(value, float) else D(value)


class LabelledChemical(object):
    """A labeled chemical considered for isotope correction.

    This class defines and check the parameters (formulas, tracer, etc.). needed
    to model a chemical undergoing MS correction.

    Default isotopic data come from:

        Isotopic Compositions of the Elements 2013, Pure Appl. Chem.,
        2016, Vol. 88, No. 3, pp. 293-306, https://doi.org/10.1515/pac-2015-0503

    Warning:
        Except specified otherwise, you should never set any attribute at runtime.
        Always make a new instance if you wish to change the parameters.

    Args:
        formula (str): elemental formula of the metabolite moiety (e.g. "C3H7O6P")
        inchi (str): InChI of the metabolite (e.g. "InChI=1/C6H12O6/c7-1-2-3(8)4(9)5(10)6(11)12-2/
            h2-11H,1H2/t2-,3-,4+,5-,6+/m1/s1" for alpha- D -glucopyranose).
            Note that the InChI might represents the metabolite moiety (e.g. a fragment
            ion) or the metabolite, hence its formula may differ from :py:attr:`~formula`.
        tracer (str): single isotopic tracer (e.g. "13C").
        tracers (dict): mapping of isotope names to purity vectors and natural flags.
            Use one tracer per element. Do not combine with scalar tracer arguments.
        charge (int): charge of the detected ion
        label (str): metabolite abbreviation (e.g. "G3P")
        data_isotopes (dict): isotopic data with mass and abundance
            as in :py:attr:`~LabelledChemical.DEFAULT_ISODATA`.
            If set to `None`, default isotopic data are used.
        derivative_formula (str): elemental formula of the derivative moiety
        tracer_purity (list): proportion of each isotope of the tracer element (metabolite moiety)
            The list must have the same length as the list of isotopes for the relevant
            isotope in :py:attr:`~data_isotopes`. Must be normalized to one.
            If set to `None`, a perfect purity is assumed.
        correct_NA_tracer (bool): flag to correct tracer natural abundance or not.
            If set to True, tracer elements of the metabolite moiety will be
            corrected for the natural isotopic abundance of the tracer.
            Note that tracer elements from the derivative moiety will always be
            corrected at natural abundance (by definition of a derivative moiety).
    """

    DEFAULT_ISODATA = {"C": {"abundance": [0.9893, 0.0107],
                             "mass": [D('12.0'), D('13.003354835')]},
                       "H": {"abundance": [0.999885, 0.000115],
                             "mass": [D('1.0078250322'), D('2.0141017781')]},
                       "N": {"abundance": [0.99636, 0.00364],
                             "mass": [D('14.003074004'), D('15.000108899')]},
                       "P": {"abundance": [1.],
                             "mass": [D('30.973761998')]},
                       "O": {"abundance": [0.99757, 0.00038, 0.00205],
                             "mass": [D('15.99491462'), D('16.999131757'), D('17.999159613')]},
                       "S": {"abundance": [0.9499, 0.0075, 0.0425, 0.0, 0.0001],
                             "mass": [D('31.972071174'), D('32.971458910'), D('33.9678670'), D('35.0'), D('35.967081')]},
                       "Si": {"abundance": [0.92223, 0.04685, 0.03092],
                              "mass": [D('27.976926535'), D('28.976494665'), D('29.9737701')]}}

    def __init__(self, formula, tracer=None, derivative_formula=None, tracer_purity=None,
                 correct_NA_tracer=False, data_isotopes=None, charge=None, label=None,
                 inchi=None, *, tracers=None):
        """Initialize a new LabelledChemical with its associated data."""
        # Load the isotope table before validating the chemical composition.
        self._data_isotopes = deepcopy(self.DEFAULT_ISODATA if data_isotopes is None else data_isotopes)
        require(self._data_isotopes, "Empty isotope database")
        # A Decimal made from a binary float retains its exact numeric value.
        # Both algorithms therefore see the same isotope masses; caller data
        # and the class-level defaults are never modified.
        for data in self._data_isotopes.values():
            if "mass" in data:
                try:
                    data["mass"] = [_decimal_mass(m) for m in data["mass"]]
                except (TypeError, ValueError, ArithmeticError) as err:
                    raise ValueError("Invalid isotope masses") from err
        generalized = tracers is not None
        if generalized:
            require(tracer is None and tracer_purity is None and not correct_NA_tracer,
                    "Specify tracer options in the tracers mapping")
        else:
            self._check_data_isotopes(self._data_isotopes)
        # Pseudo-private attributes (mostly to work with properties)
        self._molecular_weight = None
        self._tracer_purity = deepcopy(tracer_purity)
        self._correct_NA_tracer = correct_NA_tracer
        self._formula = composition(formula)
        self._inchi = inchi if inchi is not None else ""
        self._isotopic_inchi = None
        self._derivative_formula = composition(derivative_formula or "")
        self._correction_formula = None
        self._mzshift_tracer = None
        self._str_formula = formula
        self._str_derivative_formula = derivative_formula if derivative_formula is not None else ""
        self._str_tracer_code = tracer
        self.signed_charge = None
        try:
            if generalized and charge is not None:
                require(isinstance(charge, (int, float)) and not isinstance(charge, bool)
                        and float(charge).is_integer(), "Invalid charge")
            if charge is not None:
                require(not isinstance(charge, bool) and D(str(charge)) == int(charge),
                        "Invalid charge")
            self.signed_charge = None if charge is None else int(charge)
            self._charge = None if charge is None else abs(self.signed_charge)
            if self._charge == 0:
                raise ValueError(
                    "'charge' parameter should not be 0 ({})".format(charge))
        except:
            raise ValueError("'charge' parameter should be a non-null integer ({})".format(charge))
        require(self.formula, "The elemental formula is empty.")
        # Both algorithms require isotope data for every atom in the ion.
        for element in self.formula + self.derivative_formula:
            require(element in self.data_isotopes, "Missing isotope data for " + element)
            if generalized:
                validate_isotope_element(element, self.data_isotopes[element])
        if generalized:
            require(isinstance(tracers, Mapping) and tracers, "Specify formula and tracers")
            self.tracer_specs = self._validate_tracers(tracers)
            self.tracer_elements = {e: spec["name"] for e, spec in self.tracer_specs.items()}
            self.label = label if label is not None else "|".join(
                [formula, self._str_derivative_formula, ",".join(tracers)])
            # A single-tracer description also exposes the scalar properties.
            if len(self.tracer_specs) == 1:
                self._tracer_el, spec = next(iter(self.tracer_specs.items()))
                self._idx_tracer = spec["index"]
                self._str_tracer_code = spec["name"]
                self._tracer_purity = spec["purity"]
                self._correct_NA_tracer = spec["natural"]
        else:
            self._tracer_el, self._idx_tracer = self._parse_strtracer(tracer)
            self.label = label if label is not None else "|".join(
                [formula, self._str_derivative_formula, tracer])
            require(self._tracer_el in self.formula,
                    f"The tracer element {self._tracer_el} is not present in the metabolite {self.label} ({formula}).")
            require(self._idx_tracer > 0, "Use a heavy tracer")
            prob(self.tracer_purity, len(self.data_isotopes[self._tracer_el]["mass"]))
            self.tracer_elements = {self._tracer_el: tracer}
            self.tracer_specs = {self._tracer_el: dict(
                name=tracer, index=self._idx_tracer, purity=tuple(self.tracer_purity),
                natural=self.correct_NA_tracer)}

    def _validate_tracers(self, tracers):
        """Check isotope identities, purity and natural-abundance settings."""
        specs = {}
        for name, cfg in tracers.items():
            match = re.fullmatch(r"(\d+)([A-Z][a-z]*)", name) if isinstance(name, str) else None
            require(match and isinstance(cfg, Mapping) and set(cfg) <= {"purity", "natural"}
                    and isinstance(cfg.get("natural", True), bool),
                    "Check tracer definition")
            number, element = match.groups()
            require(element in self.formula,
                    f"The tracer element {element} is not present in the metabolite ({self._str_formula}).")
            require(element not in specs, "Use one tracer per accessible element")
            masses = self.data_isotopes[element]["mass"]
            idx = [round(float(m)) for m in masses].index(int(number))
            require(idx > 0, "Use a heavy tracer")
            purity = prob(cfg.get("purity", [float(i == idx) for i in range(len(masses))]),
                          len(masses))
            specs[element] = dict(name=name, index=idx, purity=purity,
                                  natural=cfg.get("natural", True))
        return specs

    def map_fragments(self, fragments):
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
        parts = {}
        kept = {}
        for f, d in fragments.items():
            a, b = composition(d["formula"]), composition(d.get("derivative", ""))
            require(
                a + b and not (a - self.formula) and not (b - self.derivative_formula),
                "Invalid fragment " + f,
            )
            require(
                f not in ("precursor", "")
                and (f != "MS" or (a == self.formula and b == self.derivative_formula)),
                "Reserved fragment name",
            )
            if "atoms" in d:
                ids = retained_atoms(d["atoms"], self.formula)
                counts = Counter(re.match(r"[A-Za-z]+", atom).group() for atom in ids)
                for e in self.formula:
                    mapped = counts[e]
                    require(mapped <= a[e], "Too many mapped atoms of " + e)
                    if e not in self.tracer_elements:
                        continue
                    require(
                        mapped == a[e],
                        f"Inconsistent retained {e} in fragment {f}: mapped {mapped}, but its formula contains {a[e]}. Check the retained atom IDs and fragment formula.",
                    )
            # For a single fragment any numbering gives the same distribution.
            # With several fragments the intersection of retained sites matters.
            else:
                require(
                    len(fragments) == 1 or f == "MS" and a == self.formula,
                    "Map tracer atoms for joint fragments",
                )
                ids = atoms(a)
            kept[f] = set(ids)
            parts[f] = (a, b)
        return parts, kept

    @property
    def data_isotopes(self):
        """dict of dicts: isotopic data with mass and abundance

        See :py:attr:`~LabelledChemical.DEFAULT_ISODATA` for an example.
        """
        return self._data_isotopes

    @property
    def formula(self):
        """Counter: elemental formula of the metabolite moiety"""
        if self._formula is None:
            self._formula = self._parse_strformula(self._str_formula)
        return self._formula

    @property
    def isotopic_inchi(self):
        """Generate isotopic inchis of the corrected fractions, or just the isotopic layer if no
        InChI has been provided.

        Standard proposed by the InChI Isotopologue and Isotopomer Development Team:

        The isotope-count layer follows the form
        ``/a(<element><isotope_count><isotope_designation>[,<atom_number>])``.
        The designation is the signed mass difference from the rounded
        average atomic mass of that element. For example, two 118Sn atoms
        are represented by ``/a(Sn2-1)``.

        A glucose isotopologue with two 13C atoms and four 12C atoms has
        the layer ``/a(C2+1),(C4+0)``.

        Returns:
            list: isotopic inchis
        """
        if len(self.tracer_specs) > 1:
            if self._isotopic_inchi is None:
                self._isotopic_inchi = [
                    isotope_count_inchi(self._inchi, self.formula, self.tracer_elements,
                                        self.data_isotopes, counts)
                    for counts in product(*(range(self.formula[e] + 1)
                                            for e in self.tracer_elements))
                ]
            return self._isotopic_inchi
        if self._isotopic_inchi is None:
            tracer_info = self.data_isotopes[self._tracer_el]
            average_iso_mass = round(sum([D(tracer_info["abundance"][i]) * tracer_info["mass"][i] for i in range(len(tracer_info["abundance"]))]))
            tracer_mass = tracer_info["mass"][self._idx_tracer]
            tracer_isotope_designation = round(tracer_mass - average_iso_mass)
            isotope_designation_0 = round(tracer_info["mass"][0] - average_iso_mass)
            # generate isotopic inchis
            self._isotopic_inchi = []
            for j in range(self.formula[self._tracer_el] + 1):
                if j == 0:
                    tmp = '{}/a({}{}{:+d})'.format(self._inchi, self._tracer_el, self.formula[self._tracer_el], isotope_designation_0)
                elif j == self.formula[self._tracer_el]:
                    tmp = '{}/a({}{}{:+d})'.format(self._inchi, self._tracer_el, self.formula[self._tracer_el], tracer_isotope_designation)
                else:
                    tmp = '{}/a({}{}{:+d}),({}{}{:+d})'.format(self._inchi, self._tracer_el, j, tracer_isotope_designation, self._tracer_el, self.formula[self._tracer_el] - j, isotope_designation_0)
                self._isotopic_inchi.append(tmp)
        return self._isotopic_inchi

    @property
    def derivative_formula(self):
        """Counter: elemental formula of the derivative moiety."""
        if self._derivative_formula is None:
            self._derivative_formula = self._parse_strformula(
                self._str_derivative_formula)
        return self._derivative_formula

    @property
    def charge(self):
        """int: absolute value of the charge of the metabolite."""
        return self._charge

    @property
    def inchi(self):
        """str: inchi of the metabolite."""
        return self._inchi

    @property
    def tracer_purity(self):
        """list: proportion of each isotope for the tracer element of the metabolite"""
        if len(getattr(self, "tracer_specs", {})) > 1:
            raise ValueError("This property applies to a single tracer; use tracer_specs.")
        if self._tracer_purity is None:  # silently replace None by default value
            default_purity = [0.0] * \
                len(self.data_isotopes[self._tracer_el]["mass"])
            default_purity[self._idx_tracer] = 1.0  # perfect purity
            self._tracer_purity = default_purity
        return self._tracer_purity

    @property
    def correct_NA_tracer(self):
        """bool: correct tracer natural abundance if set to True"""
        if len(getattr(self, "tracer_specs", {})) > 1:
            raise ValueError("This property applies to a single tracer; use tracer_specs.")
        return self._correct_NA_tracer

    @property
    def molecular_weight(self):
        """Decimal: exact molecular weight of the metabolite.

        Including the derivative and the tracer.
        """
        if self._molecular_weight is None:
            masses = [(_decimal_mass(self.data_isotopes[el]["mass"][0]), n)
                      for el, n in (self.formula + self.derivative_formula).items()]
            # A local precision sufficient to retain all supplied mass digits.
            with localcontext() as ctx:
                ctx.prec = max(28, max(m.adjusted() for m, n in masses)
                               - min(m.as_tuple().exponent for m, n in masses)
                               + len(str(sum(n for m, n in masses))) + 2)
                self._molecular_weight = sum(m * n for m, n in masses)
        return self._molecular_weight

    @property
    def mzshift_tracer(self):
        """Decimal: mass shift of the tracer

        Warning:
            Mass shift is computed from the first isotope of the list in :py:attr:`~data_isotopes`.
        """
        if len(getattr(self, "tracer_specs", {})) > 1:
            raise ValueError("This property applies to a single tracer; use tracer_specs.")
        if self._mzshift_tracer is None:
            tracer_mass = self.data_isotopes[self._tracer_el]["mass"][self._idx_tracer]
            m0_mass = self.data_isotopes[self._tracer_el]["mass"][0]
            tracer_mass, m0_mass = _decimal_mass(tracer_mass), _decimal_mass(m0_mass)
            with localcontext() as ctx:
                ctx.prec = max(28, max(tracer_mass.adjusted(), m0_mass.adjusted())
                               - min(tracer_mass.as_tuple().exponent, m0_mass.as_tuple().exponent) + 2)
                self._mzshift_tracer = tracer_mass - m0_mass
            assert self._mzshift_tracer > 0, "Unexpected negative tracer mass shift: {}".format(
                self._mzshift_tracer)
        return self._mzshift_tracer

    @property
    def correction_formula(self):
        """Counter: molecular formula on which the correction will be applied

        This formula is the one on which the correction vector is based.
        Remember that for the correction vector we need **non-tracers atoms**
        from the measured metabolite (all elements excluding the tracer element)
        and **all atoms** from the derivative (including the tracer element).
        """
        if len(getattr(self, "tracer_specs", {})) > 1:
            raise ValueError("This property applies to a single tracer; use tracer_specs.")
        if self._correction_formula is None:
            self._correction_formula = {}
            for element, n_atoms in self.formula.items():
                if element != self._tracer_el:
                    self._correction_formula[element] = n_atoms
            if self.derivative_formula is not None:
                for element, n_atoms in self.derivative_formula.items():
                    self._correction_formula[element] = self._correction_formula.get(
                        element, 0) + n_atoms
        return self._correction_formula

    @staticmethod
    def _parse_strformula(str_formula):
        """Parse the molecular formula.

        Args:
            str_formula (str): molecular formula (e.g. "H2O").

        Returns:
            dict: the number of each element in a dictionnary-like
                counter (e.g. {'H':2,'O':1}).
        """
        return None if str_formula is None else composition(str_formula)

    def _parse_strtracer(self, str_tracer):
        """Parse the tracer code.

        Args:
            str_tracer (str): tracer code (e.g. "13C")

        Returns:
            tuple
                - (str) tracer element (e.g. "C")
                - (int) tracer index in :py:attr:`~data_isotopes`
        """
        try:
            tracer = re.fullmatch(r'(\d+)([A-Z][a-z]*)', str_tracer)
            count = int(tracer.group(1))
            tracer_el = tracer.group(2)
        except (ValueError, AttributeError, TypeError):
            raise ValueError("Invalid tracer code: '{}'."
                             " Please check your inputs.".format(str_tracer))
        best_diff = float("inf")
        idx_tracer = None
        unexpected_msg = "Unexpected tracer code. Are you sure this isotope is "\
                         "in data_isotopes? '{}'".format(str_tracer)
        require(tracer_el in self.data_isotopes, unexpected_msg)
        for i, mass in enumerate(self.data_isotopes[tracer_el]["mass"]):
            test_diff = abs(mass - count)
            if test_diff < best_diff:
                best_diff = test_diff
                idx_tracer = i
        require(best_diff < 0.5, unexpected_msg)
        return (tracer_el, idx_tracer)

    @staticmethod
    def _check_data_isotopes(data_isotopes):
        """Check :py:attr:`~data_isotopes` validity

        Raises:
            ValueError: :py:attr:`~data_isotopes` is corrupted in some way.
        """
        for element, data_el in data_isotopes.items():
            validate_isotope_element(element, data_el, consecutive=True)



class InterfaceMSCorrector(object):
    """Interface for Mass Spectrometry correctors.

    This class defines the minimal methods that a corrector should implement.
    The specialized MS correctors share this vector interface. Generalized
    corrections require measured channel records and expose matrix(rows)
    and correct(rows) instead of a single cached, fixed-channel matrix.
    """

    class ImproperUsageError(Exception):
        """Raised when the corrector is used incorrectly."""
        pass

    def __init__(self):
        self._correction_matrix = None

    @property
    def correction_matrix(self):
        """Correction matrix.

        The correction matrix will be set once and for all using
        :py:meth:`~compute_correction_matrix` during the first access.
        Use `del x.correction_matrix` if you wish to reset it.
        """
        if self._correction_matrix is None:
            self._correction_matrix = self.compute_correction_matrix()
        return self._correction_matrix

    @correction_matrix.deleter
    def correction_matrix(self):
        self._correction_matrix = None

    def compute_correction_matrix(self):
        """Returns the correction matrix taking into account all parameters.

        Warning:
            Does not set :py:attr:`~correction_matrix` if called directly.

        Returns:
            array: the correction matrix
        """
        raise NotImplementedError(
            "This method must be overloaded in a child class.")

    def correct(self, measurement):
        """Return corrected measurement vector.

        Args:
            measurement (list): measured areas

        Returns:
            tuple:
                - corrected_area (array): Corrected area for each peak.
                - isotopologue_fraction (list): The abundance of each tracer
                  isotopologue (corrected area normalized to 1).
                - residuum
                - mean enrichment
        """
        raise NotImplementedError(
            "This method must be overloaded in a child class.")



def require(test, msg):
    """Reject invalid physical inputs even when Python assertions are disabled."""
    if not test:
        raise ValueError(msg)


def composition(s):
    """Parse an elemental formula into a Counter of atom counts.

    An empty string represents an absent moiety. Both fragment conservation
    and the composition of the loss are computed with Counter arithmetic.
    Check containment before subtraction, since Counter drops negative counts.
    """
    # Accept whitespace between element counts and explicit zero counts,
    # as in legacy databases. Do not join split symbols or numbers.
    require(re.fullmatch(r"\s*(?:[A-Z][a-z]*[0-9]*\s*)*", s),
            "Invalid formula " + s)
    c = Counter()
    for e, n in re.findall(r"([A-Z][a-z]*)([0-9]*)", s):
        count = int(n or 1)
        if count:
            c[e] += count
    return c


def validate_isotope_element(element, data, consecutive=False):
    """Check mass and abundance vectors without altering their numeric types.

    The specialized convolution kernels index isotopes by nominal increment.
    Their database must therefore list even zero-abundance intermediate
    isotopes, and preserve the original exact normalization requirement.
    The general mass-grid algorithm also accepts gaps in isotope masses.
    """
    require("mass" in data and "abundance" in data, "Invalid isotope data for " + element)
    masses, abundance = data["mass"], data["abundance"]
    require(len(masses) and len(masses) == len(abundance),
            "Invalid isotope vector lengths for " + element)
    require(all(math.isfinite(x) and x > 0 for x in masses)
            and all(a < b for a, b in zip(masses, masses[1:])), "Invalid isotope masses")
    if consecutive:
        require(all(_decimal_mass(b)-_decimal_mass(a) <= D("1.2") for a, b in zip(masses, masses[1:])),
                "Missing intermediate isotope masses for " + element)
        require(math.fsum(abundance) == 1., "Isotope abundances must sum to one")
    prob(abundance, len(masses))


def prob(v, n):
    """Validate an isotope distribution against the number of database masses."""
    require(
        len(v) == n and all(0 <= p <= 1 for p in v) and abs(sum(v) - 1) < 1e-8,
        "Invalid isotope probabilities: provide one value per isotope, between 0 and 1, summing to one.",
    )
    return tuple(v)


def isotope_count_inchi(base, formula, tracers, isotopes, counts):
    """Append an isotope-count layer, using the supplied tracer order."""
    layer = []
    for (element, tracer), count in zip(tracers.items(), counts):
        size = formula[element]
        if not size:
            continue
        masses = list(map(float, isotopes[element]["mass"]))
        avg = round(sum(x * y for x, y in zip(masses, isotopes[element]["abundance"])))
        heavy = next(m for m in masses if round(m) == int(tracer[: -len(element)]))
        for n, m in ((count, heavy), (size - count, masses[0])):
            if n:
                layer.append(f"({element}{n}{round(m-avg):+d})")
    return base + ("/a" + ",".join(layer) if layer else "")


def atoms(c):
    """Assign positions within each element, e.g. C1, C2 and N1 for C2N."""
    require(sum(c.values()) <= 200000, "Too many atom positions to expand (limit 200,000). Check the elemental formula and atom counts.")
    return {e + str(i + 1) for e, n in c.items() for i in range(n)}


def retained_atoms(value, parent):
    """Expand one-based atom IDs and inclusive ranges against the precursor.

    Accept comma-separated text or an iterable of IDs/ranges. Validate before
    expanding, so accidentally entering a huge endpoint cannot allocate a
    huge list. Atom IDs designate accessible positions, not derivative atoms.
    """
    fields = value.split(",") if isinstance(value, str) else list(value)
    result = []
    seen = set()
    for field in fields:
        token = str(field).strip()
        match = re.fullmatch(r"([A-Z][a-z]*)([0-9]+)(?:\s*-\s*([A-Z][a-z]*)?([0-9]+))?", token)
        require(match, f"Invalid atom IDs: {token!r}")
        element, start, end_element, end = match.groups()
        start, end = int(start), int(end or start)
        require(end_element in (None, element), f"Invalid atom IDs: different elements in {token}")
        require(1 <= start <= end <= parent.get(element, 0),
                f"Invalid atom IDs: {token} is outside the precursor or reversed")
        require(len(result) + end - start + 1 <= 200000,
                "Too many retained atom IDs (limit 200,000). Check the formula and atom ranges.")
        for number in range(start, end + 1):
            atom = f"{element}{number}"
            require(atom not in seen, f"Invalid atom IDs: duplicate atom {atom}")
            seen.add(atom)
            result.append(atom)
    return result


def positive(x):
    """Validate a scale, mass or denominator before using it in a ratio."""
    require(math.isfinite(x) and x > 0, "Expected positive finite value")
    return x


def ion_mz(formula, charge, derivative="", isotopes=None):
    """Compute the reference m/z of a complete ion, including electron mass.

    Args:
        formula: Composition of the ion after adduct formation and
            protonation or deprotonation, excluding derivative atoms.
        charge: Signed integral charge. A cation has lost electrons.
        derivative: Additional atoms present in the measured ion.
        isotopes: Custom isotope table in increasing order of mass.

    Returns:
        The lightest-isotope mass corrected for missing or additional
        electrons and divided by the magnitude of the charge.

    The reference used to specify instrumental resolving power is a
    separate instrument setting. It never enters this calculation.
    """
    db = LabelledChemical.DEFAULT_ISODATA if isotopes is None else isotopes
    require(
        isinstance(charge, (float, int))
        and not isinstance(charge, bool)
        and float(charge).is_integer()
        and charge != 0,
        "Specify a nonzero signed integer charge",
    )
    atoms_ion = composition(formula) + composition(derivative)
    require(atoms_ion, "Enter an ion formula")
    for e in atoms_ion:
        require(e in db and db[e]["mass"], "Missing isotope data for " + e)
    mass = math.fsum(float(db[e]["mass"][0]) * n for e, n in atoms_ion.items())
    return positive((mass - charge * 0.000548579909065) / abs(charge))
