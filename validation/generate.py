"""Generate reproducible tutorial data from specified positional populations.

Use direct enumeration of isotope assignments to generate areas. The
correction model is used only to list acquisition channels and to estimate
fractions from those areas. Thus the intended label distributions are known
independently of the matrix used for correction.
"""

import csv
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import math
from functools import reduce
from operator import mul
import re

import isocor
from isocor.file_io import save

ROOT = Path(__file__).resolve().parents[1] / "examples"
DATA = Path(isocor.__file__).parent / "data"
DB = defaultdict(list)
with (DATA / "Isotopes.dat").open() as stream:
    for row in csv.DictReader(stream):
        DB[row["element"]].append((float(row["mass"]), float(row["abundance"])))

CN = {
    "13C": {"natural": True, "purity": [0.01, 0.99]},
    "15N": {"natural": True, "purity": [0.005, 0.995]},
}
IDEAL = {t: {"natural": False, "purity": [0, 1]} for t in CN}
C = {"13C": CN["13C"]}
S = {"34S": {"natural": True, "purity": [0.02, 0.01, 0.96, 0, 0.01]}}
HIGH = {"resolution": 100000, "model": "constant", "reference": 200}

# (directory, precursor formula, product formula, retained IDs, tracers,
#  product settings, Q1 settings, selected, omit channels)
CASES = [
    ("ms_single_low", "C2N", "", (), C, {}, {}, False, False),
    ("ms_single_high", "C2N", "", (), C, HIGH, {}, False, False),
    ("ms_dual_nominal_ideal", "C2N", "", (), IDEAL, {}, {}, False, False),
    ("msms_conditional", "C2N", "C2", ("C1", "C2"), IDEAL, {}, {}, True, False),
    ("ms_dual_low", "C2N", "", (), CN, {}, {}, False, False),
    ("ms_dual_high", "C2N", "", (), CN, HIGH, {}, False, False),
    ("msms_all_single", "C2N", "C", ("C1",), C, {}, {}, False, False),
    ("msms_selected_single", "C2N", "C", ("C1",), C, {}, {}, True, False),
    ("msms_all_dual", "C2N", "CN", ("C1", "N1"), CN, HIGH, {}, False, False),
    ("msms_selected_dual", "C2N", "C2", ("C1", "C2"), CN, {}, {}, True, False),
    ("msms_mixed_resolution", "C2N", "CN", ("C1", "N1"), CN, {}, HIGH, True, False),
    ("incomplete", "C2N", "", (), CN, HIGH, {}, False, True),
    ("msms_all_single_high", "C2N", "C", ('C1',), C, HIGH, {}, False, False),
    ("msms_all_dual_low", "C2N", "CN", ('C1', 'N1'), CN, {}, {}, False, False),
    ("msms_single_low_high", "C2N", "C", ('C1',), C, HIGH, {}, True, False),
    ("msms_single_high_low", "C2N", "C", ('C1',), C, {}, HIGH, True, False),
    ("msms_single_high_high", "C2N", "C", ('C1',), C, HIGH, HIGH, True, False),
    ("msms_dual_high_high", "C2N", "CN", ('C1', 'N1'), CN, HIGH, HIGH, True, False),
    ("sulfur", "S2", "", (), S, {}, {}, False, False),
]


def positions(formula):
    """Enumerate all atoms with a stable element-specific index."""
    return [
        f"{e}{i+1}"
        for e, n in re.findall(r"([A-Z][a-z]*)([0-9]*)", formula)
        for i in range(int(n or 1))
    ]


def element(atom):
    return atom.rstrip("0123456789")


def light_mass(ids):
    return sum(DB[element(a)][0][0] for a in ids) - 0.000548579909065


def observed(row, prefix, mass, shift, spec):
    """Apply the specified nominal channel or m/z integration region."""
    if row.get(prefix + "mz_min"):
        return float(row[prefix + "mz_min"]) <= mass < float(row[prefix + "mz_max"])
    if row.get(prefix + "mz"):
        center = float(row[prefix + "mz"])
        width = 1.66 * center / spec["resolution"]
        return abs(center - mass) <= width
    if row.get(prefix + "isotopologue"):
        return int(row[prefix + "isotopologue"]) == shift
    return True


def generate(case):
    name, formula, fragment, retained, tracers, prod, q1, selected, missing = case
    folder = (
        ROOT
        / {
            "ms_single_low": "MS/Single_13C_low_resolution",
            "ms_single_high": "MS/Single_13C_high_resolution",
            "msms_all_single_high": "MSMS_all_precursors/Single_13C_high_resolution",
            "msms_all_dual_low": "MSMS_all_precursors/Multiple_13C_15N_low_resolution",
            "msms_single_low_high": "MSMS_selected_precursors/Single_13C_low_Q1_high_product",
            "msms_single_high_low": "MSMS_selected_precursors/Single_13C_high_Q1_low_product",
            "msms_single_high_high": "MSMS_selected_precursors/Single_13C_high_Q1_high_product",
            "msms_dual_high_high": "MSMS_selected_precursors/Multiple_13C_15N_high_Q1_high_product",
            "sulfur": "MS/Single_34S_low_resolution",
            "ms_dual_low": "MS/Multiple_13C_15N_low_resolution",
            "ms_dual_high": "MS/Multiple_13C_15N_high_resolution",
            "ms_dual_nominal_ideal": "MS/Multiple_13C_15N_low_resolution_ideal",
            "incomplete": "MS/Multiple_13C_15N_high_resolution_missing_peaks",
            "msms_all_single": "MSMS_all_precursors/Single_13C_low_resolution",
            "msms_selected_single": "MSMS_selected_precursors/Single_13C_low_resolution",
            "msms_selected_dual": "MSMS_selected_precursors/Multiple_13C_15N_low_resolution",
            "msms_all_dual": "MSMS_all_precursors/Multiple_13C_15N_high_resolution",
            "msms_conditional": "MSMS_selected_precursors/Multiple_13C_15N_low_resolution_separate_spectra",
            "msms_mixed_resolution": "MSMS_selected_precursors/Multiple_13C_15N_high_Q1_low_product",
            "method": "MSMS_selected_precursors/Multiple_13C_15N_alanine_low_Q1_high_product",
            "transmission": "MSMS_all_precursors/Single_13C_low_resolution_two_fragments",
        }[name]
    )
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "Reference").mkdir(exist_ok=True)
    for filename in ("Isotopes.dat", "Derivatives.dat"):
        (folder / filename).write_bytes((DATA / filename).read_bytes())
    method = folder / "Method.dat"
    definition = dict(name="X", formula=formula, charge=1)
    if fragment:
        definition.update(
            fragment="F",
            fragment_formula=fragment,
            fragment_charge=1,
            atoms=",".join(retained),
        )
    save(method, [definition])
    options = dict(tracers=tracers, product=prod, precursor=q1)
    rows = isocor.measurements_template(method, selected=selected, **options)
    save(folder / "Reference" / "Template.tsv", rows)
    # The precursor and product have unit charge. If intact MS, all atoms
    # are retained. The weights define a population of positional states.
    atoms = positions(formula)
    retained = set(retained if fragment else atoms)
    tracer_by_element = {t.lstrip("0123456789"): (t, v) for t, v in tracers.items()}
    sites = [a for a in atoms if element(a) in tracer_by_element]
    states = list(product((0, 1), repeat=len(sites)))
    weights = [i + 1 for i in range(len(states))]
    total = sum(weights)
    truth = defaultdict(float)
    areas = [0.0] * len(rows)
    truth_rows = []
    for state, weight in zip(states, weights):
        labeled = dict(zip(sites, state))
        fraction = weight / total
        truth_rows.append(dict(**labeled, fraction=fraction))

        def counts(kept):
            return tuple(
                sum(labeled[a] for a in sites if a in kept and element(a) == e)
                for e in tracer_by_element
            )

        def label(values):
            return ",".join(f"{t}={n}" for t, n in zip(tracers, values))

        a, b = counts(set(atoms)), counts(retained)
        for title, v, kept in [("precursor", a, set(atoms))] + (
            [("fragment/F", b, retained)] if fragment else []
        ):
            truth[title + "/" + label(v)] += fraction
            k = 0
            for (e, (t, _)), n in zip(tracer_by_element.items(), v):
                k += n * (int(t[: -len(e)]) - round(DB[e][0][0]))
                cap = sum(element(x) == e for x in kept)
                if cap:
                    truth[f"{title}/enrichment/{t}"] += fraction * n / cap
                    truth[f"{title}/{t}={n} marginal"] += fraction
            truth[f"{title}/M+{k}"] += fraction
        if fragment:
            truth["transition/F/" + label(a) + " -> " + label(b)] += fraction
        # The forward calculation uses explicit atomic isotope assignments.
        # It never invokes GeneralizedMetaboliteCorrector.matrix or the correction solver.
        distributions = []
        for atom in atoms:
            e = element(atom)
            probs = [p for _, p in DB[e]]
            if labeled.get(atom):
                probs = tracer_by_element[e][1]["purity"]
            elif e in tracer_by_element and not tracer_by_element[e][1]["natural"]:
                probs = [1] + [0] * (len(probs) - 1)
            distributions.append(
                [
                    (m - DB[e][0][0], round(m - DB[e][0][0]), p)
                    for (m, _), p in zip(DB[e], probs)
                    if p
                ]
            )
        for assignment in product(*distributions):
            prob = reduce(mul, (v[2] for v in assignment), 1.0)
            precursor_mass = light_mass(atoms) + sum(v[0] for v in assignment)
            precursor_shift = sum(v[1] for v in assignment)
            kept = [v for x, v in zip(atoms, assignment) if x in retained]
            product_mass = light_mass(retained) + sum(v[0] for v in kept)
            product_shift = sum(v[1] for v in kept)
            for j, row in enumerate(rows):
                if observed(
                    row, "precursor_", precursor_mass, precursor_shift, q1
                ) and observed(row, "", product_mass, product_shift, prod):
                    areas[j] += 100000 * fraction * prob
    save(folder / "Reference" / "Population.tsv", truth_rows)
    save(
        folder / "Reference" / "Truth.tsv",
        [dict(quantity=k, fraction=v) for k, v in sorted(truth.items())],
    )
    ifab = []
    for row, area in zip(rows, areas):
        ifab.append(dict(row, sample="S1", area=format(area, ".14g")))
    if missing:
        # Keep the first four exact channels. Blank areas mean unmeasured.
        for r in ifab[4:]:
            r["area"] = ""
    if name == "msms_conditional":
        # Each isolated precursor spectrum is independently normalised.
        sums = defaultdict(float)
        for r in ifab:
            sums[r["precursor_isotopologue"]] += float(r["area"])
        for r in ifab:
            r["group"] = r["precursor_isotopologue"]
            r["area"] = float(r["area"]) / sums[r["group"]]
    save(folder / "Measurements.tsv", ifab)

    def stage(spec):
        return dict(
            high=bool(spec),
            model=spec.get("model", "constant"),
            resolution=str(spec.get("resolution", 100000)),
            reference=str(spec.get("reference", 200)),
        )

    (folder / "Settings.json").write_text(
        json.dumps(
            dict(
                format="IsoCor settings 1",
                tracers=tracers,
                product=stage(prod),
                precursor=stage(q1),
            ),
            indent=2,
        )
        + "\n"
    )
    result = isocor.correct_file(folder / "Measurements.tsv", bounds=True, **options)[
        "X"
    ]["S1"]
    for row in result["quantities"]:
        if row["fraction"] is not None and row["quantity"] in truth:
            assert abs(row["fraction"] - truth[row["quantity"]]) < 1e-7, (name, row)
    save(
        folder / "Reference" / "Results.tsv",
        [
            dict(sample="S1", metabolite="X", derivative="", **r)
            for r in result["quantities"]
        ],
    )
    (folder / "Reference" / "Results.json").write_text(
        json.dumps({"X": {"S1": result}}, indent=2, allow_nan=False) + "\n"
    )
    print(name, result["matrix"]["rank"], result["composition"]["rank"])


if __name__ == "__main__":
    for case in CASES:
        generate(case)
