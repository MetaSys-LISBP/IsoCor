"""Generate additional practical examples from explicit forward calculations.

The expected precursor and fragment fractions are chosen first. Measured
areas are calculated by independent polynomial convolution or direct
enumeration, and only then supplied to IsoCor for correction.
"""
import csv
import json
from itertools import product
from pathlib import Path
import shutil

import numpy as np
import isocor
from isocor.advanced import save

ROOT = Path(__file__).resolve().parents[1] / "examples"
DATA = Path(isocor.__file__).parent / "data"
DB = {}
with (DATA / "Isotopes.dat").open() as stream:
    for row in csv.DictReader(stream):
        DB.setdefault(row["element"], []).append(
            (float(row["mass"]), float(row["abundance"]))
        )

CARBON = {"13C": {"natural": True, "purity": [0.01, 0.99]}}
IDEAL = {"13C": {"natural": False, "purity": [0., 1.]}}
DUAL = {**IDEAL, "15N": {"natural": False, "purity": [0., 1.]}}
STAGE = dict(high=False, model="constant", resolution="100000", reference="200")


def setup(folder, tracers, method_rows):
    """Write reusable input settings and the reference isotope table."""
    folder = ROOT / folder
    (folder / "Reference").mkdir(parents=True, exist_ok=True)
    save(folder / "Method.dat", method_rows)
    shutil.copyfile(DATA / "Isotopes.dat", folder / "Isotopes.dat")
    (folder / "Settings.json").write_text(json.dumps(
        dict(format="IsoCor settings 1", tracers=tracers,
             product=STAGE, precursor=STAGE), indent=2) + "\n")
    return folder


def reference(folder, tracers, expected):
    """Correct generated measurements and independently verify expected fractions."""
    result = isocor.correct_file(folder / "Measurements.tsv", tracers=tracers, bounds=True)
    rows = []
    for metabolite, samples in result.items():
        for sample, record in samples.items():
            name, marker, derivative = metabolite.partition(" [")
            rows.extend(dict(sample=sample, metabolite=name,
                             derivative=derivative.rstrip("]") if marker else "", **r)
                        for r in record["quantities"])
    save(folder / "Reference/Results.tsv", rows)
    (folder / "Reference/Results.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n")
    save(folder / "Reference/Expected_fractions.tsv", expected)
    for row in expected:
        val = next(r["fraction"] for r in result[row["metabolite"]][row["sample"]]["quantities"]
                   if r["quantity"] == row["quantity"])
        assert abs(val - row["fraction"]) < 1e-7, (folder, row, val)


def mass_polynomial(element):
    """Natural nominal-mass distribution for one atom, independently of IsoCor."""
    atoms = DB[element]
    result = np.zeros(1 + max(round(m - atoms[0][0]) for m, _ in atoms))
    for m, a in atoms:
        result[round(m - atoms[0][0])] += a
    return result


def alanine():
    """A realistic single-tracer MS case with a wide-format input table."""
    f = setup("MS/Single_13C_alanine_own_data", CARBON,
              [dict(name="Ala", formula="C3H8NO2", charge=1)])
    wide, long, expected = [], [], []
    for sample, fractions, scale in [
        ("Control", [1., 0., 0., 0.], 100000),
        ("Labeled_1", [.1, .2, .3, .4], 80000),
        ("Labeled_2", [.25, .25, .25, .25], 120000),
    ]:
        nuisance = np.array([1.])
        for element, count in [("H", 8), ("N", 1), ("O", 2)]:
            for _ in range(count):
                nuisance = np.convolve(nuisance, mass_polynomial(element))
        area = np.zeros(4)
        for k, fraction in enumerate(fractions):
            distribution = nuisance.copy()
            for i in range(3):
                distribution = np.convolve(distribution, [.01, .99] if i < k else mass_polynomial("C"))
            area += scale * fraction * distribution[:4]
            expected.append(dict(sample=sample, metabolite="Ala",
                                 quantity=f"precursor/13C={k}", fraction=fraction))
        expected.append(dict(sample=sample, metabolite="Ala", quantity="precursor/enrichment/13C",
                             fraction=sum(k*v for k,v in enumerate(fractions))/3))
        wide.append(dict(sample=sample, metabolite="Ala",
                         **{f"M+{i}": f"{a:.10f}" for i, a in enumerate(area)}))
        long.extend(dict(sample=sample, metabolite="Ala", isotopologue=i,
                         area=f"{a:.10f}") for i, a in enumerate(area))
    save(f / "Analytical_platform.tsv", wide)
    save(f / "Measurements.tsv", long)
    reference(f, CARBON, expected)


def windows():
    """Explicit precursor and product m/z windows and known response differences."""
    f = setup("MSMS_selected_precursors/Multiple_13C_15N_windows_and_response", DUAL,
              [dict(name="X", formula="C2N", charge=1, fragment="F",
                    fragment_formula="C2", fragment_charge=1, atoms="C1,C2")])
    weights = [1, 2, 8, 10, 7, 8]
    rows, expected = [], []
    precursor = 2*DB["C"][0][0]+DB["N"][0][0]-.000548579909065
    fragment = 2*DB["C"][0][0]-.000548579909065
    for (c,n), count in zip(product(range(3), range(2)), weights):
        response = 2. if c==1 else 1.
        rows.append(dict(sample="S1", metabolite="X", fragment="F",
                         precursor_mz_min=f"{precursor+c+n-.4:.7f}",
                         precursor_mz_max=f"{precursor+c+n+.4:.7f}",
                         mz_min=f"{fragment+c-.4:.7f}",
                         mz_max=f"{fragment+c+.4:.7f}",
                         group="calibrated", response=response, area=count*1000*response))
        expected.append(dict(sample="S1", metabolite="X",
                             quantity=f"precursor/13C={c},15N={n}", fraction=count/36))
    save(f / "Measurements.tsv", rows)
    reference(f, DUAL, expected)


def derivative():
    """A named non-labelable carbon moiety retained by a selected fragment."""
    f = setup("MSMS_selected_precursors/Single_13C_derivative", IDEAL,
              [dict(name="X", formula="C2", charge=1, derivative="ReagentC",
                    fragment="F", fragment_formula="C", fragment_charge=1,
                    atoms="C1", fragment_derivative="C")])
    save(f / "Derivatives.dat", [dict(name="ReagentC", formula="C")])
    area = {}
    for (c1,c2), fraction in zip(product(range(2),repeat=2), [.1,.2,.3,.4]):
        # The added carbon is present on both ions, and has natural
        # abundance regardless of the natural-abundance tracer option.
        for d, probability in enumerate(mass_polynomial("C")):
            key = (c1+c2+d, c1+d)
            area[key] = area.get(key, 0.) + 100000*fraction*probability
    save(f/"Measurements.tsv", [
        dict(sample="S1", metabolite="X", derivative="ReagentC", fragment="F",
             precursor_isotopologue=q, isotopologue=p, area=f"{a:.10f}")
        for (q,p),a in sorted(area.items())
    ])
    expected = [
        dict(sample="S1", metabolite="X [ReagentC]", quantity=f"precursor/13C={k}", fraction=v)
        for k,v in enumerate([.1,.5,.4])
    ] + [
        dict(sample="S1", metabolite="X [ReagentC]", quantity=f"fragment/F/13C={k}", fraction=v)
        for k,v in enumerate([.3,.7])
    ]
    reference(f, IDEAL, expected)


def joint_variants():
    """Illustrate a mixed file and separately defined ion forms."""
    original = ROOT / "Joint_MS_MSMS"
    with (original / "MS.tsv").open() as stream:
        ms = list(csv.DictReader(stream,delimiter="\t"))
    with (original / "MSMS.tsv").open() as stream:
        msms = list(csv.DictReader(stream,delimiter="\t"))
    path = original / "Combined_measurements.tsv"
    save(path,[dict(row, group="intact") for row in ms] +
         [dict(row, group="fragment") for row in msms])
    r = isocor.correct_file(path,tracers=DUAL,bounds=True)
    (original/"Reference/Combined_file_results.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    save(original/"Reference/Combined_file_results.tsv", [
        dict(sample=s,metabolite=m,**q) for m,samples in r.items() for s,record in samples.items() for q in record["quantities"]
    ])
    folder = ROOT / "Joint_different_ion_forms"
    for sub, data, method in [
        ("Intact",ms,dict(name="X", formula="C2N", charge=1, molecule_id="example_X")),
        ("Fragment",msms,dict(name="X", formula="C2N", charge=1,
                              derivative_formula="C", molecule_id="example_X",
                              fragment="F", fragment_formula="C2", fragment_charge=1,
                              atoms="C1,C2")),
    ]:
        dest=setup(folder.relative_to(ROOT)/sub,DUAL,[method])
        save(dest/"Measurements.tsv", data)
    (folder/"Reference").mkdir(exist_ok=True)
    settings=json.loads((original/"Settings.json").read_text())
    (folder/"Settings.json").write_text(json.dumps(settings,indent=2)+"\n")
    result=isocor.correct_datasets([folder/"Intact/Measurements.tsv",folder/"Fragment/Measurements.tsv"],tracers=DUAL)
    assert result["comparison"][-1]["identified"]==6
    (folder/"Reference/Results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    save(folder/"Reference/Comparison.tsv",result["comparison"])
    save(folder/"Reference/Results.tsv",[
        dict(sample=rec["sample"],metabolite=rec["metabolite"],dataset=rec["dataset"],**q)
        for rec in result["results"] for q in rec["quantities"]
    ])
    for row in result["results"][0]["quantities"]:
        if row["quantity"].startswith("precursor/") and row["fraction"] is not None:
            # The six joint fractions are checked against the original designed population.
            name=row["quantity"]
            if name in [f"precursor/13C={c},15N={n}" for c,n in product(range(3),range(2))]:
                ci,ni=map(int,[name.split("13C=")[1].split(",")[0],name.split("15N=")[1]])
                assert abs(row["fraction"]-[1,2,8,10,7,8][ci*2+ni]/36)<1e-7
    # Keep only useful files in the individual acquisition folders.
    for sub in ("Intact","Fragment"):
        (folder/sub/"Reference").rmdir()


if __name__ == "__main__":
    alanine()
    windows()
    derivative()
    joint_variants()
