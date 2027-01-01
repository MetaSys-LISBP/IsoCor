"""Analytical regressions for independently scaled spectra and invalid samples.

Simple formulas and pure labels make the forward response explicit; no
measured values below are generated from the matrix being tested.
"""
import csv
import json
from pathlib import Path
import numpy as np
import pytest

from isocor import GeneralizedMetaboliteCorrector, correct_file
from isocor.numerics.composition_fitting import FitError
from isocor.base import retained_atoms
from isocor.numerics.identifiability import space
from isocor.reports.quality_control import diagnostics, fit_warnings, write_qc_report
from isocor.ui.input_files import validate
from isocor.workflows.method_editor import generate_draft, simulate

def measurement(fragment, q, p, area, group=None):
    return dict(fragment=fragment, precursor=q, product=p, area=area,
                group=group or fragment)

@pytest.mark.parametrize("fit", ["exact", "least_squares"])
@pytest.mark.parametrize("observed", [0.00364, 0.5])
def test_uninformative_spectrum_checks_fixed_proportions(fit, observed):
    # The nitrogen-only product has one naturally distributed nitrogen.
    # The C-label fractions are 0.6/0.4, independent of the product distribution.
    p = .00364
    e = GeneralizedMetaboliteCorrector("CN", {"13C": {"natural": False}},
            fragments={"MS": {"formula": "CN"}, "F": {"formula": "N", "atoms": ["N1"]}},
            conditional_fit=fit)
    rows = [measurement("MS", "all", "M+0", 100*.6*(1-p)),
            measurement("MS", "all", "M+1", 100*(.6*p+.4*(1-p))),
            measurement("MS", "all", "M+2", 100*.4*p),
            measurement("F", "all", "M+0", 100*(1-observed)),
            measurement("F", "all", "M+1", 100*observed)]
    if fit == "exact" and observed != p:
        with pytest.raises(FitError, match="Inconsistent"):
            e.correct(rows)
        return
    result = e.correct(rows)
    q = {r["quantity"]: r["fraction"] for r in result["quantities"]}
    assert q["precursor/13C=0"] == pytest.approx(.6)
    assert diagnostics(result)["maximum"] == pytest.approx(abs(observed-p))
    assert result["fit_status"] == ("exact" if observed == p else "approximate")
    assert bool(fit_warnings([result])) == (observed != p)

@pytest.mark.parametrize("fit", ["exact","least_squares"])
@pytest.mark.parametrize("precursor_present",[False, True])
def test_single_channel_requires_positive_precursor(fit, precursor_present, tmp_path):
    # A pure M+2 precursor necessarily produces an M+1 one-carbon fragment.
    # Its measured intensity has an independent scale, but cannot come from
    # a population with absolutely no M+2 precursors.
    e=GeneralizedMetaboliteCorrector("C2", {"13C":{"natural":False}}, fragments={
        "MS":{"formula":"C2"}, "F":{"formula":"C","atoms":["C1"]}}, conditional_fit=fit)
    rows=[measurement("MS","all",f"M+{i}",a) for i,a in
          enumerate([90,0,10] if precursor_present else [100,0,0])]
    rows += [measurement("F","M+2","M+1",100)]
    if fit=="exact" and not precursor_present:
        with pytest.raises(FitError):
            e.correct(rows)
        return
    out=e.correct(rows)
    assert out["fit_status"] == ("exact" if precursor_present else "partial")
    if not precursor_present:
        assert out["set_aside"] or out["internal_only"]
        assert any("partial correction" in w for w in fit_warnings([out]))
        report=write_qc_report(tmp_path/"report.html",[out]).read_text()
        assert 'data-partial="yes"' in report and "Partial correction" in report
        assert 'control-sample' not in report

@pytest.mark.parametrize("variant", ["zero","negative","nan","nonnumeric","fractional","duplicate","impossible","blank"])
def test_one_bad_sample_does_not_stop_a_method_batch(tmp_path,variant):
    # 80% of ions are C0 and 20% C1. No background or purity correction.
    method=tmp_path/"Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    rows=[["Good","X","0","80"],["Good","X","1","20"]]
    bad=[["Bad","X","0","80"],["Bad","X","1","20"]]
    if variant=="zero":
        bad[0][3]=bad[1][3]="0"
    elif variant=="negative": bad[1][3]="-1"
    elif variant=="nan": bad[1][3]="NaN"
    elif variant=="nonnumeric": bad[1][3]="abc"
    elif variant=="fractional": bad[1][2]="1.5"
    elif variant=="duplicate": bad[1][2]="0"
    elif variant=="impossible": bad[1][2]="2"
    elif variant=="blank": bad[0][3]=bad[1][3]=""
    path=tmp_path/"Measurements.tsv"
    with path.open("w",newline="") as f:
        writer=csv.writer(f,delimiter="\t")
        writer.writerow(["sample","metabolite","isotopologue","area"])
        writer.writerows(rows+bad)
    validate(path,method)
    out=tmp_path/"out.tsv"
    results=correct_file(path,method=method,output=out,tracers={"13C":{"natural":False}})["X"]
    good={q["quantity"]:q["fraction"] for q in results["Good"]["quantities"]}
    assert good["precursor/13C=1"] == pytest.approx(.2)
    assert results["Bad"]["fit_status"]=="not corrected"
    with out.open() as f:
        data=list(csv.DictReader(f,delimiter="\t"))
    failed=[row for row in data if row["sample"]=="Bad"]
    assert failed and all(r["fraction"]=="" and r["fit_status"]=="not corrected" for r in failed)

@pytest.mark.parametrize("text,expected",[
    ("C2-15,C20", [f"C{i}" for i in range(2,16)]+["C20"]),
    ("C1,C2,C3",["C1","C2","C3"]),
    ("C2-C5, N1, Si2-3",["C2","C3","C4","C5","N1","Si2","Si3"]),
    (["C2-3","C20"],["C2","C3","C20"]),
])
def test_range_notation(text,expected):
    assert retained_atoms(text,{"C":20,"N":1,"Si":3})==expected

@pytest.mark.parametrize("text",["C0-3","C4-2","C1-N3","C2-15,C8","C2-15,C10-20","C2-25",
                                "C1,,C2","C1-999999999","H1","C1,C1","C1.5"])
def test_invalid_ranges(text):
    with pytest.raises(ValueError,match="Invalid atom IDs"):
        retained_atoms(text,{"C":20,"N":3})

@pytest.mark.parametrize("explicit", [False, True])
@pytest.mark.parametrize("selected", [False, True])
@pytest.mark.parametrize("dual",[False,True])
def test_editor_consistent_default_areas(explicit, selected, dual):
    # With independent 50% labeling of two C sites the C-count marginal is
    # binomial (1/4, 1/2, 1/4). A nitrogen site adds a second independent
    # Bernoulli distribution; selected calibrated transitions identify it
    # when the product retains C and loses N.
    formula="C2N" if dual else "C2"
    fragment="C" if not dual else "C2"
    atoms=("C1,C2" if explicit else "C1-2") if dual else "C1"
    rows=[dict(name="X",formula=formula,charge="1",fragment="MS"),
          dict(name="X",formula=formula,charge="1",fragment="F",fragment_formula=fragment,
               fragment_charge="1",atoms=atoms)]
    ts={"13C":{"natural":False}}
    if dual:ts["15N"]={"natural":False}
    settings=dict(tracers=ts,selected=selected)
    template,areas=generate_draft(rows,settings)
    assert all(r["area"]=="" for r in template)
    assert all(float(a)>=0 for a in areas)
    out=simulate(rows,settings,areas,template)
    assert out.fit_status=="exact"
    q={r["quantity"]:r["fraction"] for r in out}
    assert q["precursor/enrichment/13C"]==pytest.approx(.5)
    if dual:
        assert q["precursor/enrichment/15N"]==pytest.approx(.5)
    else:
        np.testing.assert_allclose([q[f"precursor/13C={i}"] for i in range(3)],[.25,.5,.25],atol=1e-10)

def test_rank_deficient_and_ill_conditioned():
    _,d=space(np.diag([1.,1e-7,0.]))
    assert d["rank"]==2 and d["ill_conditioned"] and d["effective_condition"]==pytest.approx(1e7)

def test_public_generalized_corrector():
    import isocor
    from isocor.correctors.generalized import GeneralizedMetaboliteCorrector
    assert isocor.GeneralizedMetaboliteCorrector is GeneralizedMetaboliteCorrector


def test_documented_partial_example(tmp_path, monkeypatch):
    """Test the analytically defined MS M+2 contradiction through the CLI."""
    from isocor.ui.isocorcli import start_cli
    folder=Path(__file__).resolve().parents[3]/"examples/Quality_control_partial"
    r=correct_file(folder/"Measurements.tsv",bounds=True,tracers={"13C":{"natural":False}})["X"]
    assert {s:x["fit_status"] for s,x in r.items()}=={
        "Consistent":"exact", "Partial":"partial", "Not corrected":"not corrected"}
    for sample,expected in [("Consistent",[.9,0,.1]),("Partial",[1,0,0])]:
        q={x["quantity"]:x["fraction"] for x in r[sample]["quantities"]}
        np.testing.assert_allclose([q[f"precursor/13C={i}"] for i in range(3)],expected,atol=1e-10)
    path=tmp_path/"strict.json"
    monkeypatch.setattr("sys.argv",["isocorcli",str(folder/"Measurements.tsv"),"--exact","-o",str(path)])
    start_cli()
    out=json.loads(path.read_text())["X"]
    assert out["Consistent"]["fit_status"]=="exact"
    assert out["Partial"]["fit_status"]=="not corrected"
