"""Ion mass calculations, method validation and the public correction API."""
import sys
import json
import pytest
import isocor
from isocor import GeneralizedMetaboliteCorrector, ion_mz
from isocor.file_io import read, save
from isocor.ui.isocorcli import start_cli
from isocor.file_io import find_method

HEADER = "name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\tatoms\n"
ROW = "A\tC2N\t1\tF\tC2\t1\tC1,C2\n"
TRACERS = {"13C": {}, "15N": {}}

@pytest.fixture
def batch(tmp_path):
    d = tmp_path / "Method.dat"
    d.write_text(HEADER + ROW)
    p = tmp_path / "signals.tsv"
    p.write_text("sample\tmetabolite\tfragment\tisotopologue\tarea\nS1\tA\tF\t0\t1\n")
    return d,p

@pytest.mark.parametrize("charge", [0, 0.5, True, "1", None])
def test_bad_charge(charge):
    with pytest.raises(ValueError):
        ion_mz("C", charge)


@pytest.mark.parametrize("z", [-3, -2, -1, 1, 2, 3])
def test_mass_with_derivative(z):
    assert ion_mz("C2", z, "C") == pytest.approx(
        (36 - z * 0.000548579909065) / abs(z), abs=1e-10
    )


@pytest.mark.parametrize(
    "formula,z,value",
    [
        ("C3H8NO2", 1, 90.054954922),
        ("C2H6N", 1, 44.049475617),
        ("C4H3O4", -1, 115.003682156),
    ],
)
def test_ions(formula, z, value):
    assert ion_mz(formula, z) == pytest.approx(value, abs=1e-8)



@pytest.mark.parametrize("old,new", [
    ("C1,C2","C1"), ("C1,C2","C2,C2"), ("C1,C2","C1,C3"),
    ("C2N","CN"), ("\t1\t","\t0\t"), ("fragment_formula","bad"),
    ("atoms","charge"), ("\tF\t","\tMS\t")])
def test_invalid(batch,old,new):
    d,p = batch
    d.write_text((HEADER+ROW).replace(old,new))
    with pytest.raises(ValueError):
        isocor.measurements_template(d,tracers=TRACERS)

@pytest.mark.parametrize("old,new", [
    ("\tA\t","\tX\t"), ("\tF\t","\tG\t"), ("\t0\t","\t\t"),
    ("\t0\t","\t@26\t"), ("\t0\t","\t~gate\t"),
    ("area","abundance"), ("\t0\t","\t0\tx\t")])
def test_bad_channel(batch,old,new):
    d,p=batch
    p.write_text(p.read_text().replace(old,new))
    with pytest.raises(ValueError):
        isocor.correct_file(p,tracers=TRACERS)

@pytest.mark.parametrize("selected",[True,False])
def test_design(batch,selected):
    d,p=batch
    rows=isocor.measurements_template(d,selected=selected,tracers=TRACERS)
    assert len(rows)==(6 if selected else 3)
    assert all(("precursor_isotopologue" in r)==selected for r in rows)
    save(p,[dict(r,sample="S1",area="1") for r in rows])
    report=isocor.correct_file(p,assess=True,tracers=TRACERS)["A"]["S1"]
    assert report["states"]==6 and report["rank"]==len(rows)

def test_joint(batch):
    from isocor.acquisition.correction_method import definition
    d,p=batch
    d.write_text(HEADER+ROW+"A\tC2N\t1\tG\tCN\t1\tC2,N1\n")
    e=GeneralizedMetaboliteCorrector(**definition(read(d),TRACERS))
    assert e.kept["F"] & e.kept["G"] == {"C2"}
    assert len(e.states)==8

def test_cli(batch,monkeypatch):
    d,p=batch
    def run(src,dest,*args):
        path=p.parent/dest
        monkeypatch.setattr(sys,"argv",["isocorcli",str(src),"-o",str(path),*args])
        start_cli()
        return path.read_text()
    assert "3" in run(d,"template.tsv","--template","--selected","-t","13C","-t","15N")
    d.write_text("name\tformula\tcharge\nA\tC\t-1\n")
    p.write_text("sample\tmetabolite\tisotopologue\tarea\nS1\tA\t0\t55\nS1\tA\t1\t45\n")
    args=["-t","13C","-p","0.1,0.9"]
    assert json.loads(run(p,"check.json","--assess",*args))["A"]["S1"]["rank"]==2
    assert "identified" in run(p,"out.tsv",*args)
    q=json.loads(run(p,"out.json","--bounds",*args))["A"]["S1"]["quantities"]
    assert next(x["fraction"] for x in q if x["quantity"]=="precursor/13C=1")==pytest.approx(.5)
    with pytest.raises(ValueError): run(p,p.name,*args)

def test_legacy(batch):
    d,p=batch
    d.unlink()
    p.write_text("sample\tmetabolite\tisotopologue\tarea\nS1\tA\t0\t1\n")
    assert find_method(p) is None
    with pytest.raises(ValueError,match="Method.dat"):
        isocor.correct_file(p)

def test_public_api_without_files():
    model=GeneralizedMetaboliteCorrector("C",{"13C":{"natural":False}})
    rows=list(model.template())
    assert model.matrix(rows).tolist()==[[1,0],[0,1]]
    for r,area in zip(rows,[75,25]): r["area"]=area
    result=model.correct(rows)
    assert next(q["fraction"] for q in result["quantities"]
                if q["quantity"]=="precursor/enrichment/13C")==pytest.approx(.25)

def test_public_file_api(batch):
    d,p=batch
    assert isocor.correct_file(p,assess=True,tracers=TRACERS)["A"]["S1"]["states"]==6
    assert isocor.correct_file(p,bounds=True,tracers=TRACERS)==isocor.correct_file(p,method=d,bounds=True,tracers=TRACERS)
