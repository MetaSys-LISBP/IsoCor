"""Analytical checks of prospective acquisition design and export."""
import json
from pathlib import Path
import pytest
from isocor import design_method, correct_file
from isocor.file_io import read_ion
from isocor.file_io import read, save

ROOT = Path(__file__).parents[3]


def example():
    return json.loads((ROOT/"examples/Design.json").read_text())


def test_carbon_nitrogen():
    # Nominal MS combines (1,0) with (0,1) and (2,0) with (1,1).
    # F contains both C. Selecting k and measuring j in F recovers (j,k-j).
    # G loses one carbon, leaving C and N unresolved in the product.
    result = design_method(**example(), bounds=True)
    assert [r["identified"] for r in result["results"]] == [2,0,6,2,6,6]
    assert [r["channels"] for r in result["results"]] == [4,3,6,6,6,7]
    # At p=0.5 there are eight equally likely positional configurations.
    # Three contribute to M+1, giving a feasible interval of [0,3/8].
    d = next(d for d in result["results"][0]["details"] if d["quantity"]=="precursor/13C=1,15N=0")
    assert [d["theoretical"],d["lower"],d["upper"]] == pytest.approx([2/8,0,3/8])


@pytest.mark.parametrize("n",range(1,8))
@pytest.mark.parametrize("power",[None,60000])
@pytest.mark.parametrize("natural",[True,False])
def test_binomial(n,power,natural):
    """The diagonal of an ideal carbon spectrum determines all n+1 counts."""
    from scipy.special import comb
    c = dict(mode="MS",product={"resolution":power} if power else {})
    r = design_method(dict(name="X",formula=f"C{n}",charge="1"),{"13C":{"natural":natural}},[c],
                      repeats=2,cv=0)["results"][0]
    assert r["identified"] == n+1
    for i,d in enumerate(r["details"][:n+1]):
        expected = comb(n,i)*0.5**n
        assert d["mean"] == pytest.approx(expected,abs=1e-8)
        assert d["rmse"] < 1e-8


@pytest.mark.parametrize("goal,total", [("joint",6),("enrichment",2),("nominal",4),("marginal",5),
                                        ("precursor/13C=0,15N=0",1)])
def test_objective(goal,total):
    r = design_method(**example(),goals=[goal])["results"][2]
    assert r["identified"] == r["total"] == total


def test_separate_q1():
    p = example()
    p["candidates"][2]["separate"] = True
    assert design_method(**p)["results"][2]["identified"] == 0


def test_plan_replay(tmp_path):
    p = example()
    result = design_method(**p,output=tmp_path/"plan",suggest=True)
    assert result["suggestions"]
    assert design_method(**json.loads((tmp_path/"plan/Design.json").read_text()))["results"] == result["results"]
    with pytest.raises(FileExistsError):
        design_method(**p,output=tmp_path/"plan")
    for i in range(1,6):
        path = tmp_path/"plan"/f"A{i}"/"Measurements.tsv"
        rows = read(path)
        assert all(not r["area"] for r in rows)
        # Equal positive areas exercise the grouped channel and mass assignments.
        for r in rows:
            r.update(sample="S",area="1")
        save(path,rows)
        assert correct_file(path,tracers=p["tracers"])["X"]["S"]["fit_status"]=="exact"


def test_reduced():
    r = design_method(**example(),suggest=True,budget=6)
    joint = next(a for a in r["results"] if a["name"]=="A1 + A3")
    assert joint["identified"]==6 and len(joint["retained"])<10
    assert r["scans"][0]["identified"]==2
    assert r["scans"][-1]["identified"]==6


def test_window_and_background():
    p = example()
    c = p["candidates"][2]
    c["windows"]=[[37.9,38.1],[38.9,39.1]]
    p["tracers"]["15N"]["natural"]=True
    r = design_method(**p)
    assert r["background"][0][1][1]=="15N"
    assert len(r["measurements"][2])==3
    c["windows"]=[[39,38]]
    with pytest.raises(ValueError):
        design_method(**p)


def test_import():
    cfg = read_ion(ROOT/"examples/MSMS_selected_precursors/Multiple_13C_15N_low_resolution/Method.dat","X")
    r = design_method(**cfg,tracers=example()["tracers"],candidates=[example()["candidates"][2]])
    assert r["results"][0]["identified"]==6


def test_conditional_and_reproducibility():
    p = example()
    p.update(goals=["conditional","fragment"],repeats=3,seed=12)
    p["candidates"]=[p["candidates"][2]]
    p["combinations"]=[]
    r = design_method(**p)
    assert r==design_method(**p)
    assert any(d["quantity"].startswith("conditional") and d["estimates"] for d in r["results"][0]["details"])


def test_suggest_restoring_channel():
    # A missing M+0 leaves the scale unknown. Reinstating it recovers all
    # three fractions in the complete nominal spectrum.
    p = dict(ion=dict(name="X",formula="C2",charge="1"),tracers={"13C":{}},
             candidates=[dict(mode="MS",omit=[1])],suggest=True)
    r = design_method(**p)
    assert r["results"][0]["identified"] == 0
    assert len(r["additions"][0]["gained"]) == 3
    assert r["additions"][0]["measurement"]["isotopologue"] == "0"
    assert not design_method(**p,budget=2)["additions"]


def test_design_does_not_count_unmeasured_fragments():
    p = example()
    p["candidates"] = p["candidates"][:4]
    p["combinations"] = [[2, 4]]
    r = design_method(**p, goals=["fragment"], bounds=True)
    for result, fragments in zip(r["results"], [set(), {"F"}, {"F"}, {"G"}, {"F", "G"}]):
        assert all(q.split("/")[1] in fragments for q in result["quantities"])
        assert all(d["quantity"].split("/")[1] in fragments for d in result["details"])
        assert result["total"] == (3 * ("F" in fragments) + 4 * ("G" in fragments))
    assert r["results"][0]["total"] == r["results"][0]["identified"] == 0
