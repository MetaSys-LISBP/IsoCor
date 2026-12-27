"""One correction command, including published single-tracer option semantics."""
import csv
import json
from pathlib import Path
import pytest
import isocor
from isocor.ui.isocorcli import start_cli
from isocor.file_io import save


@pytest.mark.parametrize("flags", [
    ["-t", "13C", "-p", "0.1,0.9"],
    ["--tracer", "13C", "--tracer_purity", "0.1,0.9"],
    ["--tracer", "13C", "--purity", "0.1,0.9"],
    ["--tracer", "13C", "--purity", "13C=0.1,0.9"],
])
@pytest.mark.parametrize("natural", [False, True])
def test_original_command_line(flags, natural, tmp_path, monkeypatch, capsys):
    """For one carbon, y1=(1-x)*p_natural + x*0.9."""
    folder = Path(isocor.__file__).parent / "data"
    method = tmp_path / "Metabolites.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    data = tmp_path / "Measurements.tsv"
    p = .0107 if natural else 0
    signal = .6*p + .4*.9
    data.write_text("sample\tmetabolite\tderivative\tisotopologue\tarea\n"
                    f"S1\tX\t\t0\t{1-signal}\nS1\tX\t\t1\t{signal}\n")
    argv = ["isocorcli", str(data), "-M", str(method),
            "-I", str(folder/"Isotopes.dat"), "-D", str(folder/"Derivatives.dat")] + flags
    if natural:
        argv.append("-n")
    monkeypatch.setattr("sys.argv", argv)
    start_cli()
    rows = list(csv.DictReader(capsys.readouterr().out.splitlines(), delimiter="\t"))
    assert [float(row["isotopologue_fraction"]) for row in rows] == pytest.approx([.6,.4], abs=1e-8)


@pytest.mark.parametrize("natural", [[], ["-n"], ["--natural", "13C"], ["--natural", "15N"],
                                    ["--natural", "13C", "--natural", "15N"]])
def test_multiple_tracers_natural_flags(natural, tmp_path, monkeypatch, capsys):
    """Independent Bernoulli distributions for a C-only and N-only fragment."""
    method = tmp_path / "Method.dat"
    method.write_text("name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\tatoms\n"
                      "X\tCN\t1\tC\tC\t1\tC1\nX\tCN\t1\tN\tN\t1\tN1\n")
    nc = "-n" in natural or "13C" in natural
    nn = "-n" in natural or "15N" in natural
    c = .6*(.0107 if nc else 0) + .4*.9
    n = .7*(.00364 if nn else 0) + .3*.95
    data = tmp_path / "Measurements.tsv"
    save(data, [dict(sample="S1", metabolite="X", fragment=f, isotopologue=i, area=a)
                for f, signal in [("C",c),("N",n)] for i,a in enumerate([1-signal,signal])])
    monkeypatch.setattr("sys.argv", ["isocorcli",str(data),"-t","13C","-t","15N",
                         "-p","13C=0.1,0.9","-p","15N=0.05,0.95"]+natural)
    start_cli()
    result = json.loads(capsys.readouterr().out)["X"]["S1"]
    values = {q["quantity"]:q["fraction"] for q in result["quantities"]}
    assert values["precursor/enrichment/13C"] == pytest.approx(.4)
    assert values["precursor/enrichment/15N"] == pytest.approx(.3)


@pytest.mark.parametrize("flags", [["-t","13C","-t","13C"], ["-t","13C","--natural","15N"]])
def test_invalid_tracer_selection(flags,tmp_path,monkeypatch):
    method=tmp_path/"Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    monkeypatch.setattr("sys.argv",["isocorcli",str(method),"--template"]+flags)
    with pytest.raises(ValueError,match="tracer"):
        start_cli()
