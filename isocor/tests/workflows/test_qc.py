"""Verify the standalone report against actual correction results and analytical cases."""
from copy import deepcopy
from html.parser import HTMLParser
from pathlib import Path
import json

import numpy as np
import pytest

import isocor
from isocor.reports.quality_control import diagnostics, legacy_record, report_path, write_qc_report, save_qc_report

EXAMPLES = Path(__file__).resolve().parents[3] / "examples"
JOINT = EXAMPLES / "Joint_MS_MSMS"


class ReportHTML(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.entries, self.scripts, self.sources = [], 0, []
        self.feed(path.read_text(encoding="utf-8"))

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "tr" and attrs.get("class") == "overview-row":
            self.entries.append(attrs)
        if tag == "script":
            self.scripts += 1
        if "src" in attrs or tag == "link":
            self.sources.append(attrs)


def record(values, fitted, **meta):
    return dict(sample="S1", metabolite="X", tracer_order=["13C"], quantities=[
        dict(quantity="precursor/13C=0", fraction=.6, status="identified"),
        dict(quantity="precursor/13C=1", fraction=None, lower=.1, upper=.4, status="ambiguous"),
        dict(quantity="precursor/M+1", fraction=.4, status="identified"),
        dict(quantity="precursor/enrichment/13C", fraction=None, status="ambiguous"),
    ], channels=[dict(fragment="MS", product=str(i), area=v, predicted=p)
                 for i,(v,p) in enumerate(zip(values, fitted))], **meta)


@pytest.mark.parametrize("scale", [1e-6, 1, 100, 1e9])
def test_relative_residual_independent_of_intensity_scale(scale):
    # Two independent response groups: one has a 2% residual, the other 1%.
    r = record(np.array([60.,40.])*scale, np.array([59.,41.])*scale)
    r["channels"] += [dict(fragment="F", group="product", area=30., predicted=32.),
                      dict(fragment="F", group="product", area=70., predicted=68.)]
    d = diagnostics(r)
    assert d["maximum"] == pytest.approx(.02)
    assert d["groups"][0]["maximum"] == pytest.approx(.01)
    assert d["groups"][1]["rms"] == pytest.approx(.02)
    assert (d["identified"],d["total"]) == (1,2)


@pytest.mark.parametrize("value", [0.,1.,100.])
def test_zero_residual_and_rank_deficiency_not_fit_warning(tmp_path, value):
    r = record([value,1],[value,1], matrix=dict(rank=1,states=2,warning="rank deficient",condition=None))
    path = write_qc_report(tmp_path/"report.html", [r])
    d = diagnostics(r)
    assert d["maximum"] == 0
    assert not d["conditioning"]
    assert 'Review fit' not in path.read_text().split('class="overview-row"')[1].split('</tr>')[0]
    assert 'Partially identified' in path.read_text()
    assert "Insufficient independent constraints" in path.read_text()


@pytest.mark.parametrize("bad", [None,float("nan"),float("inf"),-1.])
def test_invalid_predictions_have_no_residual(bad):
    assert diagnostics(record([1,1],[1,bad]))["maximum"] is None


def test_missing_vs_measured_zero(tmp_path):
    e = isocor.GeneralizedMetaboliteCorrector(formula="C2",precursor={"charge":1},tracers={"13C":{"natural":False}})
    rows = [dict(fragment="MS",precursor="all",product=f"M+{i}",area=v)
            for i,v in enumerate([20.,0.,""])]
    r = e.correct(rows,bounds=True)
    assert len(r["channels"]) == 2
    assert r["channels"][1]["area"] == 0
    assert len(r["missing_channels"]) == 1
    assert diagnostics(r)["missing"] == 1
    before=deepcopy(r)
    path=write_qc_report(tmp_path/"qc.html",r)
    assert r==before
    assert "Explicitly missing measurements" in path.read_text()


@pytest.mark.parametrize("threshold", [-1, float("nan"),float("inf"),"invalid"])
def test_invalid_threshold(tmp_path,threshold):
    with pytest.raises(ValueError):
        write_qc_report(tmp_path/"test.html", [], residual_threshold=threshold)


def test_html_escaping_and_no_remote_dependencies(tmp_path):
    r = record([50,50],[40,60])
    r.update(sample='A"<script>alert(1)</script>',metabolite="<img src=x>")
    p=write_qc_report(tmp_path/"report.html", [r], settings={"method":"<&>"})
    report=ReportHTML(p)
    assert len(report.entries)==1
    assert report.scripts==1
    assert not report.sources
    assert "&lt;img src=x&gt;" in p.read_text()
    assert report.entries[0]["data-maximum"] == "0.1"
    assert "Review fit" in p.read_text()
    assert 'id="control-sample"' not in p.read_text()


def test_sensitive_matrix_separate_from_fit():
    r=record([50,50],[50,50], composition=dict(warning="ill-conditioned"))
    d=diagnostics(r)
    assert d["maximum"]==0 and d["conditioning"]


@pytest.mark.parametrize("isotope", ["13C","34S"])
def test_legacy_reconstruction(isotope):
    A=np.array([[.9,.05],[.1,.95]])
    x=np.array([60.,40.])
    y=A@x
    r=legacy_record("S",("Ion",""),isotope,y,(x,x/100,None,.4),A)
    assert diagnostics(r)["maximum"]==pytest.approx(0)
    assert [q["fraction"] for q in r["quantities"]]==pytest.approx([.6,.4,.4])
    assert r["channels"][1]["product"]=="Label count 1"


def test_legacy_unresolved_and_invalid():
    A=np.array([[.9,.9],[.1,.1]])
    x=np.array([60.,40.])
    r=legacy_record("S",("Ion",""),"13C",A@x,(x,x/100,None,.4),A)
    assert diagnostics(r)["total"]==2
    assert diagnostics(r)["identified"]==0
    assert all(q["fraction"] is None for q in r["quantities"])
    bad=legacy_record("S",("Ion",""),"13C", [0,0],(x,x/100,None,.4),A)
    assert "error" in bad
    assert diagnostics(bad)["maximum"] is None


@pytest.mark.parametrize("suffix", [".tsv",".json"])
def test_method_sidecar_and_assessment(tmp_path,suffix):
    src=EXAMPLES/"MS"/"Multiple_13C_15N_low_resolution_ideal"/"Measurements.tsv"
    out=tmp_path/("corrected_res"+suffix)
    result=isocor.correct_file(src,tracers=["13C","15N"],bounds=True,output=out)
    p=report_path(out)
    assert p.name=="corrected_QC.html" and p.exists()
    assert ReportHTML(p).entries[0]["data-info"]=="Partially identified"
    assert result["X"]["S1"]["quantities"]
    from isocor.diagnostics import runtime_versions
    metadata = json.loads((tmp_path/"corrected.log").read_text())
    assert metadata["environment"] == runtime_versions()
    assess=tmp_path/"assessment.json"
    isocor.correct_file(src, tracers=["13C","15N"],output=assess,assess=True)
    assert not report_path(assess).exists()
    template=tmp_path/"template.tsv"
    isocor.measurements_template(src.with_name("Method.dat"),template,tracers=["13C","15N"])
    assert not report_path(template).exists()


@pytest.mark.parametrize("combine", [True,False])
def test_joint_report_roles(tmp_path,combine):
    out=tmp_path/"results"
    r=isocor.correct_datasets([JOINT/"MS.tsv",JOINT/"MSMS.tsv"],tracers=["13C","15N"],combine=combine,output=out)
    p=out/"Quality_control.html"
    from isocor.diagnostics import runtime_versions
    assert json.loads((out/"Settings.json").read_text())["environment"] == runtime_versions()
    entries=ReportHTML(p).entries
    assert len(entries)==(3 if combine else 2)
    assert [v["data-role"] for v in entries]==(["comparison","comparison","result"] if combine else ["result","result"])
    assert entries[-1]["data-info"]==("All identified" if combine else "Not identified")
    assert len(r["results"])==(1 if combine else 2)


def test_all_blank_acquisition_sample_reported(tmp_path):
    second=tmp_path/"MSMS.tsv"
    source=(JOINT/"MSMS.tsv").read_text()
    second.write_text(source+"\n".join(line.replace("S1","S2").rsplit("\t",1)[0]+"\t" for line in source.splitlines()[1:])+"\n")
    out=tmp_path/"results"
    r=isocor.correct_datasets([JOINT/"MS.tsv",dict(measurements=second,method=JOINT/"Method.dat")],
                             tracers=["13C","15N"],output=out)
    assert len(r["results"])==1
    entries=ReportHTML(out/"Quality_control.html").entries
    assert any(e["data-role"]=="skipped" and e["data-missing"]=="3" for e in entries)


def test_optional_legacy_cli_report(tmp_path,monkeypatch,capsys):
    from isocor.ui.isocorcli import parseArgs,process
    src=tmp_path/"Measurements.tsv"
    method=tmp_path/"Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC2\t1\n")
    src.write_text("sample\tmetabolite\tderivative\tisotopologue\tarea\nS1\tX\t\t0\t60\nS1\tX\t\t1\t30\nS1\tX\t\t2\t10\n")
    # Use the packaged reference database instead of a user's local config.
    db=Path(isocor.__file__).parent/"data"
    args=[str(src),"-M",str(method),"-D",str(db/"Derivatives.dat"),"-I",str(db/"Isotopes.dat"),"-t","13C"]
    process(parseArgs().parse_args(args))
    old=capsys.readouterr().out
    path=tmp_path/"report.html"
    process(parseArgs().parse_args(args+["--report",str(path)]))
    assert capsys.readouterr().out==old
    assert ReportHTML(path).entries[0]["data-info"]=="All identified"


def test_report_write_error_does_not_change_results(tmp_path):
    with pytest.warns(RuntimeWarning,match="Could not save"):
        assert save_qc_report(tmp_path/"absent"/"report.html",[record([1],[1])]) is None


def test_legacy_gui_writes_report_only_when_processing(tmp_path, monkeypatch):
    """Use the actual Tk legacy processing path, without requiring user interaction."""
    import tkinter as tk
    from tkinter import messagebox
    from isocor.ui import isocorgui as gui
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("Tk requires a display")
    errors=[]
    monkeypatch.setattr(messagebox,"showerror",lambda *a,**kw: errors.append(a))
    try:
        app=gui.GUIinterface(master=root)
        folder=EXAMPLES/"MS"/"Single_13C_fumarate_low_resolution"
        app.open_measurements(folder/"Measurements.tsv")
        app.method_controls.restore(json.loads((folder/"Settings.json").read_text()))
        app.varOutputPath.set(str(tmp_path))
        root.update()
        assert app.method_controls.legacy_ms
        app.process(check=True)
        assert not (tmp_path/"Measurements_QC.html").exists()
        app.process(check=False)
        assert not errors, errors
        assert (tmp_path/"Measurements_res.tsv").exists()
        assert ReportHTML(tmp_path/"Measurements_QC.html").entries
    finally:
        if 'app' in locals():
            app.logger.removeHandler(app.scroll_handler)
        root.destroy()
