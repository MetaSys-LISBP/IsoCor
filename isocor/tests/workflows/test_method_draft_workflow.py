"""Correction method editor: validated draft creation and persistent file edits."""
import pytest
from isocor.workflows.method_editor import MethodFile, generate_draft, simulate
from isocor.file_io import read

@pytest.mark.parametrize("selected",[False,True])
@pytest.mark.parametrize("multi",[False,True])
def test_editor_draft_correction(tmp_path,selected,multi):
    rows=[dict(name="X",formula="CN",charge="1",fragment="F",
               fragment_formula="C",fragment_charge="1",atoms="C1")]
    tracers={"13C":{"natural":False}}
    if multi: tracers["15N"]={"natural":False}
    settings=dict(tracers=tracers,selected=selected)
    template,areas=generate_draft(rows,settings)
    assert template and all(r["area"]=="" for r in template)
    result=simulate(rows,settings,areas,template)
    assert result.fit_status=="exact"
    path=tmp_path/"Method.dat"
    MethodFile().write(rows,path)
    assert read(path)==read(MethodFile(path).path)

@pytest.mark.parametrize("bad",["C3","N1","C1,C1"])
def test_editor_bad_map(bad):
    rows=[dict(name="X",formula="C2N",charge="1",fragment="F",
               fragment_formula="C",fragment_charge="1",atoms=bad)]
    with pytest.raises(ValueError):
        generate_draft(rows,dict(tracers={"13C":{},"15N":{}}))

@pytest.mark.parametrize("purity",[[],[.2,.2],[0,1,0],[-.1,1.1]])
def test_editor_invalid_tracer_purity(purity):
    rows=[dict(name="X",formula="CN",charge="1")]
    with pytest.raises(ValueError):
        generate_draft(rows,dict(tracers={"13C":{"purity":purity}}))
