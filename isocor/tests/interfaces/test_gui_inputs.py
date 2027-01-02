from pathlib import Path
from unittest.mock import patch
import pytest
from isocor.ui.input_files import validate, design_message

examples = Path(__file__).resolve().parents[3] / "examples"


@pytest.mark.parametrize("file", sorted(examples.glob("*/*/Measurements.tsv")))
def test_load_example(file):
    method = file.with_name("Method.dat")
    validate(file, method if method.exists() else None)


@pytest.mark.parametrize(
    "row",
    [
        "",
        "S1\tX\t0\t",
        "S1\tX\t0\tNaN",
        "S1\tX\t0\t-1",
        "S1\tX\tbad\t10",
        "S1\tX\t0",
        "S1\tX\t0\t1\t9",
        "\tX\t0\t10",
        "S1\tY\t0\t1",
    ],
)
def test_reject_bad_table(tmp_path, row):
    method = tmp_path / "Method.dat"
    method.write_text("name\tformula\tcharge\nX\tCN\t1\n")
    file = tmp_path / "Measurements.tsv"
    file.write_text("sample\tmetabolite\tisotopologue\tarea\n" + row)
    with pytest.raises(ValueError):
        validate(file, method)


def test_update_check():
    from isocor.ui import isocorgui as gui

    with patch.object(gui.urllib.request, "urlopen") as request, patch.object(
        gui.messagebox, "showwarning"
    ) as warn:
        request.side_effect = TimeoutError
        gui.checkupdateto()
        warn.assert_not_called()
        request.side_effect = None
        request.return_value.read.return_value = b"__version__ = '99.0.0'"
        gui.checkupdateto()
        warn.assert_called_once()


@pytest.mark.parametrize("rank", [1, 2])
def test_design_message(rank):
    assert "rank" not in design_message(dict(rank=rank, states=2)).lower()

def test_empty_spreadsheet_row_is_ignored(tmp_path):
    import isocor
    method = tmp_path / "Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    file = tmp_path / "Measurements.tsv"
    file.write_text("sample\tmetabolite\tisotopologue\tarea\n"
                    "S\tX\t0\t70\nS\tX\t1\t30\n\t\t\t\n")
    validate(file, method)
    result = isocor.correct_file(file)
    assert set(result["X"]) == {"S"}
    q = {r["quantity"]: r["fraction"] for r in result["X"]["S"]["quantities"]}
    assert q["precursor/13C=1"] == pytest.approx(.3)


def test_invalid_resolution_diagnostic(tmp_path):
    """Report filename, row, field, invalid value and how to fix it."""
    method = tmp_path / "Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    file = tmp_path / "Measurements.tsv"
    file.write_text("sample\tmetabolite\tisotopologue\tarea\tresolution\n"
                    "S\tX\t0\t70\tabc\n")
    with pytest.raises(ValueError, match=r"Measurements.tsv, line 2: resolution: enter a positive finite number.*'abc'"):
        validate(file, method)
