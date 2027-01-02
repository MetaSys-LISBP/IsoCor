"""Regression tests for independent acquisition preparation and reusable geometry."""
from collections import OrderedDict
from pathlib import Path
import numpy as np
import pytest
import isocor
from isocor.acquisition import measurements
from isocor.file_io import read, save, isotope_table, staged_outputs
from isocor.workflows import datasets

EXAMPLE = Path(__file__).resolve().parents[3] / "examples/Joint_MS_MSMS"


def acquisitions(identity):
    """Two ions interleaved in a batch, with X measured as distinct charge states."""
    method = read(EXAMPLE / "Method.dat")
    output = []
    for i, fname in enumerate(("MS.tsv", "MSMS.tsv"), 1):
        ids = "x" if i == 1 else identity
        definition = [dict(row, charge=str(i), molecule_id=ids) for row in method]
        definition += [dict(row, name="Y", molecule_id="y") for row in definition]
        rows = read(EXAMPLE / fname)
        observed = [dict(row, sample=sample, metabolite=metabolite)
                    for metabolite, sample in (("X", "A"), ("Y", "A"), ("X", "B"))
                    for row in rows]
        output.append(dict(method=definition, measurements=observed))
    return output


@pytest.mark.parametrize("matched", [True, False])
@pytest.mark.parametrize("files", [True, False])
def test_interleaved_ion_identity(tmp_path, matched, files):
    jobs = acquisitions("x" if matched else "y")
    if files:
        paths = []
        for i, job in enumerate(jobs):
            method, observed = tmp_path / f"M{i}.dat", tmp_path / f"D{i}.tsv"
            save(method, job["method"])
            save(observed, job["measurements"])
            paths.append(dict(method=method, measurements=observed))
        run = lambda: isocor.correct_datasets(paths, tracers=["13C", "15N"])
    else:
        run = lambda: isocor.correct_record_datasets(jobs, tracers=["13C", "15N"])
    if not matched:
        with pytest.raises(ValueError, match="molecule_id"):
            run()
    else:
        results = run()["results"]
        assert len(results) == 3
        assert [(r["metabolite"], r["sample"]) for r in results] == [
            ("X", "A"), ("Y", "A"), ("X", "B")]
        xs = [r for r in results if r["metabolite"] == "X"]
        assert xs[0]["quantities"] == xs[1]["quantities"]


def test_peak_groups_cache_handles_local_resolution(monkeypatch):
    """Cached groups must match uncached assignment at each actual resolution."""
    spec = dict(resolution=1e5, model="orbitrap", reference=200)
    peaks = [(0, 100., ""), (1, 101., ""), (1, 101.006, "")]
    cache = OrderedDict()
    original = measurements.groups
    calls = []
    def track(peaks, spec):
        calls.append(spec["resolution"])
        return original(peaks, spec)
    rows = [dict(mz="101", resolution=str(r)) for r in (1e5, 2e5, 1e5, 2e5)]
    # Values from independent, noncached calls to the assignment routine.
    expected = [measurements.channel(row, "", peaks, spec, 5) for row in rows]
    monkeypatch.setattr(measurements, "groups", track)
    actual = [measurements.channel(row, "", peaks, spec, 5, cache) for row in rows]
    assert actual == expected
    assert calls == [1e5, 2e5]


def test_joint_operator_reuse(monkeypatch):
    """Reuse the response geometry, never a sample's fitted composition."""
    jobs = acquisitions("x")
    calls = []
    original = datasets._Joint.__init__
    def tracked(self, blocks, fit):
        calls.append(blocks[0].name)
        original(self, blocks, fit)
    monkeypatch.setattr(datasets._Joint, "__init__", tracked)
    # B has a different known joint distribution (1,...,6)/21.
    # Its nominal MS and fragment signals are the corresponding sums.
    for job, areas in zip(jobs, ([1, 5, 9, 6], [3, 7, 11])):
        for row in job["measurements"]:
            if row["sample"] == "B":
                row["area"] = str(areas[int(row["isotopologue"])])
    report = isocor.correct_record_datasets(jobs, tracers=["13C", "15N"])
    assert calls == ["X", "Y"]
    xs = [r for r in report["results"] if r["metabolite"] == "X"]
    for result, truth in zip(xs, ([1, 2, 8, 10, 7, 8], [1, 2, 3, 4, 5, 6])):
        actual = {r["quantity"]: r["fraction"] for r in result["quantities"]}
        for c in range(3):
            for n in range(2):
                assert actual[f"precursor/13C={c},15N={n}"] == pytest.approx(
                    truth[2*c+n]/sum(truth), abs=1e-8)


def test_failed_serialization_leaves_previous_files(tmp_path):
    p = tmp_path / "Results.tsv"
    p.write_text("original")
    with pytest.raises(RuntimeError):
        with staged_outputs(p) as out:
            out.write_text("replacement")
            out.with_suffix(".json").write_text("another file")
            raise RuntimeError("serialization failed")
    assert p.read_text() == "original"
    assert not p.with_suffix(".json").exists()


def test_reference_defaults_match_packaged_table(monkeypatch):
    """The programmatic default remains independent of the installed text file."""
    from isocor.base import LabelledChemical
    table = isotope_table(read(Path(isocor.__file__).parent / "data/Isotopes.dat", ","))
    assert table == LabelledChemical.DEFAULT_ISODATA
    import isocor.file_io as file_io
    def forbidden(*args, **kwargs):
        pytest.fail("The default Python API must not read a database file.")
    monkeypatch.setattr(file_io, "reference_table", forbidden)
    monkeypatch.setattr(file_io, "read", forbidden)
    np.testing.assert_array_equal(isocor.MetaboliteCorrectorFactory("C", "13C").correction_matrix,
                                  np.eye(2))
    result = isocor.correct_records(
        [dict(sample="S", metabolite="X", isotopologue=0, area=3),
         dict(sample="S", metabolite="X", isotopologue=1, area=7)],
        [dict(name="X", formula="C", charge=1)])
    q = {r["quantity"]: r["fraction"] for r in result["X"]["S"]["quantities"]}
    assert q["precursor/13C=1"] == pytest.approx(.7)


def test_output_publication_failure_restores_previous_files(tmp_path, monkeypatch):
    from isocor import file_io
    first = tmp_path / "Results.tsv"
    second = tmp_path / "Results.json"
    first.write_text("original table")
    second.write_text("original JSON")
    original_replace = file_io.os.replace

    with pytest.raises(OSError, match="simulated publication failure"):
        with staged_outputs(first) as out:
            out.write_text("new table")
            out.with_suffix(".json").write_text("new JSON")

            def fail_second(src, dest):
                if Path(src) == out.with_suffix(".json"):
                    raise OSError("simulated publication failure")
                return original_replace(src, dest)

            monkeypatch.setattr(file_io.os, "replace", fail_second)
    assert first.read_text() == "original table"
    assert second.read_text() == "original JSON"


@pytest.mark.parametrize("combine", [False, True])
@pytest.mark.parametrize("bounds", [False, True])
def test_prepared_models_are_reused_without_reusing_results(monkeypatch, combine, bounds):
    """Compare every result against independent fits, including incomplete channels."""
    from isocor.correctors.composition import CompositionCorrector

    jobs = acquisitions("x")
    # Change one sample's areas and omit a channel in only one acquisition.
    for job, areas in zip(jobs, ([1, 5, 9, 6], [3, 7, 11])):
        for row in job["measurements"]:
            if row["sample"] == "B":
                row["area"] = str(areas[int(row["isotopologue"])])
    for row in jobs[1]["measurements"]:
        if row["sample"] == "B" and row["isotopologue"] == "1":
            row["area"] = ""
    original_fit = datasets._fit
    def independent(blocks, bounds, fit, cache=None):
        return original_fit(blocks, bounds, fit)
    with monkeypatch.context() as temporary:
        temporary.setattr(datasets, "_fit", independent)
        expected = isocor.correct_record_datasets(
            jobs, tracers=["13C", "15N"], bounds=bounds, combine=combine)

    models = []
    original = CompositionCorrector.correct_or_report
    def tracked(self, *args, **kwargs):
        models.append(self)
        return original(self, *args, **kwargs)
    monkeypatch.setattr(CompositionCorrector, "correct_or_report", tracked)
    actual = isocor.correct_record_datasets(
        jobs, tracers=["13C", "15N"], bounds=bounds, combine=combine)
    assert actual == expected
    # X, Y, X; each dataset's copy (and optionally the joint model) is reused.
    n = 3 if combine else 2
    assert len(models) == n * 3
    assert models[:n] == models[-n:]
    assert all(a is not b for a, b in zip(models[:n], models[n:2*n]))
