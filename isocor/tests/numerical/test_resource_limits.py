"""Fail before large allocations; never silently truncate a distribution."""
import pytest

from isocor import MetaboliteCorrectorFactory, GeneralizedMetaboliteCorrector
from isocor.numerics.resources import check_matrix, check_template, check_bins
from isocor.diagnostics import numeric_input, runtime_versions, user_error


@pytest.mark.parametrize("formula,tracers", [
    ("C10000000", {"13C": {}}),
    ("C1000N1000", {"13C": {}, "15N": {}}),
])
def test_state_count_before_atom_mapping(formula, tracers, monkeypatch):
    from isocor.base import LabelledChemical
    def forbidden(*args):
        pytest.fail("Atom mapping was called before the state count was checked")
    monkeypatch.setattr(LabelledChemical, "map_fragments", forbidden)
    with pytest.raises(ValueError, match="Too many states"):
        GeneralizedMetaboliteCorrector(formula, tracers)


@pytest.mark.parametrize("options", [{}, dict(resolution=1e6, mz_of_resolution=200, charge=1)])
def test_classic_matrix_guard(options):
    corrector = MetaboliteCorrectorFactory("C3000", "13C", **options)
    with pytest.raises(ValueError, match="3,001 measured channels.*MiB"):
        corrector.compute_correction_matrix()


@pytest.mark.parametrize("fn,args,match", [
    (check_matrix, (5001, 1000), "MiB"),
    (check_matrix, (0, 1000), "no channels"),
    (check_template, (200001,), "200,001 channels"),
    (check_bins, (5000001,), "mass bins"),
])
def test_resource_diagnostic(fn, args, match):
    with pytest.raises(ValueError, match=match):
        fn(*args)


@pytest.mark.parametrize("value", ["", "not a number", "nan", "inf", "0", "-1"])
def test_numeric_input_reports_field(value):
    with pytest.raises(ValueError, match="Precursor resolution: enter a positive finite number"):
        numeric_input(value, "Precursor resolution", positive=True)


def test_runtime_and_memory_diagnostics():
    assert set(runtime_versions()) == {"python", "numpy", "scipy", "pandas"}
    assert "Reduce the number" in user_error(MemoryError())
    assert "my.tsv" in user_error(FileNotFoundError("my.tsv"))


def test_runtime_versions_do_not_import_unused_libraries():
    """Version reporting must not add pandas to a numerical-only workflow."""
    import subprocess
    import sys
    subprocess.check_call([sys.executable, "-c",
        "import sys; from isocor.diagnostics import runtime_versions; "
        "before = set(sys.modules); runtime_versions(); "
        "assert 'pandas' not in set(sys.modules) - before"])


def test_large_multinomial_cluster_rejected_without_factorials():
    """Size checks must be fast even on Python versions without math.comb."""
    from isocor.numerics.isotope_clusters import elemental_peaks
    with pytest.raises(ValueError, match=r"max_peaks \(200,000\).*1,000,000 atoms and 3 isotopes"):
        elemental_peaks([0, 1, 2], [0, 1, 2], [.9, .05, .05], 1000000, 200000)
