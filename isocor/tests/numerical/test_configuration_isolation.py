"""Chemical inputs must remain stable after the correction model is created."""
from decimal import Decimal
import numpy as np
import pytest
from isocor import MetaboliteCorrectorFactory, GeneralizedMetaboliteCorrector


@pytest.mark.parametrize("generalized", [True, False])
def test_callers_cannot_accidentally_change_isotopes_or_purity(generalized):
    table = {"C": {"mass": [12, 13.003354835], "abundance": [.9, .1]}}
    purity = [.05, .95]
    if generalized:
        c = GeneralizedMetaboliteCorrector("C", {"13C": {"purity": purity, "natural": True}}, isotopes=table)
        matrix = lambda: c.matrix(list(c.template()))
    else:
        c = MetaboliteCorrectorFactory("C", "13C", tracer_purity=purity,
                                      correct_NA_tracer=True, data_isotopes=table)
        matrix = lambda: c.correction_matrix
    table["C"]["abundance"][:] = [1., 0.]
    purity[:] = [0., 1.]
    np.testing.assert_allclose(matrix(), [[.9, .05], [.1, .95]], atol=1e-14)


@pytest.mark.parametrize("charge", [True, False, 0, 1.5, -2.5])
def test_invalid_classic_charge(charge):
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory("C", "13C", charge=charge)


@pytest.mark.parametrize("resolution,reference", [(float("nan"), 200), (float("inf"), 200),
                                                   (1e5, float("nan")), (1e5, float("inf"))])
def test_nonfinite_resolution_rejected(resolution, reference):
    with pytest.raises(ValueError):
        MetaboliteCorrectorFactory("C", "13C", charge=1, resolution=resolution,
                                   mz_of_resolution=reference)


def test_mixed_mass_types():
    db = {"C": {"mass": [Decimal("12"), 13.003354835], "abundance": [.9, .1]},
          "H": {"mass": [1.007825, Decimal("2.014")], "abundance": [1., 0.]}}
    c = MetaboliteCorrectorFactory("CH2", "13C", data_isotopes=db)
    assert float(c.molecular_weight) == pytest.approx(12 + 2 * 1.007825)
    assert float(c.mzshift_tracer) == pytest.approx(13.003354835 - 12)
    assert c.isotopic_inchi == ["/a(C1+0)", "/a(C1+1)"]
    np.testing.assert_array_equal(c.correction_matrix, np.eye(2))
