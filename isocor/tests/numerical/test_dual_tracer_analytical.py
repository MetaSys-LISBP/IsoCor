"""Independent analytical probability and inverse checks for dual-tracer CN ions."""

import numpy as np
import pytest
from isocor import GeneralizedMetaboliteCorrector


@pytest.mark.parametrize("carbon,nitrogen", [(1.0, 1.0), (0.99, 0.99), (0.91, 0.97)])
@pytest.mark.parametrize(
    "natural_C,natural_N", [(False, False), (True, False), (False, True), (True, True)]
)
@pytest.mark.parametrize("acquisition", ["MS", "all", "selected"])
def test_CN(carbon, nitrogen, natural_C, natural_N, acquisition):
    # Columns in binary C,N order. Ion CN loses N, retaining C.
    # c,n are heavy probabilities at unlabelled sites. u,v at labelled sites.
    c = 0.0107 if natural_C else 0.0
    n = 0.00364 if natural_N else 0.0
    u, v = carbon, nitrogen
    m00 = [(1 - c) * (1 - n), (1 - c) * (1 - v), (1 - u) * (1 - n), (1 - u) * (1 - v)]
    m10 = [(1 - c) * n, (1 - c) * v, (1 - u) * n, (1 - u) * v]
    m11 = [c * (1 - n), c * (1 - v), u * (1 - n), u * (1 - v)]
    m21 = [c * n, c * v, u * n, u * v]
    fragments = {"F": {"formula": "C"}}
    if acquisition == "selected":
        expected = [m00, m10, m11, m21]
        pairs = [("M+0", "M+0"), ("M+1", "M+0"), ("M+1", "M+1"), ("M+2", "M+1")]
    elif acquisition == "all":
        expected = [[1 - c, 1 - c, 1 - u, 1 - u], [c, c, u, u]]
        pairs = [("all", "M+0"), ("all", "M+1")]
    else:
        fragments = None
        expected = [m00, np.add(m10, m11), m21]
        pairs = [("all", "M+0"), ("all", "M+1"), ("all", "M+2")]
    e = GeneralizedMetaboliteCorrector(
        "CN",
        {
            "13C": dict(purity=[1 - u, u], natural=natural_C),
            "15N": dict(purity=[1 - v, v], natural=natural_N),
        },
        fragments,
    )
    # The input comes from the explicit equations above, never from e.matrix().
    x = np.array([0.50, 0.12, 0.08, 0.30])
    areas = np.array(expected) @ x
    rows = [
        dict(fragment="F" if fragments else "MS", precursor=q, product=p, area=a)
        for (q, p), a in zip(pairs, areas)
    ]
    assert e.states == [(0, 0), (0, 1), (1, 0), (1, 1)]
    np.testing.assert_allclose(e.matrix(rows), expected, rtol=1e-13, atol=1e-15)
    out = e.correct(rows)
    f = {r["quantity"]: r["fraction"] for r in out["quantities"]}
    if acquisition == "selected":
        np.testing.assert_allclose(
            [f["precursor/13C=%d,15N=%d" % k] for k in e.states], x, atol=1e-12, rtol=0
        )
    elif acquisition == "all":
        assert f["fragment/F/enrichment/13C"] == pytest.approx(0.38)
        assert f["precursor/enrichment/15N"] is None
    else:
        assert out["matrix"]["rank"] == 3
        assert f["precursor/13C=1,15N=0"] is None
