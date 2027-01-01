"""Analytical inversions, invariants, missing measurements and null spaces."""

from itertools import product, combinations
import numpy as np
import pytest
from isocor import GeneralizedMetaboliteCorrector
from isocor.numerics.identifiability import space


def results(out):
    return {r["quantity"]: r for r in out["quantities"]}


def get(out, name):
    return results(out)[name]["fraction"]


def unlabelled():
    return {"13C": {"natural": False}}


@pytest.mark.parametrize("scale", [1e-12, 1e-6, 1, 1e6, 1e12])
@pytest.mark.parametrize("units", [1e-8, 1, 1e8])
@pytest.mark.parametrize("grouped", [False, True])
def test_response_units(scale, units, grouped):
    e = GeneralizedMetaboliteCorrector("C", unlabelled())
    rows = []
    for group, factor in (
        [("A", scale), ("B", 1 / scale)] if grouped else [("A", scale)]
    ):
        for i, v in enumerate([0.7, 0.3]):
            rows.append(
                dict(
                    fragment="MS",
                    precursor="all",
                    product="M+%d" % i,
                    group=group,
                    area=v * factor * units,
                    response=factor,
                )
            )
    out = e.correct(rows)
    assert out["composition"]["rank"] == 2
    for i, c in enumerate([0.7, 0.3]):
        q = results(out)["precursor/13C=%d" % i]
        assert q["fraction"] == pytest.approx(c, abs=1e-10)
        if not grouped:
            assert q["intensity"] == pytest.approx(c * units, rel=1e-8, abs=1e-17)
        else:
            assert "intensity" not in q
    for r in out["channels"]:
        assert abs(r["residual"]) < 1e-8 * r["area"]


@pytest.mark.parametrize("purity", [1, 0.99, 0.8])
@pytest.mark.parametrize("background", [False, True])
@pytest.mark.parametrize("k", [1, 2, 4, 6])
@pytest.mark.parametrize("shape", ["light", "heavy", "skew"])
def test_carbon_analytic(k, purity, background, shape):
    # Polynomial multiplication in numpy, independent of production isotope convolution.
    e = GeneralizedMetaboliteCorrector(
        "C%d" % k, {"13C": dict(purity=[1 - purity, purity], natural=background)}
    )
    x = np.arange(1, k + 2, dtype=float) ** 2
    if shape != "skew":
        x = np.eye(k + 1)[0 if shape == "light" else -1]
    x /= x.sum()
    y = np.zeros(k + 1)
    for i, w in enumerate(x):
        a = np.array([1.0])
        for p in [purity] * i + ([0.0107 if background else 0.0] * (k - i)):
            a = np.convolve(a, [1 - p, p])
        y += w * a
    rows = list(e.template())
    for r, v in zip(rows, y):
        r.update(area=v * 1e5)
    out = e.correct(rows[::-1])
    for i, v in enumerate(x):
        for fmt in ["precursor/13C=%d", "precursor/13C=%d marginal", "precursor/M+%d"]:
            q = results(out)[fmt % i]
            assert q["fraction"] == pytest.approx(v, abs=1e-10)
            assert q["intensity"] == pytest.approx(v * 1e5, abs=1e-5)
    assert get(out, "precursor/enrichment/13C") == pytest.approx(
        x @ np.arange(k + 1) / k, abs=1e-9
    )


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(
    "x", [[0.5, 0, 0, 0.5], [0, 0.4, 0.6, 0], [0.1, 0.2, 0.3, 0.4], [0, 0, 0, 1]]
)
@pytest.mark.parametrize("p,q", [(1, 1), (0.98, 0.96), (0.8, 0.85)])
def test_correlated_tracer_inverse(reverse, x, p, q):
    cfg = {"13C": dict(purity=[1 - p, p]), "15N": dict(purity=[1 - q, q])}
    if reverse:
        cfg = dict(reversed(list(cfg.items())))
    e = GeneralizedMetaboliteCorrector("CN", cfg, {"F": dict(formula="C")})
    y = np.kron([[0.9893, 1 - p], [0.0107, p]], [[0.99636, 1 - q], [0.00364, q]]) @ x
    rows = [
        dict(
            fragment="F",
            precursor="M+%d" % (c + n),
            product="M+%d" % c,
            area=y[2 * c + n],
        )
        for c, n in product(range(2), repeat=2)
    ]
    out = e.correct(rows)
    assert out["tracer_order"] == list(cfg)
    for c, n in product(range(2), repeat=2):
        label = ("15N=%d,13C=%d" % (n, c)) if reverse else ("13C=%d,15N=%d" % (c, n))
        assert get(out, "precursor/" + label) == pytest.approx(x[2 * c + n], abs=1e-10)
    assert get(out, "precursor/enrichment/15N") == pytest.approx(x[1] + x[3], abs=1e-10)
    assert get(out, "fragment/F/enrichment/13C") == pytest.approx(
        x[2] + x[3], abs=1e-10
    )


@pytest.mark.parametrize("retained", [1, 2, 3])
@pytest.mark.parametrize("lost", [1, 2, 3])
@pytest.mark.parametrize("calibrated", [True, False])
def test_nonuniform_positional_distribution(retained, lost, calibrated):
    # Counts in retained and lost pools follow an intentionally non-binomial joint law.
    e = GeneralizedMetaboliteCorrector(
        "C%d" % (retained + lost), unlabelled(), {"F": dict(formula="C%d" % retained)}
    )
    x = {
        (i + j, i): (2 * i + j + 1) ** 2
        for i, j in product(range(retained + 1), range(lost + 1))
    }
    rows = []
    for (a, b), v in x.items():
        rows.append(
            dict(
                fragment="F",
                precursor="M+%d" % a,
                product="M+%d" % b,
                group="F" if calibrated else str(a),
                area=v if calibrated else v / (a + 2),
            )
        )
    out = e.correct(rows)
    for (a, b), v in x.items():
        f = get(out, "transition/F/13C=%d -> 13C=%d" % (a, b))
        if calibrated:
            assert f == pytest.approx(v / sum(x.values()))
        else:
            assert f is None
        total = sum(w for (i, j), w in x.items() if i == a)
        assert get(out, "conditional/F/(%d,) given (%d,)" % (b, a)) == pytest.approx(
            v / total
        )


@pytest.mark.parametrize(
    "a,b", list(combinations(["1", "2", "3", "12", "13", "23", "123"], 2))
)
def test_mapped_positional_oracle(a, b):
    # Enumerate eight individual labelled configurations, aggregate by actual positions.
    fragments = {
        f: dict(formula="C%d" % len(f), atoms=["C" + i for i in f]) for f in [a, b]
    }
    e = GeneralizedMetaboliteCorrector("C3", unlabelled(), fragments)
    rows = list(e.template(True))
    states = {}
    for bits in product(range(2), repeat=3):
        mass = {f: sum(bits[int(i) - 1] for i in f) for f in [a, b]}
        key = tuple(
            sum(
                bits[i]
                for i in range(3)
                if tuple(f for f in sorted([a, b]) if str(i + 1) in f) == block
            )
            for _, block in e.blocks
        )
        expected = [
            int(
                r["precursor"] == "M+%d" % sum(bits)
                and r["product"] == "M+%d" % mass[r["fragment"]]
            )
            for r in rows
        ]
        assert states.setdefault(key, expected) == expected
    assert len(states) == len(e.states)
    np.testing.assert_array_equal(
        e.matrix(rows), np.array([states[s] for s in e.states]).T
    )
    for r in rows:
        r.update(area=0)
    for bits in product(range(2), repeat=3):
        for r in rows:
            f = r["fragment"]
            k = sum(bits[int(i) - 1] for i in f)
            if r["precursor"] == "M+%d" % sum(bits) and r["product"] == "M+%d" % k:
                r["area"] += (10 if f == a else 1) * (
                    1 + bits[0] + 2 * bits[1] + 4 * bits[2]
                )
    out = e.correct(rows)
    for f in [a, b]:
        expected = sum((18 + 2 * 2 ** (int(i) - 1)) / 36 for i in f) / len(f)
        assert get(out, "fragment/" + f + "/enrichment/13C") == pytest.approx(expected)


@pytest.mark.parametrize("low,mid,high", [(1, 2, 1), (3, 0, 1), (0, 1, 0), (1, 0, 0)])
def test_bounds(low, mid, high):
    e = GeneralizedMetaboliteCorrector("CN", {"13C": dict(natural=False), "15N": dict(natural=False)})
    rows = list(e.template())
    for r, v in zip(rows, [low, mid, high]):
        r.update(area=v)
    out = e.correct(rows, bounds=True)
    total = low + mid + high
    for name in [
        "precursor/13C=0,15N=1",
        "precursor/13C=1,15N=0",
        "precursor/enrichment/13C",
        "precursor/enrichment/15N",
    ]:
        q = results(out)[name]
        lo = high if "enrichment" in name else 0
        assert q["fraction"] is None
        assert q["lower"] == pytest.approx(lo / total)
        assert q["upper"] == pytest.approx((lo + mid) / total)
        assert q["status"] == ("ambiguous" if mid else "constraint-limited")


@pytest.mark.parametrize(
    "d,rank,warning",
    [
        (1, 2, ""),
        (1e-7, 2, "ill-conditioned"),
        (1e-12, 1, "rank deficient"),
        (0, 1, "rank deficient"),
    ],
)
def test_rank_cutoff(d, rank, warning):
    _, diag = space(np.diag([1, d]))
    assert (diag["rank"], diag["warning"]) == (rank, warning)


def test_incomplete_capture():
    e = GeneralizedMetaboliteCorrector("C2", unlabelled(), {"F": dict(formula="C")})
    out = e.correct(
        [
            dict(fragment="F", precursor="all", product="M+0", area=2),
            dict(fragment="F", precursor="all", product="M+1", area=3),
        ],
        True,
    )
    assert get(out, "fragment/F/enrichment/13C") == pytest.approx(0.6)
    assert get(out, "precursor/enrichment/13C") is None
    assert not any("given (1,)" in k for k in results(out))


@pytest.mark.parametrize("sigma", [1e-5, 1e-3, 0.01])
@pytest.mark.parametrize("scale", [1e-4, 1e4])
@pytest.mark.parametrize("p", [0.6, 0.95, 1])
def test_noisy_replicates(sigma, scale, p):
    # Two calibrated observations per channel. Exact solution is the inverse
    # of their mean because this 2x2 system has an interior feasible solution.
    e = GeneralizedMetaboliteCorrector("C", {"13C": dict(purity=[1 - p, p])})
    y = np.array([0.9893 * 0.7 + (1 - p) * 0.3, 0.0107 * 0.7 + p * 0.3])
    noise = np.random.default_rng(128).normal(size=(2, 2)) * sigma
    areas = (y + noise) * scale
    rows = [
        dict(fragment="MS", product="M+%d" % j, precursor="all", area=areas[i, j])
        for i, j in product(range(2), repeat=2)
    ]
    out = e.correct(rows)
    est = (areas[:, 1].mean() / areas.sum(axis=1).mean() - 0.0107) / (p - 0.0107)
    assert get(out, "precursor/13C=1") == pytest.approx(est, abs=1e-10)
    np.testing.assert_allclose(
        [r["residual"] / scale for r in out["channels"]],
        (noise - noise.mean(0)).ravel(),
        atol=1e-12,
    )


@pytest.mark.parametrize("p,q", [(0.2, 0.7), (0.1, 0.8), (0.55, 0.65)])
@pytest.mark.parametrize("scale", [1e-10, 1, 1e10])
def test_inconsistent_groups(p, q, scale):
    rows = [
        dict(
            fragment="MS",
            group=str(g),
            precursor="all",
            product="M+%d" % i,
            area=s * v,
            response=s,
        )
        for g, (t, s) in enumerate([(p, scale), (q, 1 / scale)])
        for i, v in enumerate([1 - t, t])
    ]
    with pytest.raises(ValueError, match="Inconsistent"):
        GeneralizedMetaboliteCorrector("C", unlabelled(), conditional_fit="exact").correct(rows)
    out = GeneralizedMetaboliteCorrector("C", unlabelled()).correct(rows)
    assert get(out, "precursor/13C=1") == pytest.approx((p + q) / 2, abs=1e-7)
    assert out["fit"] == "conditional local least squares"
