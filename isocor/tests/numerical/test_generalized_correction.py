"""Independent atom enumeration, analytical examples and inverse checks."""

import itertools
import numpy as np
import pytest
from isocor import GeneralizedMetaboliteCorrector
from isocor.acquisition.resolution import response
from isocor import MetaboliteCorrectorFactory

dual = {"13C": {}, "15N": {}}


def channel(q, p, y=1, f="F", g=""):
    return dict(fragment=f, precursor=q, product=p, area=y, group=g)


def value(out, k):
    return next(v["fraction"] for v in out["quantities"] if v["quantity"] == k)


@pytest.mark.parametrize("carbon", [1, 2, 3])
@pytest.mark.parametrize("nitrogen", [1, 2])
@pytest.mark.parametrize("purity", [1, 0.97])
def test_enumerated(carbon, nitrogen, purity):
    # Explicit Bernoulli products for C retained, N lost and one derivative H retained.
    exp = GeneralizedMetaboliteCorrector(
        "C%dN%d" % (carbon, nitrogen),
        {"13C": {"purity": [1 - purity, purity]}, "15N": {}},
        {"F": {"formula": "C%d" % carbon, "derivative": "H"}},
        derivative="H",
    )
    rows = list(exp.template(True))
    truth = np.zeros((len(rows), len(exp.states)))
    for j, (c, n) in enumerate(exp.states):
        ps = (
            [purity] * c
            + [0.0107] * (carbon - c)
            + [1] * n
            + [0.00364] * (nitrogen - n)
            + [0.000115]
        )
        for bits in itertools.product((0, 1), repeat=len(ps)):
            p = np.prod([v if b else 1 - v for b, v in zip(bits, ps)])
            for i, r in enumerate(rows):
                if r["precursor"] == "M+%d" % sum(bits) and r["product"] == "M+%d" % (
                    sum(bits[:carbon]) + bits[-1]
                ):
                    truth[i, j] += p
    np.testing.assert_allclose(exp.matrix(rows), truth, atol=1e-14)
    x = np.arange(1, len(exp.states) + 1, dtype=float)
    x /= x.sum()
    for r, y in zip(rows, truth @ x):
        r["area"] = y
    out = exp.correct(rows)
    for (c, n), v in zip(exp.states, x):
        assert value(out, "precursor/13C=%d,15N=%d" % (c, n)) == pytest.approx(
            v, abs=1e-10
        )


@pytest.mark.parametrize(
    "formula,tracer",
    [
        ("C", "13C"),
        ("C2", "13C"),
        ("C2H3NO2", "13C"),
        ("CH4NS", "15N"),
        ("H2O2", "18O"),
    ],
)
def test_against_v2(formula, tracer):
    e = GeneralizedMetaboliteCorrector(formula, {tracer: {}})
    old = MetaboliteCorrectorFactory(formula, tracer=tracer, correct_NA_tracer=True)
    np.testing.assert_allclose(
        e.matrix(list(e.template())), old.compute_correction_matrix(), atol=1e-12
    )


def test_all():
    e = GeneralizedMetaboliteCorrector("C2N", dual, {"F": {"formula": "C2"}})
    rows = list(e.template())
    for r, v in zip(rows, [1, 2, 3]):
        r["area"] = v
    out = e.correct(rows, True)
    assert value(out, "precursor/enrichment/15N") is None
    assert value(out, "fragment/F/enrichment/13C") is not None
    assert np.allclose(e.matrix(rows).sum(0), 1)


def test_unresolved():
    e = GeneralizedMetaboliteCorrector("CN", {t: {"natural": False} for t in dual})
    rows = list(e.template())
    for r, v in zip(rows, [1, 2, 1]):
        r["area"] = v
    out = e.correct(rows, True)
    assert value(out, "precursor/M+1") == pytest.approx(0.5)
    assert value(out, "precursor/13C=1,15N=0") is None
    assert out["matrix"]["rank"] == 3


@pytest.mark.parametrize(
    "tracers",
    [
        dual,
        {"13C": {}, "2H": {}},
        {"13C": {}, "18O": {}},
        {"13C": {}, "2H": {}, "15N": {}},
    ],
)
def test_exact(tracers):
    e = GeneralizedMetaboliteCorrector(
        "CHNO", tracers, precursor={"mz": 100, "resolution": 1000000, "charge": 2}
    )
    A = e.matrix(list(e.template()))
    assert np.linalg.matrix_rank(A) == len(e.states)
    assert np.all(A.sum(0) <= 1 + 1e-10)


def test_window():
    e = GeneralizedMetaboliteCorrector(
        "CN",
        dual,
        {"F": {"formula": "C", "mz": 50}},
        precursor={"mz": 120, "charge": 2},
    )
    rows = [channel("120.498:120.499", "49.99:50.01")]
    assert e.matrix(rows)[0, 1] == pytest.approx(0.9893)
    assert e.matrix(rows)[0, 2] == 0


def test_conditional():
    e = GeneralizedMetaboliteCorrector("C2", {"13C": {"natural": False}}, {"F": {"formula": "C"}})
    rows = [
        channel("M+0", "M+0", 1, g="a"),
        channel("M+1", "M+0", 0.7, g="b"),
        channel("M+1", "M+1", 0.3, g="b"),
    ]
    assert value(e.correct(rows), "precursor/M+0") is None


def test_overlap():
    e = GeneralizedMetaboliteCorrector(
        "C3",
        {"13C": {}},
        {
            "A": {"formula": "C2", "atoms": ["C1", "C2"]},
            "B": {"formula": "C2", "atoms": ["C2", "C3"]},
        },
    )
    assert len(e.states) == 8
    rows = list(e.template(True))
    for r, v in zip(rows, e.matrix(rows) @ np.ones(8)):
        r["area"] = v
    out = e.correct(rows)
    assert value(out, "fragment/A/enrichment/13C") == pytest.approx(0.5)


@pytest.mark.parametrize(
    "bad",
    [
        {"formula": "C3"},
        {"formula": "C", "atoms": ["C3"]},
        {"formula": "C", "atoms": ["C1", "C1"]},
    ],
)
def test_invalid(bad):
    with pytest.raises(ValueError):
        GeneralizedMetaboliteCorrector("C2", {"13C": {}}, {"F": bad})


def test_bad_area():
    e = GeneralizedMetaboliteCorrector("C", {"13C": {}})
    for v in [-1, 0, float("nan"), ""]:
        with pytest.raises(ValueError):
            e.correct([channel("all", "M+0", v, "MS")])


def test_profile():
    assert response("~q", 1, 1, dict(mz=10, profiles={"q": [[10, 1], [12, 0]]})) == 0.5


def test_conditional_ratio():
    e = GeneralizedMetaboliteCorrector("C2", {"13C": {"natural": False}}, {"F": {"formula": "C"}})
    out = e.correct(
        [
            channel("M+0", "M+0", 1, g="a"),
            channel("M+1", "M+0", 0.7, g="b"),
            channel("M+1", "M+1", 0.3, g="b"),
        ]
    )
    assert value(out, "conditional/F/(1,) given (1,)") == pytest.approx(0.3)


def test_missing():
    e = GeneralizedMetaboliteCorrector("C", {"13C": {}})
    rows = list(e.template())
    rows[1]["area"] = 1
    assert value(e.correct(rows), "precursor/13C=1") is None
    rows[0]["area"] = 0
    assert value(e.correct(rows), "precursor/13C=1") == pytest.approx(1)


def test_rank_gain():
    e = GeneralizedMetaboliteCorrector("C2N", dual)
    assert np.linalg.matrix_rank(e.matrix(list(e.template()))) == 4
    e = GeneralizedMetaboliteCorrector("C2N", dual, {"F": {"formula": "C2"}})
    assert np.linalg.matrix_rank(e.matrix(list(e.template(True)))) == 6


def test_noise():
    e = GeneralizedMetaboliteCorrector("C", {"13C": {}})
    rows = list(e.template())
    for r, v in zip(rows, [100, 0]):
        r["area"] = v
    out = e.correct(rows)
    assert out["channels"][1]["residual"] < 0
    assert value(out, "precursor/13C=1") == pytest.approx(0)


def test_low_resolution():
    with pytest.raises(ValueError, match="Overlapping"):
        GeneralizedMetaboliteCorrector("CN", dual, precursor=dict(mz=300, resolution=20000)).targets()


def test_lost_only():
    e = GeneralizedMetaboliteCorrector("CN", {"13C": {}}, {"F": {"formula": "N"}})
    assert e.matrix([channel("M+1", "M+0")])[0, 1] == pytest.approx(0.99636)


def test_sulfur():
    e = GeneralizedMetaboliteCorrector("S", {"34S": {"purity": [0.1, 0, 0.9, 0, 0]}})
    np.testing.assert_allclose(
        e.matrix(list(e.template())), [[0.9499, 0.1], [0.0425, 0.9]]
    )


def test_headless_actions(tmp_path):
    from isocor import measurements_template, correct_file
    from isocor.file_io import save, read
    method = tmp_path / "Method.dat"
    method.write_text("name\tformula\tcharge\nX\tC\t1\n")
    rows = measurements_template(method)
    path = tmp_path / "Measurements.tsv"
    save(path, [dict(r, sample="S1", area=1) for r in rows])
    assert correct_file(path, assess=True)["X"]["S1"]["rank"] == 2
    dest = tmp_path / "corrected.tsv"
    correct_file(path, output=dest)
    assert len(read(dest)) > 0


@pytest.mark.parametrize("labelled", [0, 0.5, 1])
def test_resolved_serine_standard_mixtures(labelled):
    """Synthetic serine mixtures with independent binomial input (Wang et al., 2021, Fig. 5A)."""
    from math import factorial

    tracers = {k: {"purity": [0.01, 0.99]} for k in dual}
    low = GeneralizedMetaboliteCorrector("C3H6NO3", tracers)
    assert np.linalg.matrix_rank(low.matrix(list(low.template()))) == 5
    e = GeneralizedMetaboliteCorrector(
        "C3H6NO3",
        tracers,
        precursor=dict(mz=104.0353, resolution=70000, model="orbitrap", reference=200),
    )
    rows = list(e.template())

    # Explicit multinomial oracle with H, O satellites and isotope masses
    # written independently of the library, including coincident combinations.
    def choose(n, k):
        return factorial(n) / factorial(k) / factorial(n - k)

    for r in rows:
        center = float(r["product"][1:])
        limit = 1.66 * center**1.5 / (70000 * 200**0.5)
        total = 0.0
        for k, n, h, a, b in itertools.product(
            range(4), range(2), range(7), range(4), range(4)
        ):
            if a + b > 3:
                continue
            mass = (
                104.0353
                + k * 1.003354835
                + n * 0.997034895
                + h * 1.0062767459
                + a * 1.004217137
                + b * 2.004244993
            )
            if abs(mass - center) > limit:
                continue

            def signal(cprob, nprob):
                return (
                    choose(3, k)
                    * cprob**k
                    * (1 - cprob) ** (3 - k)
                    * nprob**n
                    * (1 - nprob) ** (1 - n)
                )

            oxygen = (
                choose(3, a)
                * choose(3 - a, b)
                * 0.00038**a
                * 0.00205**b
                * 0.99757 ** (3 - a - b)
            )
            hydrogen = choose(6, h) * 0.000115**h * 0.999885 ** (6 - h)
            total += (
                oxygen
                * hydrogen
                * (
                    labelled * signal(0.99, 0.99)
                    + (1 - labelled) * signal(0.0107, 0.00364)
                )
            )
        r["area"] = total
    out = e.correct(rows)
    assert out["matrix"]["rank"] == 8
    assert value(out, "precursor/13C=3,15N=1") == pytest.approx(labelled, abs=1e-8)


def test_noisy_groups():
    rows = [channel("all", "M+0", v, "MS", g) for v, g in [(4, "a"), (6, "b")]] + [
        channel("all", "M+1", v, "MS", g) for v, g in [(6, "a"), (4, "b")]
    ]
    cfg = {"13C": {"natural": False}}
    with pytest.raises(ValueError, match="Inconsistent"):
        GeneralizedMetaboliteCorrector("C", cfg, conditional_fit="exact").correct(rows)
    out = GeneralizedMetaboliteCorrector("C", cfg).correct(rows)
    assert value(out, "precursor/13C=1") == pytest.approx(0.5)
    assert "local" in out["fit"]
