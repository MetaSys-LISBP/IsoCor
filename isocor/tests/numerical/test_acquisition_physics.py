"""Small exact reference calculations independent of IsoCor state and mass routines."""

from itertools import product
import numpy as np
import pytest
from isocor import GeneralizedMetaboliteCorrector
from isocor.acquisition.resolution import response

# Frozen v2 values. Tuple fields are tracer, mass offsets, natural vector, impure vector.
DB = {
    "C": ("13C", [0, 1.003354835], [0.9893, 0.0107], [0.03, 0.97]),
    "N": ("15N", [0, 0.997034895], [0.99636, 0.00364], [0.08, 0.92]),
    "H": ("2H", [0, 1.0062767459], [0.999885, 0.000115], [0.1, 0.9]),
    "O": (
        "18O",
        [0, 1.004217137, 2.004244993],
        [0.99757, 0.00038, 0.00205],
        [0.02, 0.04, 0.94],
    ),
    "S": (
        "34S",
        [0, 0.999387721, 1.9957959, 3.027928826, 3.995009826],
        [0.9499, 0.0075, 0.0425, 0, 0.0001],
        [0.05, 0.01, 0.9, 0, 0.04],
    ),
}


def row(q, p, f="F", r=1):
    return dict(fragment=f, precursor=q, product=p, response=r)


@pytest.mark.parametrize(
    "elements,keep",
    [
        ("CN", "C"),
        ("CN", "N"),
        ("CH", "H"),
        ("CO", "O"),
        ("NO", "N"),
        ("CS", "S"),
        ("CHN", "CH"),
        ("CHN", "N"),
        ("CNO", "CO"),
        ("CNO", "N"),
        ("CN", "CN"),
        ("HO", "H"),
    ],
)
@pytest.mark.parametrize("natural", ["all", "none", "first", "rest"])
@pytest.mark.parametrize("impure", [False, True])
@pytest.mark.parametrize(
    "retained", [False, True], ids=["lost-derivative", "retained-derivative"]
)
def test_joint_atom_enumeration(elements, keep, natural, impure, retained):
    # Every tracer occurs once. One additional carbon is always inaccessible.
    # A natural H is also present in the parent and is always lost.
    names = sorted(elements)
    cfg = {}
    for i, e in enumerate(elements):
        t, m, b, p = DB[e]
        cfg[t] = {
            "natural": natural == "all"
            or (natural == "first" and i == 0)
            or (natural == "rest" and i > 0)
        }
        if impure:
            cfg[t]["purity"] = p
    exp = GeneralizedMetaboliteCorrector(
        elements,
        cfg,
        {"F": dict(formula=keep, derivative="C" if retained else "")},
        derivative="CH",
    )
    end = sum(len(DB[e][1]) - 1 for e in names) + 2
    n = sum(len(DB[e][1]) - 1 for e in keep) + int(retained)
    states = list(product([0, 1], repeat=len(names)))
    assert exp.states == states
    truth = np.zeros((end + 1, n + 1, len(states)))
    for j, state in enumerate(states):
        v = []
        for e, label in zip(names, state):
            t, m, b, p = DB[e]
            if label:
                v.append(
                    p
                    if impure
                    else [
                        float(
                            k
                            == round(float(t[:-1]))
                            - {"S": 32, "O": 16, "N": 14, "C": 12, "H": 1}[e]
                        )
                        for k in range(len(b))
                    ]
                )
            else:
                v.append(b if cfg[t]["natural"] else [1] + [0] * (len(b) - 1))
        v.extend([DB["C"][2], DB["H"][2]])
        for isotopes in product(*(range(len(x)) for x in v)):
            weight = 1.0
            for vector, i in zip(v, isotopes):
                weight *= vector[i]
            k = (
                sum(i for i, e in zip(isotopes, names) if e in keep)
                + retained * isotopes[-2]
            )
            truth[sum(isotopes), k, j] += weight
    channels = [
        row("M+%d" % a, "M+%d" % b) for a, b in product(range(end + 1), range(n + 1))
    ]
    actual = exp.matrix(channels).reshape(truth.shape)
    np.testing.assert_allclose(actual, truth, atol=2e-15, rtol=2e-13)
    np.testing.assert_allclose(actual.sum((0, 1)), 1, atol=2e-14)
    all_q = exp.matrix([row("all", "M+%d" % b) for b in range(n + 1)])
    np.testing.assert_allclose(all_q, truth.sum(0), atol=2e-15)
    np.testing.assert_allclose(
        exp.matrix([row("M+%d" % a, "all") for a in range(end + 1)]),
        truth.sum(1),
        atol=2e-15,
    )


def channels(mode, base, z, shifts):
    # Each descriptor is paired with an independent weight for every isotope event.
    if mode == "all":
        return [("all", np.ones(len(shifts)))]
    if mode == "nominal":
        return [("M+%d" % k, np.rint(shifts) == k) for k in range(3)]
    masses = base + np.array(shifts) / abs(z)
    if mode == "resolved":
        return [("@%.10f" % m, masses == m) for m in sorted(set(masses))]
    if mode == "window":
        return [
            (
                "%s:%s" % (base + a / abs(z), base + b / abs(z)),
                (np.asarray(shifts) >= a) & (np.asarray(shifts) < b),
            )
            for a, b in [(-0.1, 1.001), (0.98, 2.1)]
        ]
    return [("~gate", 1 - np.asarray(shifts) / 3)]


@pytest.mark.parametrize("qtype", ["all", "nominal", "resolved", "window", "profile"])
@pytest.mark.parametrize("ptype", ["nominal", "resolved", "window", "profile"])
@pytest.mark.parametrize("z,w", [(1, 1), (-2, -1), (3, 2)])
@pytest.mark.parametrize("keep", ["C", "N"])
def test_mixed_stages(qtype, ptype, z, w, keep):
    def spec(base, charge):
        return dict(
            mz=base,
            charge=charge,
            resolution=2000000,
            profiles={"gate": [[base, 1], [base + 3 / abs(charge), 0]]},
        )

    exp = GeneralizedMetaboliteCorrector(
        "CN",
        {"13C": {"purity": [0.03, 0.97]}, "15N": {"purity": [0.08, 0.92]}},
        {"F": dict(formula=keep, **spec(60, w))},
        precursor=spec(125, z),
    )
    # Physical event and intended-state order is light-light, light-heavy, heavy-light, heavy-heavy.
    C, N = 1.003354835, 0.997034895
    q = channels(qtype, 125, z, [0, N, C, C + N])
    p = channels(ptype, 60, w, [0, 0, C, C] if keep == "C" else [0, N, 0, N])
    isotope = np.kron(
        [[0.9893, 0.03], [0.0107, 0.97]], [[0.99636, 0.08], [0.00364, 0.92]]
    )
    rows = []
    expected = []
    for i, ((a, u), (b, v)) in enumerate(product(q, p)):
        r = (i + 1) / 7
        rows.append(row(a, b, r=r))
        expected.append(r * ((u * v) @ isotope))
    np.testing.assert_allclose(exp.matrix(rows), expected, rtol=1e-10, atol=2e-13)


@pytest.mark.parametrize(
    "model,power", [("constant", 0), ("datafile", 0), ("orbitrap", 0.5), ("ft-icr", 1)]
)
@pytest.mark.parametrize("center", [80.0, 400.0, 1200.0])
@pytest.mark.parametrize("z", [1, -2, 3])
def test_resolution_boundary(model, power, center, z):
    width = 1.66 * center / 60000 * (center / 200) ** power
    spec = dict(model=model, reference=200, resolution=60000, charge=z, mz=center - 1)
    for sign in (-1, 1):
        for factor in (0.999999, 1.000001):
            delta = abs(z) * (1 + sign * factor * width)
            assert response("@" + str(center), delta, 1, spec) == int(factor < 1)


@pytest.mark.parametrize("q,p,truth", [(0, 0, 1), (1, 0, 0), (0, 1, 0), (1, 1, 0)])
def test_zero_shift_window_edges(q, p, truth):
    # Exact lower endpoints are included. Upper endpoints are excluded.
    e = GeneralizedMetaboliteCorrector(
        "CN",
        {"13C": {"natural": False}, "15N": {"natural": False}},
        {"F": dict(formula="C", mz=50)},
        precursor=dict(mz=100),
    )
    assert (
        e.matrix([row(["100:101", "99:100"][q], ["50:51", "49:50"][p])])[0, 0] == truth
    )


@pytest.mark.parametrize(
    "target,vector",
    [
        ("17O", [0.03, 0.92, 0.05]),
        ("18O", [0.02, 0.05, 0.93]),
        ("33S", [0.1, 0.9, 0, 0, 0]),
        ("34S", [0.1, 0, 0.8, 0, 0.1]),
        ("36S", [0.1, 0, 0.05, 0, 0.85]),
    ],
)
def test_multinuclide_nominal(target, vector):
    e = GeneralizedMetaboliteCorrector(target[-1], {target: dict(purity=vector)})
    rows = [row("all", "M+%d" % i, "MS") for i in range(len(vector))]
    np.testing.assert_allclose(e.matrix(rows), np.array([DB[target[-1]][2], vector]).T)
    assert e.targets() == ["M+0", "M+%d" % np.argmax(vector)]


@pytest.mark.parametrize("resolution", [25000, 70000, 180000, 500000])
@pytest.mark.parametrize("z", [1, -2])
@pytest.mark.parametrize("side", ["Q1", "product"])
@pytest.mark.parametrize(
    "model,power", [("constant", 0), ("orbitrap", 0.5), ("ft-icr", 1)]
)
def test_fine_structure(resolution, z, side, model, power):
    # Two accessible carbons and an inaccessible oxygen. A product can either
    # retain O or lose it. The O-18 contribution to a C-13(2) target changes
    # with m/z, charge and analyser. O-17 also overlaps the C-13(1) target.
    base = 186.04 if side == "Q1" else 104.03
    spec = dict(mz=base, resolution=resolution, charge=z, model=model, reference=200)
    q = side == "Q1"
    exp = GeneralizedMetaboliteCorrector(
        "C2",
        {"13C": {"natural": False}},
        {"F": dict(formula="C2", derivative="" if q else "O", **({} if q else spec))},
        derivative="O",
        precursor=spec if q else {},
    )
    for target in [1, 2]:
        center = base + target * 1.003354835 / abs(z)
        width = 1.66 * center / resolution * (center / 200) ** power
        label = "@%.12f" % center
        obs = exp.matrix([row(label, "all") if q else row("all", label)])[0]
        for c in range(3):
            expect = sum(
                w
                for m, w in zip(DB["O"][1], DB["O"][2])
                if abs(m + (c - target) * 1.003354835) / abs(z) <= width
            )
            assert obs[c] == pytest.approx(expect, abs=1e-14)


@pytest.mark.parametrize(
    "formula,tracer,derivative",
    [
        ("C3H7NO2", "13C", ""),
        ("C5H9NO4", "15N", "C3H9Si"),
        ("C3H7NO2S", "13C", "C6H18Si2"),
        ("C6H12O6", "13C", ""),
        ("C4H6O4", "18O", ""),
        ("C3H7NO2", "2H", ""),
    ],
)
@pytest.mark.parametrize("na", [False, True])
@pytest.mark.parametrize("resolution", [None, 1000000])
def test_v2_matrix_reduction(formula, tracer, derivative, na, resolution):
    from isocor import MetaboliteCorrectorFactory

    kw = (
        dict(
            resolution=resolution,
            mz_of_resolution=200,
            charge=1,
            resolution_formula_code="constant",
        )
        if resolution
        else {}
    )
    old = MetaboliteCorrectorFactory(
        formula,
        tracer=tracer,
        derivative_formula=derivative,
        correct_NA_tracer=na,
        **kw
    )
    detector = (
        dict(resolution=resolution, mz=float(old.molecular_weight))
        if resolution
        else {}
    )
    e = GeneralizedMetaboliteCorrector(
        formula, {tracer: dict(natural=na)}, derivative=derivative, precursor=detector
    )
    np.testing.assert_allclose(
        e.matrix(list(e.template())),
        old.compute_correction_matrix(),
        rtol=1e-9,
        atol=1e-12,
    )
