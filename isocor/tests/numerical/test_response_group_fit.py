"""Fitting of data with several response groups (fragments or precursor spectra)."""
import collections
import csv
import functools
import random

import numpy as np
import pytest
from scipy.optimize import least_squares

import isocor
from isocor import GeneralizedMetaboliteCorrector
from isocor.mscorrectors import HighResMetaboliteCorrector as HR
from isocor.reports.quality_control import fit_warnings
from isocor.ui.isocorcli import start_cli

ISOTOPES = {e: {k: [float(x) for x in v[k]] for k in ("mass", "abundance")}
            for e, v in HR.DEFAULT_ISODATA.items()}
TRACERS = {"C": "13C", "N": "15N", "S": "34S", "O": "18O"}


def formula(counts):
    return "".join(f"{e}{n}" for e, n in counts.items() if n)


def design(seed, high):
    """Random ion, tracers (possibly impure) and one or two mapped fragments."""
    r = random.Random(seed)
    parent = {"C": r.randint(2, 4), "N": r.randint(1, 2), "H": r.randint(0, 3),
              "O": r.randint(0, 2), "S": r.randint(0, 1)}
    parent = {e: n for e, n in parent.items() if n}
    elements = [e for e in TRACERS if e in parent]
    chosen = r.sample(elements, r.randint(1, min(2, len(elements))))
    config = {}
    for e in chosen:
        nominal = [round(m) for m in ISOTOPES[e]["mass"]]
        impurity = r.choice([0, .01, .03])
        purity = [0.0] * len(nominal)
        purity[nominal.index(int(TRACERS[e][:-len(e)]))] = 1 - impurity
        purity[0] += impurity
        config[e] = {"purity": purity, "natural": r.random() < .7}
    derivative = {"C": r.randint(0, 2), "Si": r.randint(0, 1), "H": r.randint(0, 2)}
    derivative = {e: n for e, n in derivative.items() if n}
    fragments, kept = {}, {}
    for i in range(r.randint(1, 2)):
        ids, composition = [], {}
        for e, n in parent.items():
            k = r.randint(1 if e == "C" else 0, n)
            composition[e] = k
            ids += r.sample([f"{e}{j + 1}" for j in range(n)], k)
        partial = {e: r.randint(0, n) for e, n in derivative.items()}
        spec = dict(formula=formula(composition), derivative=formula(partial),
                    atoms=ids, charge=r.choice([1, -1, 2]))
        if high:
            spec.update(resolution=r.choice([30000, 140000, 1e6]),
                        model=r.choice(["constant", "orbitrap", "ft-icr"]))
        fragments[f"F{i}"] = spec
        kept[f"F{i}"] = (set(ids), partial)
    precursor = dict(charge=r.choice([1, -1, 2]))
    if high:
        precursor.update(resolution=r.choice([30000, 140000, 1e6]))
    experiment = GeneralizedMetaboliteCorrector(formula(parent), {TRACERS[e]: dict(config[e]) for e in chosen},
                            fragments=fragments, derivative=formula(derivative),
                            precursor=precursor)
    return r, experiment, parent, derivative, config, kept


def simulate(seed, noise):
    """A multi-group data set with known composition, or None if not multi-group."""
    _, e, *_ = design(seed, seed % 4 == 1)
    selected = seed % 2 == 0
    try:
        rows = list(e.template(selected))
    except ValueError:  # Unresolved target regions: not a usable design.
        return None
    if len(rows) * len(e.states) > 8000:
        return None
    A = e.matrix(rows)
    rows = [row for row, keep in zip(rows, A.any(1)) if keep]
    A = e.matrix(rows)
    rng = np.random.default_rng(seed)
    x = rng.dirichlet(np.ones(len(e.states)) * rng.choice([.05, 1]))
    if rng.random() < .3:
        x[rng.random(len(x)) < .6] = 0
        x = x + (x.sum() == 0)
        x /= x.sum()
    separate = selected and seed % 3 == 0
    y = A @ x
    groups = collections.defaultdict(list)
    for i, row in enumerate(rows):
        row["group"] = row["fragment"] + ("|" + row["precursor"] if separate else "")
        groups[row["group"]].append(i)
    groups = [g for g in groups.values() if y[g].sum() > 1e-6]
    if len(groups) < 2:
        return None
    for g in groups:
        y[g] *= 10 ** rng.uniform(0, 9) * (1 + rng.normal(0, noise, len(g)))
    index = [i for g in groups for i in g]
    data = [dict(rows[i], area=float(max(y[i], 0))) for i in index]
    return e, data, x


# A. Consistent data that the linear programme used to declare infeasible.
def test_consistent_data_are_not_rejected():
    e = GeneralizedMetaboliteCorrector(
        "C2N2H1O2", {"18O": {"purity": [0, 0, 1], "natural": True}}, derivative="C1H2",
        fragments={
            "F0": dict(formula="C2N1H1", derivative="C1", atoms=["C2", "C1", "N2", "H1"]),
            "F1": dict(formula="C2N2H1", derivative="C1",
                       atoms=["C1", "C2", "N2", "N1", "H1"])},
        conditional_fit="exact")
    areas = {"F0": [8.572580406820096, 0.31700152082557054, 356959877.43433046],
             "F1": [8.572580406820096, 0.31697045700879767, 356959877.43432975]}
    rows = [dict(fragment=f, precursor=f"M+{k}", product="M+0", area=v, group=f)
            for f, values in areas.items() for k, v in zip((0, 2, 4), values)]
    result = e.correct(rows, bounds=True)
    assert result["fit"] == "conditional exact"
    assert result["composition"]["rank"] == 3
    found = {q["quantity"]: q["fraction"] for q in result["quantities"]}
    for name, value in (("precursor/18O=0", 2.4132671e-08),
                        ("precursor/18O=1", 7.9118332e-10),
                        ("precursor/18O=2", 0.999999975076)):
        assert found[name] == pytest.approx(value, abs=1e-9)


# B. Exact data: recovery of identified quantities and coverage by the bounds.
@pytest.mark.parametrize("seeds", [range(450), range(1000, 1450)], ids=["original", "ill-conditioned"])
def test_exact_data_are_recovered(seeds):
    cases = 0
    for seed in seeds:
        simulated = simulate(seed, 0)
        if simulated is None:
            continue
        e, rows, x = simulated
        cases += 1
        result = e.correct(rows, bounds=True)
        truth = {name: float(c @ x) for name, c in e.quantities()}
        for q in result["quantities"]:
            if q["quantity"] not in truth:
                continue
            value = truth[q["quantity"]]
            if q["fraction"] is None:
                assert q["lower"] - 1e-6 <= value <= q["upper"] + 1e-6, (seed, q)
            else:
                assert q["fraction"] == pytest.approx(value, abs=1e-6), (seed, q)
    assert cases > 200


def test_ill_conditioned_exact_composition():
    """A small residual alone does not guarantee accurate composition."""
    e, rows, x = simulate(1212, 0)
    result = e.correct(rows, bounds=True)
    truth = dict((name, float(c @ x)) for name, c in e.quantities())
    q = next(q for q in result["quantities"]
             if q["quantity"] == "precursor/13C=0 marginal")
    assert q["lower"] - 1e-6 <= truth[q["quantity"]] <= q["upper"] + 1e-6


# C. Noisy data: no failure, and a fit as good as an independent optimiser.
def objective(x, A, y, groups):
    return np.concatenate([A[g] @ x / (A[g] @ x).sum() - y[g] for g in groups])


@pytest.mark.parametrize("noise", [.001, .01, .05])
def test_noisy_data_fit(noise):
    cases = 0
    for seed in range(120):
        simulated = simulate(seed, noise)
        if simulated is None:
            continue
        e, rows, x = simulated
        groups = collections.defaultdict(list)
        for i, row in enumerate(rows):
            groups[row["group"]].append(i)
        groups = [g for g in groups.values() if sum(rows[i]["area"] for i in g) > 0]
        if len(groups) < 2:
            continue
        cases += 1
        A = e.matrix(rows)
        y = np.array([row["area"] for row in rows])
        predicted = np.array([c["predicted"] for c in e.correct(rows)["channels"]])
        found = sum(((predicted[g] / predicted[g].sum() - y[g] / y[g].sum()) ** 2).sum()
                    for g in groups)
        for g in groups:
            y[g] /= y[g].sum()
        rng = np.random.default_rng(seed)
        best = np.inf
        for _ in range(3):
            start = rng.dirichlet(np.ones(A.shape[1]))
            s = least_squares(
                lambda z: np.r_[objective(z, A, y, groups), z.sum() - 1],
                start, bounds=(0, 1), ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=200)
            best = min(best, (objective(s.x / s.x.sum(), A, y, groups) ** 2).sum())
        assert found <= 1.01 * best + 1e-14, (seed, found, best)
    assert cases > 40


# Noisy designs for which the linear programme of the bounds used to stop with
# numerical difficulties.
@pytest.mark.parametrize("seed", [390, 576, 654])
def test_bounds_of_noisy_fits(seed):
    e, rows, _ = simulate(seed, .05)
    for q in e.correct(rows, bounds=True)["quantities"]:
        if q["fraction"] is None:
            assert -1e-6 <= q["lower"] <= q["upper"] + 1e-6 <= 1 + 2e-6


# D. Response matrices against a brute-force enumeration of the isotopes.
def enumerate_isotopes(parent, derivative, ids, partial, tracers, labelled, config):
    atoms = []
    def distribution(element, probabilities):
        masses = ISOTOPES[element]["mass"]
        return [(masses[i] - masses[0], round(masses[i] - masses[0]), p)
                for i, p in enumerate(probabilities) if p]
    for e, n in parent.items():
        for i in range(1, n + 1):
            if f"{e}{i}" in labelled:
                p = config[e]["purity"]
            elif e in config and not config[e]["natural"]:
                p = [1] + [0] * (len(ISOTOPES[e]["mass"]) - 1)
            else:
                p = ISOTOPES[e]["abundance"]
            atoms.append((f"{e}{i}" in ids, distribution(e, p)))
    for e, n in derivative.items():
        atoms += [(i < partial.get(e, 0), distribution(e, ISOTOPES[e]["abundance"]))
                  for i in range(n)]
    joint = {(0.0, 0, 0.0, 0): 1.0}
    for retained, isotopes in atoms:
        new = collections.defaultdict(float)
        for (fm, fn, lm, ln), p in joint.items():
            for mass, nominal, q in isotopes:
                key = ((round(fm + mass, 8), fn + nominal, lm, ln) if retained
                       else (fm, fn, round(lm + mass, 8), ln + nominal))
                new[key] += p * q
        joint = new
    return joint


@pytest.mark.parametrize("seed", range(24))
def test_matrix_against_enumeration(seed):
    high = seed % 2 == 1
    r, e, parent, derivative, config, kept = design(seed, high)

    def channel(spec, maximum):
        k = r.randint(0, maximum)
        if not high:
            return f"M+{k}"
        centre = spec["mz"] + (k * 1.003355 + r.choice([0, -.006, .0033])) / abs(spec["charge"])
        width = r.choice([.002, .02, .6]) / abs(spec["charge"])
        return f"{centre - width}:{centre + width}"

    rows = [dict(fragment=f, product=channel(d, 3),
                 precursor="all" if r.random() < .4 else channel(e.q, 4))
            for f, d in e.fragments.items() for _ in range(6)]
    A = np.array([e.matrix([row])[0] for row in rows])

    def selected(label, shift, nominal, spec):
        if label == "all":
            return True
        if label.startswith("M+"):
            return nominal == int(label[2:])
        low, up = map(float, label.split(":"))
        return low <= spec["mz"] + shift / abs(spec["charge"]) < up

    for j, state in enumerate(e.states):
        labelled = set()
        for count, (element, groups) in zip(state, e.blocks):
            candidates = [f"{element}{i + 1}" for i in range(parent[element])
                          if tuple(sorted(f for f in kept if f"{element}{i + 1}" in kept[f][0]))
                          == groups]
            labelled |= set(candidates[:count])

        @functools.lru_cache(None)
        def joint(f):
            return enumerate_isotopes(parent, derivative, *kept[f], config, labelled, config)

        for i, row in enumerate(rows):
            d = e.fragments[row["fragment"]]
            value = sum(p for (fm, fn, lm, ln), p in joint(row["fragment"]).items()
                        if selected(row["product"], fm, fn, d)
                        and selected(row["precursor"], fm + lm, fn + ln, e.q))
            assert A[i, j] == pytest.approx(value, abs=1e-9), (row, state)


# Noisy intact ion plus two fragments: rejected by the former "exact" default.
NOISY = {"": [13678.399889, 729355.120723, 178999.966323, 85087.867121],
         "F12": [728202.083528, 153743.983845, 112643.982931],
         "F23": [13709.118318, 838221.172454, 158060.387150]}
EXPECTED = [0.013942, 0.739528, 0.163854, 0.082676]


def write_noisy(folder, samples=("S1",), extra=""):
    (folder / "Method.dat").write_text(
        "name\tformula\tcharge\tfragment\tfragment_formula\tfragment_charge\tatoms"
        + ("\tconditional_fit" if extra else "") + "\n"
        + "".join(f"X\tC3\t1\t{row}" + (f"\t{extra}" if extra else "") + "\n"
                  for row in ("MS\t\t\t", "F12\tC2\t1\tC1,C2", "F23\tC2\t1\tC2,C3")))
    path = folder / "measurements.tsv"
    with path.open("w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t")
        out.writerow(["sample", "metabolite", "fragment", "isotopologue", "area"])
        for sample in samples:
            for fragment, areas in NOISY.items():
                out.writerows([sample, "X", fragment, i, a] for i, a in enumerate(areas))
    return path


def test_noisy_data_accepted_by_default(tmp_path):
    result = isocor.correct_file(write_noisy(tmp_path), tracers={"13C": {"natural": True}})
    sample = result["X"]["S1"]
    assert sample["fit"] == "conditional local least squares"
    assert sample["composition"]["rank"] == 8
    found = {q["quantity"]: q["fraction"] for q in sample["quantities"]}
    assert [found[f"precursor/13C={i}"] for i in range(4)] == pytest.approx(EXPECTED, abs=1e-5)


def test_noisy_data_rejected_when_exact_is_requested(tmp_path):
    path = write_noisy(tmp_path, extra="exact")
    with pytest.raises(ValueError, match="Inconsistent"):
        isocor.correct_file(path, tracers={"13C": {"natural": True}})


def test_noisy_batch_from_command_line(tmp_path, monkeypatch):
    path = write_noisy(tmp_path, samples=("S1", "S2", "S3"))
    out = tmp_path / "out.tsv"
    monkeypatch.setattr("sys.argv", ["isocorcli", str(path), "--natural", "13C", "-o", str(out)])
    start_cli()
    with out.open(newline="") as handle:
        assert {r["sample"] for r in csv.DictReader(handle, delimiter="\t")} == {"S1", "S2", "S3"}


def test_poor_fit_is_reported_on_the_command_line(tmp_path, monkeypatch, capsys):
    path = write_noisy(tmp_path)
    text = path.read_text().replace("728202.083528", "72820.2083528")
    path.write_text(text)
    out = tmp_path / "out.tsv"
    monkeypatch.setattr("sys.argv", ["isocorcli", str(path), "--natural", "13C", "-o", str(out)])
    start_cli()
    assert "X, S1 — approximate fit" in capsys.readouterr().err


def test_good_noisy_fit_is_not_reported(tmp_path, monkeypatch, capsys):
    path = write_noisy(tmp_path)
    out = tmp_path / "out.tsv"
    monkeypatch.setattr("sys.argv", ["isocorcli", str(path), "--natural", "13C", "-o", str(out)])
    start_cli()
    assert "approximate fit" not in capsys.readouterr().err


def test_uninformative_spectrum_does_not_matter():
    """A one-channel spectrum is 100 % whatever x: it must not change anything."""
    fragments = {"F12": dict(formula="C2", charge=1, atoms=["C1", "C2"]),
                 "F3": dict(formula="C1", charge=1, atoms=["C3"])}
    e = GeneralizedMetaboliteCorrector("C3", {"13C": {"natural": False}}, fragments=fragments)
    rows = [dict(fragment="F12", precursor="all", product=f"M+{i}", area=a)
            for i, a in enumerate([50, 30, 20])]
    alone = e.correct(rows, bounds=True)
    single = dict(fragment="F3", precursor="M+0", product="M+0", area=7)
    both = e.correct(rows + [single], bounds=True)
    assert both["set_aside"] == []
    for a, b in zip(alone["quantities"], both["quantities"]):
        if a["quantity"].startswith("precursor/"):
            assert b["fraction"] == pytest.approx(a["fraction"], abs=1e-9), a


# Noisy data for which the best fit would remove the whole signal of one
# spectrum. It used to end without any result.
@pytest.mark.parametrize("noise", [.01, .05])
def test_unexplained_spectrum_is_excluded_and_reported(noise):
    # Fixed ion, composition and perturbations: the distribution generated
    # by a NumPy random seed is not identical in all supported versions.
    e = GeneralizedMetaboliteCorrector(
        "C3N2H2S", {"13C": {"natural": False}, "34S": {"natural": False}},
        derivative="C", precursor={"charge": -1},
        fragments={"F0": dict(formula="C2NS", atoms=["C1", "C3", "N1", "S1"], charge=2)})
    rows = [dict(r, group="F0|" + r["precursor"]) for r in e.template(True)
            if r["precursor"] in ("M+2", "M+3", "M+4", "M+5")]
    rows = [r for r, keep in zip(rows, e.matrix(rows).any(axis=1)) if keep]
    x = np.zeros(len(e.states))
    x[e.states.index((0, 2, 0))] = .003665
    x[e.states.index((1, 2, 0))] = .996335
    # Perturb each measured transition by a prescribed relative amount.
    # All other transitions retain their theoretical intensities.
    shifts = {("M+2", "M+2"): 1.25, ("M+3", "M+2"): 1.70,
              ("M+3", "M+3"): -.60, ("M+4", "M+2"): -1.02,
              ("M+4", "M+3"): 1.45, ("M+5", "M+2"): .344,
              ("M+5", "M+3"): -.298}
    for r, area in zip(rows, e.matrix(rows) @ x):
        r["area"] = float(area * (1 + noise * shifts.get((r["precursor"], r["product"]), 0.)))
    result = e.correct(rows, bounds=True)
    assert result["internal_only"] == ["F0|M+2"] and result["set_aside"] == []
    truth = {name: float(c @ x) for name, c in e.quantities()}
    identified = [q for q in result["quantities"]
                  if q["fraction"] is not None and q["quantity"] in truth]
    assert identified
    for q in identified:
        assert q["fraction"] == pytest.approx(truth[q["quantity"]], abs=1e-6), q
    # This one-peak spectrum fits several precursors: none may be singled out.
    assert not [q for q in result["quantities"] if q["status"] == "within spectrum only"]
    assert "not quantifiable" in fit_warnings({"S1": result})[0]


def precursor_missed_by_ms(ms, extra=()):
    """C3 ion: intact-ion areas and an MS/MS spectrum of the M+2 precursor."""
    e = GeneralizedMetaboliteCorrector("C3", {"13C": {"natural": False}}, fragments={
        "MS": dict(formula="C3", charge=1),
        "F": dict(formula="C2", charge=1, atoms=["C1", "C2"])})
    rows = [dict(fragment="MS", group="MS", precursor="all", product=f"M+{i}", area=a)
            for i, a in enumerate(ms)]
    rows += [dict(fragment="F", group="F from M+2", precursor="M+2",
                  product=f"M+{i}", area=a) for i, a in ((1, 30), (2, 70), *extra)]
    return e, rows


def within(result):
    return {q["quantity"]: q["fraction"] for q in result["quantities"]
            if q["status"] == "within spectrum only"}


def test_spectrum_of_a_missed_precursor_gives_its_distribution():
    e, rows = precursor_missed_by_ms([50, 50, 0, 0])
    result = e.correct(rows)
    assert result["internal_only"] == ["F from M+2"] and result["set_aside"] == []
    assert result["fit"] == "conditional local least squares"
    assert within(result) == pytest.approx({"conditional/F/(1,) given (2,)": .3,
                                            "conditional/F/(2,) given (2,)": .7})
    found = {q["quantity"]: q["fraction"] for q in result["quantities"]}
    assert found["precursor/13C=0"] == pytest.approx(.5)
    assert found["precursor/13C=2"] == pytest.approx(0, abs=1e-9)
    assert max(abs(c["residual"]) for c in result["channels"]) < 1e-6
    e.conditional_fit = "exact"
    with pytest.raises(ValueError, match="Inconsistent"):
        e.correct(rows)


def test_spectrum_that_contradicts_itself_stays_set_aside():
    # The same channel measured twice, with incompatible areas.
    e, rows = precursor_missed_by_ms([50, 50, 0, 0], extra=((1, 90),))
    result = e.correct(rows)
    assert result["set_aside"] == ["F from M+2"] and result["internal_only"] == []
    assert not within(result)
    assert "set aside" in fit_warnings({"S1": result})[0]


def test_nothing_changes_when_the_spectra_agree():
    e, rows = precursor_missed_by_ms([40, 40, 20, 0])
    result = e.correct(rows)
    assert result["internal_only"] == [] and result["set_aside"] == []
    assert result["fit"] == "conditional exact"


def test_solver_iteration_limits_are_not_fatal(monkeypatch):
    def exhausted(*args, **kwargs):
        raise RuntimeError("Maximum number of iterations reached.")

    e, rows, x = simulate(24, 0)
    expected = e.correct(rows)
    monkeypatch.setattr("isocor.numerics.least_squares.nnls", exhausted)
    result = e.correct(rows)
    for a, b in zip(expected["quantities"], result["quantities"]):
        if a["fraction"] is not None:
            assert b["fraction"] == pytest.approx(a["fraction"], abs=1e-6), a


def test_independently_scaled_spectra_keep_all_possible_precursors(monkeypatch):
    """An exact minimizer on a boundary must not exclude measured spectra."""
    from isocor.numerics import composition_fitting as gc

    original = gc._best_composition

    def boundary(blocks, observed, n):
        x, accepted = original(blocks, observed, n)
        x = x.copy()
        absent = ~np.vstack(blocks).any(axis=0)
        x[absent] = 0
        return x / x.sum(), accepted

    monkeypatch.setattr(gc, "_best_composition", boundary)

    e = GeneralizedMetaboliteCorrector(
        "C2N",
        {"13C": {"natural": False}, "15N": {"natural": False}},
        fragments={
            "F": dict(formula="C2", atoms=["C1", "C2"], charge=1)
        }
    )

    rows = [
        dict(fragment="F", precursor=f"M+{q}", product=f"M+{k}",
             area=a, group=str(q))
        for q, k, a in [
            (0, 0, 1),
            (1, 0, 2),
            (1, 1, 8),
            (2, 1, 10),
            (2, 2, 7),
            (3, 2, 1)
        ]
    ]

    result = e.correct(rows, bounds=True)

    assert result["fit_status"] == "exact"
    assert result["set_aside"] == result["internal_only"] == []

    assert all(
        c["predicted"] == pytest.approx(c["area"], abs=1e-9)
        for c in result["channels"]
    )

    q = {r["quantity"]: r for r in result["quantities"]}

    for name in (
        "conditional/F/(0, 0) given (0, 0)",
        "conditional/F/(2, 0) given (2, 1)"
    ):
        assert q[name]["status"] == "if precursor present"
        assert q[name]["fraction"] == pytest.approx(1.0)

    # Independent one-channel spectra still determine no abundance.
    for name in ("precursor/M+0", "precursor/M+3"):
        assert q[name]["fraction"] is None
        assert q[name]["lower"] == pytest.approx(0.0, abs=1e-8)
        assert q[name]["upper"] == pytest.approx(1.0, abs=1e-8)


@pytest.mark.parametrize("possible", [True, False])
def test_missing_signal_feasibility_with_overlapping_states(
    monkeypatch, possible
):
    """Recover a possible signal, but never invent an absent state."""
    from isocor.numerics import composition_fitting as gc

    x = np.array([.5, .5, 0.])

    A = (
        np.array([[1., 0., .5], [0., 1., .5], [0., 0., 1.]])
        if possible else
        np.array([[1., 1., 0.], [0., 0., 1.], [0., 0., 1.]])
    )

    groups = {"MS": [0, 1], "fragment": [2]}
    y = A @ x
    y[2] = 1.

    monkeypatch.setattr(
        gc, "_best_composition",
        lambda *args: (x.copy(), True)
    )

    fitted, _, _ = gc.fit_groups(A, y, groups)

    assert fitted.sum() == pytest.approx(1.)

    np.testing.assert_allclose(
        (A[:2] @ fitted) / (A[:2] @ fitted).sum(),
        y[:2],
        atol=1e-12
    )

    if possible:
        assert A[2] @ fitted > 0.
    else:
        assert A[2] @ fitted == 0.
