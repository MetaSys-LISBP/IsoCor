"""Plan measurements on a common set of tracer positions before acquiring data."""
from collections import defaultdict
from decimal import Decimal
from copy import copy
from pathlib import Path
import json
import numpy as np

from isocor.file_io import export_design
from isocor.acquisition.correction_method import definition
from isocor.correctors import MetaboliteCorrectorFactory
from isocor.base import require, positive
from isocor.numerics.identifiability import space
from isocor.acquisition.resolution import response
from isocor.acquisition.measurements import targets, template_channels, channel
from isocor.numerics.resources import check_template

GOALS = {"joint": "Joint precursor fractions", "nominal": "Nominal precursor fractions",
         "enrichment": "Mean precursor enrichments", "marginal": "Per-tracer distributions",
         "fragment": "Joint fragment fractions", "conditional": "Product fractions given precursor"}


def _model(ion, fragments, tracers, isotopes):
    """Build a common labeling-state basis for all proposed acquisitions."""
    # Keep every candidate fragment in the basis to compare acquisitions with
    # different atom maps. Report only quantities of the measured fragments.
    require(ion.get("name") and ion["name"].strip()==ion["name"] and tracers, "Specify the metabolite and tracers.")
    rows = [dict(ion)]
    for f in fragments:
        require(f.get("fragment") and "/" not in f["fragment"] and f["fragment"].lower() != "ms",
                "Give each fragment a unique name without /, other than MS.")
        rows.append(dict(rows[0], **f))
    cfg = definition(rows, tracers)
    cfg.update(isotopes=isotopes)
    return MetaboliteCorrectorFactory(**cfg)


def _stage(base, spec):
    """Validate an analyser specification and merge it with the ion properties."""
    require(set(spec) <= {"model", "reference", "resolution"}, "Unknown analyser setting.")
    if spec:
        positive(spec.get("resolution", 0))
        positive(spec.get("reference", 200))
        require(spec.get("model", "constant") in ("constant", "orbitrap", "ft-icr"),
                "Check the resolution model.")
    return dict(base, **spec)


def _interferences(m, f, label):
    """List single natural substitutions in the light background of one stage.

    This annotation is deliberately limited to one substitution. The response
    matrix includes simultaneous substitutions and tracer impurities as well.
    """
    if label == "all":
        return ""
    a,b = (m.parent,m.deriv) if f is None else m.parts[f]
    spec = m.q if f is None else m.fragments[f]
    hits = []
    for e in a+b:
        for i, shift in enumerate(m.mass[e]):
            if shift and (a[e]*m.base[e][i]+b[e]*m.nat[e][i]) and response(
                    label,shift/m.mass_scale,m.nominal_mass[e][i],spec):
                hits.append(str(round(float(m.db[e]["mass"][i])))+e)
    return ", ".join(hits)


def _channels(base, ion, fragments, candidate, index):
    """Generate the same grouped targets and integration regions as routine correction."""
    mode = candidate["mode"]
    require(mode in ("MS", "all", "selected"), "Choose MS, all or selected.")
    f = candidate.get("fragment") or "MS"
    require(f in base.fragments and (f == "MS") == (mode == "MS"), "Check the candidate fragment.")
    q = candidate.get("precursor", {})
    windows = candidate.get("windows", [])
    separate = candidate.get("separate", False)
    require(type(separate) is bool, "Use a Boolean for separate.")
    require(mode == "selected" or not (q or windows or separate), "Q1 settings require selected MS/MS.")
    require(not (windows and q), "Use either explicit Q1 limits or a Q1 resolution.")
    m = copy(base)
    m.fragments = base.fragments.copy()
    m.q = _stage(base.q, q)
    d = m.fragments[f] = _stage(base.fragments[f], candidate.get("product", {}))
    product = ion if f == "MS" else next(r for r in fragments if r["fragment"] == f)
    peaks = targets(m, f, product.get("inchi" if f == "MS" else "fragment_inchi", ""))
    parents = targets(m, None, ion.get("inchi", ""))
    qs = [{}]
    if windows:
        qs = []
        for lo, hi in windows:
            require(0 < float(lo) < float(hi) < np.inf, "Enter increasing positive Q1 limits.")
            qs.append(dict(precursor_mz_min=str(float(lo)), precursor_mz_max=str(float(hi))))
        require(len(set(tuple(r.values()) for r in qs)) == len(qs), "Repeated isolation window.")
    elif mode == "selected":
        qs = list(template_channels(parents, m.q, "precursor_"))
    products = list(template_channels(peaks, d, ""))
    check_template(len(qs)*len(products))
    rows, blank = [], []
    for j, parent in enumerate(qs, 1):
        pre = channel(parent, "precursor_", parents, m.q, 5)
        for p in products:
            group = f"A{index}" + (f".Q{j}" if separate else "")
            rows.append(dict(fragment=f, precursor=pre, product=channel(p, "", peaks, d, 5),
                             group=group, dataset=f"A{index}"))
            blank.append(dict(sample="", metabolite=ion["name"], fragment="" if f == "MS" else f,
                              group=group, **parent, **p, area=""))
    ok = m._template_response(rows)
    keep = [i for i, v in enumerate(ok) if v]
    require(keep, "No supported measurements. Check the isolation window.")
    if windows:
        require(len({rows[i]["precursor"] for i in keep}) == len(windows),
                "A Q1 window transmits no modeled signal.")
    notes = {}
    for i in keep:
        for tag,part in (("precursor",None),("product",f)):
            label = rows[i][tag]
            if (part,label) not in notes:
                notes[part,label] = _interferences(m,part,label)
            rows[i]["natural_"+tag] = notes[part,label]
    return m, [rows[i] for i in keep], [blank[i] for i in keep]


def _objectives(m, goals, x):
    """For a ratio use numerator minus simulated ratio times denominator."""
    weights = {}
    for key, c in m.quantities():
        prefix, suffix = key.rsplit("/", 1)
        if key.startswith("precursor/"):
            category = ("enrichment" if "/enrichment/" in key else "nominal" if suffix.startswith("M+")
                        else "marginal" if suffix.endswith(" marginal") else "joint")
        elif key.startswith("fragment/") and "=" in suffix and not suffix.endswith(" marginal"):
            category = "fragment"
        else:
            category = None
        if key in goals or category in goals:
            weights[key] = (c, float(c @ x))
    if "conditional" in goals or any(k.startswith("conditional/") for k in goals):
        for key, ratio, c, den in m._conditionals(x):
            if key in goals or "conditional" in goals:
                weights[key] = (c, float(ratio))
    require(weights and set(goals) <= set(GOALS) | set(weights), "Check the requested quantities and fragments.")
    return weights


def _basis(matrix, groups, x):
    # Only proportions within each independently scaled group are observed.
    # A missing channel contributes no constraint, including during reduction.
    """Find identifiable directions after eliminating the independent intensity scales."""
    H = [np.ones(len(x))]
    for indices in groups.values():
        a = matrix[indices]
        a = a / a.max()
        y = a @ x
        H.append(a - np.outer(y / positive(y.sum()), a.sum(axis=0)))
    return space(np.vstack(H))[0]


def _measured_objectives(objectives, fragments):
    """Match the quantities reported by correction of the measured ions."""
    return {key: value for key, value in objectives.items()
            if key.startswith("precursor/") or key.split("/", 2)[1] in fragments}


def _identified(A, rows, scenarios, ids):
    """Determine which requested quantities are identifiable for each simulated population."""
    groups = defaultdict(list)
    for i in ids:
        groups[rows[i]["group"]].append(i)
    fragments = {rows[i]["fragment"] for i in ids}
    for x, objectives in scenarios:
        b = _basis(A, groups, x)
        objectives = _measured_objectives(objectives, fragments)
        yield {key for key, (c, _) in objectives.items()
               if np.linalg.norm(c - b.T @ (b @ c)) < 1e-8 * max(1, np.linalg.norm(c))}


def _analyse(model, label, rows, A, scenarios, repeats, cv, seed, reduce, bounds):
    """Assess information content, optional channel reduction and sensitivity to area errors."""
    ids = list(range(len(rows)))
    fragments = {r["fragment"] for r in rows}
    scenarios = [(x, _measured_objectives(o, fragments)) for x, o in scenarios]
    found = list(_identified(A, rows, scenarios, ids))
    common = set.intersection(*found)
    kept = ids.copy()
    if reduce and common:
        # Backward elimination is order dependent. Preserve every requested
        # quantity identified throughout the simulated populations.
        for i in reversed(ids):
            trial = [j for j in kept if j != i]
            if trial and all(common <= s for s in _identified(A, rows, scenarios, trial)):
                kept = trial
    # All simulations have exactly these rows in the same order. Only
    # their areas vary. Reuse the assembled matrix for the production fit.
    fit = copy(model)
    fit.matrix = lambda records: A
    rng = np.random.default_rng(seed)
    sigma = np.sqrt(np.log1p(cv**2))
    details = []
    failed = 0
    for scenario, ((x, objectives), known) in enumerate(zip(scenarios, found), 1):
        y = A @ x
        samples = defaultdict(list)
        intervals = {}
        def correct(values, limits):
            return fit.correct([dict(r, area=float(v)) for r, v in zip(rows, values)], bounds=limits)
        if bounds:
            intervals = {r["quantity"]: r for r in correct(y, True)["quantities"]}
        for _ in range(repeats):
            # Independent, positive area errors with unit mean and specified CV.
            try:
                result = correct(y * rng.lognormal(-sigma**2 / 2, sigma, len(y)), False)
            except (ValueError, RuntimeError, np.linalg.LinAlgError):
                failed += 1
                continue
            if result["fit_status"] == "partial":
                failed += 1
                continue
            for r in result["quantities"]:
                if r["fraction"] is not None and r["quantity"] in known:
                    samples[r["quantity"]].append(r["fraction"])
        for key, (_, truth) in objectives.items():
            values = samples[key]
            interval = intervals.get(key, {})
            details.append(dict(pattern=scenario, quantity=key, determined=key in known,
                                theoretical=truth, lower=interval.get("lower"), upper=interval.get("upper"),
                                estimates=len(values), mean=float(np.mean(values)) if values else None,
                                sd=float(np.std(values, ddof=1)) if len(values)>1 else None,
                                rmse=float(np.sqrt(np.mean((np.array(values)-truth)**2))) if values else None))
    return dict(name=label, channels=len(rows), identified=len(common), total=len(scenarios[0][1]),
                quantities=sorted(common), details=details, failed=failed,
                retained=[i+1 for i in kept], rows=rows)


def design_method(ion, tracers, candidates, fragments=(), goals=("joint",), combinations=(),
                  isotopes=None, repeats=0, cv=0.05, seed=42, reduce=False, bounds=False,
                  suggest=False, budget=None, output=None):
    """Compare candidate acquisitions under three simulated labeling patterns.

    Candidate modes are MS, all and selected. Combinations use one-based
    candidate numbers. A new output folder holds an offline report and templates.
    """
    require(isinstance(tracers,dict) and tracers, "Select a tracer.")
    require(candidates and goals and isinstance(repeats, int) and 0 <= repeats <= 10000
            and 0 <= cv <= 10 and (budget is None or isinstance(budget, int) and budget > 0),
            "Check candidates, goals, number of simulations, CV and channel budget.")
    tracers = {k:dict({"natural":False},**v) for k,v in tracers.items()}
    require(set(ion) <= {"name","charge","formula","derivative_formula","inchi","mz","molecule_id"}
            and all(set(f) <= {"fragment","fragment_charge","fragment_formula","fragment_mz",
                "fragment_inchi","atoms","fragment_derivative"} for f in fragments),
            "Use read_ion to import a method. Place analyser settings in candidates.")
    require(all(not any(c in str(v) for c in "\r\n\t") for d in [ion,*fragments] for v in d.values()),
            "Remove tabs and line breaks from ion fields.")
    if isotopes is None:
        from isocor.file_io import read, isotope_table
        isotopes = isotope_table(read(Path(__file__).parents[1]/"data"/"Isotopes.dat",","))
    # JSON plans can preserve decimal masses as text; older numeric plans
    # remain readable without changing the user-facing interface.
    isotopes = {e: dict(mass=[Decimal(m) if isinstance(m, str) else m for m in d["mass"]],
                        abundance=list(d["abundance"])) for e, d in isotopes.items()}
    base = _model(ion, fragments, tracers, isotopes)
    for element,t in base.tr.items():
        tracers[t].setdefault("purity",list(base.pure[element]))
    rng = np.random.default_rng(seed)
    populations = [base.example_composition(), rng.dirichlet(np.ones(len(base.states))),
                   rng.dirichlet(np.full(len(base.states), 2.0))]
    scenarios = [(x, _objectives(base, goals, x)) for x in populations]
    require(all(set(s[1]) == set(scenarios[0][1]) for s in scenarios),
            "A conditional precursor is too rare in a simulated population.")
    blocks, results, scans, additions = [], [], [], []
    for i, candidate in enumerate(candidates, 1):
        require(set(candidate) <= {"mode","fragment","product","precursor","windows","separate",
                                   "scan","stage","name","omit"}, "Unknown acquisition option.")
        m, rows, blank = _channels(base, ion, fragments, candidate, i)
        A = m.matrix(rows)
        # Test omitted channels on the same within-spectrum scale. Adding an
        # independent spectrum instead would lose its relative intensity.
        omitted = candidate.get("omit", [])
        if omitted:
            require(not candidate.get("scan"), "Resolve the scan first. Channel numbers can change.")
            require(all(type(j) is int and 1 <= j <= len(rows) for j in omitted),
                    "Check omitted channel numbers against the full measurement list.")
            ids = [j for j in range(len(rows)) if j+1 not in omitted]
            require(ids,"Keep at least one channel.")
            if suggest and (budget is None or len(ids)+1 <= budget):
                before = set.intersection(*_identified(A,rows,scenarios,ids))
                for j in sorted(set(omitted)):
                    gain = set.intersection(*_identified(A,rows,scenarios,ids+[j-1])) - before
                    if gain:
                        additions.append(dict(candidate=i,full_row=j,measurement=blank[j-1],gained=sorted(gain)))
            rows, A, blank = [rows[j] for j in ids], A[ids], [blank[j] for j in ids]
        blocks.append((rows, A, blank))
        default = {"MS":"MS", "all":"MS/MS · all precursors", "selected":"MS/MS · selected precursors"}
        label = f"A{i} · " + (candidate.get("name") or default[candidate["mode"]])
        results.append(_analyse(base, label, rows, A, scenarios, repeats, cv, seed, reduce, bounds))
        for power in candidate.get("scan", []):
            stage = candidate.get("stage", "product")
            require(stage in ("product","precursor"), "Choose product or precursor for the scan.")
            changed = dict(candidate)
            changed[stage] = dict(candidate.get(stage, {}), resolution=positive(power))
            model, rr, bb = _channels(base, ion, fragments, changed, i)
            run = _analyse(base, label, rr, model.matrix(rr), scenarios, 0, cv, seed, False, False)
            scans.append(dict(candidate=i, stage=stage, resolution=power, channels=len(rr),
                              identified=run["identified"], quantities=run["quantities"], measurements=bb))
    pairs = [tuple(c) for c in combinations]
    if suggest:
        pairs.extend((i, j) for i in range(1,len(blocks)+1) for j in range(i+1,len(blocks)+1))
    seen = set()
    for pair in pairs:
        require(len(pair)>1 and len(set(pair))==len(pair) and
                all(isinstance(i,int) and 1<=i<=len(blocks) for i in pair), "Invalid combination.")
        if tuple(sorted(pair)) in seen:
            continue
        seen.add(tuple(sorted(pair)))
        rows = [r for i in pair for r in blocks[i-1][0]]
        require(len(rows)*len(base.states)<=5000000, "Too many combined measurements.")
        A = np.vstack([blocks[i-1][1] for i in pair])
        label = " + ".join(f"A{i}" for i in pair)
        results.append(_analyse(base, label, rows, A, scenarios, repeats, cv, seed, reduce, bounds))
    blanks = [b[2] for b in blocks]
    notes = [[(r["natural_precursor"], r["natural_product"]) for r in b[0]] for b in blocks]
    for r in results:
        r["within_budget"] = budget is None or len(r["retained"]) <= budget
        r["references"] = []
        counts = defaultdict(int)
        for row in r.pop("rows"):
            key = row["dataset"]
            counts[key] += 1
            r["references"].append([key, counts[key]])
    suggestions = []
    if suggest:
        for i, initial in enumerate(results[:len(blocks)], 1):
            for r in results[len(blocks):]:
                if r["within_budget"] and f"A{i}" in r["name"].split(" + "):
                    gain = sorted(set(r["quantities"])-set(initial["quantities"]))
                    if gain:
                        suggestions.append(dict(start=i, combination=r["name"], gained=gain))
    plan = dict(ion=ion, tracers=tracers, candidates=candidates, fragments=fragments, goals=goals,
                combinations=combinations,
                isotopes={e: dict(mass=[str(m) if isinstance(m, Decimal) else m for m in d["mass"]],
                                   abundance=d["abundance"]) for e, d in isotopes.items()},
                repeats=repeats, cv=cv, seed=seed,
                reduce=reduce, bounds=bounds, suggest=suggest, budget=budget)
    report = dict(plan=plan, additions=additions, background=notes, results=results, measurements=blanks, scans=scans, suggestions=suggestions)
    if output:
        export_design(report, output)
    return report


def main():
    """Evaluate the same JSON plan exported by the desktop application."""
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan",type=Path)
    parser.add_argument("-o","--output",required=True)
    args = parser.parse_args()
    try:
        plan = json.loads(args.plan.read_text(encoding="utf-8-sig"))
        design_method(**plan,output=args.output)
    except (OSError,ValueError,TypeError,KeyError) as error:
        parser.error(str(error))
