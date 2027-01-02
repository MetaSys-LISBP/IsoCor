"""In-memory correction of samples and combinations of independent acquisitions."""

from collections import defaultdict, OrderedDict
from copy import copy
from dataclasses import dataclass, replace
import numpy as np

from isocor.correctors.generalized import GeneralizedMetaboliteCorrector
from isocor.correctors.composition import CompositionCorrector
from isocor._progress import checkpoint
from isocor.base import require, composition
from isocor.numerics.composition_fitting import require_some_corrected
from isocor.acquisition.correction_method import METHOD, definition, annotations, field
from isocor.acquisition.measurements import COLUMNS, targets, channel, template_channels
from isocor.correctors import MetaboliteCorrectorFactory
from isocor.correctors.generalized_matrix import MatrixCache
from isocor.numerics.resources import check_matrix, check_template
from isocor.diagnostics import user_error


@dataclass(frozen=True)
class PreparedIon:
    """Sample-independent response model and peak assignments."""
    model: GeneralizedMetaboliteCorrector
    inchis: dict
    peaks: dict
    molecule_id: str
    groups: dict


@dataclass(frozen=True)
class PreparedAcquisition:
    """One sample's channels and the ion that generated them."""
    name: str
    sample: str
    derivative: str
    ion: PreparedIon
    channels: list
    dataset: str = ""


def tracer_options(tracers):
    """Normalize tracer selection for a correction run without changing its order."""
    settings = tracers or {"13C": {"natural": False}}
    return settings if isinstance(settings, dict) else {t: {"natural": False} for t in settings}


def _process_records(measurements, method_records, *, tracers=None, product=None,
                     precursor=None, selected=False, isotopes=None, derivatives=None,
                     bounds=False, assess=False, ppm=5, conditional_fit=None,
                     collect=False, example_areas=False):
    """Prepare and correct in-memory method and measurement records.

    Return the scientific results and the information needed for optional
    serialization. Collection mode retains the uncorrected channel operators
    for joint fitting. No file paths or filesystem operations enter this routine.
    """
    has_measurements = measurements is not None
    tracer_settings = tracer_options(tracers)
    derivatives = derivatives or {}
    collected = []
    methods = defaultdict(list)
    for no, r in enumerate(method_records, 2):
        name = r.get("name") or r.get("metabolite")
        require(name, f"Missing name in Method.dat line {no}")
        methods[name].append(r)
    require(methods, "Empty Method.dat")
    todo = defaultdict(list)
    if has_measurements:
        for no, r in enumerate(measurements, 2):
            require(r.get("metabolite") in methods, f"Unknown metabolite on line {no}: {r.get('metabolite')!r}. Check that the name matches an entry in Method.dat.")
            require(
                r.get("sample") and (assess or "area" in r),
                f"Missing sample or area column on line {no}",
            )
            todo[r["metabolite"], r.get("derivative", ""), r["sample"]].append(r)
        require(todo, "Empty measurements")
    else:
        for name, rows in methods.items():
            todo[name, field(rows, "derivative"), ""] = []
    templates = []
    results = {}
    flat = []
    details = []
    qc_records = []
    # The ion definition does not depend on sample identity or peak areas.
    # Cache its model and theoretical targets, but still identify the actual
    # channels (including any per-measurement resolution) for every sample.
    # All models in this run share one bounded matrix cache.
    models = OrderedDict()
    matrix_cache = MatrixCache()
    for index, ((name, derivative, sample), data) in enumerate(todo.items()):
        checkpoint("Preparing" if collect else "", index, len(todo))
        try:
            model_key = name, derivative
            if model_key in models:
                models.move_to_end(model_key)
                prepared = models[model_key]
                e, inchis, peaks = prepared.model, prepared.inchis, prepared.peaks
            else:
                rows = [dict(r) for r in methods[name]]
                elements = composition(field(rows, "formula"))
                ts = {
                    t: opts
                    for t, opts in tracer_settings.items()
                    if t.lstrip("0123456789") in elements
                }
                require(ts, "None of the selected tracer elements is present")
                for r in rows:
                    for key in ("resolution", "model", "reference"):
                        if r.get("precursor_" + key):
                            r[key] = r["precursor_" + key]
                cfg = definition(rows, ts)
                cfg.update(isotopes=isotopes)
                if conditional_fit is not None:
                    cfg["conditional_fit"] = conditional_fit
                if derivative:
                    derivs = derivatives
                    require(derivative in derivs, "Unknown derivative " + derivative)
                    require(
                        not cfg["derivative"] or cfg["derivative"] == derivs[derivative],
                        "Conflicting derivative",
                    )
                    cfg["derivative"] = derivs[derivative]

                # Explicit analyser settings in the method describe this ion.
                # Run-level defaults are applied only in their absence.
                def settings(d, default):
                    """Combine acquisition settings with ion-specific definitions and supplied defaults."""
                    if not d.get("resolution"):
                        d.update(default or {})

                if "fragments" in cfg:
                    settings(cfg["precursor"], precursor)
                    for f, d in cfg["fragments"].items():
                        if f == "MS":
                            d.update(derivative=cfg["derivative"])
                        settings(d, product)
                else:
                    settings(cfg["precursor"], product)
                e = MetaboliteCorrectorFactory(**cfg)
                inchis = {None: field(rows, "inchi")}
                inchis.update(
                    {
                        r["fragment"]: r.get("fragment_inchi", "")
                        for r in rows
                        if r.get("fragment") and r["fragment"] != "MS"
                    }
                )
                inchis["MS"] = inchis[None]
                peaks = {f: targets(e, f, inchis[f]) for f in [None] + list(e.fragments)}
                e._matrix_cache = matrix_cache
                prepared = PreparedIon(e, inchis, peaks, field(rows, "molecule_id"),
                                       {f: OrderedDict() for f in peaks})
                models[model_key] = prepared
                if len(models) > 128:
                    models.popitem(last=False)
            details.append(
                dict(
                    metabolite=name,
                    sample=sample,
                    ions={str(k or "precursor"): v for k, v in peaks.items()},
                )
            )
            if not has_measurements:
                data = []
                for f, d in e.fragments.items():
                    q = (
                        list(template_channels(peaks[None], e.q, "precursor_"))
                        if selected and f != "MS"
                        else [{}]
                    )
                    products = list(template_channels(peaks[f], d, ""))
                    check_template(len(data) + len(q) * len(products))
                    for parent in q:
                        checkpoint()
                        for ion in products:
                            data.append(
                                dict(
                                    sample="",
                                    metabolite=name,
                                    derivative=derivative,
                                    fragment="" if f == "MS" else f,
                                    **parent,
                                    **ion,
                                    area="",
                                )
                            )
            # Validate the physical channels before fitting, and prevent
            # accidental counting of the same integrated peak twice.
            channels = []
            seen = set()
            for r in data:
                try:
                    f = r.get("fragment") or "MS"
                    require(f in e.fragments, "Unknown fragment " + f)
                    q = channel(r, "precursor_", peaks[None], e.q, ppm, prepared.groups[None])
                    require(
                        f != "MS" or q == "all",
                        "Specify a fragment for precursor selection",
                    )
                    p = channel(r, "", peaks[f], e.fragments[f], ppm, prepared.groups[f])
                    key = (f, q, p, r.get("group", ""))
                    require(
                        key not in seen,
                        "Duplicate channel. Check resolution or sample names.",
                    )
                    seen.add(key)
                    channels.append(
                        dict(
                            fragment=f,
                            precursor=q,
                            product=p,
                            area=r.get("area", ""),
                            group=r.get("group", ""),
                            response=r.get("response", ""),
                        )
                    )
                except (ValueError, TypeError, KeyError) as err:
                    if not has_measurements or assess:
                        raise
                    channels.append(dict(fragment=r.get("fragment") or "MS",
                        precursor=r.get("precursor_mz") or r.get("precursor_isotopologue") or "all",
                        product=r.get("mz") or r.get("isotopologue") or "unknown",
                        group=r.get("group", ""), area=r.get("area", ""),
                        measurement_error=str(err)))
            if not has_measurements:
                if example_areas:
                    predicted = e._template_response(channels,e.example_composition())
                    # One common illustrative scale, preserving ratios across
                    # precursor selections within each fragment.
                    templates.extend(dict(r, area=float(v * 100000))
                                     for r, v in zip(data, predicted))
                else:
                    measurable = e._template_response(channels)
                    templates.extend(r for r, ok in zip(data,measurable) if ok)
                continue
            if collect:
                # A joint fit needs the original channels, including constraints
                # that would be lost by exporting individual corrected values.
                collected.append(PreparedAcquisition(name, sample, derivative, prepared, channels))
                continue
            if assess:
                from isocor.numerics.identifiability import space

                result = space(e.matrix(channels))[1]
            else:
                result = e.correct_or_report(channels, bounds=bounds)
                qc_records.append(dict(metabolite=name, derivative=derivative, sample=sample, **result))
                labels = annotations(e, inchis)
                for item in result["quantities"]:
                    item.update(labels.get(item["quantity"], {}))
                    flat.append(
                        dict(
                            sample=sample,
                            metabolite=name,
                            derivative=derivative,
                            fit_status=result["fit_status"],
                            fit_error=result.get("error", ""),
                            excluded_spectra="; ".join(result.get("set_aside", []) + result.get("internal_only", [])),
                            **item,
                        )
                    )
            results.setdefault(
                name if not derivative else f"{name} [{derivative}]", {}
            )[sample] = result
        except (ValueError, TypeError, KeyError, MemoryError) as err:
            raise ValueError(f"{name} {sample} — {user_error(err)}") from err
    failed = [
        (name, sample, fit["error"])
        for name, samples in results.items()
        for sample, fit in samples.items()
        if fit.get("fit") == "not corrected"
    ]
    if failed and len(failed) == sum(map(len, results.values())):
        name, sample, error = failed[0]
        raise ValueError(f"{name} {sample} — {error}")
    return dict(result=results if has_measurements else templates, flat=flat,
                details=details, qc_records=qc_records, failed=failed,
                collected=collected, tracers=tracer_settings)


def _normalize_records(rows, allowed):
    """Convert table-like mappings to the same representation as tabulated input."""
    result = []
    for no, row in enumerate(rows, 2):
        require(not (set(row) - allowed), f"Unrecognized columns on line {no}")
        result.append({k: "" if v is None else str(v).strip() for k, v in row.items()})
    return result


def correct_records(measurements, method, *, isotopes=None, derivatives=None,
                    tracers=None, product=None, precursor=None, selected=False,
                    bounds=False, assess=False, ppm=5, conditional_fit=None):
    """Correct in-memory measurements or generate their theoretical channels.

    Args:
        measurements: Iterable of mappings with the measurement column names,
            or None to generate the theoretical list of peaks.
        method: Iterable of mappings with Method.dat column names.
        isotopes: Isotope database mapping (defaults to the standard isotope data).
        derivatives: Mapping of derivative names to elemental formulas.
        tracers: Mapping of isotope names to purity and natural flags, or an
            iterable of isotope names.
        product, precursor: Default analyser settings. Ion-specific settings
            in the method take precedence.
        selected: Generate selected-precursor transitions in a template.
        bounds: Calculate feasible ranges for unresolved quantities.
        assess: Describe the calibrated matrix rather than fit peak areas.
        ppm: Positive tolerance for matching observed and calculated m/z.
        conditional_fit: Fit policy for independent spectra (exact or
            least_squares), overriding the method's setting when supplied.

    Returns:
        The same dictionary or list as correct_file() or measurements_template().
        No files are read or written.
    """
    return _process_records(
        None if measurements is None else _normalize_records(measurements, COLUMNS),
        _normalize_records(method, METHOD), isotopes=isotopes,
        derivatives=derivatives, tracers=tracers, product=product,
        precursor=precursor, selected=selected, bounds=bounds, assess=assess,
        ppm=ppm, conditional_fit=conditional_fit)["result"]


class _Joint(CompositionCorrector):
    """Use one state space with a separate physical response operator per ion."""

    def __init__(self, blocks, fit):
        first = blocks[0].ion.model
        self.parent, self.tr, self.delta = first.parent, first.tr, first.delta
        self.mass_scale = first.mass_scale
        self.nominal_delta = first.nominal_delta
        self.db, self.nat = first.db, first.nat
        self.fragments, self.parts, self.kept = {}, {}, {}
        self.conditional_fit = fit
        self.models = {}
        self.inchis = {None: blocks[0].ion.inchis[None]}
        identities = {b.ion.molecule_id for b in blocks}
        for block in blocks:
            e, inchis = block.ion.model, block.ion.inchis
            derivative, identity, key = block.derivative, block.ion.molecule_id, block.dataset
            require(e.db == self.db, "Use the same isotope table for all acquisitions.")
            require(
                e.tr == self.tr
                and all(e.parent[t] == first.parent[t] for t in self.tr),
                "Incompatible labelable atoms. Check formulas and derivative moieties.",
            )
            # A change in the ion form requires explicit confirmation of the
            # common molecular backbone. IDs C1, C2, ... refer to that backbone.
            if (
                e.parent != first.parent
                or e.deriv != first.deriv
                or e.q.get("charge") != first.q.get("charge")
                or inchis[None] != self.inchis[None]
                or derivative != blocks[0].derivative
            ):
                require(
                    identity and len(identities) == 1,
                    "Different ion forms. Supply the same molecule_id in each method "
                    "and use consistent tracer atom numbering.",
                )
            require(
                len(identities) == 1, "Conflicting molecule_id values in the methods."
            )
            self.models[key] = copy(e)
            for f, spec in e.fragments.items():
                if f == "MS":
                    continue
                tag = key + "/" + f
                # A formula alone defines an unambiguous map only if every
                # tracer element is either fully retained or entirely lost.
                require(
                    "atoms" in spec
                    or all(e.parts[f][0][t] in (0, e.parent[t]) for t in self.tr),
                    f"Provide retained atom IDs for {f} before combining acquisitions.",
                )
                self.fragments[tag] = spec
                self.kept[tag], self.parts[tag] = e.kept[f], e.parts[f]
                self.inchis[tag] = inchis.get(f, "")
        self._enumerate_states(5000)
        # Each local operator sees exactly the same columns. Project product
        # memberships onto that acquisition without merging distinct columns.
        for key, model in self.models.items():
            model.states = self.states
            model.blocks = [
                (
                    element,
                    tuple(
                        f
                        for f in model.fragments
                        if f == "MS" or key + "/" + f in members
                    ),
                )
                for element, members in self.blocks
            ]

    def matrix(self, rows):
        check_matrix(len(rows), len(self.states), "joint matrix")
        result = np.empty((len(rows), len(self.states)))
        for key, model in self.models.items():
            indices = [i for i, row in enumerate(rows) if row["dataset"] == key]
            if indices:
                result[indices] = model.matrix([rows[i] for i in indices])
        return result


def _fit(blocks, bounds, fit, cache=None):
    # Reuse prepared geometry for individual acquisitions as well as joint
    # fits. Measured channels are checked by the model for every sample.
    signature = (fit, tuple((b.dataset, b.derivative, id(b.ion)) for b in blocks))
    model = cache.get(signature) if cache is not None else None
    if model is None:
        if len(blocks) == 1:
            model = copy(blocks[0].ion.model)
            model.conditional_fit = fit
        else:
            model = _Joint(blocks, fit)
        if cache is not None:
            # Retain the prepared ions so their identities cannot be reused.
            model._prepared_ions = tuple(b.ion for b in blocks)
            cache[signature] = model
            if len(cache) > 16:
                cache.popitem(last=False)
    elif cache is not None:
        cache.move_to_end(signature)

    if len(blocks) == 1:
        block = blocks[0]
        inchis = block.ion.inchis
        channels = [dict(r, dataset=block.dataset) for r in block.channels]
    else:
        inchis = model.inchis
        channels = [
            dict(r, dataset=b.dataset, group=b.dataset + "/" + (r["group"] or r["fragment"]))
            for b in blocks
            for r in b.channels
        ]
    result = model.correct_or_report(channels, bounds=bounds)
    labels = annotations(model, inchis)
    if len(blocks) > 1:
        for b in blocks:
            local = annotations(b.ion.model, b.ion.inchis)
            for name, ids in local.items():
                if name.startswith(("transition/", "conditional/")):
                    category, tail = name.split("/", 1)
                    labels[category + "/" + b.dataset + "/" + tail] = ids
                elif name.startswith("precursor/") and ids != labels.get(name):
                    labels[name] = dict(
                        labels[name],
                        **{"isotopic_inchi_" + b.dataset: ids["isotopic_inchi"]},
                    )
    for row in result["quantities"]:
        row.update(labels.get(row["quantity"], {}))
    # Keep one identifier per ion form, including adducts with distinct InChIs.
    result["ion_identifiers"] = {b.dataset: b.ion.inchis[None] for b in blocks}
    result["residuals"] = {}
    for key in result["ion_identifiers"]:
        obs = [r for r in result["channels"] if r["dataset"] == key]
        if obs and result["fit"] != "not corrected":
            totals = defaultdict(float)
            for r in obs:
                totals[r["group"] or r["fragment"]] += float(r["area"])
            result["residuals"][key] = max(
                abs(r["residual"]) / totals[r["group"] or r["fragment"]] for r in obs
            )
    return result


def coverage(result):
    """Summarize joint precursor fractions separately from nominal sums."""
    rows = result["quantities"]
    prefix = "precursor/" + result["tracer_order"][0] + "="
    fractions = [
        r
        for r in rows
        if r["quantity"].startswith(prefix) and not r["quantity"].endswith(" marginal")
    ]
    return dict(
        identified=sum(r["status"] == "identified" for r in fractions),
        total=len(fractions),
        enrichments=[
            r["quantity"].split("/")[-1]
            for r in rows
            if r["quantity"].startswith("precursor/enrichment/")
            and r["status"] == "identified"
        ],
    )


def add_acquisition(jobs, qc_records, collected, key):
    """Group channels by metabolite and sample, keeping empty acquisitions in the report."""
    require(any(r["area"] for b in collected for r in b.channels),
            f"{key} contains no measured areas.")
    for b in collected:
        name, sample, derivative = b.name, b.sample, b.derivative
        if not any(r["area"] for r in b.channels):
            qc_records.append(dict(metabolite=name, sample=sample, derivative=derivative, dataset=key,
                role="skipped", error="All listed channel areas are blank. This acquisition was not corrected.",
                missing_channels=[dict(r, dataset=key) for r in b.channels]))
            continue
        jobs[name, sample].append(replace(b, dataset=key))


def fit_acquisitions(jobs, qc_records, *, combine, bounds, fit):
    """Correct each acquisition and, when requested, their common composition."""
    require(jobs, "No measured areas.")
    results, table, comparisons, channels = [], [], [], []
    model_cache = OrderedDict()
    for index, ((name, sample), blocks) in enumerate(jobs.items()):
        checkpoint("", index, len(jobs))
        try:
            parts = []
            for b in blocks:
                res = _fit(
                    [b], bounds if not combine or len(blocks) == 1 else False, fit, model_cache
                )
                parts.append((b.dataset, b.derivative, res))
            if combine and len(parts) > 1:
                require(
                    len({b.dataset for b in blocks}) == len(blocks),
                    "Put each derivative of this metabolite in its own measurements file.",
                )
                parts.append(("Combined", "", _fit(blocks, bounds, fit, model_cache)))
            for key, derivative, res in parts:
                meta = dict(
                    sample=sample, metabolite=name, derivative=derivative, dataset=key
                )
                summary = coverage(res)
                comparisons.append(
                    dict(
                        **meta,
                        **dict(summary, enrichments=", ".join(summary["enrichments"])),
                        fit=res["fit"], fit_status=res.get("fit_status", ""),
                        excluded_spectra="; ".join(res.get("set_aside", []) + res.get("internal_only", [])),
                        max_relative_residual=max(res["residuals"].values(), default=None),
                    )
                )
                qc_records.append(dict(**meta, **res, role="comparison" if combine and key != parts[-1][0] else "result"))
                if combine and key != parts[-1][0]:
                    continue
                results.append(dict(**meta, **res))
                table.extend(dict(**meta, fit_status=res.get("fit_status", ""),
                                  fit_error=res.get("error", ""),
                                  excluded_spectra="; ".join(res.get("set_aside", []) + res.get("internal_only", [])),
                                  **r) for r in res["quantities"])
                channels.extend(
                    dict(
                        **meta,
                        **{"acquisition": r["dataset"]},
                        **{k: v for k, v in r.items() if k != "dataset"},
                    )
                    for r in res["channels"]
                )
        except Exception as exc:
            raise ValueError(f"{name}, {sample} — {user_error(exc)}") from exc
    require_some_corrected(results)
    report = dict(results=results, comparison=comparisons)
    return dict(report=report, table=table, comparisons=comparisons,
                channels=channels, qc_records=qc_records)


def correct_record_datasets(datasets, *, tracers=None, combine=True,
                            bounds=True, fit="least_squares"):
    """Correct multiple in-memory acquisitions without using the filesystem.

    Each acquisition is a mapping with "measurements" and "method" records,
    optional isotope and derivative mappings, and its own analyser settings
    (product, precursor and ppm). Matching metabolites and sample names are
    combined using independent intensity scales.
    """
    require(fit in ("exact", "least_squares"), "Choose exact or least_squares")
    jobs, qc_records = defaultdict(list), []
    for i, item in enumerate(datasets, 1):
        opts = dict(item)
        rows = _normalize_records(opts.pop("measurements"), COLUMNS)
        method = _normalize_records(opts.pop("method"), METHOD)
        require(set(opts) <= {"product", "precursor", "ppm", "isotopes", "derivatives"},
                "Specify tracer and fit settings once for the whole run.")
        key = f"D{i}"
        try:
            batch = _process_records(rows, method, tracers=tracers, collect=True, **opts)
            add_acquisition(jobs, qc_records, batch["collected"], key)
        except Exception as exc:
            raise ValueError(f"{key} — {exc}") from exc
    return fit_acquisitions(jobs, qc_records, combine=combine, bounds=bounds,
                            fit=fit)["report"]
