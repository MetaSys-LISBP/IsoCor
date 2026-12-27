"""Read the method description and associate integrated peaks with isotope channels.

The method describes ions and fragmentation independently of samples and
tracer settings. Peak assignment, correction, and export use the same
GeneralizedMetaboliteCorrector objects so template generation and correction share the mass
and isotope conventions.
"""

import csv
import io
import json
import math
import re

import numpy as np
from collections import defaultdict, OrderedDict
from pathlib import Path
from .generalized_corrector import GeneralizedMetaboliteCorrector, require, composition, HR, positive, _freeze
from .measurement_validation import isotopologue_index
from .response_matrix import MatrixCache
from .experiment_file import DEFS, definition, records
from .advanced import save
from .table import field

COLUMNS = {
    "sample",
    "metabolite",
    "derivative",
    "fragment",
    "precursor_isotopologue",
    "precursor_mz",
    "isotopologue",
    "mz",
    "area",
    "group",
    "response",
    "resolution",
    "precursor_resolution",
    "isotopic_inchi",
    "precursor_isotopic_inchi",
    "mz_min",
    "mz_max",
    "precursor_mz_min",
    "precursor_mz_max",
    "theoretical_mz",
    "theoretical_precursor_mz",
}
METHOD = (DEFS - {"tracers"}) | {
    "molecule_id",
    "fragment_inchi",
    "precursor_resolution",
    "precursor_model",
    "precursor_reference",
    "derivative",
}


def find_method(path, database=None):
    """Find a method next to the measurements, then in the selected database folder."""
    for folder in (Path(path).parent, Path(database) if database else None):
        if not folder or not folder.is_dir():
            continue
        hits = [
            p
            for p in folder.iterdir()
            if p.name.lower() == "method.dat" and p.is_file()
        ]
        require(len(hits) <= 1, "Multiple Method.dat files in this folder")
        if hits:
            return hits[0]


def save_sources(out, sources):
    """Save byte-for-byte copies of the method and databases used for correction."""
    out = Path(out)
    stem = re.sub("_res$", "", out.stem)
    for name, data in sources.items():
        out.with_name(stem + "_" + name).write_bytes(data)


def identifier(e, base, f, counts):
    """Append the isotope-count layer to the supplied precursor or product InChI."""
    layer = []
    for (element, tracer), count in zip(e.tr.items(), counts):
        size = (e.parent if f is None else e.parts[f][0])[element]
        if not size:
            continue
        masses = list(map(float, e.db[element]["mass"]))
        avg = round(sum(x * y for x, y in zip(masses, e.nat[element])))
        heavy = next(m for m in masses if round(m) == int(tracer[: -len(element)]))
        for n, m in ((count, heavy), (size - count, masses[0])):
            if n:
                layer.append(f"({element}{n}{round(m-avg):+d})")
    return base + ("/a" + ",".join(layer) if layer else "")


def annotations(e, inchis):
    """Reuse sample-independent identifiers, guarding against model changes."""
    if getattr(e.counts, "__func__", None) is not GeneralizedMetaboliteCorrector.counts:
        return _build_annotations(e, inchis)
    key = (e._geometry_key(), tuple(inchis.items()), _freeze(e.parent),
           _freeze(e.parts), _freeze(e.db), _freeze(e.nat))
    cached = getattr(e, "_annotations_cache", None)
    if cached is not None and cached[0] == key:
        return {name: dict(ids) for name, ids in cached[1].items()}
    labels = _build_annotations(e, inchis)
    # Large annotation tables can be generated without retaining a second copy.
    size = sum(128 + 4*(len(name) + sum(len(str(v)) for v in ids.values()))
               for name, ids in labels.items())
    if size <= 1024 * 1024:
        e._annotations_cache = (key, {name: dict(ids) for name, ids in labels.items()})
    return labels


def _build_annotations(e, inchis):
    """Associate corrected quantities with isotope-count identifiers.

    Nominal sums and marginal fractions can contain several isotope
    compositions. Retain all constituent identifiers, separated by a pipe.
    Transitions carry separate precursor and product identifiers."""
    labels = {}

    def name(v):
        """Construct the quantity label for a vector of tracer counts."""
        return ",".join(f"{t}={n}" for t, n in zip(e.tr.values(), v))

    def add(key, ion, precursor=""):
        """Associate each reported quantity with the corresponding isotope-count identifiers."""
        labels[key] = dict(isotopic_inchi=ion, precursor_isotopic_inchi=precursor)

    for f in [None] + [v for v in e.fragments if v != "MS"]:
        title = "precursor" if f is None else "fragment/" + f
        nominal = defaultdict(set)
        marginal = defaultdict(set)
        for state in e.states:
            a, b = e.counts(state), e.counts(state, f)
            ion = identifier(e, inchis[f], f, b)
            add(title + "/" + name(b), ion)
            k = sum(n * round(m / 1e9) for n, m in zip(b, e.delta.values()))
            nominal[k].add(ion)
            for t, n in zip(e.tr.values(), b):
                marginal[t, n].add(ion)
            if f:
                parent = identifier(e, inchis[None], None, a)
                add("transition/" + f + "/" + name(a) + " -> " + name(b), ion, parent)
                add(f"conditional/{f}/{b} given {a}", ion, parent)
        for k, ids in nominal.items():
            add(title + f"/M+{k}", " | ".join(sorted(ids)))
        for (t, n), ids in marginal.items():
            add(title + f"/{t}={n} marginal", " | ".join(sorted(ids)))
    return labels


def targets(e, f, base):
    """Calculate nominal shifts, exact tracer m/z values and identifiers.

    These are the target peaks of ideal tracer isotopologues. The full
    natural isotope and impurity clusters enter the correction matrix later."""
    spec = e.q if f is None else e.fragments[f]
    peaks = defaultdict(set)
    for state in e.states:
        v = e.counts(state, f)
        exact = sum(n * m for n, m in zip(v, e.delta.values()))
        nominal = sum(n * round(m / 1e9) for n, m in zip(v, e.delta.values()))
        x = spec["mz"] + exact / 1e9 / abs(spec["charge"])
        peaks[nominal, x].add(identifier(e, base, f, v))
    return [(n, x, " | ".join(sorted(ids))) for (n, x), ids in sorted(peaks.items())]


def groups(peaks, spec):
    """Group theoretical tracer targets by nominal mass or resolution.

    At finite resolving power merge intersecting extraction regions.
    This conservative grouping avoids assigning the same mass to multiple
    automatically generated observations. Explicit integration limits can
    describe other acquisition conventions."""
    result = []
    for n, x, ids in peaks:
        if spec.get("resolution"):
            width = HR.RES_FORMULAS[spec.get("model", "constant")](
                x,
                positive(float(spec["resolution"])),
                positive(float(spec.get("reference", 200))),
            )
            lo, hi = x - width, x + width
            merge = result and lo <= result[-1][1]
        else:
            lo = hi = x
            merge = result and result[-1][2] == n
        if merge:
            result[-1][1] = max(result[-1][1], hi)
            result[-1][3].append(x)
            result[-1][4].append(ids)
        else:
            result.append([lo, hi, n, [x], [ids]])
    return result


def channel(row, prefix, peaks, spec, ppm):
    """Convert one integrated peak into a channel understood by GeneralizedMetaboliteCorrector.

    Explicit m/z limits specify an effective rectangular response. Otherwise
    find the theoretical target region by index or observed m/z. The ppm
    tolerance determines assignment, not the physical resolving power."""
    index = row.get(prefix + "isotopologue", "")
    mass = row.get(prefix + "mz", "")
    lo = row.get(prefix + "mz_min", "")
    hi = row.get(prefix + "mz_max", "")
    if lo or hi:
        require(lo and hi and not index, "Specify both m/z limits without an index")
        return f"{lo}:{hi}"
    if prefix and not mass and index in ("", "all"):
        return "all"
    require(
        bool(index) != bool(mass),
        "Supply either " + prefix + "mz or " + prefix + "isotopologue",
    )
    if row.get(prefix + "resolution"):
        spec = dict(
            spec,
            resolution=positive(float(row[prefix + "resolution"])),
            model="constant",
        )
    if index:
        n = isotopologue_index(index)
        if not spec.get("resolution"):
            return f"M+{n}"
        choices = [g for g in groups(peaks, spec) if g[2] == n]
        require(
            len(choices) == 1, "Multiple or missing peaks for M+" + index + ". Use m/z."
        )
    else:
        x = positive(float(mass))
        tol = max(0.00000051, x * positive(ppm) * 1e-6)
        choices = [
            g for g in groups(peaks, spec) if min(g[3]) - tol <= x <= max(g[3]) + tol
        ]
        require(
            len(choices) == 1,
            f"Unmatched or ambiguous m/z {x}. Check charge, resolution or integration limits.",
        )
        if not spec.get("resolution"):
            return f"M+{choices[0][2]}"
    lo, hi, n, xs, ids = choices[0]
    return f"{lo}:{float(np.nextafter(hi, math.inf))}"


def template_channels(peaks, spec, prefix):
    """Represent a resolvable peak by its m/z or an unresolved group by its limits.

    Nominal acquisition uses integer mass increments. Theoretical masses
    and isotope-count identifiers are informational columns."""
    for lo, hi, n, xs, ids in groups(peaks, spec):
        values = {prefix + "isotopic_inchi": " | ".join(ids)}
        if spec.get("resolution") and len(xs) == 1:
            values[prefix + "mz"] = f"{xs[0]:.10f}"
        else:
            if spec.get("resolution"):
                values[prefix + "mz_min"] = repr(lo)
                values[prefix + "mz_max"] = repr(float(np.nextafter(hi, math.inf)))
            else:
                values[prefix + "isotopologue"] = str(n)
            values["theoretical_" + prefix + "mz"] = " | ".join(f"{x:.10f}" for x in xs)
        yield values


def run_method(
    measurements,
    method,
    output=None,
    *,
    tracers=None,
    product=None,
    precursor=None,
    selected=False,
    database=None,
    database_files=None,
    bounds=False,
    assess=False,
    ppm=5,
    conditional_fit=None,
    _collect=None,
    _example_areas=False,
):
    """Generate a measurement template or correct all samples in a method.

    Args:
        measurements: TSV path, or None to generate the theoretical channels.
        method: Path to Method.dat.
        output: Optional destination. TSV for a template, TSV or JSON for
            corrected results, JSON for matrix assessment.
        tracers: Mapping of isotope names to purity and natural flags, or
            an iterable of isotope names. Defaults to pure 13C.
        product, precursor: Default analyser settings (resolution, model,
            reference). Method-specific settings take precedence and
            per-measurement resolution specifies the local resolving power.
        selected: Generate selected-precursor transitions in a template.
        database: Directory to search after the method folder for isotope
            and derivative tables. Packaged defaults are the final fallback.
        database_files: Mapping of reference filenames to explicitly chosen
            paths. Overrides both the method folder and database directory.
        bounds: Calculate feasible ranges for unresolved fractions.
        assess: Return calibrated response matrix diagnostics.
        ppm: Positive tolerance for matching measured and theoretical m/z.
        conditional_fit: Optional explicit override of Method.dat's fit policy
            (least_squares or exact, for independent spectra).

    Returns:
        List of blank channel records for a template, or a dictionary
        indexed by analyte and sample for a correction or assessment.
    """
    from . import __version__

    method = Path(method)
    source = Path(measurements) if measurements else None
    out = Path(output) if output else None
    if out:
        require(
            out.resolve() not in {p.resolve() for p in (source, method) if p},
            "Choose a new output file",
        )
        require(
            out.suffix.lower()
            in ({".tsv"} if not source else {".json"} if assess else {".tsv", ".json"}),
            "Use TSV for a template or results and JSON for diagnostics.",
        )
    tracer_settings = tracers or {"13C": {"natural": False}}
    if not isinstance(tracer_settings, dict):
        tracer_settings = {t: {"natural": False} for t in tracer_settings}
    sources = {"Method.dat": method.read_bytes()}

    def dbfile(name, delimiter):
        """Resolve the required reference file independently of the method filename."""
        paths = [
            method.parent,
            Path(database) if database else method.parent,
            Path(__file__).parent / "data",
        ]
        path = Path((database_files or {}).get(name) or next(p / name for p in paths if (p / name).is_file()))
        sources[name] = path.read_bytes()
        return list(
            csv.DictReader(
                io.StringIO(sources[name].decode("utf-8-sig")), delimiter=delimiter
            )
        )

    isotope_data = defaultdict(lambda: dict(mass=[], abundance=[]))
    for r in sorted(dbfile("Isotopes.dat", ","), key=lambda r: float(r["mass"])):
        for k in ("mass", "abundance"):
            isotope_data[r["element"]][k].append(float(r[k]))
    methods = defaultdict(list)
    for no, r in records(method, METHOD):
        name = r.get("name") or r.get("metabolite")
        require(name, f"Missing name in Method.dat line {no}")
        methods[name].append(r)
    require(methods, "Empty Method.dat")
    todo = defaultdict(list)
    if source:
        for no, r in records(source, COLUMNS):
            require(r.get("metabolite") in methods, f"Unknown metabolite on line {no}")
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
    for (name, derivative, sample), data in todo.items():
        try:
            model_key = name, derivative
            if model_key in models:
                models.move_to_end(model_key)
                e, inchis, peaks = models[model_key]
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
                    r["tracers"] = ",".join(ts)
                    for key in ("resolution", "model", "reference"):
                        if r.get("precursor_" + key):
                            r[key] = r["precursor_" + key]
                cfg = definition(rows)
                cfg.update(tracers=ts, isotopes=dict(isotope_data))
                if conditional_fit is not None:
                    cfg["conditional_fit"] = conditional_fit
                if derivative:
                    derivs = {
                        r["name"]: r["formula"] for r in dbfile("Derivatives.dat", "\t")
                    }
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
                e = GeneralizedMetaboliteCorrector(**cfg)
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
                models[model_key] = e, inchis, peaks
                if len(models) > 128:
                    models.popitem(last=False)
            details.append(
                dict(
                    metabolite=name,
                    sample=sample,
                    ions={str(k or "precursor"): v for k, v in peaks.items()},
                )
            )
            if not source:
                data = []
                for f, d in e.fragments.items():
                    q = (
                        list(template_channels(peaks[None], e.q, "precursor_"))
                        if selected and f != "MS"
                        else [{}]
                    )
                    for parent in q:
                        for ion in template_channels(peaks[f], d, ""):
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
                    q = channel(r, "precursor_", peaks[None], e.q, ppm)
                    require(
                        f != "MS" or q == "all",
                        "Specify a fragment for precursor selection",
                    )
                    p = channel(r, "", peaks[f], e.fragments[f], ppm)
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
                    if not source or assess:
                        raise
                    channels.append(dict(fragment=r.get("fragment") or "MS",
                        precursor=r.get("precursor_mz") or r.get("precursor_isotopologue") or "all",
                        product=r.get("mz") or r.get("isotopologue") or "unknown",
                        group=r.get("group", ""), area=r.get("area", ""),
                        measurement_error=str(err)))
            if not source:
                if _example_areas:
                    predicted = e._template_response(channels,e.example_composition())
                    # One common illustrative scale, preserving ratios across
                    # precursor selections within each fragment.
                    templates.extend(dict(r, area=float(v * 100000))
                                     for r, v in zip(data, predicted))
                else:
                    measurable = e._template_response(channels)
                    templates.extend(r for r, ok in zip(data,measurable) if ok)
                continue
            if _collect is not None:
                # A joint fit needs the original channels, including constraints
                # that would be lost by exporting individual corrected values.
                _collect.append((name, sample, derivative, e, channels, inchis,
                                 field(rows, "molecule_id"), sources))
                continue
            if assess:
                from .generalized_corrector import space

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
        except (ValueError, TypeError, KeyError) as err:
            raise ValueError(f"{name} {sample} — {err}") from err
    failed = [
        (name, sample, fit["error"])
        for name, samples in results.items()
        for sample, fit in samples.items()
        if fit.get("fit") == "not corrected"
    ]
    if failed and len(failed) == sum(map(len, results.values())):
        name, sample, error = failed[0]
        raise ValueError(f"{name} {sample} — {error}")
    # Delay all output until every sample has been checked and corrected.
    if out:
        if not source:
            save(out, templates)
        else:
            if out.suffix.lower() == ".json":
                out.write_text(
                    json.dumps(results, indent=2, allow_nan=False), encoding="utf-8"
                )
            else:
                save(out, flat)
            save_sources(out, sources)
            log = dict(
                version=__version__,
                measurements=str(source),
                method=str(method),
                tracers=tracer_settings,
                product=product,
                precursor=precursor,
                ppm=ppm,
                bounds=bounds,
                assess=assess,
                targets=details,
                not_corrected=[
                    dict(metabolite=n, sample=s, error=err) for n, s, err in failed
                ],
            )
            out.with_name(re.sub("_res$", "", out.stem) + ".log").write_text(
                json.dumps(log, indent=2), encoding="utf-8"
            )
            if not assess:
                from .qc import report_path, save_qc_report

                save_qc_report(report_path(out), qc_records, settings={
                    **{k: v for k, v in log.items()
                       if k not in ("targets", "not_corrected")},
                    "measurements": source.name, "method": method.name,
                })
    return results if source else templates
