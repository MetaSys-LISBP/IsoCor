"""Read the method description and associate integrated peaks with isotope channels.

The method describes ions and fragmentation independently of samples and
tracer settings. Peak assignment, correction, and export use the same
GeneralizedMetaboliteCorrector objects so template generation and correction share the mass
and isotope conventions.
"""

import csv
import io
import json
import re

from collections import defaultdict, OrderedDict
from pathlib import Path
from .generalized_corrector import GeneralizedMetaboliteCorrector, _freeze
from .base import require, composition
from .measurements import COLUMNS, identifier, targets, channel, template_channels
from .response_matrix import MatrixCache
from .file_io import records, field, save

# Accepted ion and fragment properties. Tracer settings belong to a correction run.
ION = {"charge", "mz", "resolution", "reference", "model", "formula"}
METHOD = ION | {"metabolite", "name", "inchi", "fragment", "derivative_formula",
                "fragment_derivative", "atoms", "conditional_fit", "molecule_id",
                "fragment_inchi", "precursor_resolution", "precursor_model",
                "precursor_reference", "derivative"} | {"fragment_" + k for k in ION}


def definition(rows, tracers):
    """Combine rows describing one precursor into GeneralizedMetaboliteCorrector keyword arguments.

    Precursor properties may be repeated or supplied once. A disagreement
    indicates that two methods are sharing an identifier. Keep every product
    separate even when several products have exactly the same formula.
    """

    def ion(data, prefix=""):
        """Read either precursor settings or their fragment-prefixed equivalents."""

        def value(k):
            return field(data, prefix + k)

        require(
            value("charge") and value("formula"),
            f"Provide {prefix}formula and {prefix}charge",
        )
        d = {"charge": int(value("charge"))}
        for k in ("mz", "resolution", "reference", "model"):
            if value(k):
                d[k] = value(k) if k == "model" else float(value(k))
        return d

    names = list(tracers)
    require(names and len(names) == len(set(names)), "List the tracers once each")
    cfg = dict(
        formula=field(rows, "formula"),
        derivative=field(rows, "derivative_formula"),
        precursor=ion(rows),
        tracers=tracers,
        conditional_fit=field(rows, "conditional_fit", "least_squares"),
    )
    tracer_elements = [t.lstrip("0123456789") for t in names]
    frags = {}
    for r in rows:
        name = r.get("fragment") or "MS"
        require(name not in frags, "Duplicate fragment " + name)
        if name == "MS":
            require(
                not any(
                    v for k, v in r.items() if k.startswith("fragment_") or k == "atoms"
                ),
                "Name the product ion in fragment",
            )
            frags[name] = dict(
                formula=cfg["formula"], derivative=cfg["derivative"], **cfg["precursor"]
            )
        else:
            d = frags[name] = dict(
                formula=r.get("fragment_formula", ""),
                derivative=r.get("fragment_derivative", ""),
                **ion([r], "fragment_"),
            )
            # An ion such as PO3 in a carbon labelling experiment retains
            # no tracer sites. An empty map then specifies the loss exactly.
            if not any(el in composition(d["formula"]) for el in tracer_elements):
                d["atoms"] = []
            if r.get("atoms"):
                d["atoms"] = [v.strip() for v in r["atoms"].split(",")]
    if set(frags) != {"MS"}:
        cfg["fragments"] = frags
    return cfg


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
                    for key in ("resolution", "model", "reference"):
                        if r.get("precursor_" + key):
                            r[key] = r["precursor_" + key]
                cfg = definition(rows, ts)
                cfg.update(isotopes=dict(isotope_data))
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
                from .identifiability import space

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
