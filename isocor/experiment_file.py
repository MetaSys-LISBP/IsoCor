"""One reusable, tab-separated experiment per directory."""

import csv, json
from collections import defaultdict
from pathlib import Path
from .advanced import GeneralizedMetaboliteCorrector, require, space, save, composition
from .table import field, correct
from .generalized_corrector import require_some_corrected

ION = {"charge", "mz", "resolution", "reference", "model", "formula"}
DEFS = (
    ION
    | {
        "metabolite",
        "name",
        "inchi",
        "fragment",
        "derivative_formula",
        "fragment_derivative",
        "atoms",
        "tracers",
        "conditional_fit",
    }
    | {"fragment_" + k for k in ION}
)
MEAS = {
    "sample",
    "metabolite",
    "fragment",
    "precursor",
    "product",
    "isotopologue",
    "area",
    "response",
    "group",
}


def locate(path):
    """Find a unique sibling experiment.dat, allowing case differences across systems."""
    hits = [
        p
        for p in Path(path).parent.iterdir()
        if p.name.lower() == "experiment.dat" and p.is_file()
    ]
    require(len(hits) <= 1, "Multiple experiment.dat files in this folder")
    return hits[0] if hits else None


def records(path, allowed):
    """Read a tab-separated table and retain line numbers for input errors.

    Check the header before consuming any data. DictReader would silently
    replace earlier values of a duplicated column with the last one.
    """
    with open(path, encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp, delimiter="\t")
        cols = reader.fieldnames or []
        require(
            cols and len(set(cols)) == len(cols),
            f"{path.name} has an empty or duplicate header",
        )
        unknown = [
            k
            for k in cols
            if k not in allowed
            and not (allowed == DEFS and k.startswith(("purity_", "natural_")))
        ]
        require(
            not unknown, f"{path.name} has unrecognized columns " + ", ".join(unknown)
        )
        for no, r in enumerate(reader, 2):
            require(
                None not in r and None not in r.values(),
                f"{path.name} line {no} has the wrong number of fields",
            )
            yield no, {k: v.strip() for k, v in r.items()}


def definition(rows):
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

    names = [v.strip() for v in field(rows, "tracers").split(",") if v.strip()]
    require(
        names and len(set(names)) == len(names),
        "List the tracers once each, e.g. 13C,15N",
    )
    cfg = dict(
        formula=field(rows, "formula"),
        derivative=field(rows, "derivative_formula"),
        precursor=ion(rows),
        tracers={},
        conditional_fit=field(rows, "conditional_fit", "least_squares"),
    )
    for r in rows:
        for k, v in r.items():
            if k.startswith(("purity_", "natural_")) and v:
                require(k.split("_", 1)[1] in names, "Unknown tracer in " + k)
    for t in names:
        na = field(rows, "natural_" + t, "yes").lower()
        require(
            na in ("yes", "no", "true", "false", "1", "0"),
            "Use yes or no in natural_" + t,
        )
        d = cfg["tracers"][t] = {"natural": na in ("yes", "true", "1")}
        p = field(rows, "purity_" + t)
        if p:
            d["purity"] = list(map(float, p.split(",")))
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


def definitions(path):
    """Validate every metabolite and return its settings indexed by name."""
    groups = defaultdict(list)
    for i, r in records(Path(path), DEFS):
        name = r.get("metabolite") or r.get("name")
        require(name, f"Name the metabolite on line {i}")
        require(not r.get("name") or r["name"] == name, "Conflicting metabolite names")
        groups[name].append(r)
    require(groups, "Empty experiment.dat")
    out = {}
    for name, rows in groups.items():
        try:
            cfg = definition(rows)
            GeneralizedMetaboliteCorrector(**cfg)
            out[name] = cfg
        except (ValueError, KeyError, TypeError) as err:
            raise ValueError(f"{name} in experiment.dat — {err}") from err
    return out


def load_batch(path):
    """Associate each measurement with a precursor and one of its product ions.

    Args:
        path: Measurement file with an adjacent experiment.dat.

    Returns:
        Mapping from metabolite names to (configuration, records) pairs.
        Samples remain together here so they can share the same GeneralizedMetaboliteCorrector
        when calculate() performs the correction.
    """
    path = Path(path)
    source = locate(path)
    require(source, "Place experiment.dat next to the measurements.")
    configs = definitions(source)
    groups = defaultdict(list)
    for i, r in records(path, MEAS):
        name = r.get("metabolite")
        require(name in configs, f"Unknown metabolite on line {i} — {name}")
        cfg = configs[name]
        f = r.get("fragment") or "MS"
        require(
            f in cfg.get("fragments", {"MS": {}}),
            f"{name}, line {i} — unknown fragment {f}",
        )
        # For an intact mass spectrum there is no preceding isolation.
        # For MS/MS, require the user to state whether Q1 was open.
        q = r.get("precursor") or ("all" if f == "MS" else "")
        p = r.get("product") or r.get("isotopologue")
        require(
            q and p and "area" in r,
            f"Line {i} needs precursor, product and area. Use all for full transmission.",
        )
        require(
            not (r.get("product") and r.get("isotopologue")),
            f"Line {i} specifies the same channel twice",
        )
        require(f != "MS" or q == "all", "Use a fragment name for selected precursors.")
        # Accept the integer channel indices familiar to users of v2.
        # Keep explicit windows and exact peak centres intact.
        q = "M+" + q if q.isdigit() else q
        p = "M+" + p if p.isdigit() else p
        r.update(fragment=f, product=p, precursor=q, sample=r.get("sample") or "S1")
        for label, spec in [
            (q, cfg["precursor"]),
            (p, cfg.get("fragments", {}).get(f, cfg["precursor"])),
        ]:
            if label.startswith("@"):
                require(
                    "resolution" in spec,
                    f"{name} line {i} needs resolution for {label}",
                )
            require(
                not label.startswith("~"),
                "Use the advanced JSON workflow for transmission profiles.",
            )
        groups[name].append(r)
    require(groups, "No measurement rows")
    return {name: (configs[name], rows) for name, rows in groups.items()}


def calculate(batch, bounds=False, assess=False):
    """Correct a batch in memory or assess the acquisition before correction.

    The result is indexed first by metabolite, then by sample. With assess
    enabled, all listed channels are included even if the area is blank.
    The rank then describes the proposed design assuming calibrated areas.
    """
    result = {}
    for name, (cfg, rows) in batch.items():
        try:
            if assess:
                e = GeneralizedMetaboliteCorrector(**cfg)
                result[name] = {}
                for sample in dict.fromkeys(r["sample"] for r in rows):
                    a = e.matrix([r for r in rows if r["sample"] == sample])
                    result[name][sample] = space(a)[1]
            else:
                result[name] = correct(cfg, rows, bounds, require_success=False)
        except Exception as exc:
            raise ValueError(f"{name} — {exc}") from exc
    if not assess:
        require_some_corrected(fit for samples in result.values() for fit in samples.values())
    return result


def write(path, result, assess=False):
    """Export per-quantity fractions to TSV or full per-sample details to JSON.

    Keep the metabolite identifier when flattening the nested dictionary.
    A design report has no fractions and can only be saved as JSON.
    """
    path = Path(path)
    if path.suffix.lower() == ".json":
        path.write_text(json.dumps(result, indent=2, allow_nan=False), encoding="utf-8")
    else:
        require(
            path.suffix.lower() == ".tsv" and not assess,
            "Use .json for a design report or .tsv for fractions.",
        )
        save(
            path,
            [
                dict(sample=s, metabolite=m, fit_status=out.get("fit_status", ""),
                     fit_error=out.get("error", ""),
                     excluded_spectra="; ".join(out.get("set_aside", []) + out.get("internal_only", [])), **v)
                for m, samples in result.items()
                for s, out in samples.items()
                for v in out["quantities"]
            ],
        )


def template(path, selected=False):
    """Generate all nonzero channels, keeping intact MS independent of Q1 selection."""
    rows = []
    for name, cfg in definitions(path).items():
        e = GeneralizedMetaboliteCorrector(**cfg)
        channels = [
            r for r in e.template(selected) if r["fragment"] != "MS" or not selected
        ]
        if selected and "MS" in e.fragments:
            channels.extend(r for r in e.template(False) if r["fragment"] == "MS")
        for r, measurable in zip(channels, e._template_response(channels)):
            if measurable:
                rows.append(dict(metabolite=name, **r))
    return rows
