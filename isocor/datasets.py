"""Combine independent acquisitions with shared tracer-origin populations."""

from collections import defaultdict
from copy import copy
from pathlib import Path
import json
import numpy as np

from .file_io import save
from .generalized_corrector import GeneralizedMetaboliteCorrector
from .base import require
from .composition_fitting import require_some_corrected
from .method import annotations, run_method, find_method


class _Joint(GeneralizedMetaboliteCorrector):
    """Use one state space with a separate physical response operator per ion."""

    def __init__(self, blocks, fit):
        first = blocks[0][3]
        self.parent, self.tr, self.delta = first.parent, first.tr, first.delta
        self.db, self.nat = first.db, first.nat
        self.fragments, self.parts, self.kept = {}, {}, {}
        self.conditional_fit = fit
        self.models = {}
        self.inchis = {None: blocks[0][5][None]}
        identities = {b[6] for b in blocks}
        for name, sample, derivative, e, rows, inchis, identity, sources, key in blocks:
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
                or derivative != blocks[0][2]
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
        require(
            0 < len(rows) * len(self.states) <= 5000000,
            "Empty or oversized joint matrix",
        )
        result = np.empty((len(rows), len(self.states)))
        for key, model in self.models.items():
            indices = [i for i, row in enumerate(rows) if row["dataset"] == key]
            if indices:
                result[indices] = model.matrix([rows[i] for i in indices])
        return result


def _fit(blocks, bounds, fit):
    if len(blocks) == 1:
        _, _, _, model, channels, inchis, _, _, key = blocks[0]
        model = copy(model)
        model.conditional_fit = fit
        channels = [dict(r, dataset=key) for r in channels]
    else:
        model = _Joint(blocks, fit)
        inchis = model.inchis
        channels = [
            dict(r, dataset=b[-1], group=b[-1] + "/" + (r["group"] or r["fragment"]))
            for b in blocks
            for r in b[4]
        ]
    result = model.correct_or_report(channels, bounds=bounds)
    labels = annotations(model, inchis)
    if len(blocks) > 1:
        for b in blocks:
            local = annotations(b[3], b[5])
            for name, ids in local.items():
                if name.startswith(("transition/", "conditional/")):
                    category, tail = name.split("/", 1)
                    labels[category + "/" + b[-1] + "/" + tail] = ids
                elif name.startswith("precursor/") and ids != labels.get(name):
                    labels[name] = dict(
                        labels[name],
                        **{"isotopic_inchi_" + b[-1]: ids["isotopic_inchi"]},
                    )
    for row in result["quantities"]:
        row.update(labels.get(row["quantity"], {}))
    # Keep one identifier per ion form, including adducts with distinct InChIs.
    result["ion_identifiers"] = {b[-1]: b[5][None] for b in blocks}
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


def correct_datasets(
    datasets,
    *,
    tracers=None,
    combine=True,
    bounds=True,
    fit="least_squares",
    output=None,
):
    """Fit a sequence of measurement paths or dictionaries of run_method options.

    Each dictionary specifies measurements, optional method and analyser defaults.
    Matching samples and metabolite names share one distribution when combine=True.
    Each file has independent intensity groups. For distinct ion forms supply
    a common molecule_id in Method.dat and consistent tracer atom numbering.
    Output is an optional new folder containing tables, settings and input copies.
    """
    require(fit in ("exact", "least_squares"), "Choose exact or least_squares")
    jobs, files, inputs, seen = defaultdict(list), [], {}, set()
    qc_records = []
    for i, item in enumerate(datasets, 1):
        opts = dict(item) if isinstance(item, dict) else {"measurements": item}
        path = Path(opts.pop("measurements")).resolve()
        require(path not in seen, "Repeated measurements file: " + str(path))
        seen.add(path)
        method = opts.pop("method", None) or find_method(path, opts.get("database"))
        require(method, f"Select a method for {path.name}.")
        require(
            set(opts) <= {"product", "precursor", "database", "database_files", "ppm"},
            "Specify tracer and fit settings once for the whole run.",
        )
        key = f"D{i}"
        collected = []
        try:
            run_method(path, method, tracers=tracers, _collect=collected, **opts)
        except Exception as exc:
            raise ValueError(f"{key} ({path.name}) — {exc}") from exc
        require(
            any(r["area"] for b in collected for r in b[4]),
            f"{key} ({path.name}) contains no measured areas.",
        )
        files.append(dict(dataset=key, measurements=path, method=method, **opts))
        inputs[key] = {"Measurements.tsv": path.read_bytes(), **collected[0][7]}
        for b in collected:
            name, sample, derivative = b[:3]
            if not any(r["area"] for r in b[4]):
                qc_records.append(dict(metabolite=name, sample=sample, derivative=derivative, dataset=key,
                    role="skipped", error="All listed channel areas are blank. This acquisition was not corrected.",
                    missing_channels=[dict(r, dataset=key) for r in b[4]]))
                continue
            jobs[name, sample].append((*b, key))
    require(jobs, "No measured areas.")
    results, table, comparisons, channels = [], [], [], []
    for (name, sample), blocks in jobs.items():
        try:
            parts = []
            for b in blocks:
                res = _fit(
                    [b], bounds if not combine or len(blocks) == 1 else False, fit
                )
                parts.append((b[-1], b[2], res))
            if combine and len(parts) > 1:
                require(
                    len({b[-1] for b in blocks}) == len(blocks),
                    "Put each derivative of this metabolite in its own measurements file.",
                )
                parts.append(("Combined", "", _fit(blocks, bounds, fit)))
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
            raise ValueError(f"{name}, {sample} — {exc}") from exc
    require_some_corrected(results)
    report = dict(results=results, comparison=comparisons)
    if output:
        from . import __version__
        from tempfile import TemporaryDirectory

        out = Path(output)
        require(not out.exists(), "Choose a new results folder.")
        with TemporaryDirectory(dir=out.parent) as tmp:
            root = Path(tmp) / "results"
            root.mkdir()
            for key, data in inputs.items():
                (root / key).mkdir()
                for filename, payload in data.items():
                    (root / key / filename).write_bytes(payload)
            save(root / "Results.tsv", table)
            save(root / "Comparison.tsv", comparisons)
            save(root / "Channels.tsv", channels)
            settings = dict(
                version=__version__,
                datasets=files,
                tracers=tracers or ["13C"],
                combine=combine,
                fit=fit,
                bounds=bounds,
            )
            for filename, data in [
                ("Settings.json", settings),
                ("Results.json", report),
            ]:
                (root / filename).write_text(
                    json.dumps(data, default=str, allow_nan=False, indent=2),
                    encoding="utf-8",
                )
            from .qc import save_qc_report

            save_qc_report(root / "Quality_control.html", qc_records, settings={
                **settings, "datasets": [dict(f, measurements=Path(f["measurements"]).name,
                    method=Path(f["method"]).name) for f in files],
            })
            root.rename(out)
    return report
