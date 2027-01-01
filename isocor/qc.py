"""Standalone quality-control reports; reporting does not modify the fitted data."""

from collections import defaultdict
from html import escape
from pathlib import Path
import math
import json
import warnings
import re

import numpy as np


def report_path(output):
    """Choose a companion filename without modifying the existing result table."""
    output = Path(output)
    return output.with_name(re.sub(r"_res$", "", output.stem) + "_QC.html")


def _number(value):
    """Return a finite numeric value or None for absent or invalid results."""
    try:
        v = float(value)
        return v if math.isfinite(v) else None
    except (ValueError, TypeError):
        return None


def _fmt(value, digits=5):
    """Format a displayed result without representing a missing value as zero."""
    value = _number(value)
    return "—" if value is None else format(value, f".{digits}g")


def _pct(value):
    """Readable percentages; raw residual values remain in numerical results."""
    v = _number(value)
    if v is None:
        return "—"
    if 0 < abs(v) < 0.0005:
        return "&lt;0.001" if v > 0 else "&gt;−0.001"
    return f"{v:.3f}"


def _fixed(value):
    """Recognize quantities fixed by the fit or by its non-negativity constraints."""
    return value.get("status") in ("identified", "constraint-limited")


def _precursor(q):
    """Identify the joint precursor isotopologue quantities, excluding marginals."""
    name = q.get("quantity", "")
    return name.startswith("precursor/") and "=" in name and not name.endswith(" marginal")


def _records(results):
    """Accept API results, a single fit, or explicitly labelled fit records."""
    if isinstance(results, (list, tuple)):
        return list(results)
    if "results" in results and isinstance(results["results"], list):
        return results["results"]
    if "quantities" in results and "channels" in results:
        return [results]
    records = []
    for name, value in results.items():
        if "quantities" in value and "channels" in value:
            records.append(dict(sample=name, **value))
        else:
            for sample, fit in value.items():
                records.append(dict(metabolite=name, sample=sample, **fit))
    return records


def diagnostics(record):
    """Measure residuals relative to each independently scaled measured group.

    Identifiability is evaluated separately from goodness of fit. A zero
    intensity is a measurement, whereas an explicit blank is not.
    """
    groups = defaultdict(list)
    for row in record.get("channels", []):
        groups[row.get("group") or row.get("fragment") or "MS"].append(row)
    summaries = []
    for name, rows in groups.items():
        y = [_number(r.get("area")) for r in rows]
        p = [_number(r.get("predicted")) for r in rows]
        valid = all(v is not None and v >= 0 for v in y + p)
        total = sum(y) if valid else None
        deviations = [(a - b) / total for a, b in zip(y, p)] if total and total > 0 else []
        summaries.append(dict(name=name, rows=rows, total=total,
                              maximum=max(map(abs, deviations), default=None),
                              rms=math.sqrt(sum(v*v for v in deviations)/len(deviations)) if deviations else None))
    maxima = [g["maximum"] for g in summaries if g["maximum"] is not None]
    fractions = [q for q in record.get("quantities", []) if _precursor(q)]
    identified = sum(q.get("status") == "identified" for q in fractions)
    limited = sum(q.get("status") == "constraint-limited" for q in fractions)
    return dict(groups=summaries, maximum=max(maxima) if maxima and len(maxima)==len(summaries) else None,
                identified=identified, limited=limited, total=len(fractions),
                missing=len(record.get("missing_channels", [])),
                partial=bool(record.get("internal_only") or record.get("set_aside") or record.get("fit_status") == "partial"),
                bounds_fallback=any(q.get(k) in ("relaxed", "conservative") for q in record.get("quantities", [])
                                    for k in ("lower_status", "upper_status")),
                conditioning=any(record.get(k, {}).get("warning")=="ill-conditioned"
                                 or record.get(k, {}).get("ill_conditioned", False)
                                 for k in ("matrix", "composition")))


def fit_warnings(results, threshold=0.01):
    """Describe approximate fits whose residuals exceed the review threshold.

    Noisy data with several response groups are fitted approximately. A large
    difference between measured and reconstructed signals must be visible
    wherever the correction was launched, not only in the report.
    """
    messages = []
    for record in _records(results):
        label = ", ".join(str(record[k]) for k in ("metabolite", "sample") if record.get(k)) or "Fit"
        if record.get("fit") == "not corrected":
            messages.append(f"{label} — not corrected: {record['error']}")
            continue
        if record.get("internal_only"):
            messages.append(
                f"{label} — partial correction; precursor amount not quantifiable for: "
                f"{', '.join(record['internal_only'])}. These spectra were not used for the "
                "shared composition. Only independently supported within-spectrum fractions are reported."
            )
        if record.get("set_aside"):
            messages.append(
                f"{label} — partial correction; spectrum set aside: {', '.join(record['set_aside'])}. "
                "A common fit was not obtained. Check peak areas and grouping; exclusion does not prove which measurement is wrong."
            )
        d = diagnostics(record)
        worst = d["maximum"]
        if worst is not None and worst > threshold:
            messages.append(
                f"{label} — approximate fit: a signal differs from its reconstruction by {worst:.1%} "
                "of its group total. Check peak areas, grouping and calibration."
            )
        if d["conditioning"]:
            messages.append(f"{label} — numerical sensitivity: small measurement errors may strongly affect some fractions.")
        if d["bounds_fallback"]:
            messages.append(f"{label} — some feasible ranges use relaxed constraints or conservative limits.")
    return messages


def legacy_record(sample, label, tracer, areas=(), corrected=None, matrix=None, error=None, matrix_diagnostics=None):
    """Adapt established MS outputs, reconstructing areas with the actual operator.

    The legacy solver returns one estimate even if the composition is not
    uniquely determined. Report only identified fractions in that situation.
    An optional per-metabolite dictionary reuses the diagnostics of the
    unchanged correction matrix, not the sample-specific composition.
    """
    from .identifiability import space
    record = dict(sample=sample, metabolite=label[0], derivative=label[1],
                  dataset="MS", tracer_order=[tracer], role="result")
    if len(label)>2:
        record["resolution"] = label[2]
    if error or corrected is None:
        return dict(record, error=error or "No corrected distribution.")
    y, A, x = np.asarray(areas, float), np.asarray(matrix, float), np.asarray(corrected[0], float)
    if (y.ndim != 1 or not np.isfinite(y).all() or np.any(y < 0) or y.sum() <= 0
            or not np.isfinite(x).all() or np.any(x < 0) or x.sum() <= 0
            or A.shape != (len(y), len(x))):
        return dict(record, error="No valid corrected distribution. Check the peak areas.")
    p = A @ x
    if not np.isfinite(p).all() or p.sum() <= 0:
        return dict(record, error="No valid reconstructed signal.")
    if matrix_diagnostics is None:
        matrix_diagnostics = space(A)[1]
    elif not matrix_diagnostics:
        matrix_diagnostics.update(space(A)[1])
    H = np.vstack([np.ones(len(x)), A - np.outer(p/p.sum(), A.sum(axis=0))])
    basis, diag = space(H, full_rank_hint=(
        matrix_diagnostics["rank"] == len(x) and not matrix_diagnostics["ill_conditioned"]))
    def quantity(name, c):
        fixed = diag["rank"] == len(x) or (
            np.linalg.norm(c - basis.T @ (basis @ c)) < 1e-8 * max(1, np.linalg.norm(c)))
        return dict(quantity=name, fraction=float(c @ x / x.sum()) if fixed else None,
                    status="identified" if fixed else "ambiguous")
    quantities = [quantity(f"precursor/{tracer}={i}", c) for i, c in enumerate(np.eye(len(x)))]
    if len(x)>1:
        quantities.append(quantity(f"precursor/enrichment/{tracer}", np.arange(len(x))/(len(x)-1)))
    # Each returned record owns its diagnostic values.
    rawdiag = dict(matrix_diagnostics, singular_values=list(matrix_diagnostics["singular_values"]))
    return dict(record, fit="Legacy MS (nonnegative least squares)", matrix=rawdiag,
                composition=diag, quantities=quantities,
                channels=[dict(fragment="MS", precursor="all", product=f"Label count {i}",
                               area=float(v), predicted=float(w), residual=float(v-w))
                          for i,(v,w) in enumerate(zip(y,p))])


def _e(value):
    """Escape user-provided text before placing it in the HTML report."""
    return escape(str(value), quote=True)


def _badge(label, kind="neutral"):
    return f'<span class="badge {kind}">{_e(label)}</span>'


def _info(d):
    if not d["total"]:
        return "Not assessed"
    if d["identified"] == d["total"]:
        return "All identified"
    if d["identified"] + d["limited"] == d["total"]:
        return "Fixed at fitted constraints"
    return "Partially identified" if d["identified"] or d["limited"] else "Not identified"


def _fit(d, threshold):
    v = d["maximum"]
    if d.get("partial"):
        return "Partial correction", "warn"
    return ("Not corrected", "bad") if v is None else (
        ("Review fit", "warn") if v > threshold else ("Within threshold", "good"))


def _table(headers, rows, cls=""):
    """Render already escaped cell contents with labelled table columns."""
    return ('<div class="table-wrap"><table class="' + cls + '"><thead><tr>' +
            "".join(f"<th scope='col'>{_e(h)}</th>" for h in headers) +
            "</tr></thead><tbody>" + "".join("<tr>"+"".join(f"<td>{v}</td>" for v in row)+"</tr>" for row in rows) +
            "</tbody></table></div>")


def _channel_label(r):
    """Identify a measurement by acquisition, ion and gate labels."""
    return (r.get("dataset", "") or "", r.get("fragment") or "MS", r.get("precursor") or "all",
            r.get("product", ""))


def _acquisition(record):
    """Describe which types of channels actually contributed to a fit."""
    rows = record.get("channels", []) or record.get("missing_channels", [])
    modes = []
    if any((r.get("fragment") or "MS") == "MS" for r in rows):
        modes.append("MS")
    if any((r.get("fragment") or "MS") != "MS" and r.get("precursor") in ("all", "", None) for r in rows):
        modes.append("MS/MS (all precursors)")
    if any((r.get("fragment") or "MS") != "MS" and r.get("precursor") not in ("all", "", None) for r in rows):
        modes.append("MS/MS (selected precursors)")
    return " + ".join(modes) or "—"


def _fraction_plot(quantities):
    """Draw identified values or feasible intervals on a common 0–1 scale."""
    rows = []
    for q in quantities:
        value, lo, hi = (_number(q.get(k)) for k in ("fraction", "lower", "upper"))
        def percent(v):
            return 100*max(0, min(1, v))
        if _fixed(q) and value is not None:
            marker = f'<span class="fraction-point" style="left:{percent(value):.7f}%"></span>'
        elif lo is not None and hi is not None:
            marker = f'<span class="fraction-range" style="left:{percent(lo):.7f}%;width:{max(.2, percent(hi)-percent(lo)):.7f}%"></span>'
        else:
            marker = '<span class="unresolved">Not determined</span>'
        rows.append(f'<div class="fraction-line"><span>{_e(q["quantity"].split("/")[-1])}</span><div class="fraction-axis">{marker}</div><span class="fraction-value">{_fmt(value) if value is not None else _fmt(lo)+" – "+_fmt(hi) if lo is not None and hi is not None else "—"}</span></div>')
    return '<div class="fraction-plot"><p class="muted"><span class="dot-key"></span> Identified fraction &nbsp; <span class="range-key"></span> Feasible range</p><div class="fraction-line axis-label"><span></span><div><span>0</span><span>0.5</span><span>1</span></div><span></span></div>'+''.join(rows)+'</div>'


def _quantity_label(q):
    name = q.get("quantity", "")
    return name.replace("/enrichment/", " / mean enrichment / ").replace("/", " / ")


def _quantity_rows(quantities):
    """Format value, compatible interval and human-readable identifiability status."""
    for q in quantities:
        val = q.get("fraction")
        lo, hi = q.get("lower"), q.get("upper")
        interval = f'{_fmt(lo)} – {_fmt(hi)}' if lo is not None and hi is not None else "—"
        label = q.get("status", "")
        if label == "ambiguous":
            label = "Not uniquely identified"
        elif label == "constraint-limited":
            label = "Fixed at fitted constraints"
        yield [_e(_quantity_label(q)), _fmt(val), interval, _e(label)]


def _detail(record, d, i, title, threshold):
    """Render one sample and ion with its fit, isotopic quantities and measured channels."""
    quantities = record.get("quantities", [])
    enrich = [q for q in quantities if q["quantity"].startswith("precursor/enrichment/")]
    precursor = [q for q in quantities if _precursor(q)]
    parts = [f'<details class="record" id="detail-{i}" data-index="{i}"><summary><span><b>{_e(title)}</b>'
             f'<small>{_e(record.get("sample",""))} · {_e(record.get("dataset","") or _acquisition(record))} · {_e(record.get("role","result").capitalize())}</small></span>'
             f'<span class="summary-right"><span class="fit-badge">{_badge(*_fit(d, threshold))}</span>'
             f'{_badge(_info(d))}</span></summary><div class="detail-body">']
    parts.append('<p class="notice fit-advice"'+("" if _fit(d,threshold)[1]=="warn" else " hidden")+'>The reconstructed signal differs from the measurements above the review threshold. Check peak integration, interference, tracer purity, resolution and the method definition. For combined fits, also check whether the acquisitions describe the same population.</p>')
    if record.get("error"):
        parts.append(f'<p class="notice">{_e(record["error"])}</p>')
    if record.get("internal_only"):
        parts.append(f'<p class="notice">Precursor amount not quantifiable for: {_e(", ".join(record["internal_only"]))}. '
                     'The other spectra cannot account for this signal. Only the distribution within the spectrum is reported.</p>')
    if record.get("set_aside"):
        parts.append(f'<p class="notice">Spectrum not used in the fit: {_e(", ".join(record["set_aside"]))}. '
                     'A common fit was not obtained. The reported composition uses the other spectra; check all measurements.</p>')
    if record.get("resolution") is not None:
        parts.append(f'<p>Local resolution: {_e(record["resolution"])}</p>')
    if d["missing"]:
        parts.append(f'<p class="notice">{d["missing"]} explicitly blank channel(s), excluded from the fit. A blank is not a measured zero.</p>')
    if d.get("bounds_fallback"):
        parts.append('<p class="notice">Some feasible ranges use relaxed constraints or conservative limits because of numerical difficulties.</p>')
    if d["conditioning"]:
        parts.append('<p class="notice">Numerical sensitivity: at least one matrix is ill-conditioned. Small measurement errors can be amplified.</p>')
    if quantities:
        parts.append('<h4>Precursor labeling</h4>')
        if precursor:
            parts.append(_fraction_plot(precursor))
        parts.append(_table(["Quantity", "Fraction", "Feasible range", "Information"], _quantity_rows(precursor + enrich)))
        remaining = [q for q in quantities if not _precursor(q) and not q["quantity"].startswith("precursor/enrichment/")]
        if remaining:
            parts.append('<details class="nested"><summary>Other corrected quantities (nominal sums, marginals, fragment and transition information)</summary>'+_table(["Quantity","Fraction","Feasible range","Information"], _quantity_rows(remaining))+'</details>')
    if d["groups"]:
        parts.append('<h4>Measured and reconstructed signals</h4><p class="muted"><span class="legend measured"></span> Measured &nbsp; <span class="legend fitted"></span> Reconstructed. Bars show areas relative to the measured total within each response group.</p>')
    for group in d["groups"]:
        total = group["total"]
        usage = record.get("group_status", {}).get(group["name"], "")
        parts.append(f'<section class="group"><div class="group-title"><b>{_e(group["name"])}</b><span>{_e(usage)}</span><span>Measured total: {_fmt(total)} · Max. residual: {_pct(100*group["maximum"] if group["maximum"] is not None else None)}% · RMS: {_pct(100*group["rms"] if group["rms"] is not None else None)}%</span></div>')
        rows = []
        for r in group["rows"]:
            y, p = _number(r.get("area")), _number(r.get("predicted"))
            delta = y-p if y is not None and p is not None else None
            def bar(v):
                return min(100, max(0, v/total*100)) if total and v is not None else 0
            bars = f'<div class="bars"><span class="measured" style="width:{bar(y):.6f}%"></span><span class="fitted" style="width:{bar(p):.6f}%"></span></div>'
            rows.append([*map(_e,_channel_label(r)), _fmt(y), _fmt(p), _fmt(delta),
                         _pct(delta/total*100 if total and delta is not None else None), bars])
        parts.append(_table(["Dataset","Ion / fragment","Q1 selection","Channel used for correction","Measured area","Reconstructed area","Residual","Residual (%)","Relative signal"], rows, "signals")+"</section>")
    if d["missing"]:
        parts.append('<h4>Explicitly missing measurements</h4>'+_table(["Dataset","Ion / fragment","Q1 selection","Channel"], [list(map(_e,_channel_label(r))) for r in record["missing_channels"]]))
    if record.get("matrix") or record.get("composition"):
        rows = []
        for key,label in (("matrix","Calibrated response"),("composition","Composition information")):
            m = record.get(key,{})
            if m:
                rows.append([label, f'{_e(m.get("rank","—"))} / {_e(m.get("states","—"))}', _fmt(m.get("condition")),
                             _e("Insufficient independent constraints" if m.get("warning")=="rank deficient" else "Numerically sensitive" if m.get("warning")=="ill-conditioned" else "No conditioning warning")])
        parts.append('<details class="nested"><summary>Matrix diagnostics</summary><p class="muted">Rank is the number of independent constraints. A reduced rank may still permit some fractions or enrichments to be identified. The condition number is shown only for full-column-rank matrices.</p>'+_table(["Operator","Rank / states","Condition number","Interpretation"],rows)+f'<p>Fit: {_e(record.get("fit","—"))}</p></details>')
    parts.append('</div></details>')
    return "".join(parts)


STYLE = """
.fraction-plot{max-width:750px;padding:4px 10px 12px;border:1px solid #dce5eb;border-radius:6px;margin-bottom:12px}.fraction-line{display:grid;grid-template-columns:minmax(105px,155px) minmax(100px,1fr) 145px;align-items:center;gap:12px;padding:5px 0;font-size:12px;font-variant-numeric:tabular-nums}.fraction-axis{position:relative;height:13px;border-left:1px solid #c5d3d9;border-right:1px solid #c5d3d9;background:linear-gradient(to right,#f1f5f7 49.7%,#beced7 50%,#f1f5f7 50.3%);border-radius:3px}.fraction-point{position:absolute;height:10px;width:10px;border-radius:50%;background:#007f83;top:1.5px;transform:translateX(-50%)}.fraction-range{position:absolute;background:#d9a14d;height:6px;top:3.5px;border-radius:2px}.fraction-value{text-align:right}.unresolved{color:#7b8994;display:block;text-align:center;font-size:10px;line-height:13px}.axis-label div{display:flex;justify-content:space-between;color:#547084}.dot-key,.range-key{display:inline-block;width:10px;height:10px;background:#007f83;border-radius:50%;vertical-align:middle}.range-key{width:20px;height:6px;background:#d9a14d;border-radius:2px}.fraction-line>span:first-child{overflow-wrap:anywhere}@media(max-width:600px){.fraction-line{grid-template-columns:90px minmax(60px,1fr) 80px;gap:6px}}
:root{color-scheme:light;--ink:#172b3d;--muted:#547084;--line:#dce5eb;--navy:#17354b;--teal:#007f83;--bg:#f4f7f9;font-family:system-ui,-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;color:var(--ink);font-size:14px}
*{box-sizing:border-box}body{margin:0;background:var(--bg)}header{background:var(--navy);color:#fff;padding:32px max(24px,calc((100vw - 1300px)/2));border-bottom:5px solid #35b1ad}header p.run-context{margin-top:7px;color:#a6e2de;font-size:12px;max-width:none}header .brand{font-weight:750;font-size:15px;letter-spacing:.07em;color:#a6e2de;margin-bottom:12px}h1{font-size:30px;margin:0 0 7px;letter-spacing:-.025em}header p{margin:0;max-width:80ch;color:#d9e8f0}main{max-width:1300px;margin:0 auto;padding:24px}h2{font-size:20px;letter-spacing:-.02em;margin:28px 0 12px}h3{margin:0 0 8px}h4{font-size:15px;margin:22px 0 8px}p{line-height:1.55}.muted,small{color:var(--muted)}small{display:block;font-weight:400;margin-top:3px}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px}.card,.panel,.record{background:white;border:1px solid var(--line);border-radius:8px}.card{padding:16px;border-top:3px solid #8da7b7;min-height:110px}.card.review{border-top-color:#db9b45}.card strong{display:block;font-size:29px;font-weight:720;letter-spacing:-.03em;margin:4px 0}.card span{font-size:13px;font-weight:650}.card small{font-size:12px}.panel{padding:16px;margin:10px 0}.callout{border-left:4px solid var(--teal);background:#e8f5f4;padding:12px 16px;border-radius:4px;line-height:1.6;margin-top:16px}.notice{border-left:3px solid #c78e38;background:#fff6e8;padding:10px 12px}.controls{display:flex;align-items:end;gap:12px;flex-wrap:wrap;margin:15px 0}.controls label{display:flex;flex-direction:column;gap:5px;font-weight:600;font-size:12px;color:var(--muted)}input,select,button{font:inherit;color:var(--ink);background:white;border:1px solid #b9c9d3;border-radius:5px;padding:8px 10px;max-width:100%}input[type=number]{width:100px}input[type=search]{width:250px}button{cursor:pointer}button:hover{background:#eaf4f5}a{color:#006e79;font-weight:650;text-decoration:none}a:hover{text-decoration:underline}.table-wrap{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:13px}th{text-align:left;color:#486476;background:#f0f5f7;white-space:nowrap;font-size:12px}th,td{padding:9px 10px;border-bottom:1px solid #e8eef2;vertical-align:middle}tbody tr:hover{background:#f8fbfc}td{overflow-wrap:anywhere}.badge{display:inline-block;font-size:11px;font-weight:650;padding:4px 8px;border-radius:5px;line-height:1.4;background:#eaf0f4;color:#41596b;white-space:normal}.good{color:#006657;background:#ddf4ec}.warn{color:#87510c;background:#fff0d6}.bad{color:#a12737;background:#fbe5e8}.record{margin:9px 0;scroll-margin-top:12px}.record>summary{cursor:pointer;display:flex;gap:12px;align-items:center;padding:15px;list-style:none}.record>summary:before{content:'›';font-size:24px;line-height:1;color:#6b8898}.record[open]>summary:before{transform:rotate(90deg)}.summary-right{margin-left:auto;display:flex;gap:6px;flex-wrap:wrap;justify-content:end}.detail-body{border-top:1px solid var(--line);padding:10px 16px 18px}.nested{margin:12px 0;padding:10px;background:#f6f9fa;border:1px solid var(--line);border-radius:5px}.nested summary{cursor:pointer;font-weight:650}.nested[open] summary{margin-bottom:10px}.group{margin:12px 0;border:1px solid var(--line);border-radius:5px;overflow:hidden}.group-title{padding:9px 10px;display:flex;gap:16px;flex-wrap:wrap;background:#e9f2f4}.group-title span{color:var(--muted);font-size:12px}.bars{width:100px;background:#edf2f4;border-radius:3px;display:grid;gap:2px;min-height:16px;padding:2px}.bars span{height:5px;border-radius:2px;display:block}.measured{background:#267b9d}.fitted{background:#d88438}.legend{width:13px;height:7px;display:inline-block;border-radius:2px;vertical-align:middle}.signals td:nth-child(n+5):nth-child(-n+8){text-align:right;white-space:nowrap}pre{white-space:pre-wrap;overflow-wrap:anywhere;line-height:1.5;font-size:12px}footer{color:var(--muted);padding:20px 0;border-top:1px solid var(--line);margin-top:30px;font-size:12px}[hidden]{display:none!important}.subtle{font-weight:400;color:var(--muted)}#match-count{align-self:center;color:var(--muted)}@media(max-width:600px){main{padding:12px}header{padding:20px}h1{font-size:25px}.summary-right{max-width:48%}.card{min-height:95px}.controls input[type=search]{width:190px}}@media print{body{background:white}header{background:white;color:#172b3d;padding:12px;border-bottom:1px solid #ccc}header p,header p.run-context{margin-top:7px;color:#a6e2de;font-size:12px;max-width:none}header .brand{color:#172b3d}.controls,button{display:none!important}main{padding:0}.record{break-inside:avoid-page}.table-wrap{overflow:visible}table{font-size:9px}td,th{padding:3px}a{color:inherit}.cards{grid-template-columns:repeat(3,1fr)}}
"""
SCRIPT = """
(function(){
const rows=Array.from(document.querySelectorAll('tr.overview-row'));
const threshold=document.getElementById('threshold'), search=document.getElementById('search'), fit=document.getElementById('fit'), info=document.getElementById('info'), scope=document.getElementById('scope');
function update(){
 const t=threshold.validity.valid && threshold.value!==''?Number(threshold.value)/100:Number(threshold.defaultValue)/100, query=search.value.toLowerCase().trim();
 let shown=0, review=0;
 rows.forEach(r=>{
   const d=document.getElementById('detail-'+r.dataset.index), v=r.dataset.maximum===''?null:Number(r.dataset.maximum);
   const status=r.dataset.partial==="yes"? "Partial correction":v===null?'Not corrected':v>t?'Review fit':'Within threshold';
   const kind=status==='Not corrected'?'bad':status==='Within threshold'?'good':'warn';
   [r,d].forEach(el=>{const b=el.querySelector('.fit-badge .badge');b.textContent=status;b.className='badge '+kind;});
   d.querySelector('.fit-advice').hidden=status!=='Review fit';
   if(r.dataset.role!=='comparison' && (status!=='Within threshold'||r.dataset.missing!=='0'||r.dataset.condition==='yes'))review++;
   const show=(!query||r.dataset.search.includes(query))&&(fit.value==='all'||fit.value===status||(fit.value==='Needs review'&&(status!=='Within threshold'||r.dataset.missing!=='0'||r.dataset.condition==='yes')))&&(info.value==='all'||info.value===r.dataset.info)&&(scope.value==='all'||r.dataset.role!=='comparison');
   r.hidden=!show;d.hidden=!show;if(show)shown++;
 });
 document.getElementById('review-count').textContent=review;
 document.getElementById('match-count').textContent=shown+' of '+rows.length+' entries';
}
[threshold,search,fit,info,scope].forEach(e=>e.addEventListener('input',update));
document.querySelectorAll('a.detail-link').forEach(a=>a.addEventListener('click',()=>{document.querySelector(a.getAttribute('href')).open=true;}));
document.getElementById('expand').addEventListener('click',()=>document.querySelectorAll('.record:not([hidden])').forEach(d=>d.open=true));
document.getElementById('collapse').addEventListener('click',()=>document.querySelectorAll('.record').forEach(d=>d.open=false));
update();
})();
"""


def write_qc_report(path, results, *, settings=None, residual_threshold=0.01):
    """Write one offline HTML file from correction results; return its path.

    The threshold is a fraction of the measured total per group (default 1%).
    It is an exploratory display threshold, not a significance or acceptance
    criterion. The numerical results are neither recomputed nor changed.
    """
    from . import __version__
    path = Path(path)
    threshold = _number(residual_threshold)
    if path.suffix.lower() != ".html" or threshold is None or threshold < 0:
        raise ValueError("Choose an HTML report path and a finite nonnegative threshold.")
    records = _records(results)
    summary = [(r, diagnostics(r)) for r in records]
    primary = [(r,d) for r,d in summary if r.get("role") != "comparison"]
    multi = any(r.get("dataset") not in (None, "", "MS") or r.get("role") == "comparison" for r,d in summary)
    samples = sorted({str(r.get("sample","")) for r,d in primary})
    analytes = {str(r.get("metabolite","")) for r,d in primary}
    review = sum(bool(d["maximum"] is None or d["maximum"]>threshold or d["missing"] or d["conditioning"] or d["partial"] or d["bounds_fallback"]) for r,d in primary)
    complete = sum(d["total"]>0 and d["identified"]==d["total"] for r,d in primary)
    cards = [("Samples",len(samples),"Unique sample identifiers"),("Metabolites",len(analytes),"Unique metabolite names"),
             ("Result entries",len(primary),"Final and skipped entries; no comparisons" if multi else "Sample–metabolite combinations"),("Entries to review",review,"Fit, missing measurements or conditioning"),
             ("Fully identified precursors",complete,"All isotope-count fractions identified"),
             ("Blank channels",sum(d["missing"] for r,d in primary),"Explicitly blank measurement rows")]
    card_html = "".join(f'<div class="card {"review" if i==3 else ""}"><span>{_e(label)}</span><strong {"id=review-count" if i==3 else ""}>{v}</strong><small>{_e(note)}</small></div>' for i,(label,v,note) in enumerate(cards))
    overview, details = [], []
    for i,(r,d) in enumerate(summary,1):
        title=str(r.get("metabolite","Metabolite")) + (f' [{r["derivative"]}]' if r.get("derivative") else "")
        sample, dataset, role = str(r.get("sample","")),str(r.get("dataset","")),r.get("role","result")
        mx=d["maximum"]
        attrs = dict(index=i, maximum="" if mx is None else mx, role=role, missing=d["missing"], condition="yes" if d["conditioning"] or d["bounds_fallback"] else "no", partial="yes" if d["partial"] else "no", info=_info(d), search=" ".join([sample,title,dataset]).lower())
        td = [f'<a class="detail-link" href="#detail-{i}">{_e(title)}</a>',_e(sample),*([_e(dataset or "—")] if multi else []),_e(_acquisition(r)),*([_e(role.capitalize())] if multi else []),
              f'<span class="fit-badge">{_badge(*_fit(d,threshold))}</span>',_pct(mx*100 if mx is not None else None),
              f'{d["identified"]}/{d["total"]}' if d["total"] else "—",_badge(_info(d)),
              str(d["missing"]),_badge("Review","warn") if d["conditioning"] else "—"]
        overview.append('<tr class="overview-row" '+" ".join(f'data-{k}="{_e(v)}"' for k,v in attrs.items())+'>'+''.join(f'<td>{v}</td>' for v in td)+'</tr>')
        details.append(_detail(r,d,i,title,threshold))
    headers=["Metabolite","Sample",*(["Dataset"] if multi else []),"Acquisition",*(["Role"] if multi else []),"Fit review","Max. residual (%)","Identified fractions","Precursor information","Blanks","Conditioning"]
    def select(id, choices):
        return f'<select id="{id}">'+''.join(f'<option value="{_e(v)}">{_e(l)}</option>' for v,l in choices)+'</select>'
    settings_html = _e(json.dumps(settings or {}, default=str, indent=2, ensure_ascii=False))
    setting_rows = []
    for key, value in (settings or {}).items():
        if isinstance(value, dict):
            value = ", ".join(f"{k}: {v}" for k, v in value.items())
        elif isinstance(value, list):
            value = "; ".join(str(item) for item in value)
        setting_rows.append([_e(key.replace("_", " ").capitalize()), _e(value if value is not None else "Not specified")])
    settings_summary = _table(["Setting", "Value"], setting_rows) if setting_rows else "<p>No run settings supplied to the report writer.</p>"
    context = settings or {}
    source = context.get("measurements") or context.get("Measurements")
    if isinstance(context.get("datasets"), (list, tuple)):
        names = [str(Path(d["measurements"]).name) if isinstance(d, dict) and d.get("measurements") else str(d) for d in context["datasets"]]
        source = ", ".join(names)
    run_context = (f'<p class="run-context"><b>Source:</b> {_e(source)}</p>' if source else "")
    if context.get("Data"):
        run_context += f'<p class="run-context"><b>{_e(context["Data"])}</b></p>'
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>IsoCor | Quality control report</title><style>{STYLE}</style></head>
<body><header><div class="brand">IsoCor · {__version__}</div><h1>Quality control report</h1><p>Review measurement consistency, reconstruction and the isotopic information supported by your data.</p>{run_context}</header>
<main><section aria-label="Overview"><h2>Correction overview</h2><div class="cards">{card_html}</div>
<div class="callout"><b>Two different questions.</b> Fit quality asks whether the model reconstructs the measured signals. Identifiability asks which corrected fractions are uniquely supported by those signals. A good fit does not demonstrate that the data, atom mapping, tracer settings or ion definitions are correct. A partially identified distribution is not necessarily a poor measurement.</div></section>
<h2>Review results</h2><div class="panel"><div class="controls"><label>Search sample or metabolite<input id="search" type="search" placeholder="Search…"></label><label>Fit status{select("fit",[("all","All"),("Needs review","Needs review (any reason)"),("Review fit","Review fit"),("Partial correction","Partial correction"),("Within threshold","Within threshold"),("Not corrected","Not corrected")])}</label><label>Precursor information{select("info",[("all","All")]+[(v,v) for v in ["All identified","Partially identified","Not identified","Fixed at fitted constraints","Not assessed"]])}</label><label {"" if multi else "hidden"}>Entries{select("scope",[("primary","Final results"),("all","Include individual fits")])}</label><label>Review threshold (%)<input type="number" id="threshold" min="0" step="any" value="{threshold*100:.12g}"></label><span id="match-count"></span></div>
<p class="muted">Maximum residual = largest absolute difference between measured and reconstructed areas, divided by the total measured area in its own response group. The adjustable threshold is a screening aid, not a statistical test. It changes only the report display. Partial corrections, blanks and numerical sensitivity also trigger review, regardless of the residual.</p>
<div class="table-wrap"><table><thead><tr>{''.join(f'<th scope="col">{_e(h)}</th>' for h in headers)}</tr></thead><tbody>{''.join(overview)}</tbody></table></div></div>
<h2>Detailed results</h2><p class="muted">Expand an entry or select its metabolite in the table. Fractions are on a 0–1 scale; feasible ranges describe compatible compositions, not confidence intervals. A dash means not available, never zero. Very small nonzero residual percentages are indicated by a limit; precise residuals are in the numerical output.</p>
<div class="controls"><button id="expand" type="button">Expand visible entries</button><button id="collapse" type="button">Collapse all</button></div>{''.join(details)}
<h2>Interpretation and provenance</h2><div class="panel"><p>Explicit blank areas are excluded. Rows entirely absent from the source file cannot be inferred here. Reported constraints and numerical diagnostics refer to the supplied acquisition and correction model. Residuals cannot detect every systematic error, and independently scaled groups must describe the same underlying labeling distribution when combined. Confirm ion compositions and atom numbering, particularly for multiple datasets. The report does not replace experimental replicates, standards or analytical quality control.</p>
<details class="nested"><summary>Correction settings and source files</summary>{settings_summary}<details class="nested"><summary>Machine-readable settings</summary><pre>{settings_html}</pre></details></details></div>
<footer>Generated by IsoCor {__version__}. Self-contained HTML · no external resources. Open the numerical result files for export and downstream analysis.</footer></main><script>{SCRIPT}</script></body></html>"""
    path.write_text(page, encoding="utf-8")
    return path


def save_qc_report(path, results, *, settings=None):
    """Save an automatic sidecar and preserve numerical outputs on a file I/O error."""
    try:
        result = write_qc_report(path, results, settings=settings)
    except OSError as exc:
        # Workers must not invoke GUI logging handlers (Tk is main-thread only).
        warnings.warn(f"Could not save quality control report: {exc}", RuntimeWarning, stacklevel=2)
        return None
    return result
