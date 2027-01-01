"""HTML rendering of MS method design results."""
def _html(report):
    """Render a self-contained, printable comparison using the correction report style."""
    from isocor.reports.html import STYLE, _table, _e
    from isocor.workflows.ms_method_design import GOALS
    import json
    p = report["plan"]
    def table(headers, rows):
        return _table(headers, [[_e("—" if v is None else f"{v:.6g}" if isinstance(v,float)
                                   else str(v)) for v in row] for row in rows])
    parts = ['<!doctype html><html lang="en"><meta charset="utf-8"><title>IsoCor | MS method design</title>',
             '<style>'+STYLE+'</style><header><div class="brand">IsoCor · MS method designer</div><h1>',
             _e(p["ion"]["name"]), '</h1><p>Requested information · ',
             _e(", ".join(GOALS.get(k,k) for k in p["goals"])), '</p></header><main>',
             '<h2>Comparison</h2><div class="panel">',
             table(["Design","Determined in all patterns","Channels","Retained","Within budget","Failed or partial simulations"],
                   [(r["name"],f'{r["identified"]} / {r["total"]}',r["channels"],len(r["retained"]),
                     r["within_budget"],r["failed"]) for r in report["results"]]),
             '</div><p class="notice">Patterns 1–3 represent independent 50% labeling and two simulated mixtures. '
             'Results can depend on composition and scaling. Confirm the atom map, response and sensitivity experimentally. '
             'Each channel is one integrated area. The instrument may collect several in one scan.</p>',
             '<p>Each acquisition has its own scale. Separate Q1 spectra also have independent scales when selected. '
             'Reduction removes channels in reverse order while preserving the quantities determined across all patterns. '
             'Precision and ranges refer to the full design. Ranges describe ambiguity in noiseless data. '
             'Natural columns list single substitutions from the light background per stage. Noise simulations use independent lognormal errors. SD and RMSE are in fraction units.</p>']
    parts += ["<h2>Acquisitions</h2>",table(["ID","Mode","Fragment","Q1","MS / product","Independent Q1 scales"],
             [(i, {"MS":"MS","all":"MS/MS · all","selected":"MS/MS · selected"}[c["mode"]],
               c.get("fragment",""), c.get("windows") or c.get("precursor") or ("Nominal" if c["mode"]=="selected" else "—"),
               c.get("product") or "Nominal",c.get("separate",False)) for i,c in enumerate(p["candidates"],1)])]
    if report["scans"]:
        parts.append("<h2>Resolution scan</h2>")
        total = report["results"][0]["total"]
        for scan in report["scans"]:
            parts.append(f'<div class="fraction-line"><span>A{scan["candidate"]} · {scan["resolution"]:g}</span>'
                         f'<meter min="0" max="{total}" value="{scan["identified"]}" style="width:100%"></meter>'
                         f'<span>{scan["identified"]} / {total} determined</span></div>')
        parts += [table(["Candidate","Stage","Resolution","Channels","Determined"],
                  [[s[k] for k in ("candidate","stage","resolution","channels","identified")] for s in report["scans"]])]
    if report["additions"]:
        parts += ["<h2>Individual channels to restore</h2>",table(["Candidate","Original row","New quantities"],
                  [(s["candidate"],s["full_row"],", ".join(s["gained"])) for s in report["additions"]])]
    if report["suggestions"]:
        parts += ["<h2>Additional information</h2>",table(["Starting acquisition","Combination","New quantities"],
                  [(s["start"],s["combination"],", ".join(s["gained"])) for s in report["suggestions"]])]
    for r in report["results"]:
        parts += ['<details class="record"><summary>'+_e(r["name"])+'</summary><div class="detail-body">',
                  "<p>Retained channels · "+_e(", ".join("%s #%d"%tuple(r["references"][i-1]) for i in r["retained"]))+"</p>",
                  table(["Pattern","Quantity","Determined","True","Lower","Upper","Estimates","Mean","SD","RMSE"],
                        [d.values() for d in r["details"]]),"</div></details>"]
    for i, rows in enumerate(report["measurements"],1):
        keys = list(dict.fromkeys(k for row in rows for k in row if k not in ("area","sample","metabolite")))
        parts += [f"<h2>A{i} · Theoretical measurements</h2>",table(["#"]+keys+["Natural Q1", "Natural MS / product"],
                  [[j]+[r.get(k,"") for k in keys]+list(report["background"][i-1][j-1]) for j,r in enumerate(rows,1)])]
    return "".join(parts)+"<h2>Design settings</h2><pre>"+_e(json.dumps({k:v for k,v in p.items() if k!="isotopes"},indent=2))+"</pre></main></html>"

