"""Interpret analytical method records and identify corrected isotopic species.

Method records describe the measured ions, fragmentation and acquisition
settings independently of samples and peak areas.
"""
from collections import defaultdict
from isocor.base import require, composition
from isocor.diagnostics import numeric_input
from isocor.acquisition.measurements import identifier
from isocor.correctors.generalized import GeneralizedMetaboliteCorrector, _freeze

# Accepted ion and fragment properties. Tracer settings belong to a correction run.
ION = {"charge", "mz", "resolution", "reference", "model", "formula"}
METHOD = ION | {"metabolite", "name", "inchi", "fragment", "derivative_formula",
                "fragment_derivative", "atoms", "conditional_fit", "molecule_id",
                "fragment_inchi", "precursor_resolution", "precursor_model",
                "precursor_reference", "derivative"} | {"fragment_" + k for k in ION}


def field(rows, key, default=""):
    """Return a shared property after checking consistency across nonempty rows."""
    values = {r[key] for r in rows if r.get(key)}
    require(
        len(values) <= 1, "Conflicting " + key + " values. Use one precursor per file."
    )
    return next(iter(values), default)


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
        try:
            charge = int(value("charge"))
            if not charge:
                raise ValueError
        except (TypeError, ValueError, OverflowError):
            raise ValueError(f"{prefix}charge: enter a nonzero signed integer "
                             f"(received {value('charge')!r}, e.g. 1 or -2).") from None
        d = {"charge": charge}
        for k in ("mz", "resolution", "reference", "model"):
            if value(k):
                d[k] = value(k) if k == "model" else numeric_input(value(k), prefix + k, positive=True)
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
            k = sum(n * k for n, k in zip(b, e.nominal_delta.values()))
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


def method_rows(plan, number):
    """Materialize one candidate as an independent correction method."""
    c = plan["candidates"][number-1]
    row = dict(plan["ion"])
    if c["mode"] != "MS":
        row.update(next(f for f in plan["fragments"] if f["fragment"] == c["fragment"]))
    for stage, prefix in (("product", "" if c["mode"]=="MS" else "fragment_"),
                          ("precursor", "precursor_")):
        row.update({prefix+k: str(v) for k,v in c.get(stage, {}).items()})
    return [{k:str(v) for k,v in row.items() if v != ""}]
