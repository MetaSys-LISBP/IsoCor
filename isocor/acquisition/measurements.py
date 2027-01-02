"""Validation, assignment and representation of measured and theoretical peaks."""
import math
from collections import defaultdict
import numpy as np
from isocor.base import require, positive, isotope_count_inchi
from isocor.diagnostics import numeric_input
from isocor.acquisition.resolution import RES_FORMULAS
from decimal import Decimal, InvalidOperation


def isotopologue_index(value):
    """Return an exact nonnegative integer, never truncate a fractional index."""
    try:
        index = Decimal(str(value).strip())
        if not index.is_finite() or index < 0 or index != index.to_integral_value():
            raise ValueError
        return int(index)
    except (InvalidOperation, ValueError, OverflowError):
        raise ValueError(f"Invalid isotopologue index {value!r}. Enter a nonnegative integer.") from None


def peak_area(value):
    """Convert a measured peak area to a finite nonnegative float."""
    try:
        area = float(value)
        if not math.isfinite(area) or area < 0:
            raise ValueError
        return area
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"Invalid area {value!r}. Enter a finite nonnegative intensity. Use 0 for a measured zero, not for an omitted measurement.") from None


def area_vector(values):
    """Validate a measured spectrum before invoking the v2 solver."""
    areas = [peak_area(v) for v in values]
    if not areas or not math.isfinite(sum(areas)) or sum(areas) <= 0:
        raise ValueError("Check peak areas. The measured total must be positive and finite.")
    return areas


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

def identifier(e, base, f, counts):
    """Append the isotope-count layer to the supplied precursor or product InChI."""
    return isotope_count_inchi(base, e.parent if f is None else e.parts[f][0],
                               e.tr, e.db, counts)


def targets(e, f, base):
    """Calculate nominal shifts, exact tracer m/z values and identifiers.

    These are the target peaks of ideal tracer isotopologues. The full
    natural isotope and impurity clusters enter the correction matrix later."""
    spec = e.q if f is None else e.fragments[f]
    peaks = defaultdict(set)
    for v in set(e.counts(state, f) for state in e.states):
        exact = sum(n * m for n, m in zip(v, e.delta.values()))
        nominal = sum(n * k for n, k in zip(v, e.nominal_delta.values()))
        x = spec["mz"] + exact / e.mass_scale / abs(spec["charge"])
        peaks[nominal, x].add(identifier(e, base, f, v))
    return [(n, x, " | ".join(sorted(ids))) for (n, x), ids in sorted(peaks.items())]


def groups(peaks, spec):
    """Group theoretical tracer targets by nominal mass or resolution.

    At finite resolving power merge intersecting extraction regions.
    This conservative grouping avoids assigning the same mass to multiple
    automatically generated observations. Explicit integration limits can
    describe other acquisition conventions."""
    if spec.get("resolution"):
        peaks = sorted(peaks, key=lambda peak: peak[1])
    result = []
    for n, x, ids in peaks:
        if spec.get("resolution"):
            width = RES_FORMULAS[spec.get("model", "constant")](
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
            result[-1][0] = min(result[-1][0], lo)
            result[-1][1] = max(result[-1][1], hi)
            result[-1][3].append(x)
            result[-1][4].append(ids)
        else:
            result.append([lo, hi, n, [x], [ids]])
    return result


def channel(row, prefix, peaks, spec, ppm, group_cache=None):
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
            resolution=numeric_input(row[prefix + "resolution"], prefix + "resolution", positive=True),
            model="constant",
        )
    def assigned_groups():
        if group_cache is None or len(peaks) > 2000:
            return groups(peaks, spec)
        key = (spec.get("resolution"), spec.get("model", "constant"),
               spec.get("reference", 200))
        if key not in group_cache:
            group_cache[key] = groups(peaks, spec)
            if len(group_cache) > 4:
                group_cache.popitem(last=False)
        else:
            group_cache.move_to_end(key)
        return group_cache[key]

    if index:
        n = isotopologue_index(index)
        if not spec.get("resolution"):
            return f"M+{n}"
        choices = [g for g in assigned_groups() if g[2] == n]
        require(
            len(choices) == 1, "Multiple or missing peaks for M+" + index + ". Use m/z."
        )
    else:
        x = numeric_input(mass, prefix + "mz", positive=True)
        tol = max(0.00000051, x * positive(ppm) * 1e-6)
        choices = [
            g for g in assigned_groups() if min(g[3]) - tol <= x <= max(g[3]) + tol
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
