"""Validation shared by the batch interfaces; the original MS solvers are unchanged."""
import math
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
        raise ValueError(f"Invalid area {value!r}. Enter a finite nonnegative intensity.") from None


def area_vector(values):
    """Validate a measured spectrum before invoking the v2 solver."""
    areas = [peak_area(v) for v in values]
    if not areas or not math.isfinite(sum(areas)) or sum(areas) <= 0:
        raise ValueError("Check peak areas. The measured total must be positive and finite.")
    return areas
