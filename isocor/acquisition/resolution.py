"""Instrument resolution models and physical transmission functions."""
import math
import re
import numpy as np
from isocor.base import require, positive

# Half-width convention used by the MS correctors and explicit acquisitions.
RES_FORMULAS = {
    "orbitrap": lambda mw, res, at_mz: 1.66*mw**(3/2)/(res*math.sqrt(at_mz)),
    "ft-icr": lambda mw, res, at_mz: 1.66*mw**2/(res*at_mz),
    "constant": lambda mw, res, at_mz: 1.66*mw/res,
    "datafile": lambda mw, res, at_mz: 1.66*mw/res
}


def mz(spec):
    """Return reference m/z and absolute charge for converting isotope shifts."""
    return positive(spec["mz"]), positive(abs(spec.get("charge", 1)))


def response(label, shift, nominal, spec):
    """Transmission for a physical isotopic mass shift (Da)."""
    if label == "all":
        return 1.0
    if label.startswith("~"):
        points = np.asarray(spec["profiles"][label[1:]], dtype=float)
        require(
            points.ndim == 2
            and points.shape[1] == 2
            and len(points) > 1
            and np.isfinite(points).all()
            and (np.diff(points[:, 0]) > 0).all()
            and ((points[:, 1] >= 0) & (points[:, 1] <= 1)).all(),
            "Invalid transmission profile",
        )
        m, z = mz(spec)
        return float(
            np.interp(m + shift / z, points[:, 0], points[:, 1], left=0, right=0)
        )
    if re.fullmatch(r"M\+\d+", label):
        return float(nominal == int(label[2:]))
    m, z = mz(spec)
    x = m + shift / z
    if label.startswith("@"):
        center = float(label[1:])
        resolution = positive(spec["resolution"])
        limit = RES_FORMULAS[spec.get("model", "constant")](
            center, resolution, positive(spec.get("reference", 200))
        )
        return float(abs(x - center) <= limit)
    lo, hi = map(float, label.split(":"))
    require(0 < lo < hi and math.isfinite(hi), "Invalid m/z interval")
    return float(lo <= x < hi)
