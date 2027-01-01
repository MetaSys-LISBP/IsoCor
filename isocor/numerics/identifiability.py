"""Identifiability of linear isotope quantities and their feasible ranges."""
from collections import OrderedDict
import numpy as np
from scipy.optimize import linprog

# HiGHS defaults can treat a weak but informative constraint as zero.
# Use its tighter supported feasibility tolerances for both exact and
# relaxed problems, and check the returned primal solution independently.
LP_TOLERANCE = 1e-10
LP_OPTIONS = {"primal_feasibility_tolerance": LP_TOLERANCE,
              "dual_feasibility_tolerance": LP_TOLERANCE}


class PreparedBounds:
    """One sample's feasible polytope, with reusable LP constraints.

    Exact duplicate objectives are solved only once. Never reuse a range
    across different fitted samples, or infer a range from nearly identical
    objectives. Keep the existing HiGHS formulation and relaxation sequence.
    """

    def __init__(self, A, b, feasible=None):
        self.A = np.array(A, dtype=float, copy=True)
        self.b = np.array(b, dtype=float, copy=True)
        # A known feasible point can prove an objective's exact zero minimum.
        # Accept it only if it is nonnegative and reproduces the supplied
        # constraints exactly (normally b was formed from this very point).
        self.support = None
        if feasible is not None:
            x = np.asarray(feasible, dtype=float)
            if (x.shape == (self.A.shape[1],) and np.isfinite(x).all()
                    and np.all(x >= 0) and np.array_equal(self.A @ x, self.b)):
                self.support = x > 0
        self.relaxed = None
        self.results = OrderedDict()
        self.bytes = 0

    def _valid(self, lp, c, margin=0.):
        if not lp.success or not np.isfinite(lp.fun):
            return False
        x = lp.x
        if not np.isfinite(x).all() or np.any(x < -LP_TOLERANCE):
            return False
        # Allow roundoff in the independently calculated constraints,
        # but not a violation larger than the requested LP tolerance.
        residual = self.A @ x - self.b
        return (np.all(np.abs(residual) <= margin + 2 * LP_TOLERANCE)
                and abs(lp.fun - c @ x) <= LP_TOLERANCE * max(1., abs(lp.fun)))

    def minimum(self, c, details=False):
        c = np.asarray(c, dtype=float)
        # For c >= 0 and x >= 0 the objective cannot be negative. If
        # our known feasible point has no overlap with the objective,
        # the lower bound is exactly zero; no LP or tolerance is needed.
        if (self.support is not None and np.all(c >= 0)
                and not np.any(c[self.support])):
            return (0., "computed") if details else 0.
        # Store only nonzero weights in the key: typical fraction objectives
        # are sparse. Both the coefficient values and their positions matter.
        indices = np.flatnonzero(c)
        key = indices.tobytes(), c[indices].tobytes()
        if key in self.results:
            self.results.move_to_end(key)
            value, quality = self.results[key]
        else:
            lp = linprog(c, A_eq=self.A, b_eq=self.b, method="highs", options=LP_OPTIONS)
            valid = self._valid(lp, c)
            quality = "computed"
            for margin in (1e-9, 1e-8, 1e-7, 1e-6):
                if valid:
                    break
                quality = "relaxed"
                if self.relaxed is None:
                    self.relaxed = np.vstack([self.A, -self.A])
                lp = linprog(c, A_ub=self.relaxed,
                             b_ub=np.r_[self.b + margin, margin - self.b],
                             method="highs", options=LP_OPTIONS)
                valid = self._valid(lp, c, margin)
            value = lp.fun if valid else None
            if value is None:
                quality = "conservative"
            # Bound memory per sample even when many transitions are reported.
            cost = len(key[0]) + len(key[1]) + 128
            # A failed or relaxed solve is not memoized: another request
            # should still get the full numerical fallback sequence.
            if quality == "computed" and cost <= 4 * 1024 * 1024:
                while self.results and (self.bytes + cost > 4 * 1024 * 1024
                                        or len(self.results) >= 4096):
                    old, _ = self.results.popitem(last=False)
                    self.bytes -= len(old[0]) + len(old[1]) + 128
                self.results[key] = value, quality
                self.bytes += cost
        return (value, quality) if details else value


def space(A, *, full_rank_hint=False):
    """Return an orthonormal basis for the row space and rank diagnostics.

    A linear quantity can be recovered uniquely if its weight vector
    belongs to this space. Rank is evaluated relative to the largest
    singular value so a change of intensity units has no effect.

    When full column rank is expected, calculate only the singular values
    first. For a safely full-rank matrix the identity is already an
    orthonormal basis of its row space. Otherwise use the complete SVD,
    including for near-singular matrices and ambiguous compositions.
    """
    V = None
    if full_rank_hint and 0 < A.shape[1] <= A.shape[0]:
        try:
            s = np.linalg.svd(A, compute_uv=False)
            # Stay comfortably away from both the rank and the numerical
            # sensitivity thresholds. Do not infer rank from the hint.
            if s[-1] > 1e-5 * s[0]:
                V = np.eye(A.shape[1])
        except np.linalg.LinAlgError:
            pass
    if V is None:
        _, s, V = np.linalg.svd(A, full_matrices=False)
    rank = int((s > s[0] * 1e-10).sum()) if len(s) else 0
    effective_condition = float(s[0] / s[rank - 1]) if rank else None
    ill_conditioned = effective_condition is not None and effective_condition > 1e6
    return V[:rank], dict(
        rank=rank, effective_condition=effective_condition, ill_conditioned=ill_conditioned,
        states=A.shape[1],
        singular_values=s.tolist(),
        condition=effective_condition if rank == A.shape[1] else None,
        warning=(
            "rank deficient"
            if rank < A.shape[1]
            else ("ill-conditioned" if s[0] / s[-1] > 1e6 else "")
        ),
    )
