"""Conservative direct solutions of nonnegative least-squares problems.

An unconstrained minimizer strictly inside the nonnegative orthant is also
the constrained minimizer. Rank-deficient, poorly conditioned, boundary
and infeasible solutions are left to the existing constrained solvers.
"""
import numpy as np
from scipy.linalg import lu_factor, lu_solve, qr, solve_triangular, LinAlgError

# Limit persistent factorization memory per corrector. Large operators
# continue to use the established numerical solver.
MAX_FACTOR_ENTRIES = 65536
MAX_CONDITION = 1e4


class PreparedLeastSquares:
    """A checked factorization of one unchanged response matrix."""

    def __init__(self, matrix):
        self.matrix = np.array(matrix, dtype=float, copy=True)
        self.factor = None
        A = self.matrix
        if A.ndim != 2 or A.shape[0] < A.shape[1] or not A.size:
            return
        if not np.isfinite(A).all():
            return
        try:
            singular = np.linalg.svd(A, compute_uv=False)
            if not singular[-1] > 0:
                return
            self.condition = singular[0] / singular[-1]
            if self.condition > MAX_CONDITION:
                return
            if A.shape[0] == A.shape[1]:
                # Use triangular substitution directly when the exact
                # structure permits it, otherwise reuse an LU factorization.
                if not np.any(np.triu(A, 1)):
                    self.factor = "lower", A
                elif not np.any(np.tril(A, -1)):
                    self.factor = "upper", A
                else:
                    self.factor = "lu", lu_factor(A)
            else:
                self.factor = "qr", qr(A, mode="economic")
            self.norm = float(np.linalg.norm(A, ord=np.inf))
            self.gradient_norm = float(np.linalg.norm(A, ord=1))
        except (ValueError, LinAlgError, FloatingPointError):
            # A failed acceleration must never prevent a normal correction.
            self.factor = None

    def solve(self, rhs):
        """Return a certified interior solution, or None for solver fallback."""
        if self.factor is None:
            return None
        try:
            b = np.asarray(rhs, dtype=float)
        except (ValueError, TypeError, OverflowError):
            return None
        if b.ndim != 1 or len(b) != self.matrix.shape[0] or not np.isfinite(b).all():
            return None
        scale = np.max(np.abs(b))
        if not scale > 0 or np.any(b < 0):
            return None
        b = b / scale
        mode, factor = self.factor
        try:
            if mode in ("lower", "upper"):
                x = solve_triangular(factor, b, lower=mode == "lower", check_finite=False)
            elif mode == "lu":
                x = lu_solve(factor, b, check_finite=False)
            else:
                Q, R = factor
                x = solve_triangular(R, Q.T @ b, check_finite=False)
            if not np.isfinite(x).all():
                return None
            # A solution close to the active constraints is delegated to the
            # constrained solver rather than clipped or rounded to zero.
            eps = np.finfo(float).eps
            margin = 128 * eps * self.condition * max(1., np.abs(x).max())
            if np.min(x) <= margin:
                return None
            # Verify first-order optimality independently of the factorization.
            # The objective is convex and A has full column rank.
            r = self.matrix @ x - b
            reference = max(1., self.norm * np.abs(x).max())
            if not np.isfinite(r).all() or np.max(np.abs(self.matrix.T @ r)) > (
                    128 * eps * self.gradient_norm * reference):
                return None
            result = x * scale
            if not np.isfinite(result).all() or np.min(result) <= 0:
                return None
            return result
        except (ValueError, LinAlgError, FloatingPointError):
            return None


def direct_solution(owner, matrix, rhs):
    """Reuse a factorization only while every matrix entry remains unchanged."""
    A = np.asarray(matrix)
    if A.ndim != 2 or A.size > MAX_FACTOR_ENTRIES or A.shape[0] < A.shape[1]:
        return None
    prepared = getattr(owner, "_prepared_least_squares", None)
    if prepared is None or not np.array_equal(prepared.matrix, A):
        prepared = PreparedLeastSquares(A)
        owner._prepared_least_squares = prepared
    return prepared.solve(rhs)
