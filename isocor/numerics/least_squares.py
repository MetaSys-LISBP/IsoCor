"""Numerical solutions of nonnegative least-squares problems.

An unconstrained minimizer strictly inside the nonnegative orthant is also
the constrained minimizer. Rank-deficient, poorly conditioned, boundary
and infeasible solutions are left to the existing constrained solvers.
"""
import numpy as np
from scipy.optimize import nnls, lsq_linear
from scipy.linalg import lu_factor, lu_solve, qr, solve_triangular, LinAlgError

# Limit persistent factorization memory per corrector. Large operators
# continue to use the established numerical solver.
MAX_FACTOR_ENTRIES = 65536
MAX_CONDITION = 1e4


class FitError(ValueError):
    """The measurements of one sample cannot be fitted."""


def require_fit(test, msg):
    """Check a condition that depends on the measured areas."""
    if not test:
        raise FitError(msg)


def _optimal(A, b, x):
    """Check nonnegativity and the first-order conditions of the convex fit."""
    if not np.isfinite(x).all() or np.any(x < 0):
        return False
    predicted = A @ x
    gradient = A.T @ (predicted - b)
    # A positive component requires a zero gradient; at zero it must
    # be nonnegative. Scale the numerical tolerance to the problem.
    reference = max(np.max(np.abs(A.T @ b)), np.max(np.abs(A.T @ predicted)),
                    np.finfo(float).tiny)
    tolerance = 1e-9 * reference
    return (np.isfinite(gradient).all() and np.all(gradient >= -tolerance)
            and np.all(np.abs(gradient[x > 0]) <= tolerance))


def _nnls(A, b, maxiter, prefer_bvls=False, check_optimality=False):
    """Solve nonnegative least squares, with a checked BVLS fallback.

    BVLS avoids the normal equations used by some NNLS implementations.
    Use it directly when a previously computed factorization indicates
    poor conditioning, or if NNLS fails. For a final single-spectrum fit
    also check optimality independently. The linearized steps of a
    multi-spectrum fit are checked by the outer iteration instead.
    """
    if not prefer_bvls:
        try:
            x = nnls(A, b, maxiter=maxiter)[0]
            if np.isfinite(x).all() and (not check_optimality or _optimal(A, b, x)):
                return np.maximum(x, 0)
        except (RuntimeError, ValueError, np.linalg.LinAlgError):
            pass
    result = lsq_linear(A, b, bounds=(0, np.inf), method="bvls",
                        tol=1e-13 if check_optimality else 1e-10)
    x = result.x
    if check_optimality and result.success and np.isfinite(x).all():
        # BVLS may return a roundoff-sized positive value for a variable
        # explicitly on its lower bound. Restore that bound before checking
        # stationarity. Never round a free variable, even if it is tiny.
        roundoff = 64 * np.finfo(float).eps * np.max(np.abs(x))
        active = (result.active_mask == -1) & (np.abs(x) <= roundoff)
        if active.any():
            x = x.copy()
            x[active] = 0.
    # Check the final solution independently of the solver's success flag.
    require_fit(result.success and np.isfinite(x).all()
                and (not check_optimality or _optimal(A, b, x)),
                "Numerical least-squares solver did not converge. Check the measured areas, tracer purities, resolution and precursor selection. No reliable fit was obtained.")
    return np.maximum(x, 0)


def poorly_conditioned(owner):
    """Use conditioning information already available from the direct solver."""
    prepared = getattr(owner, "_prepared_least_squares", None)
    return prepared is not None and getattr(prepared, "condition", 0) > 1e6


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
                self.condition = np.inf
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
        owner._prepared_least_squares = None
        return None
    prepared = getattr(owner, "_prepared_least_squares", None)
    if prepared is None or not np.array_equal(prepared.matrix, A):
        prepared = PreparedLeastSquares(A)
        owner._prepared_least_squares = prepared
    return prepared.solve(rhs)
