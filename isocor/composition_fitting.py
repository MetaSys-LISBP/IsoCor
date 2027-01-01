"""Fit isotopic compositions to independently scaled spectra.

The numerical routines work on response matrices and measured areas; they
are independent of ion definitions, input files and user interfaces.
"""
import numpy as np
from scipy.optimize import nnls, linprog, lsq_linear
from .identifiability import space
from ._progress import checkpoint

# Acceptance tolerances for stationary solutions and internally consistent spectra.
STATIONARITY_TOLERANCE = 1e-6
INTERNAL_FIT_TOLERANCE = 0.01

class FitError(ValueError):
    """The measurements of one sample cannot be fitted.

    The method and the input file are valid, so other samples can be corrected.
    """


def require_fit(test, msg):
    """Like require(), for conditions that depend on the measured areas."""
    if not test:
        raise FitError(msg)


def require_some_corrected(records):
    """Raise when no sample at all could be fitted: there is nothing to report."""
    records = list(records)
    if records and all(r.get("fit") == "not corrected" for r in records):
        raise FitError(records[0]["error"])


def _nnls(A, b, maxiter):
    """Non-negative least squares that always returns a solution.

    The active-set method can exhaust its iterations on degenerate problems.
    A bounded-variable solver then takes over.
    """
    try:
        x = nnls(A, b, maxiter=maxiter)[0]
    except (RuntimeError, ValueError, np.linalg.LinAlgError):
        result = lsq_linear(A, b, bounds=(0, np.inf), method="bvls")
        require_fit(result.success, "Numerical least-squares solver did not converge")
        x = result.x
    require_fit(np.isfinite(x).all(), "Numerical least-squares solver returned invalid values")
    return np.maximum(x, 0)


def informative(Z):
    """Whether the proportions predicted for one spectrum depend on x.

    A spectrum with a single channel, or whose channels respond in fixed
    ratios, has the same proportions for every composition.
    """
    singular = np.linalg.svd(Z, compute_uv=False)
    return len(singular) > 1 and singular[1] > 1e-12 * singular[0]


def _descend(x, blocks, observed, iterations):
    """Damped Gauss-Newton iteration on the within-group proportions.

    Return the composition, its cost, the smallest predicted group signal and
    whether it is a stationary point.
    """
    n = len(x)

    def signal(z):
        return min((Z @ z).sum() for Z in blocks)

    def residual(z):
        return np.concatenate([Z @ z / (Z @ z).sum() - p for Z, p in zip(blocks, observed)])

    def jacobian(z):
        rows = []
        for Z in blocks:
            total = (Z @ z).sum()
            rows.append((Z - np.outer(Z @ z / total, Z.sum(axis=0))) / total)
        return np.vstack(rows)

    if signal(x) < 1e-9:
        x = 0.999 * x + 0.001 / n
    if signal(x) <= 1e-12:
        return x, np.inf, 0.0, False
    r = residual(x)
    cost = r @ r
    damping = 1e-6
    converged = False
    for _ in range(iterations):
        checkpoint()
        if cost < 1e-28:
            converged = True
            break
        J = jacobian(x)
        matrix = np.vstack([J, np.sqrt(damping) * np.eye(n), np.full(n, 10.0)])
        target = np.r_[J @ x - r, np.sqrt(damping) * x, 10.0]
        z = _nnls(matrix, target, 100 * n)
        if z.sum() <= 0:
            break
        z = z / z.sum()
        new_cost = np.inf
        if signal(z) > 1e-12:
            trial = residual(z)
            new_cost = trial @ trial
        if new_cost < cost:
            converged = cost - new_cost < 1e-14 * cost or np.abs(z - x).max() < 1e-13
            x, r, cost = z, trial, new_cost
            damping = max(damping / 10, 1e-12)
            if converged:
                break
        else:
            damping *= 10
            if damping > 1e6:
                break
    # On the simplex, a minimum has no negative gradient component (the
    # gradient is orthogonal to x because the ratios ignore scale).
    stationary = (2 * jacobian(x).T @ r).min() > -STATIONARITY_TOLERANCE
    return x, cost, signal(x), stationary


def _best_composition(blocks, observed, n):
    """Search the best composition from several starting points.

    The objective is not convex. Return (composition, accepted), where
    accepted means a stationary point at which every spectrum keeps a signal.
    """
    # A_g x - p_g (1' A_g x) = 0 for every group, with sum(x) = 1. This
    # already solves consistent data.
    B = np.vstack([Z - np.outer(p, Z.sum(axis=0)) for Z, p in zip(blocks, observed)])
    
    matrix = np.vstack([B, np.ones(n)])
    rhs = np.r_[np.zeros(len(B)), 1.0]

    # BVLS avoids the normal equations used by some versions of NNLS,
    # which square the condition number in this near-singular problem.
    initial = lsq_linear(
        matrix, rhs, bounds=(0, np.inf),
        method="bvls", tol=1e-14
    )

    # Reuse the singular values of the unconstrained BVLS initialization
    # when available. Older SciPy versions do not expose these values.
    unbounded = initial.get("unbounded_sol")
    check_condition = True

    if unbounded is not None:
        singular = unbounded[3]
        retained = singular[singular > singular[0] * 1e-10]
        check_condition = bool(
            len(retained) and retained[-1] < singular[0] * 1e-6
        )

    # For nearly singular systems, small residuals in the original equations
    # can mask substantial errors in the weakly constrained directions.
    # Solve the exact homogeneous constraints in an orthonormal row basis,
    # retaining the same numerical rank criterion as identifiability analysis.
    # Only use this candidate if it reproduces the measured proportions to
    # floating-point precision. Inconsistent data still use least squares.
    if check_condition:
        try:
            basis, diagnostic = space(B)
            if diagnostic["ill_conditioned"]:
                exact_matrix = np.vstack([basis, np.ones(n)])
                exact_rhs = np.r_[np.zeros(len(basis)), 1.0]
                candidate = _nnls(exact_matrix, exact_rhs, 100 * n)
                if candidate.sum() > 0:
                    candidate /= candidate.sum()
                    predictions = [Z @ candidate for Z in blocks]
                    if (min(v.sum() for v in predictions) > 1e-10
                            and np.linalg.norm(exact_matrix @ candidate - exact_rhs) < 1e-12
                            and sum(np.linalg.norm(v / v.sum() - p) ** 2
                                    for v, p in zip(predictions, observed)) < 1e-26):
                        return candidate, True
        except (FitError, np.linalg.LinAlgError):
            # If preconditioning fails, retain the established fitting procedure.
            pass

    # Compare residuals, not the distance between the solutions: very
    # different compositions can reproduce an ill-conditioned spectrum.
    original = _nnls(matrix, rhs, 100 * n)
    if (initial.success and np.isfinite(initial.x).all()
            and np.linalg.norm(matrix @ initial.x - rhs)
            < np.linalg.norm(matrix @ original - rhs)):
        x = initial.x
    else:
        x = original

    x = x / x.sum() if x.sum() > 0 else np.full(n, 1.0 / n)
    random = np.random.default_rng(0)  # The same data always give the same fit.
    starts = [x, 0.999 * x + 0.001 / n, np.full(n, 1.0 / n)]
    starts += [random.dirichlet(np.full(n, a)) for a in (1, 1, 0.3, 0.3, 0.1, 0.1)]

    def accepted(result):
        _, cost, signal, stationary = result
        return (cost < 1e-20 and signal > 1e-10) or (stationary and signal > 1e-7)

    results = []
    for start in starts:
        checkpoint()
        results.append(_descend(start, blocks, observed, 100))
        if results[-1][1] < 1e-20 and accepted(results[-1]):
            return results[-1][0], True  # Exact agreement cannot be improved.
    best = min(results, key=lambda result: result[1])
    if not accepted(best) and best[2] > 1e-7:
        best = _descend(best[0], blocks, observed, 3000)  # Slow convergence.
        results.append(best)
    good = [result for result in results if accepted(result)]
    if good:
        found = min(good, key=lambda result: result[1])
        if found[1] <= 1.01 * min(result[1] for result in results) + 1e-12:
            return found[0], True
    return best[0], False


def fit_within(Z, areas):
    """Fit one spectrum alone, over the states that contribute to it.

    Return state proportions (zero for states it does not observe) if they
    reproduce the spectrum within INTERNAL_FIT_TOLERANCE, otherwise None. The
    absolute abundance of these states is not determined.
    """
    observed = areas / areas.sum()
    support = Z.any(axis=0)
    restricted = Z[:, support]
    x, _ = _best_composition([restricted], [observed], restricted.shape[1])
    predicted = restricted @ x
    if (
        predicted.sum() <= 0
        or np.abs(predicted / predicted.sum() - observed).max() > INTERNAL_FIT_TOLERANCE
    ):
        return None
    full = np.zeros(Z.shape[1])
    full[support] = x
    return full


def _preserve_observed_groups(A, x, groups, used, set_aside):
    """Choose an equivalent composition that explains additional spectra.

    An uninformative spectrum has fixed proportions, but its positive signal
    still demonstrates that at least one of its contributing states is present.
    A particular minimizer may assign zero abundance to all those states even
    when another minimizer explains every measured spectrum. Check feasibility
    before setting such a spectrum aside. No unique precursor abundance is
    inferred from a signal with an independent response scale.
    """
    missing = [
        g for name, g in groups.items()
        if name not in used
        and name not in set_aside
        and (A[g] @ x).sum() <= 0
    ]
    if not missing:
        return x

    blocks = [
        A[g] for name, g in groups.items()
        if name not in set_aside and (A[g] @ x).sum() > 0
    ]
    proportions = [Z @ x / (Z @ x).sum() for Z in blocks]
    free = ~np.vstack(blocks).any(axis=0)
    basis = target = None
    count = 1

    for g in missing:
        if (A[g] @ x).sum() > 0:
            continue

        signal = A[g].sum(axis=0)
        support = free & (signal > 0)

        if support.any():
            # Adding a state that none of the already explained spectra
            # observes cannot change their proportions.
            witness = support.astype(float) / support.sum()
        else:
            # Find a positive-signal composition in the same affine
            # space of fitted proportions, with normalisation.
            if basis is None:
                H = np.vstack([np.ones(len(x))] + [
                    Z - np.outer(p, Z.sum(axis=0))
                    for Z, p in zip(blocks, proportions)
                ])
                basis, _ = space(H)
                target = basis @ x

            objective = signal / signal.max()

            lp = linprog(
                -objective,
                A_eq=basis,
                b_eq=target,
                method="highs",
                options={
                    "primal_feasibility_tolerance": 1e-10,
                    "dual_feasibility_tolerance": 1e-10
                }
            )

            if (
                not lp.success
                or not np.isfinite(lp.x).all()
                or np.any(lp.x < 0)
                or objective @ lp.x <= 1e-8
                or np.max(np.abs(basis @ lp.x - target)) > 1e-10
            ):
                # Do not mistake LP feasibility error for evidence
                # of precursor presence.
                continue

            witness = lp.x / lp.x.sum()

        # Averaging compatible compositions preserves the linear
        # constraints and all already positive group signals.
        candidate = (count * x + witness) / (count + 1)

        if all(
            np.max(
                np.abs((Z @ candidate) / (Z @ candidate).sum() - p)
            ) <= 1e-12
            for Z, p in zip(blocks, proportions)
        ):
            x = candidate
            count += 1

    return x


def fit_groups(A, y, groups, group_information=None):
    """Fit one composition to independently normalised spectra.

    Args:
        A: Response matrix scaled within each group.
        y: Measured intensities in row order.
        groups: Mapping from group names to their row indices.

    Returns:
        (x, used, set_aside). x is a nonnegative composition summing to one
        that minimises the squared differences between predicted and measured
        within-group proportions of the spectra in used, each with equal
        weight. set_aside lists the spectra that could not be explained
        together with the others.

    Spectra whose proportions do not depend on x carry no information and are
    not used. If the best fit would need a spectrum to lose its whole signal,
    its proportions become meaningless: that spectrum is set aside and the
    others are fitted again. A composition is always returned.
    """
    n = A.shape[1]
    if group_information is None:
        group_information = {name: informative(A[g]) for name, g in groups.items()}
    used = [name for name in groups if group_information[name]]
    set_aside = []
    while used:
        blocks = [A[groups[name]] for name in used]
        observed = [y[groups[name]] / y[groups[name]].sum() for name in used]
        x, accepted = _best_composition(blocks, observed, n)
        if accepted:
            x = _preserve_observed_groups(A, x, groups, used, set_aside)
            return x, used, set_aside
        worst = min(range(len(used)), key=lambda i: (blocks[i] @ x).sum())
        set_aside.append(used.pop(worst))
    return np.full(n, 1.0 / n), used, set_aside
