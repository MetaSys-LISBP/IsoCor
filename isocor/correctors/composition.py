"""Composition estimation shared by single-ion and joint responses."""
from collections import defaultdict
from copy import copy
from isocor._progress import checkpoint
import numpy as np
from isocor.base import positive
from isocor.numerics.identifiability import PreparedBounds, space
from isocor.numerics.composition_fitting import FitError, require_fit, require_some_corrected, informative, fit_groups, fit_within
from isocor.acquisition.measurements import peak_area
from isocor.numerics.least_squares import _nnls, poorly_conditioned, direct_solution, MAX_FACTOR_ENTRIES


def _freeze(value):
    """Hashable snapshot of mutable ion and detector settings for matrix reuse."""
    if isinstance(value, dict):
        return tuple(sorted((k, _freeze(v)) for k,v in value.items()))
    if isinstance(value, np.ndarray):
        return _freeze(value.tolist())
    if isinstance(value, (tuple,list)):
        return tuple(_freeze(v) for v in value)
    if isinstance(value, (set,frozenset)):
        return tuple(sorted(_freeze(v) for v in value))
    return value


from isocor.correctors.state_space import IsotopicStateSpace


class CompositionCorrector:
    """Fit a calibrated response on an isotope-count state space."""

    def _enumerate_states(self, max_states):
        self.state_space = IsotopicStateSpace(self.parent, self.tr, self.kept, max_states)

    @property
    def states(self):
        """Isotope counts in the blocks of equivalent tracer positions."""
        return self.state_space.states

    @states.setter
    def states(self, values):
        self.state_space = copy(self.state_space)
        self.state_space.states = values

    @property
    def blocks(self):
        """Tracer element and product membership of each equivalent-position block."""
        return self.state_space.blocks

    @blocks.setter
    def blocks(self, values):
        self.state_space = copy(self.state_space)
        self.state_space.blocks = values

    def example_composition(self):
        """An illustrative composition with independent 50% labeling of each position."""
        return self.state_space.example_composition()

    def counts(self, s, f=None):
        """Count tracer atoms in the precursor or product f, in tracer order."""
        return self.state_space.counts(s, f)

    def _geometry_key(self):
        """Snapshot the state basis, ordering, and isotope-count definitions."""
        return (tuple(map(tuple, self.states)), _freeze(self.blocks),
                tuple(self.tr.items()), self.mass_scale, tuple(self.delta.items()), tuple(self.fragments))

    def _cached_vectors(self, attr, generator):
        """Reuse only sample-independent vectors, with bounded persistent memory.

        A shallow copy used for a joint fit or a modified state basis cannot
        accidentally reuse another basis. Yield independent arrays so a
        Python caller may modify its result without affecting later samples.
        """
        # Custom subclasses may override count definitions dynamically.
        if getattr(self.counts, "__func__", None) is not CompositionCorrector.counts:
            yield from generator()
            return
        key = self._geometry_key()
        cached = getattr(self, attr, None)
        if cached is not None and cached[0] == key:
            if cached[1] is not None:
                for name, *vectors in cached[1]:
                    yield (name, *(v.copy() for v in vectors))
            else:
                yield from generator()
            return
        entries, size = [], 0
        for name, *vectors in generator():
            if entries is not None:
                size += sum(v.nbytes for v in vectors) + len(name) * 4 + 128
                if size <= 1024 * 1024:
                    entries.append((name, *(v.copy() for v in vectors)))
                else:
                    # Do not keep dense state-by-quantity arrays for big ions.
                    entries = None
            yield (name, *vectors)
        setattr(self, attr, (key, entries))

    def quantities(self):
        """Yield a name and a linear weight vector for every corrected quantity."""
        yield from self._cached_vectors("_quantity_vectors", self._iter_quantities)

    def _iter_quantities(self):
        """Yield a name and a linear weight vector for each reported quantity.

        A state contributes one unit to its own isotopologue and to every
        aggregate containing it. For enrichment its contribution is the
        fraction of accessible sites occupied by the tracer. A transition
        constrains both precursor and product counts simultaneously.
        """
        parent = [self.counts(s) for s in self.states]
        for f in [None] + [k for k in self.fragments if k != "MS"]:
            title = "precursor" if f is None else "fragment/" + f
            c = np.array(parent if f is None else [self.counts(s, f) for s in self.states])

            def labels(v):
                return ",".join("%s=%d" % t for t in zip(self.tr.values(), v))

            for v in sorted(set(map(tuple, c))):
                yield title + "/" + labels(v), np.all(c == v, axis=1).astype(float)
            nominal = c @ np.array(list(self.nominal_delta.values()))
            for k in sorted(set(nominal)):
                yield title + "/M+%d" % k, (nominal == k).astype(float)
            for j, name in enumerate(self.tr.values()):
                if c[:, j].max():
                    yield title + "/enrichment/" + name, c[:, j] / c[:, j].max()
                    for k in range(c[:, j].max() + 1):
                        yield title + "/%s=%d marginal" % (name, k), (
                            c[:, j] == k
                        ).astype(float)
            if f is not None and f != "MS":
                pairs = self._transition_indices(parent, map(tuple, c))
                for (a, b), indices in sorted(pairs.items()):
                    yield "transition/" + f + "/" + labels(a) + " -> " + labels(
                        b
                    ), self._mask(indices)

    @staticmethod
    def _transition_indices(parent, product):
        """Group column indices once by precursor and product isotope counts."""
        pairs = defaultdict(list)
        for i, pair in enumerate(zip(parent, product)):
            pairs[pair].append(i)
        return pairs

    def _mask(self, indices):
        """Construct an independent weight vector for a group of columns."""
        mask = np.zeros(len(self.states))
        mask[indices] = 1.
        return mask

    def _conditional_masks(self):
        """Calculate numerator and denominator masks independently of samples."""
        parent = [self.counts(s) for s in self.states]
        precursor_indices = defaultdict(list)
        for i, counts in enumerate(parent):
            precursor_indices[counts].append(i)
        for f in self.fragments:
            if f == "MS":
                continue
            pairs = self._transition_indices(parent, (self.counts(s, f) for s in self.states))
            for (a, b), indices in sorted(pairs.items()):
                yield f"conditional/{f}/{b} given {a}", self._mask(indices), self._mask(
                    precursor_indices[a])

    def _conditionals(self, x):
        """Yield sample-specific ratios and vectors for their identifiability."""
        for name, num, den in self._cached_vectors("_conditional_vectors", self._conditional_masks):
            total = den @ x
            if total < 1e-10:
                continue
            ratio = float((num @ x) / total)
            yield name, ratio, num - ratio * den, den

    def _absolute_space(self, A):
        """Reuse the absolute row space only for an exactly identical operator."""
        cached = getattr(self, "_absolute_space_cache", None)
        if cached is not None and np.array_equal(cached[0], A):
            basis, diag = cached[1:]
        else:
            basis, diag = space(A)
            if A.size <= MAX_FACTOR_ENTRIES:
                self._absolute_space_cache = (A.copy(), basis, diag)
        # The diagnostic dictionary is returned to users, including its
        # mutable list of singular values.
        return basis, dict(diag, singular_values=list(diag["singular_values"]))

    def _group_information(self, A, groups):
        """Cache sample-independent group informativeness, never fitted ratios."""
        key = tuple((name, tuple(indices)) for name, indices in groups.items())
        cached = getattr(self, "_group_information_cache", None)
        if cached is not None and key == cached[0] and np.array_equal(cached[1], A):
            return cached[2]
        result = {name: informative(A[g]) for name, g in groups.items()}
        if A.size <= MAX_FACTOR_ENTRIES:
            self._group_information_cache = (key, A.copy(), result)
        return result

    def correct(self, rows, bounds=False):
        """Correct all channels of one sample for the same precursor.

        Args:
            rows: Records accepted by matrix(), plus area and optionally group.
                Each group has a common response scale. By default, areas are
                comparable across Q1 settings within each fragment.
            bounds: Compute limiting fractions for ambiguous quantities.

        Returns:
            A dictionary with the fitted signals, residuals, matrix diagnostics,
            tracer order and corrected quantities. An ambiguous fraction is None.
            Bounds describe compositions compatible with the fit; they are
            distinct from confidence intervals due to experimental noise.

        Use separate groups for spectra independently normalised at each Q1
        setting. Their total areas no longer encode precursor abundances.
        """
        # A measured zero constrains the fit. An unmeasured channel gives no
        # constraint and must be removed before constructing the operator.
        # Preserve explicitly blank rows for QC; do not treat them as measured zeros.
        rows = list(rows)
        for r in rows:
            require_fit(not r.get("measurement_error"), r.get("measurement_error"))
        missing_channels = [dict(r) for r in rows if not str(r.get("area", "")).strip()]
        rows = [r for r in rows if str(r.get("area", "")).strip()]
        require_fit(rows, "No measured areas")
        try:
            A = self.matrix(rows)
        except (ValueError, KeyError, TypeError) as err:
            raise FitError(f"Invalid measurement channel: {err}") from err
        try:
            y = np.array([peak_area(r["area"]) for r in rows])
        except (ValueError, TypeError, OverflowError) as err:
            raise FitError("Invalid area: enter a finite nonnegative number") from err
        require_fit(np.isfinite(y).all() and min(y) >= 0, "Invalid area")
        groups = defaultdict(list)
        for i, r in enumerate(rows):
            groups[r.get("group") or r["fragment"]].append(i)
        require_fit(all(np.isfinite(y[g].sum()) and y[g].sum() > 0 for g in groups.values()), "Zero or invalid group signal")
        require_fit(
            not np.any((A.max(axis=1) == 0) & (y > 0)), "Signal in impossible channel"
        )
        original = A
        A, x, pred, fit, multiplier, set_aside, internal = self._fit(A, y, groups)
        n = len(x)
        # For a group g, write p for its fitted proportions. Another
        # composition x is observationally equivalent when
        #
        #     A_g x = p * sum(A_g x).
        #
        # Moving the right side to the left gives a linear constraint.
        # Stack all groups and add sum(x) = 1. This also covers a single
        # group whose absolute amount is unknown. Use the fitted proportions
        # because raw measurements with noise need not be exactly feasible.
        H = np.vstack(
            [np.ones(n)]
            + [
                A[g] - np.outer(pred[g] / pred[g].sum(), A[g].sum(axis=0))
                for name, g in groups.items()
                # A spectrum that was excluded, or has no predicted signal,
                # does not constrain the composition.
                if name not in set_aside and name not in internal and pred[g].sum() > 0
            ]
        )
        absolute, rawdiag = self._absolute_space(original)
        # One well-conditioned, full-column-rank response matrix indicates
        # that the composition may have full rank too. The sample-specific
        # singular values still decide whether the shortcut is valid.
        basis, diag = space(H, full_rank_hint=(
            len(groups) == 1 and rawdiag["rank"] == n and not rawdiag["ill_conditioned"]))
        # The equivalent composition constraints depend on this sample.
        # Only the absolute space, not H, may be reused across samples.
        limits = None
        quantities = []
        # The solver may have chosen one of many equivalent compositions.
        # Project each requested quantity onto the measured subspace before
        # reporting it. A sum may be unique even if its components are not.
        for name, c in self.quantities():
            checkpoint()
            identifiable = diag["rank"] == n or (
                np.linalg.norm(c - basis.T @ (basis @ c)) < 1e-8 * max(1, np.linalg.norm(c))
            )
            out = {
                "quantity": name,
                "fraction": float(c @ x) if identifiable else None,
                "status": "identified" if identifiable else "ambiguous",
            }
            if (
                identifiable
                and len(groups) == 1
                and (rawdiag["rank"] == n or
                     np.linalg.norm(c - absolute.T @ (absolute @ c)) < 1e-8)
            ):
                out["intensity"] = float(c @ x * multiplier)
            # Optimise over nonnegative compositions giving the same fitted
            # proportions. The normalisation row in H fixes their sum to one.
            if bounds and not identifiable:
                if limits is None:
                    limits = PreparedBounds(basis, basis @ x, feasible=x)
                for sign, k in [(1, "lower"), (-1, "upper")]:
                    lowest, quality = limits.minimum(sign * c, details=True)
                    # If no limit can be computed, report the trivial one.
                    # Retain conservative bounds and mark relaxed constraints.
                    trivial = 0.0 if k == "lower" else 1.0
                    value = trivial if lowest is None else float(sign * lowest)
                    # A numerical LP tolerance must never exclude the fit itself.
                    fitted = float(c @ x)
                    value = min(value, fitted) if k == "lower" else max(value, fitted)
                    out[k] = min(1.0, max(0.0, value))
                    out[k + "_status"] = quality
                if (out["upper"] - out["lower"] < 1e-8
                        and out["lower_status"] == out["upper_status"] == "computed"):
                    out["status"] = "constraint-limited"
            quantities.append(out)
        # A conditional transition fraction can be fixed even if the
        # corresponding unconditional precursor abundance varies.
        for quantity, ratio, c, _ in self._conditionals(x):
            checkpoint()
            if diag["rank"] == n or np.linalg.norm(c - basis.T @ (basis @ c)) < 1e-8:
                quantities.append(
                    dict(
                        quantity=quantity,
                        fraction=ratio,
                        status="if precursor present",
                    )
                )
        # A spectrum excluded from the composition can still determine the
        # product labelling of the precursors it observes.
        reported = {q["quantity"] for q in quantities}
        for name, d in internal.items():
            g = groups[name]
            p = A[g] @ d / (A[g] @ d).sum()
            H_own = A[g] - np.outer(p, A[g].sum(axis=0))
            own, _ = space(H_own)
            # Compositions of the observed states that give the same spectrum.
            support = A[g].any(axis=0)
            same, _ = space(np.vstack([np.ones(support.sum()), H_own[:, support]]))
            within_limits = PreparedBounds(same, same @ d[support], feasible=d[support])
            for quantity, ratio, c, precursor in self._conditionals(d):
                if quantity in reported:
                    continue
                # Without other evidence, the spectrum itself must prove that
                # this precursor is present: no composition reproducing it may
                # lack the precursor.
                least = within_limits.minimum(precursor[support])
                if least is None or least < 1e-6:
                    continue
                if np.linalg.norm(c - own.T @ (own @ c)) < 1e-8:
                    reported.add(quantity)
                    quantities.append(
                        dict(
                            quantity=quantity,
                            fraction=ratio,
                            status="within spectrum only",
                            spectrum=name,
                        )
                    )
        # Overall fit status is independent of the legacy solver name. In
        # particular, a separately reconstructed spectrum is not a joint fit.
        worst = max(np.abs(pred[g] - y[g]).max() / y[g].sum()
                    for g in groups.values())
        fit_status = ("partial" if set_aside or internal else
                      "exact" if worst < 1e-7 else "approximate")
        group_information = ({name: True for name in groups} if len(groups) == 1
                             else self._group_information(A, groups))
        group_status = {
            name: ("within spectrum only" if name in internal else
                   "not used" if name in set_aside else
                   "used" if group_information[name]
                   else "no composition information")
            for name, g in groups.items()
        }
        return dict(
            tracer_order=list(self.tr.values()),
            fit=fit, fit_status=fit_status, group_status=group_status,
            matrix=rawdiag,
            composition=diag,
            groups=len(groups),
            set_aside=set_aside,
            internal_only=list(internal),
            quantities=quantities,
            missing_channels=missing_channels,
            channels=[
                dict(r, predicted=float(p), residual=float(v - p))
                for r, p, v in zip(rows, pred, y)
            ],
        )

    def correct_or_report(self, rows, bounds=False):
        """Correct one sample of a batch, recording a failed fit instead of raising.

        Invalid input still raises. A sample that cannot be fitted is returned
        with fit="not corrected", the reason in "error" and no fractions.
        """
        rows = list(rows)
        try:
            return self.correct(rows, bounds)
        except FitError as err:
            missing = [dict(r) for r in rows if not str(r.get("area", "")).strip()]
            return dict(
                tracer_order=list(self.tr.values()),
                fit="not corrected", fit_status="not corrected", group_status={},
                error=str(err),
                matrix={},
                composition={},
                set_aside=[],
                internal_only=[],
                quantities=[
                    dict(quantity=name, fraction=None, status="not corrected")
                    for name, _ in self.quantities()
                ],
                missing_channels=missing,
                channels=[
                    dict(r, area=str(r.get("area", "")), predicted=None, residual=None)
                    for r in rows
                    if str(r.get("area", "")).strip()
                ],
            )

    def correct_samples(self, samples, bounds=False, *, require_success=True):
        """Correct several samples, given as a mapping from names to records."""
        results = {
            name: self.correct_or_report(rows, bounds) for name, rows in samples.items()
        }
        if require_success:
            require_some_corrected(results.values())
        return results

    def _fit(self, A, y, groups):
        """Fit one composition, allowing a distinct scale per acquisition group.

        Return the scaled operator, fractions, fitted areas, fit method and
        absolute intensity multiplier. Only a common scale allows reporting
        an absolute intensity for each component.
        """
        # Normalise each comparable group by one common coefficient, so
        # arbitrary instrument units cannot dominate LP/SVD tolerances.
        multiplier = None
        A = A.copy()
        for g in groups.values():
            unit = positive(A[g].max())
            A[g] /= unit
        n = A.shape[1]
        fit = "nnls"
        set_aside = []
        internal = {}
        if len(groups) == 1:
            raw = direct_solution(self, A, y / y.max())
            if raw is None:
                raw = _nnls(A, y / y.max(), maxiter=100 * n,
                            prefer_bvls=poorly_conditioned(self), check_optimality=True)
            x = raw / positive(raw.sum())
            pred = A @ raw * y.max()
            multiplier = raw.sum() * y.max() / unit
        else:
            x, used, set_aside = fit_groups(A, y, groups, self._group_information(A, groups))
            pred = A @ x
            # A rank-one group cannot constrain ratios, but a positive measured
            # signal still cannot be explained by a composition predicting zero.
            # Include such groups in partial-fit diagnostics, rather than calling
            # the result exact. A tiny *positive* signal remains meaningful.
            for name, g in groups.items():
                if name not in set_aside and (A[g] @ x).sum() <= 0:
                    set_aside.append(name)
            # Excluded spectra that are consistent on their own are kept for
            # the distribution within the states they observe.
            for name in list(set_aside):
                within = fit_within(A[groups[name]], y[groups[name]])
                if within is not None:
                    internal[name] = within
                    set_aside.remove(name)
            # Any excluded spectrum means the data do not agree exactly.
            deviation = np.inf if set_aside or internal else 0.0
            for name, g in groups.items():
                if name in internal:
                    predicted = A[g] @ internal[name]
                    pred[g] = predicted * y[g].sum() / predicted.sum()
                    continue
                total = pred[g].sum()
                if total <= 0:
                    pred[g] = 0.0
                    deviation = np.inf
                    continue
                observed = y[g] / y[g].sum()
                # Even an uninformative rank-one spectrum can have the wrong
                # fixed proportions. Check every group, including those omitted
                # from optimisation. Keep a predicted ratio for excluded groups
                # only as a diagnostic, never as a composition constraint.
                deviation = max(deviation, np.abs(pred[g] / total - observed).max())
                pred[g] = (pred[g] / total) * y[g].sum()
            exact = deviation < 1e-7
            require_fit(
                exact or self.conditional_fit == "least_squares",
                "Inconsistent conditional spectra. Check grouping and calibration.",
            )
            fit = "conditional exact" if exact else "conditional local least squares"
        return A, x, pred, fit, multiplier, set_aside, internal
