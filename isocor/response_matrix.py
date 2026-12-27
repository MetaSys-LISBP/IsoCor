"""Numerical construction of isotope-response matrices.

The physical model is defined by GeneralizedMetaboliteCorrector. This module
only evaluates its forward operator. Nominal masses use dense polynomial
convolutions; exact masses use elemental blocks and positive range sums.
No probability threshold is applied. Generalized acquisitions use integer
nanodaltons; the single-tracer MS kernel uses the exact isotope database grid.
The nominal neutron increment is stored independently.
"""
from collections import OrderedDict, defaultdict
from functools import lru_cache
import math

import numpy as np
from scipy.special import gammaln

# Bound transient Cartesian products and persistent matrix memory independently.
WORK_ENTRIES = 262144
CACHE_BYTES = 64 * 1024 * 1024
MATRIX_ENTRIES = 5000000


def nominal(label):
    """Return a nominal neutron increment, or None for a different channel."""
    return int(label[2:]) if label.startswith("M+") else None


class MatrixCache:
    """Run-local, byte-bounded LRU cache; areas and sample IDs are not keys."""

    def __init__(self, budget=CACHE_BYTES):
        self.budget = budget
        self.bytes = 0
        self.data = OrderedDict()

    def get(self, key):
        """Return an independent copy and mark the matrix as recently used."""
        if key in self.data:
            self.data.move_to_end(key)
            return self.data[key].copy()
        return None

    def put(self, key, matrix):
        """Cache a copy, evicting least recently used matrices to respect the byte budget."""
        if matrix.nbytes > self.budget:
            return
        if key in self.data:
            self.bytes -= self.data.pop(key).nbytes
        while self.data and self.bytes + matrix.nbytes > self.budget:
            _, old = self.data.popitem(last=False)
            self.bytes -= old.nbytes
        self.data[key] = matrix.copy()
        self.bytes += matrix.nbytes
        # A large number of tiny matrices can also consume substantial key memory.
        while len(self.data) > 256:
            _, old = self.data.popitem(last=False)
            self.bytes -= old.nbytes


def _cached_blocks(func, budget):
    """Reuse elemental blocks without retaining unlimited fine-structure data."""
    cache = OrderedDict()
    size = 0

    def get(*args):
        nonlocal size
        if args in cache:
            cache.move_to_end(args)
            return cache[args][0]
        result = func(*args)
        blocks = result if isinstance(result,tuple) else (result,)
        cost = sum(x.nbytes*3 for x in blocks)
        if cost <= budget:
            while cache and (size+cost > budget or len(cache)>=512):
                _, (_, old) = cache.popitem(last=False)
                size -= old
            cache[args] = result,cost
            size += cost
        return result

    return get


def power(vector, n, support=False):
    """Polynomial exponentiation by convolution (including the n=0 case)."""
    out = np.array([1.])
    while n:
        if n & 1:
            out = np.convolve(out, vector)
            if support:
                out = (out>0).astype(float)
        n //= 2
        if n:
            vector = np.convolve(vector, vector)
            if support:
                vector = (vector>0).astype(float)
    return out


class Peaks:
    """A positive isotope block, sorted by exact mass.

    Distinct nominal increments can share an exact mass in a custom database;
    do not collapse them until only the exact response is needed.
    """

    def __init__(self, mass, neutron, prob):
        # Only exceptionally fine custom mass grids need Python integers.
        values = np.asarray(mass)
        self.mass = values.astype(object if values.dtype == object else np.int64,
                                  copy=False)
        self.neutron = np.asarray(neutron, dtype=np.int64)
        self.prob = np.asarray(prob, dtype=float)

    @classmethod
    def unit(cls):
        return cls([0], [0], [1.])

    @classmethod
    def aggregate(cls, mass, neutron, prob, support=False):
        """Sum probabilities of identical exact-mass and nominal-shift pairs."""
        keep = prob > 0
        mass, neutron, prob = mass[keep], neutron[keep], prob[keep]
        if len(prob) == 0:
            return cls([], [], [])
        idx = np.lexsort((neutron, mass))
        mass, neutron, prob = mass[idx], neutron[idx], prob[idx]
        start = np.r_[0, np.flatnonzero((mass[1:] != mass[:-1]) |
                                       (neutron[1:] != neutron[:-1])) + 1]
        return cls(mass[start], neutron[start],
                   np.ones(len(start)) if support else np.add.reduceat(prob, start))

    def __len__(self):
        return len(self.prob)

    @property
    def max_mass(self):
        return int(self.mass[-1]) if len(self) else 0

    @property
    def nbytes(self):
        return self.mass.nbytes + self.neutron.nbytes + self.prob.nbytes

    def merge(self, other, limit, support=False):
        """Convolve two sparse blocks, coalescing exact and nominal mass pairs."""
        if len(self) > len(other):
            return other.merge(self, limit, support)
        if not len(self) or not len(other):
            return Peaks([], [], [])
        if (self.mass.dtype != object and other.mass.dtype != object and
                self.max_mass + other.max_mass > np.iinfo(np.int64).max):
            raise OverflowError("Exact shifts exceed integer range")
        if len(self) == 1:
            mass = other.mass.astype(object) if self.mass.dtype == object else other.mass
            return Peaks(mass + self.mass[0],
                         other.neutron + self.neutron[0],
                         other.prob * self.prob[0])
        result = Peaks([], [], [])
        chunk = max(1, WORK_ENTRIES // len(other))
        for i in range(0, len(self), chunk):
            sl = slice(i, i + chunk)
            m = (self.mass[sl, None] + other.mass).ravel()
            n = (self.neutron[sl, None] + other.neutron).ravel()
            p = (self.prob[sl, None] * other.prob).ravel()
            if len(result):
                m = np.concatenate((result.mass, m))
                n = np.concatenate((result.neutron, n))
                p = np.concatenate((result.prob, p))
            result = Peaks.aggregate(m, n, p, support)
            if len(result) > limit:
                raise ValueError("Isotope cluster exceeds max_peaks")
        return result

    def ranges(self, intervals):
        """Return positive sums for closed integer mass intervals.

        A segment tree stores sums over disjoint blocks. Unlike subtracting
        two cumulative probabilities near one, this never cancels a real,
        very small peak into zero.
        """
        if not hasattr(self, "_tree"):
            width = 1 << (max(1, len(self)) - 1).bit_length()
            tree = np.zeros(2 * width, dtype=float)
            tree[width:width + len(self)] = self.prob
            k = width
            while k > 1:
                tree[k // 2:k] = tree[k:2*k].reshape(-1, 2).sum(axis=1)
                k //= 2
            self._tree, self._width = tree, width
        lo, hi = intervals
        mass = self.mass
        if lo.dtype == object and mass.dtype != object:
            mass = mass.astype(object)
        a = np.searchsorted(mass, lo, side="left") + self._width
        b = np.searchsorted(mass, hi, side="right") + self._width
        b = np.maximum(b, a)
        out = np.zeros(a.shape, dtype=float)
        while np.any(a < b):
            active = a < b
            left = active & ((a & 1) != 0)
            right = active & ((b & 1) != 0)
            # Index only active nodes, never the one-past-end sentinel.
            out[left] += self._tree[a[left]]
            out[right] += self._tree[b[right] - 1]
            a = (a + (a & 1)) // 2
            b = b // 2
        return out


def _integer_boundary(maximum, predicate):
    """First integer mass satisfying a monotone predicate, or maximum+1."""
    lo, hi = 0, maximum + 1
    while lo < hi:
        mid = (lo + hi) // 2
        if predicate(mid):
            hi = mid
        else:
            lo = mid + 1
    return lo


class Channel:
    """Precompute the exact support of a physical acquisition channel."""

    def __init__(self, label, spec, maximum):
        from .mscorrectors import HighResMetaboliteCorrector as HR

        self.label = label
        self.nominal = nominal(label)
        self.all = label == "all"
        self.profile = None
        self.lo, self.hi = 0, maximum
        if self.nominal is not None or self.all:
            return
        self.mz = spec["mz"]
        self.z = abs(spec.get("charge", 1))
        # Use the same floating-point calculation and comparisons as response().
        # Binary search over integer masses avoids a rounded m/z boundary
        # incorrectly including or excluding a peak on that boundary.
        def x(m):
            return self.mz + (m / 1e9) / self.z

        if label.startswith("@"):
            center = float(label[1:])
            w = HR.RES_FORMULAS[spec.get("model", "constant")](
                center, spec["resolution"], spec.get("reference", 200))
            lower = lambda m: x(m) - center >= -w
            beyond = lambda m: x(m) - center > w
        elif label.startswith("~"):
            self.profile = np.asarray(spec["profiles"][label[1:]], dtype=float)
            a, b = self.profile[0, 0], self.profile[-1, 0]
            lower = lambda m: x(m) >= a
            beyond = lambda m: x(m) > b
        else:
            a, b = map(float, label.split(":"))
            lower = lambda m: x(m) >= a
            beyond = lambda m: x(m) >= b
        self.lo = _integer_boundary(maximum, lower)
        self.hi = _integer_boundary(maximum, beyond) - 1

    def weights(self, mass):
        """Interpolate calibrated transmission, with zero outside the measured support."""
        if self.profile is None:
            return np.ones(len(mass))
        return np.interp(self.mz + (mass / 1e9) / self.z,
                         self.profile[:, 0], self.profile[:, 1], left=0, right=0)


class Spectrum:
    """A convolution of two elemental blocks, optionally materialized.

    Large isotope clusters need not be materialized: integrate a window by
    conditioning on one block and summing the other in the shifted window.
    """

    def __init__(self, a, b, limit, materialize=False, support=False):
        if materialize and len(a) * len(b) <= limit:
            a, b = a.merge(b, limit, support), Peaks.unit()
        if len(a) < len(b):
            a, b = b, a
        self.a, self.b = a, b
        self.limit = limit
        self.support = support

    @property
    def nbytes(self):
        return self.a.nbytes + self.b.nbytes

    @property
    def cache_cost(self):
        """Reserve room for the exact size of the optional positive range tree."""
        width = 1 << (max(1, len(self.a)) - 1).bit_length()
        return self.nbytes + 2*width*np.dtype(float).itemsize

    def project(self, ch):
        """Return only exact product peaks in this channel, weighted by response."""
        a, b = self.a, self.b
        masses, neutrons, probs = [], [], []
        size = 0
        for m, n, p in zip(b.mass, b.neutron, b.prob):
            if ch.nominal is not None:
                idx = np.flatnonzero(a.neutron == ch.nominal - n)
            elif ch.all:
                idx = slice(None)
            else:
                start = np.searchsorted(a.mass, ch.lo - m, side="left")
                end = np.searchsorted(a.mass, ch.hi - m, side="right")
                idx = slice(start, end)
            mm = a.mass[idx] + m
            pp = a.prob[idx] * p
            if ch.profile is not None:
                w = ch.weights(mm)
                pp *= (w>0) if self.support else w
            keep = pp > 0
            if np.any(keep):
                masses.append(mm[keep])
                neutrons.append(a.neutron[idx][keep] + n)
                probs.append(pp[keep])
                size += int(keep.sum())
                if size > 2*self.limit:
                    merged = Peaks.aggregate(np.concatenate(masses),np.concatenate(neutrons),
                                             np.concatenate(probs),self.support)
                    if len(merged)>self.limit:
                        raise ValueError("Isotope cluster exceeds max_peaks in the product window")
                    masses,neutrons,probs = [merged.mass],[merged.neutron],[merged.prob]
                    size = len(merged)
        if not probs:
            return Peaks([], [], [])
        # Coalesce duplicate peaks from the two blocks after filtering.
        out = Peaks.aggregate(np.concatenate(masses), np.concatenate(neutrons),
                              np.concatenate(probs),self.support)
        if len(out)>self.limit:
            raise ValueError("Isotope cluster exceeds max_peaks in the product window")
        return out

    def transmit_windows(self, channels, shifts):
        """Integrate several rectangular windows with one set of range queries."""
        return self.window_sums([c.lo for c in channels],
                                [c.hi for c in channels], shifts)

    def window_sums(self, lo, hi, shifts):
        """Integrate closed mass intervals for the supplied shifts.

        Retain Python integers if a custom isotope database needs more
        precision than a signed 64-bit grid can represent.
        """
        a, b = self.a, self.b
        dtype = object if any(np.asarray(v).dtype == object
                              for v in (a.mass, b.mass, lo, hi, shifts)) else np.int64
        lo, hi, shifts = (np.asarray(v, dtype=dtype) for v in (lo, hi, shifts))
        nq, nm = len(lo), len(shifts)
        out = np.zeros((nq,nm))
        if not nq or not nm or not len(a) or not len(b):
            return out
        batch = max(1, WORK_ENTRIES//max(1,len(b)))
        dest = out.ravel()
        for i in range(0,nq*nm,batch):
            j = np.arange(i,min(i+batch,nq*nm))
            q,m = j//nm,j%nm
            delta = shifts[m,None]+b.mass
            values = a.ranges((lo[q,None]-delta,hi[q,None]-delta))
            dest[j] = np.sum(values*b.prob,axis=1)
        return out

    def transmit(self, ch, shift):
        """Probability of transmission at each supplied complementary mass shift."""
        a, b = self.a, self.b
        shift = np.asarray(shift, dtype=np.int64)
        answer = np.zeros(shift.shape, dtype=float)
        if ch.hi < ch.lo or not len(a) or not len(b):
            return answer
        if ch.all:
            return np.full(shift.shape, a.prob.sum() * b.prob.sum(), dtype=float)
        # Rectangular isolation/extraction regions: vectorized positive range sums.
        if ch.profile is None:
            return self.transmit_windows([ch],shift.ravel())[0].reshape(shift.shape)
        # A measured transmission profile can have arbitrary piecewise-linear
        # weights. Evaluate only peaks in its physical support, without making
        # a rectangular-window assumption or truncating low probabilities.
        flat, dest = shift.ravel(), answer.ravel()
        for i, d in enumerate(flat):
            total = 0.
            for m, p in zip(b.mass, b.prob):
                delta = d + m
                lo = np.searchsorted(a.mass, ch.lo - delta, side="left")
                hi = np.searchsorted(a.mass, ch.hi - delta, side="right")
                w = ch.weights(a.mass[lo:hi] + delta)
                total += p * np.dot(a.prob[lo:hi], (w>0) if self.support else w)
            dest[i] = total
        return answer


def _compositions(n, k):
    """Enumerate isotope count vectors, not individual atomic assignments."""
    if k == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for rest in _compositions(n - i, k - 1):
                yield (i,) + rest


def elemental_peaks(masses, neutrons, probs, count, limit, support=False):
    """One elemental isotope block using binary convolution or multinomial counts."""
    if not count:
        return Peaks.unit()
    masses = np.asarray(masses)
    neutrons = np.asarray(neutrons, dtype=np.int64)
    if masses.dtype != object and int(masses[-1])*count > np.iinfo(np.int64).max:
        raise OverflowError("Exact shifts exceed integer range")
    active = np.flatnonzero(probs)
    m, n, p = masses[active], neutrons[active], np.asarray(probs)[active]
    if support:
        p = np.ones(len(p))
    if len(p) == 1:
        return Peaks(np.asarray([m[0]*count], dtype=masses.dtype),
                     [n[0]*count], [p[0]**count])
    if len(p) == 2:
        if count+1>limit:
            raise ValueError("Isotope cluster exceeds max_peaks")
        k = np.arange(count+1, dtype=np.int64)
        v = power(p, count, support)
        mk = k.astype(object) if masses.dtype == object else k
        out = Peaks.aggregate(m[0]*(count-mk)+m[1]*mk,
                              n[0]*(count-k)+n[1]*k, v, support)
    else:
        size = math.comb(count+len(p)-1, len(p)-1) if hasattr(math, "comb") else (
            math.factorial(count+len(p)-1)//math.factorial(count)//math.factorial(len(p)-1))
        if size > limit:
            raise ValueError("Isotope cluster exceeds max_peaks")
        k = np.asarray(list(_compositions(count,len(p))), dtype=np.int64)
        v = (np.ones(len(k)) if support else
             np.exp(gammaln(count+1)-gammaln(k+1).sum(axis=1)+k@np.log(p)))
        out = Peaks.aggregate(k@m, k@n, v, support)
    if len(out) > limit:
        raise ValueError("Isotope cluster exceeds max_peaks")
    return out


def merge_blocks(blocks, limit, support=False):
    """Keep two factors when a full fine-structure cluster is too large.

    Balancing their sizes limits memory without dropping probability.
    """
    a, b = Peaks.unit(), Peaks.unit()
    for block in sorted(blocks, key=len, reverse=True):
        if len(a) > len(b):
            a, b = b, a
        if len(a)*len(block) > limit:
            # The product upper bound can overestimate the unique support
            # (notably for purity and natural abundance of one element).
            try:
                a = a.merge(block, limit, support)
            except ValueError:
                raise ValueError("Isotope cluster exceeds max_peaks; narrow the method or increase max_peaks")
        else:
            a = a.merge(block, limit, support)
    return a, b


class MatrixBuilder:
    """Evaluate the same forward operator by acquisition-specific algorithms."""

    def __init__(self, experiment, support=False):
        self.e = experiment
        self.support = support
        self.limit = experiment.limit
        self.states = np.asarray(experiment.states, dtype=np.int64)
        self.total = self.states @ np.asarray(
            [[int(el == t) for t in experiment.tr] for el, _ in experiment.blocks],
            dtype=np.int64)
        self._nominal_power = lru_cache(maxsize=512)(self._nominal_power)
        self._nominal_cluster = lru_cache(maxsize=256)(self._nominal_cluster)
        self._element = _cached_blocks(self._element, CACHE_BYTES//4)
        self._fixed = _cached_blocks(self._fixed, CACHE_BYTES//4)
        self._spectra = OrderedDict()
        self._spectrum_bytes = 0

    def _parts(self, fragment, loss):
        """Separate labelable and background atoms in the retained ion or complementary loss."""
        if fragment is None:
            return self.e.parent, self.e.deriv
        a, b = self.e.parts[fragment]
        return (self.e.parent - a, self.e.deriv - b) if loss else (a, b)

    def _max_mass(self, a, b):
        return sum(max(self.e.mass[el]) * n for el, n in (a+b).items())

    def _nominal_power(self, el, probs, n):
        """Calculate one elemental nominal isotope distribution on the neutron-shift grid."""
        if not n:
            return np.array([1.])
        shifts = [round(m / 1e9) for m in self.e.mass[el]]
        if max(shifts)*n > 1000000:
            raise OverflowError("Sparse nominal mass support")
        v = np.zeros(max(shifts) + 1)
        for k, p in zip(shifts, probs):
            v[k] += (p>0) if self.support else p
        d = power(v, n, self.support)
        if np.count_nonzero(d) > self.limit:
            raise ValueError("Isotope cluster exceeds max_peaks")
        return d

    def _nominal_cluster(self, fragment, loss, counts):
        """Convolve intended labels, unlabelled atoms and background for one ion or loss."""
        a, b = self._parts(fragment, loss)
        heavy = dict(zip(self.e.tr, counts))
        d = np.array([1.])
        for el in a+b:
            h = heavy.get(el, 0)
            for n, p in ((h, self.e.pure.get(el)), (a[el]-h, self.e.base[el]),
                         (b[el], self.e.nat[el])):
                if n:
                    other = self._nominal_power(el, p, n)
                    if len(d) + len(other) > 1000001:
                        raise OverflowError("Sparse nominal mass support")
                    d = np.convolve(d, other)
                    if self.support:
                        d = (d>0).astype(float)
                    if np.count_nonzero(d) > self.limit:
                        raise ValueError("Isotope cluster exceeds max_peaks")
        return d

    def _element(self, el, probs, count):
        """One elemental block on the generalized acquisition mass grid."""
        masses = self.e.mass[el]
        neutrons = [round(m/1e9) for m in masses]
        return elemental_peaks(masses, neutrons, probs, count, self.limit, self.support)

    def _merge_blocks(self, blocks):
        return merge_blocks(blocks, self.limit, self.support)

    def _fixed(self, fragment, loss):
        """Calculate reusable isotope blocks independent of the tracer counts."""
        a, b = self._parts(fragment, loss)
        blocks = []
        for el in a+b:
            n = a[el]+b[el] if el not in self.e.tr else b[el]
            if n:
                blocks.append(self._element(el, self.e.nat[el], n))
        # Reuse the non-tracer and derivative clusters across label states.
        return self._merge_blocks(blocks)

    def _spectrum(self, fragment, loss, counts, materialize):
        """Construct a factored exact isotope distribution for a specified labeling composition."""
        key = fragment, loss, counts, materialize
        if key in self._spectra:
            self._spectra.move_to_end(key)
            return self._spectra[key]
        a, _ = self._parts(fragment, loss)
        h = dict(zip(self.e.tr, counts))
        blocks = list(self._fixed(fragment, loss))
        for el in self.e.tr:
            n = a[el]
            if not n:
                continue
            # For a two-isotope tracer both purity and natural abundance
            # live on the same polynomial grid. Combine them before expanding
            # across other elements, as in the v2 binary tracer algorithm.
            if len(self.e.mass[el]) == 2:
                pur,base = np.asarray(self.e.pure[el]),np.asarray(self.e.base[el])
                if self.support:
                    pur,base = (pur>0).astype(float),(base>0).astype(float)
                v = np.convolve(power(pur,h[el],self.support),
                                power(base,n-h[el],self.support))
                m = self.e.mass[el][1]; k = np.arange(n+1, dtype=np.int64)
                block = Peaks.aggregate(k*m, k*round(m/1e9), v, self.support)
                if len(block)>self.limit:
                    raise ValueError("Isotope cluster exceeds max_peaks")
            else:
                block = self._element(el, self.e.pure[el], h[el]).merge(
                    self._element(el, self.e.base[el], n-h[el]), self.limit,self.support)
            blocks.append(block)
        a, b = self._merge_blocks(blocks)
        obj = Spectrum(a, b, self.limit, materialize=materialize,support=self.support)
        # A retained spectrum is already reused for every loss composition
        # while processing its label counts. Cache the complementary spectra
        # across retained counts; caching both would evict useful loss blocks.
        cost = obj.cache_cost
        if loss and cost <= CACHE_BYTES:
            while self._spectra and self._spectrum_bytes + cost > CACHE_BYTES:
                _, old = self._spectra.popitem(last=False)
                self._spectrum_bytes -= old.cache_cost
            self._spectra[key] = obj
            self._spectrum_bytes += cost
        return obj

    @staticmethod
    def _lookup(d, k):
        """Return a nominal probability, including zero outside the distribution support."""
        return d[k] if 0 <= k < len(d) else 0.

    def _nominal_rows(self, f, rows, indices, A, retained, lost):
        """Evaluate nominal product and precursor gates using convolution distributions."""
        cr, ir = np.unique(retained, axis=0, return_inverse=True)
        cl, il = np.unique(lost, axis=0, return_inverse=True)
        R = [self._nominal_cluster(f, False, tuple(r)) for r in cr]
        selected = any(rows[i]["precursor"] != "all" for i in indices)
        L = [self._nominal_cluster(f, True, tuple(l)) for l in cl] if selected else []
        # Vectorize over distinct retained/lost counts, then scatter identical
        # physical columns into the original position-resolved state space.
        for i in indices:
            q, p = nominal(rows[i]["precursor"]), nominal(rows[i]["product"])
            if p is None:
                if q is None:
                    A[i] = np.array([d.sum() for d in R])[ir]
                else:
                    # Product "all": use the complete precursor distribution,
                    # independent of the fragmentation pattern.
                    ct,it = np.unique(self.total,axis=0,return_inverse=True)
                    A[i] = np.array([self._lookup(
                        self._nominal_cluster(None,False,tuple(t)),q)
                        for t in ct])[it]
            else:
                v = np.array([self._lookup(d,p) for d in R])[ir]
                if q is not None:
                    v *= np.array([self._lookup(d,q-p) for d in L])[il]
                A[i] = v

    def _exact_rows(self, f, rows, indices, A, retained, lost):
        """Evaluate exact or mixed gates without enumerating every precursor isotope assignment."""
        e = self.e
        fmax = self._max_mass(*self._parts(f,False))
        qmax = fmax + self._max_mass(*self._parts(f,True))
        if qmax >= np.iinfo(np.int64).max//2:
            raise OverflowError("Exact shifts exceed integer range")
        pp = {rows[i]["product"]:Channel(rows[i]["product"],e.fragments[f],fmax)
              for i in indices}
        qq = {rows[i]["precursor"]:Channel(rows[i]["precursor"],e.q,qmax)
              for i in indices}
        all_indices = [i for i in indices if rows[i]["precursor"]=="all"]
        selected = [i for i in indices if rows[i]["precursor"]!="all"]
        # If every product is transmitted, the signal is just that of the
        # complete precursor. This also handles very large complementary
        # clusters without ever forming their full Cartesian product.
        precursor_only = [i for i in selected if rows[i]["product"]=="all"]
        if precursor_only:
            ct,it = np.unique(self.total,axis=0,return_inverse=True)
            data = np.empty((len(precursor_only),len(ct)))
            for j,t in enumerate(ct):
                X = self._spectrum(None,False,tuple(t),False)
                for k,i in enumerate(precursor_only):
                    data[k,j] = X.transmit(qq[rows[i]["precursor"]],[0])[0]
            A[precursor_only] = data[:,it]
            selected = [i for i in selected if i not in precursor_only]
        # Calculate the probability of each physical row for every distinct
        # pair of counts, then assign it to all equivalent columns.
        cr, ir = np.unique(retained, axis=0, return_inverse=True)
        pairs, inv = np.unique(np.concatenate((retained,lost),axis=1),
                               axis=0, return_inverse=True)
        n = len(e.tr)
        if all_indices:
            values = np.empty((len(all_indices),len(cr)))
            for j,r in enumerate(cr):
                R = self._spectrum(f,False,tuple(r),False)
                rect = [k for k,i in enumerate(all_indices)
                        if pp[rows[i]["product"]].profile is None]
                if rect:
                    values[rect,j] = R.transmit_windows(
                        [pp[rows[all_indices[k]]["product"]] for k in rect],[0])[:,0]
                for k,i in enumerate(all_indices):
                    ch = pp[rows[i]["product"]]
                    if ch.profile is not None:
                        values[k,j] = R.transmit(ch,np.array([0],dtype=np.int64))[0]
            A[all_indices] = values[:,ir]
        if not selected:
            return
        by_q = defaultdict(list)
        for i in selected:
            by_q[rows[i]["precursor"]].append(i)
        vals = np.empty((len(selected),len(pairs)), dtype=float)
        pos = {i:j for j,i in enumerate(selected)}
        # Process pairs grouped by retained counts, reusing the projection for
        # every complementary labeling composition. Channel projections are
        # filtered BEFORE taking Cartesian products with the loss.
        current_r = None
        for j,pair in enumerate(pairs):
            r,l = tuple(pair[:n]),tuple(pair[n:])
            if r != current_r:
                R = self._spectrum(f,False,r,True)
                projections = {p:R.project(pp[p]) for p in {rows[i]["product"] for i in selected}}
                packed, layouts, rectangle_groups = {}, {}, defaultdict(list)
                for q, ix in by_q.items():
                    # Reuse the physical product layout when several Q1
                    # channels measure exactly the same set of product peaks.
                    layout = tuple(rows[i]["product"] for i in ix)
                    if layout not in layouts:
                        parts = [projections[p] for p in layout]
                        layouts[layout] = (
                            np.concatenate([x.mass for x in parts]),
                            np.concatenate([x.neutron for x in parts]),
                            np.concatenate([x.prob for x in parts]),
                            np.repeat(np.arange(len(ix)),[len(x) for x in parts]))
                    packed[q] = (*layouts[layout], [pos[i] for i in ix])
                    if qq[q].profile is None and qq[q].nominal is None:
                        rectangle_groups[layout].append(q)
                current_r = r
            L = None
            for qs in rectangle_groups.values():
                m,k,pr,channel,ix = packed[qs[0]]
                for first in range(0,len(qs),max(1,WORK_ENTRIES//max(1,len(pr)))):
                    batch = qs[first:first+max(1,WORK_ENTRIES//max(1,len(pr)))]
                    if not len(pr):
                        for q in batch:
                            vals[packed[q][-1],j] = 0.
                        continue
                    if L is None:
                        L = self._spectrum(f,True,l,True)
                    transmission = L.transmit_windows([qq[q] for q in batch],m)
                    for q,weights in zip(batch,transmission):
                        vals[packed[q][-1],j] = np.bincount(
                            channel,weights=pr*weights,minlength=len(ix))
            for q,(m,k,pr,channel,ix) in packed.items():
                ch = qq[q]
                if ch.profile is None and ch.nominal is None:
                    continue
                if not len(pr):
                    vals[ix,j] = 0.
                    continue
                if ch.nominal is not None:
                    d = self._nominal_cluster(f,True,l)
                    lookup = ch.nominal-k
                    valid = (lookup>=0)&(lookup<len(d))
                    transmission = np.zeros(len(pr))
                    transmission[valid] = d[lookup[valid]]
                else:
                    if L is None:
                        L = self._spectrum(f,True,l,True)
                    transmission = L.transmit(ch,m)
                vals[ix,j] = np.bincount(channel,weights=pr*transmission,minlength=len(ix))
        A[selected] = vals[:,inv]

    def build(self, rows):
        """Partition the measurements by fragment and gate type and assemble their response rows."""
        A = np.empty((len(rows),len(self.states)), dtype=float)
        fragments = defaultdict(list)
        for i,row in enumerate(rows):
            fragments[row["fragment"]].append(i)
        for f,indices in fragments.items():
            kept = self.states @ np.asarray(
                [[int(el==t and f in names) for t in self.e.tr] for el,names in self.e.blocks],
                dtype=np.int64)
            lost = self.total-kept
            lo,hi = [],[]
            fmax = self._max_mass(*self._parts(f,False))
            lmax = self._max_mass(*self._parts(f,True))
            qmax = fmax+lmax
            la,lb=self._parts(f,True)
            lnom = sum(max(round(m/1e9) for m in self.e.mass[el])*n
                       for el,n in (la+lb).items())
            channels = {}
            def channel(label, stage):
                key=label,stage
                if key not in channels:
                    channels[key]=Channel(label,self.e.q if stage=="q" else self.e.fragments[f],
                                          qmax if stage=="q" else fmax)
                return channels[key]
            for i in indices:
                row=rows[i]
                q,p=row["precursor"],row["product"]
                qn,pn=nominal(q),nominal(p)
                if qn is not None and pn is not None and not 0<=qn-pn<=lnom:
                    A[i]=0.
                    continue
                if q!="all" and p!="all" and qn is None and pn is None:
                    Q,P=channel(q,"q"),channel(p,"p")
                    if Q.hi<P.lo or Q.lo>P.hi+lmax or Q.hi<Q.lo or P.hi<P.lo:
                        A[i]=0.
                        continue
                if all(x=="all" or nominal(x) is not None for x in (p,q)):
                    lo.append(i)
                else:
                    hi.append(i)
            if lo:self._nominal_rows(f,rows,lo,A,kept,lost)
            if hi:self._exact_rows(f,rows,hi,A,kept,lost)
        factors = np.array([float(1 if r.get("response") in ("",None) else r["response"])
                            for r in rows])
        if not self.support:
            A *= factors[:,None]
        return A
