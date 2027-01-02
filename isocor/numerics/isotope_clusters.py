"""Nominal and exact isotope mass distributions.

An isotope cluster describes the probability of each mass shift, independently
of which measurement will observe it. Exact-mass blocks keep nominal increments
separately and can be convolved without materializing the full Cartesian product.
All positive probabilities are retained; memory limits raise explicit errors.
"""
from fractions import Fraction
import math
import sys
from isocor._progress import checkpoint
from isocor.numerics.resources import check_bins
import numpy as np
from scipy.special import gammaln

# Bound transient Cartesian products, including shifted-window integration.
WORK_ENTRIES = 262144

def power(vector, n, support=False):
    """Polynomial exponentiation by convolution (including the n=0 case)."""
    out = np.array([1.])
    check_bins(1 + n * (len(vector)-1))
    while n:
        checkpoint()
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


def exact_mass_grid(elements, database):
    """Integer mass shifts on the coarsest grid that represents the database exactly."""
    shifts = {}
    scale = 1
    for element in elements:
        masses = [Fraction(m.item() if isinstance(m, np.generic) else m)
                  for m in database[element]["mass"]]
        shifts[element] = [m - masses[0] for m in masses]
        for m in shifts[element]:
            scale = scale * m.denominator // math.gcd(scale, m.denominator)
    return scale, {e: tuple(int(m * scale) for m in values)
                   for e, values in shifts.items()}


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
        # Object arrays store pointers, not the memory of the Python integers.
        integers = len(self) * sys.getsizeof(self.max_mass) if self.mass.dtype == object else 0
        return self.mass.nbytes + self.neutron.nbytes + self.prob.nbytes + integers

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
            return Peaks(mass + int(self.mass[0]),
                         other.neutron + self.neutron[0],
                         other.prob * self.prob[0])
        result = Peaks([], [], [])
        chunk = max(1, WORK_ENTRIES // len(other))
        for i in range(0, len(self), chunk):
            checkpoint()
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
                raise ValueError("Isotope cluster exceeds max_peaks. Check molecular size and resolution; use fewer fragments or increase max_peaks in the Python API if memory permits.")
        return result

    def ranges(self, intervals):
        """Return positive sums for closed integer mass intervals.

        A segment tree stores sums over disjoint blocks. Unlike subtracting
        two cumulative probabilities near one, this never cancels a real,
        very small peak into zero.
        """
        lo, hi = intervals
        mass = self.mass
        if lo.dtype == object and mass.dtype != object:
            mass = mass.astype(object)
        a = np.searchsorted(mass, lo, side="left")
        b = np.maximum(np.searchsorted(mass, hi, side="right"), a)
        # Exact-mass windows often contain at most one peak per block.
        # Avoid building or traversing a sum tree in that common case.
        if np.all(b - a <= 1):
            out = np.zeros(a.shape, dtype=float)
            nonempty = a < b
            out[nonempty] = self.prob[a[nonempty]]
            return out
        if not hasattr(self, "_tree"):
            width = 1 << (max(1, len(self)) - 1).bit_length()
            tree = np.zeros(2 * width, dtype=float)
            tree[width:width + len(self)] = self.prob
            k = width
            while k > 1:
                tree[k // 2:k] = tree[k:2*k].reshape(-1, 2).sum(axis=1)
                k //= 2
            self._tree, self._width = tree, width
        a, b = a + self._width, b + self._width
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
        dtype = object if a.mass.dtype == object or b.mass.dtype == object else np.int64
        mass = a.mass.astype(dtype, copy=False)
        size = 0
        for m, n, p in zip(b.mass, b.neutron, b.prob):
            if ch.nominal is not None:
                idx = np.flatnonzero(a.neutron == ch.nominal - n)
            elif ch.all:
                idx = slice(None)
            else:
                start = np.searchsorted(mass, ch.lo - int(m), side="left")
                end = np.searchsorted(mass, ch.hi - int(m), side="right")
                idx = slice(start, end)
            mm = mass[idx] + int(m)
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
                        raise ValueError("Isotope cluster exceeds max_peaks in the product window. Check the integration limits or increase max_peaks in the Python API if memory permits.")
                    masses,neutrons,probs = [merged.mass],[merged.neutron],[merged.prob]
                    size = len(merged)
        if not probs:
            return Peaks([], [], [])
        # Coalesce duplicate peaks from the two blocks after filtering.
        out = Peaks.aggregate(np.concatenate(masses), np.concatenate(neutrons),
                              np.concatenate(probs),self.support)
        if len(out)>self.limit:
            raise ValueError("Isotope cluster exceeds max_peaks in the product window. Check the integration limits or increase max_peaks in the Python API if memory permits.")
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
            checkpoint()
            j = np.arange(i,min(i+batch,nq*nm))
            q,m = j//nm,j%nm
            delta = shifts[m,None]+b.mass
            values = a.ranges((lo[q,None]-delta,hi[q,None]-delta))
            dest[j] = np.sum(values*b.prob,axis=1)
        return out

    def transmit(self, ch, shift):
        """Probability of transmission at each supplied complementary mass shift."""
        a, b = self.a, self.b
        dtype = object if any(v.dtype == object for v in (a.mass, b.mass, np.asarray(shift))) else np.int64
        shift = np.asarray(shift, dtype=dtype)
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
        mass = a.mass.astype(dtype, copy=False)
        for i, d in enumerate(flat):
            total = 0.
            for m, p in zip(b.mass, b.prob):
                delta = int(d) + int(m)
                lo = np.searchsorted(mass, ch.lo - delta, side="left")
                hi = np.searchsorted(mass, ch.hi - delta, side="right")
                w = ch.weights(mass[lo:hi] + delta)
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
            raise ValueError("Isotope cluster exceeds max_peaks. Check molecular size and resolution; use fewer fragments or increase max_peaks in the Python API if memory permits.")
        k = np.arange(count+1, dtype=np.int64)
        v = power(p, count, support)
        mk = k.astype(object) if masses.dtype == object else k
        out = Peaks.aggregate(m[0]*(count-mk)+m[1]*mk,
                              n[0]*(count-k)+n[1]*k, v, support)
    else:
        # Count multinomial compositions without constructing enormous
        # factorials on older Python versions. Stop as soon as the limit
        # is exceeded; the count is monotonic for nonnegative atom counts.
        size = 1
        for i in range(1, len(p)):
            size = size * (count + i) // i
            if size > limit:
                raise ValueError(f"Isotope cluster exceeds max_peaks ({limit:,}) for "
                                 f"{count:,} atoms and {len(p)} isotopes. Check the formula "
                                 "or increase max_peaks in the Python API if memory permits.")
        k = np.asarray(list(_compositions(count,len(p))), dtype=np.int64)
        v = (np.ones(len(k)) if support else
             np.exp(gammaln(count+1)-gammaln(k+1).sum(axis=1)+k@np.log(p)))
        out = Peaks.aggregate(k@m, k@n, v, support)
    if len(out) > limit:
        raise ValueError("Isotope cluster exceeds max_peaks. Check molecular size and resolution; use fewer fragments or increase max_peaks in the Python API if memory permits.")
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
                raise ValueError("Isotope cluster exceeds max_peaks; narrow the method or increase max_peaks in the Python API")
        else:
            a = a.merge(block, limit, support)
    return a, b


class SingleTracerMassKernel:
    """Shared exact-mass blocks in the original MS mass-window convention."""

    def __init__(self, corrector):
        self.c = corrector
        self.limit = corrector.max_peaks
        el = corrector._tracer_el
        self.count = corrector.formula[el]
        # Convert the actual database masses to a common exact integer grid.
        # This preserves the precision of custom Decimal masses, as well as
        # the 10 decimal places of the default isotope database.
        scale, grid = exact_mass_grid(set(corrector.correction_formula) | {el},
                                      corrector.data_isotopes)
        self.step = grid[el][corrector._idx_tracer]
        if self.step <= 0:
            raise ValueError("The tracer must be heavier than the lightest isotope")
        # A closed interval on the integer grid includes exactly the masses
        # allowed by the original Decimal versus float tolerance comparison.
        self.width = math.floor(Fraction(float(corrector.correction_limit)) * scale)
        self.background_max = sum(max(grid[e]) * n
                                  for e, n in corrector.correction_formula.items())
        span = self.background_max + self.count * max(grid[el]) + self.width
        # Keep the fast fixed-width path for ordinary databases. Python ints
        # avoid overflow when a custom database uses many decimal places.
        self.dtype = object if 2 * span > np.iinfo(np.int64).max else np.int64
        self.grid = {e: np.asarray(v, dtype=self.dtype) for e, v in grid.items()}
        blocks = [self.element(e, corrector.data_isotopes[e]["abundance"], n)
                  for e, n in corrector.correction_formula.items() if n]
        self.fixed = merge_blocks(blocks, self.limit)

    def element(self, el, probabilities, count):
        """Calculate one elemental probability distribution on the exact grid."""
        masses = self.grid[el]
        # Nominal shifts are irrelevant when only exact windows are measured.
        return elemental_peaks(masses, np.zeros(len(masses), dtype=np.int64),
                               probabilities, count, self.limit)

    def integrate(self, blocks, count):
        """Sum probabilities in windows centered at integer tracer increments."""
        if count > self.limit:
            raise ValueError("Mass distribution exceeds max_peaks; increase max_peaks in the Python API")
        centers = np.asarray([i * self.step for i in range(count)], dtype=self.dtype)
        spectrum = Spectrum(*blocks, self.limit)
        # Factoring the distribution avoids expanding the full Cartesian
        # product of isotope clusters. Positive range sums preserve small
        # contributions, even beside much more abundant species.
        return spectrum.window_sums(centers - self.width, centers + self.width,
                                    np.asarray([0], dtype=self.dtype))[:, 0]

    def background_distribution(self):
        """Return the background mass vector for binary tracer convolution."""
        # Include the last window if its center lies just above the heaviest
        # background species but that species is still within the window.
        count = (self.background_max + self.width) // self.step + 1
        return self.integrate(self.fixed, count).tolist()

    def matrix(self):
        """Construct columns when the tracer element has more than two isotopes."""
        el = self.c._tracer_el
        pure = self.c.tracer_purity
        natural = self.c.data_isotopes[el]["abundance"]
        base = natural if self.c.correct_NA_tracer else [1.] + [0.] * (len(natural) - 1)
        if self.count + 1 > self.limit:
            raise ValueError("Mass distribution exceeds max_peaks; increase max_peaks in the Python API")
        result = np.zeros((self.count + 1, self.count + 1))
        for i in range(self.count + 1):
            checkpoint()
            # Combine the labelled and unlabelled tracer atoms, then combine
            # their block with the background factors reused by every column.
            tracer = self.element(el, pure, i).merge(
                self.element(el, base, self.count - i), self.limit)
            blocks = merge_blocks([*self.fixed, tracer], self.limit)
            result[:, i] = self.integrate(blocks, self.count + 1)
        return result
