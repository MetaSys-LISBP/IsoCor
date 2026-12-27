"""Threshold-free exact-mass calculation for single-tracer MS.

The original single-tracer MS model uses equally spaced extraction windows,
with a fixed mass tolerance calculated at the monoisotopic ion. This kernel
preserves that model rather than substituting the peak-dependent windows
used for explicitly specified acquisitions.
"""
from fractions import Fraction
import math

import numpy as np

from .response_matrix import Peaks, Spectrum, elemental_peaks, merge_blocks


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
        shifts = {}
        scale = 1
        for element in set(corrector.correction_formula) | {el}:
            masses = [Fraction(m) for m in corrector.data_isotopes[element]["mass"]]
            shifts[element] = [m - masses[0] for m in masses]
            for m in shifts[element]:
                scale = scale * m.denominator // math.gcd(scale, m.denominator)
        grid = {element: [int(m * scale) for m in values]
                for element, values in shifts.items()}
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
            raise ValueError("Mass distribution exceeds max_peaks; increase max_peaks")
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
            raise ValueError("Mass distribution exceeds max_peaks; increase max_peaks")
        result = np.zeros((self.count + 1, self.count + 1))
        for i in range(self.count + 1):
            # Combine the labelled and unlabelled tracer atoms, then combine
            # their block with the background factors reused by every column.
            tracer = self.element(el, pure, i).merge(
                self.element(el, base, self.count - i), self.limit)
            blocks = merge_blocks([*self.fixed, tracer], self.limit)
            result[:, i] = self.integrate(blocks, self.count + 1)
        return result
