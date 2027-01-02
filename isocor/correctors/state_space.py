"""Equivalent-position partition and isotope-count coordinates."""
from collections import Counter
from itertools import product
import numpy as np
from scipy.stats import binom
from isocor.base import atoms, require, positive


class IsotopicStateSpace:
    def __init__(self, parent, tr, kept, max_states):
        """Group positions by element and membership in the measured products.

        For fragments C1,C2 and C2,C3, the three carbons have distinct
        memberships. We need three binary counts, giving eight states.
        With only the first fragment, C1 and C2 always travel together.
        Their count takes values 0, 1 or 2 and that of C3 is 0 or 1,
        giving six states. Intact MS alone would need only four states.

        The operator therefore represents all distinguishable position
        classes without assuming independent incorporation across sites.
        The choice of measured channels can reduce the rank further.
        """
        self.tr = tuple(tr)
        # Check the minimal count before allocating atom IDs (also for joint acquisitions).
        minimum = 1
        for element in tr:
            minimum *= parent[element] + 1
        require(minimum <= max_states, f"Too many states: at least {minimum:,} (max_states={max_states:,}). Check the tracer atom counts or use fewer tracers.")
        # Equivalent positions have identical membership across all products.
        blocks = Counter()
        for e in tr:
            for atom in sorted(atoms({e: parent[e]})):
                blocks[
                    e, tuple(sorted(f for f in kept if atom in kept[f]))
                ] += 1
        self.blocks = sorted(blocks)
        # A block of n indistinguishable positions has n + 1 label counts.
        # Check the product before materialising all combinations.
        count = 1
        for b in self.blocks:
            count *= blocks[b] + 1
        require(
            count <= max_states,
            f"Too many states: {count:,} (max_states={max_states:,}). Use fewer fragments or tracer elements. "
            "If you have sufficient memory, increase max_states in the Python API.",
        )
        self.states = list(product(*(range(blocks[b] + 1) for b in self.blocks)))

    def example_composition(self):
        """Independent 50% labeling of each accessible tracer position.

        This is an illustrative population for the method editor, not an
        assumption of the correction. Each equivalent-position block has a
        binomial distribution; multiplying across blocks gives one joint
        population consistent with every measured fragment.
        """
        sizes = [max(state[i] for state in self.states)
                 for i in range(len(self.blocks))]
        weights = [binom.pmf(np.arange(n + 1), n, 0.5) for n in sizes]
        x = np.array([np.prod([w[k] for w, k in zip(weights, state)])
                      for state in self.states])
        return x / positive(x.sum())

    def counts(self, s, f=None):
        """Count incorporated tracer atoms in the precursor or product f.

        The order of the returned tuple is the order of the input tracers,
        independent of how the blocks are sorted internally.
        """
        return tuple(
            sum(
                i
                for i, (el, fs) in zip(s, self.blocks)
                if el == e and (f is None or f in fs)
            )
            for e in self.tr
        )

