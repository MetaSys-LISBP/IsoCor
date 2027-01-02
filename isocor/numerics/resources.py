"""Conservative allocation limits for dense isotope correction calculations.

Limits protect against unbounded allocations, rather than approximating the
isotope distribution or trying to guess the machine's available memory.
"""
MATRIX_ENTRIES = 5_000_000
TEMPLATE_CHANNELS = 200_000
NOMINAL_BINS = 5_000_000


def check_matrix(rows, states, context="matrix", limit=MATRIX_ENTRIES):
    entries = rows * states
    if entries <= 0:
        raise ValueError(f"Empty or oversized {context}: no channels or isotopic states. Check the method and measurements.")
    if entries > limit:
        raise ValueError(
            f"Empty or oversized {context}: {rows:,} measured channels × {states:,} isotopic states "
            f"would require {entries * 8 / 2**20:.1f} MiB for one matrix alone "
            f"(limit {limit:,} entries). Reduce the number of fragments, "
            "precursor selections or tracer elements, or correct smaller independent sets of measurements. "
            "No probabilities were discarded.")


def check_template(channels):
    if channels > TEMPLATE_CHANNELS:
        raise ValueError(
            f"The measurement template would contain {channels:,} channels "
            f"(limit {TEMPLATE_CHANNELS:,}). Narrow the precursor selection or "
            "generate separate templates for fewer fragments.")


def check_bins(bins):
    if bins > NOMINAL_BINS:
        raise ValueError(
            f"The nominal isotope distribution requires {bins:,} mass bins "
            f"(limit {NOMINAL_BINS:,}). Check the atom counts in the ion and derivative formulas.")
