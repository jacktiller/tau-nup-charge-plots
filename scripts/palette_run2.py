"""
palette_run2.py -- the extra colour series this run needs, validated with the
project's own checker.

palette_qc.py is a byte-identical copy of scd_full_run/scripts/palette_qc.py
and is deliberately left alone, so the two runs share one validator. The
series below are new, because this run has figures the first run did not: five
states rather than nine, a three-level charge comparison, and a two-bar poster
panel.

Each series was SEARCHED rather than chosen by eye: candidates were scored
with palette_qc.check() at the all-pairs level (not merely adjacent pairs,
because a grouped bar chart puts non-adjacent colours side by side) and the
combination with the largest worst-case margin was kept.

Run standalone to re-validate:
    python scripts/palette_run2.py
"""

from __future__ import annotations

from palette_qc import ISOFORM_SERIES, SINGLE_SERIES, check  # noqa: F401

# Five states. The first five of ISOFORM_SERIES do NOT pass at the all-pairs
# level (worst normal dE 12.9, below the 15.0 floor), so a separate series is
# used. Worst CVD dE 11.8, worst normal dE 20.9.
STATE_SERIES = ["#1b4f9c", "#6aa9ef", "#4f9e23", "#a33208", "#e07b94"]

# Three charge magnitudes: -1.0 (aspartate, real), -1.5 and -2.0
# (counterfactual). Worst CVD dE 9.2, worst normal dE 24.0.
CHARGE_SERIES = ["#2a78d6", "#eb6834", "#1baf7a"]

# Two bars for the poster panel: unmodified vs PAD12. Worst CVD dE 26.1.
POSTER_SERIES = ["#2a78d6", "#c0392b"]

# Inside / outside the repeat-domain window.
INOUT_SERIES = ["#2a78d6", "#c0392b"]


if __name__ == "__main__":
    print("=" * 78)
    print("Palette QC for scd_run2 figures")
    print("=" * 78)
    results = [
        check(STATE_SERIES, "light", "all", "5-state series"),
        check(CHARGE_SERIES, "light", "all", "3-charge series (-1/-1.5/-2.0)"),
        check(POSTER_SERIES, "light", "all", "2-bar poster series"),
        check(ISOFORM_SERIES, "light", "adjacent", "6-isoform series (reused)"),
        check(SINGLE_SERIES, "light", "adjacent", "single series (reused)"),
    ]
    print(f"\noverall: {'OK' if all(results) else 'REVIEW NEEDED'}")
    print("\nNote: a contrast WARN means the colour sits below 3:1 against the")
    print("surface, which obliges something other than colour to carry the")
    print("value. Every bar in this run carries a direct numeric label, and")
    print("the full table ships as CSV and XLSX.")
    print("=" * 78)
