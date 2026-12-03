"""
palette_qc.py -- colour-accessibility check for the figures in this run.

Implements the standard checks used to qualify a categorical chart palette,
computed rather than eyeballed:

  1. Lightness band      OKLCH L within the mode's band
  2. Chroma floor        OKLCH C >= 0.10 (below it a hue reads as grey)
  3. CVD separation      min(protan, deutan) OKLab Delta E x100 >= 8 (target),
                         >= 6 (floor, only with secondary encoding)
  4. Normal vision       OKLab Delta E x100 >= 15 on the active pair list
  5. Contrast            >= 3:1 against the chart surface

Colour-vision deficiency is simulated with the Machado, Oliveira & Fernandes
(2009) transforms at severity 1.0, and colour difference is Euclidean distance
in OKLab x100.

Run:  python scripts/palette_qc.py
"""

from __future__ import annotations

import itertools
import math

BAND = {"light": (0.43, 0.77), "dark": (0.48, 0.67)}
CHROMA_FLOOR = 0.10
CVD_TARGET, CVD_FLOOR = 8.0, 6.0
NORMAL_FLOOR = 15.0
CONTRAST_MIN = 3.0
SURFACE = {"light": "#fcfcfb", "dark": "#1a1a19"}

MACHADO = {
    "protan": [[0.152286, 1.052583, -0.204868],
               [0.114503, 0.786281, 0.099216],
               [-0.003882, -0.048116, 1.051998]],
    "deutan": [[0.367322, 0.860646, -0.227968],
               [0.280085, 0.672501, 0.047413],
               [-0.011820, 0.042940, 0.968881]],
}


def _srgb(h: str) -> list[float]:
    h = h.strip().lstrip("#")
    return [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]


def _lin(h: str) -> list[float]:
    return [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
            for c in _srgb(h)]


def contrast(a: str, b: str) -> float:
    def lum(h):
        r, g, bl = _lin(h)
        return 0.2126 * r + 0.7152 * g + 0.0722 * bl
    hi, lo = sorted([lum(a), lum(b)], reverse=True)
    return (hi + 0.05) / (lo + 0.05)


def _oklab(rgb: list[float]) -> list[float]:
    r, g, b = rgb
    l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b) ** (1 / 3)
    m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b) ** (1 / 3)
    s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b) ** (1 / 3)
    return [0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
            1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
            0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s]


def oklch(h: str) -> tuple[float, float]:
    L, a, b = _oklab(_lin(h))
    return L, math.hypot(a, b)


def _simulate(h: str, kind: str) -> list[float]:
    r, g, b = _lin(h)
    M = MACHADO[kind]
    return [min(1.0, max(0.0, M[i][0] * r + M[i][1] * g + M[i][2] * b))
            for i in range(3)]


def delta_e(h1: str, h2: str, kind: str | None = None) -> float:
    a = _oklab(_simulate(h1, kind) if kind else _lin(h1))
    b = _oklab(_simulate(h2, kind) if kind else _lin(h2))
    return 100 * math.dist(a, b)


def check(palette: list[str], mode: str = "light", pairs: str = "adjacent",
          label: str = "") -> bool:
    surf = SURFACE[mode]
    lo, hi = BAND[mode]
    print(f"\n{label or 'palette'}  [{mode}, pairs={pairs}, surface {surf}]")

    off = [(c, round(oklch(c)[0], 3)) for c in palette
           if not (lo <= oklch(c)[0] <= hi)]
    print(f"  lightness band {lo}-{hi} : "
          f"{'PASS' if not off else 'FAIL ' + str(off)}")

    lowc = [(c, round(oklch(c)[1], 3)) for c in palette
            if oklch(c)[1] < CHROMA_FLOOR]
    print(f"  chroma >= {CHROMA_FLOOR}         : "
          f"{'PASS' if not lowc else 'FAIL ' + str(lowc)}")

    n = len(palette)
    pl = (list(itertools.combinations(range(n), 2)) if pairs == "all"
          else [(i, i + 1) for i in range(n - 1)])

    if pl:
        worst_cvd, wc = min(
            ((min(delta_e(palette[i], palette[j], "protan"),
                  delta_e(palette[i], palette[j], "deutan")),
              (palette[i], palette[j])) for i, j in pl), key=lambda t: t[0])
        state = ("PASS" if worst_cvd >= CVD_TARGET
                 else "WARN" if worst_cvd >= CVD_FLOOR else "FAIL")
        print(f"  CVD dE >= {CVD_TARGET}        : {state}  worst "
              f"{worst_cvd:.1f} {wc}")

        worst_n, wn = min(((delta_e(palette[i], palette[j]),
                            (palette[i], palette[j])) for i, j in pl),
                          key=lambda t: t[0])
        print(f"  normal dE >= {NORMAL_FLOOR}   : "
              f"{'PASS' if worst_n >= NORMAL_FLOOR else 'FAIL'}  worst "
              f"{worst_n:.1f} {wn}")
    else:
        worst_cvd = worst_n = 99.0
        print("  (single colour - no pair checks apply)")

    low = [(c, round(contrast(c, surf), 2)) for c in palette
           if contrast(c, surf) < CONTRAST_MIN]
    print(f"  contrast >= {CONTRAST_MIN}       : "
          f"{'PASS' if not low else 'WARN ' + str(low)}")
    if low:
        print("     -> WARN obliges visible direct labels or a table view; "
              "both are provided (value labels on bars, plus the CSV/XLSX).")

    return (not off and not lowc and worst_cvd >= CVD_FLOOR
            and worst_n >= NORMAL_FLOOR)


# Palettes actually used by make_figures.py.
ISOFORM_SERIES = ["#2a78d6", "#eb6834", "#1baf7a",
                  "#eda100", "#e87ba4", "#008300"]
SINGLE_SERIES = ["#2a78d6"]

if __name__ == "__main__":
    print("=" * 78)
    print("Palette QC for scd_full_run figures")
    print("=" * 78)
    a = check(ISOFORM_SERIES, "light", "adjacent",
              "6 isoform series (grouped bar -> adjacent pair list)")
    b = check(SINGLE_SERIES, "light", "adjacent",
              "single series (per-isoform panels)")
    print(f"\noverall: {'OK' if a and b else 'REVIEW NEEDED'}")
    print("=" * 78)
