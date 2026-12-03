"""
make_sliding_window.py -- 8-residue sliding-window charge figures.

Produces, as PNG and PDF:

    sliding_window_<isoform>      6 files, one per isoform: five states as
                                  stacked small multiples sharing one x-axis,
                                  with a labelled domain schematic above the
                                  first trace, a difference trace under each
                                  modified state, and the repeat-domain net
                                  charge annotated on every panel
    sliding_window_Nup98FG        the Nup98 FG-domain on its own axis, since
                                  it is a different length
    poster_charge_map_<isoform>   2 files (1N3R, 1N4R): a single unmodified
                                  trace making one argument -- the
                                  physiological sites fall inside the
                                  repeat-domain window and the PAD12 sites
                                  fall outside it

WINDOW SIZE AND METHOD follow Diez et al. (2022) Figure 1B, whose legend
states: "analyzed using EMBOSS (http://www.bioinformatics.nl/cgi-bin/emboss/
charge) with a sliding window of 8 aa". Charge is summed within each window
and plotted at the window centre.

COMPUTED HERE RATHER THAN IN EMBOSS, and the reason matters: EMBOSS accepts
only the twenty standard amino acids, so it cannot represent a phosphoserine,
an acetyl-lysine, or a substituted aspartate carrying a modified charge. It
could not draw four of the five states.

CHARGE CONVENTION -- STATED, NOT SMOOTHED OVER
----------------------------------------------
EMBOSS's Eamino.dat assigns histidine +0.5. This project assigns +0.1, which
validate_charge_model.py shows reproduces Diez et al.'s own published net
charges (worst error 0.20) where +0.5 does not (worst error 5.00). The two
conventions differ by 0.4 per histidine: up to 4.8 charge units on
full-length 2N4R, and up to 0.8 within any single 8-residue window. SHAPES
ARE COMPARABLE WITH FIGURE 1B; ABSOLUTE VALUES ARE NOT.

DOMAIN BOUNDARIES
-----------------
N1 (45-73), N2 (74-102) and R2 (275-305) are not assumed: they are the
cassettes this project's own alignment proved by reconstruction, with a
unique placement for N1+N2 and four equivalent placements for R2.

P1 (151-198), P2 (199-243) and R' (368-400) are STATED CONVENTIONS in 2N4R
numbering. Diez et al. name P1, P2 and R' but give no numeric limits in their
text. They affect only where a label sits, never a computed value.

Run:  python scripts/make_sliding_window.py
"""

from __future__ import annotations

import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from charge_model2 import (PH_CHARGES, REGION_STATE_ORDER, STATE_ORDER,
                           ModType, apply_state, assign_base_charges,
                           build_region_states, build_states)
from run_analysis2 import (FG_END, FG_START, NUP98_ACCESSION, RD_SPAN_2N4R,
                           map_rd_window, split_charge)
from tau_isoforms import (ISOFORM_ORDER, REFERENCE_ISOFORM, build_all_maps,
                          fetch_all_isoforms, fetch_fasta, parse_fasta)

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_ROOT = SCRIPT_DIR.parent
DATA_DIR = RUN_ROOT / "data"
FIG_DIR = RUN_ROOT / "figures"

WINDOW = 8
POSTER_ISOFORMS = ["1N3R", "1N4R"]

# Diez et al. 2022 quote +7.1 at pH 7.0 for their Nup98-FG construct, which
# they define as "aa 1-498" -- the same boundary used here. The canonical
# UniProt sequence (P52948-1) gives +9.10 over those residues. The cause is a
# different SPLICE ISOFORM, not a different boundary: P52948-2/-4/-5 give
# +7.20 by integer counting and +7.10 by Henderson-Hasselbalch at pH 7.0.
# Reported, not reconciled -- the charge model is unchanged. See the methods
# note for the residue-level account.
DIEZ_NUP98_FG_NET_CHARGE = 7.1

INK = "#0b0b0b"
INK_2 = "#52514e"
INK_3 = "#8b939c"
GRID = "#e6e5e1"
SURFACE = "#fcfcfb"

# Area fill, by sign. Validated together with the modification-type colours
# below at the all-pairs level: worst CVD dE 11.6, worst normal dE 15.2.
POS = "#2a78d6"
NEG = "#c0392b"
RD_SHADE = "#ece6f7"
DIFF = "#5c5470"

# Modification types carry BOTH a colour and a shape, so the marks remain
# separable when small and when printed in greyscale.
MOD_STYLE = {
    ModType.PHOSPHO: ("#c08400", "o", "phosphorylation (real phosphate)"),
    ModType.ASP_SUB: ("#e07b94", "^", "aspartate substitution "
                                      "(phosphomimetic)"),
    ModType.ACETYL:  ("#6aa9ef", "s", "acetylation"),
}

# 2N4R numbering, 1-based inclusive. `proved` records whether this project
# verified the boundary against the sequence or adopted it as a convention.
DOMAINS = [
    ("N1", 45, 73, "#f0d58c", True),
    ("N2", 74, 102, "#e3bc5c", True),
    ("P1", 151, 198, "#bcd3ef", False),
    ("P2", 199, 243, "#8fb6e4", False),
    ("R1", 244, 274, "#d3c4ec", True),
    ("R2", 275, 305, "#b49ddb", True),
    ("R3", 306, 336, "#d3c4ec", True),
    ("R4", 337, 367, "#b49ddb", True),
    ("R'", 368, 400, "#e8e1f5", False),
]

# Short row labels and label colours for the four plotted states. Same
# four colours region_charges.py uses, taken from the validated series.
from palette_run2 import STATE_SERIES  # noqa: E402

STATE_SHORT = {
    "unmodified": "unmodified",
    "kxgs": "KXGS",
    "pad12": "PAD12",
    "pad12_kxgs": "PAD12 + KXGS",
}
# Full labels live in the caption, where there is room for them.
STATE_FULL = {
    "unmodified": "unmodified (recombinant reference)",
    "kxgs": "KXGS (normal microtubule release)",
    "pad12": "PAD12 (flanking phosphomimetic)",
    "pad12_kxgs": "PAD12 + KXGS",
}
STATE_LABEL_COLOUR = {
    "unmodified": STATE_SERIES[0], "kxgs": "#8a6a00",
    "pad12": STATE_SERIES[3], "pad12_kxgs": STATE_SERIES[4],
}

STATE_TITLES = {
    "unmodified": "Unmodified",
    "physiological_P": "Physiological P  —  pS262, pS324, pS356",
    "pad12": "PAD12  —  twelve Ser/Thr→Asp",
    "k174ac": "K174ac  —  one lysine neutralised",
    "pad12_k174ac": "PAD12 + K174ac",
}


def window_charge(q: np.ndarray, w: int = WINDOW):
    """Sum of charge in each w-residue window, and the window centres."""
    if len(q) < w:
        raise ValueError("sequence shorter than the window")
    c = np.concatenate(([0.0], np.cumsum(q)))
    sums = c[w:] - c[:-w]
    centres = np.arange(len(sums)) + 1 + (w - 1) / 2.0
    return centres, sums


def map_span(iso_map, a: int, b: int):
    """Map a 2N4R span into an isoform; None if wholly spliced out."""
    kept = [iso_map.position_map[p] for p in range(a, b + 1)
            if p in iso_map.position_map]
    return (min(kept), max(kept)) if kept else None


def draw_domain_bar(ax, iso_map, fontsize: float = 7.5) -> None:
    """A labelled domain schematic on its own axes, sharing the x-axis."""
    for name, a, b, colour, _proved in DOMAINS:
        span = map_span(iso_map, a, b)
        if span is None:
            continue
        lo, hi = span
        ax.add_patch(plt.Rectangle((lo, 0.18), hi - lo + 1, 0.64,
                                   facecolor=colour, edgecolor="white",
                                   linewidth=0.8, zorder=2))
        if hi - lo > 14:
            ax.text((lo + hi) / 2, 0.5, name, ha="center", va="center",
                    fontsize=fontsize, color="#2e2e2c", zorder=3)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(bottom=False, labelbottom=False)
    ax.set_facecolor(SURFACE)


def style_trace(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=INK_2, labelsize=8, length=0)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, linewidth=0.7)
    ax.set_facecolor(SURFACE)


def fill_trace(ax, x, y) -> None:
    ax.fill_between(x, 0, y, where=(y >= 0), facecolor=POS, alpha=0.92,
                    interpolate=True, linewidth=0)
    ax.fill_between(x, 0, y, where=(y < 0), facecolor=NEG, alpha=0.92,
                    interpolate=True, linewidth=0)
    ax.axhline(0, color=INK_2, linewidth=1.0, zorder=4)


def mod_ticks(ax, applied, y: float = -0.085, size: float = 7.0) -> None:
    """Modification sites as marks below the axis, by type."""
    by_type: dict[ModType, list[int]] = {}
    for sm, mod in zip(applied.mapped, [m for m in applied_mods(applied)]):
        by_type.setdefault(mod, []).append(sm.pos_isoform)
    for t, xs in by_type.items():
        colour, marker, _ = MOD_STYLE[t]
        ax.plot(xs, [y] * len(xs), linestyle="none", marker=marker,
                markersize=size, markerfacecolor=colour,
                markeredgecolor="white", markeredgewidth=0.7,
                transform=ax.get_xaxis_transform(), clip_on=False, zorder=6)


def applied_mods(applied):
    """The ModType of each mapped site, in the order they were mapped."""
    return applied._mod_types


def apply_with_types(state, iso_map, reference, **kw):
    """apply_state, plus the modification type of each mapped site.

    apply_state returns SiteMapping objects, which carry the label but not
    the type. Recovering the type by label keeps this presentational code out
    of the analysis module, which is deliberately not being changed.
    """
    applied = apply_state(state, iso_map, reference, **kw)
    by_label = {m.site_2n4r: m.mod_type for m in state.modifications}
    applied._mod_types = [by_label[sm.label] for sm in applied.mapped]
    return applied


def save(fig, stem: str) -> list[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out = []
    for ext in ("png", "pdf"):
        p = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(p, dpi=200 if ext == "png" else None, facecolor=SURFACE,
                    bbox_inches="tight")
        out.append(p)
    plt.close(fig)
    return out


# --------------------------------------------------------------------------
def multi_panel(iso: str, maps, reference, states) -> list[Path]:
    iso_map = maps[iso]
    win = map_rd_window(iso_map)
    by_key = {s.key: s for s in states}

    applied = {k: apply_with_types(by_key[k], iso_map, reference)
               for k in STATE_ORDER}
    traces = {k: window_charge(applied[k].charges) for k in STATE_ORDER}
    rd = {k: split_charge(applied[k].charges, win)[0] for k in STATE_ORDER}
    base_y = traces["unmodified"][1]

    ymax = max(float(np.abs(y).max()) for _, y in traces.values())
    ylim = ymax * 1.22
    dmax = max(float(np.abs(traces[k][1] - base_y).max())
               for k in STATE_ORDER if k != "unmodified")
    dlim = max(dmax * 1.3, 0.5)

    # One row for the domain bar, then per state a trace row and -- for the
    # modified states -- a thin difference row beneath it.
    rows, ratios = [("domains", None)], [0.52]
    for k in STATE_ORDER:
        rows.append(("trace", k))
        ratios.append(3.0)
        if k != "unmodified":
            rows.append(("diff", k))
            ratios.append(1.05)

    fig = plt.figure(figsize=(12.2, 14.2), facecolor=SURFACE)
    gs = GridSpec(len(rows), 1, height_ratios=ratios, hspace=0.42,
                  figure=fig)
    axes = [fig.add_subplot(gs[i]) for i in range(len(rows))]
    for a in axes[1:]:
        a.sharex(axes[1])

    draw_domain_bar(axes[0], iso_map)
    axes[0].set_xlim(1, len(iso_map.sequence))
    axes[0].set_title(
        f"domain map — N1, N2 and R1–R4 verified by reconstruction; "
        f"P1, P2 and R' are stated conventions",
        fontsize=8, color=INK_3, loc="left", pad=3)

    for ax, (kind, key) in zip(axes[1:], rows[1:]):
        ax.axvspan(win.start, win.end, facecolor=RD_SHADE, edgecolor="none",
                   zorder=0)
        ax.set_xlim(1, len(iso_map.sequence))
        style_trace(ax)
        if kind == "trace":
            x, y = traces[key]
            fill_trace(ax, x, y)
            ax.set_ylim(-ylim, ylim)
            ax.set_ylabel("charge / 8 aa", fontsize=8.5, color=INK_2)
            ax.set_title(STATE_TITLES[key], fontsize=10.5, color=INK,
                         loc="left", pad=4)
            ax.annotate(f"repeat-domain net charge  {rd[key]:+.2f}",
                        xy=(0.995, 0.93), xycoords="axes fraction",
                        ha="right", va="top", fontsize=9, color=INK,
                        bbox=dict(boxstyle="round,pad=0.32", facecolor="white",
                                  edgecolor=GRID, linewidth=0.8))
            if key != "unmodified":
                mod_ticks(ax, applied[key])
        else:
            x, y = traces[key]
            d = y - base_y
            ax.fill_between(x, 0, d, facecolor=DIFF, alpha=0.85, linewidth=0)
            ax.axhline(0, color=INK_2, linewidth=0.9)
            ax.set_ylim(-dlim, dlim)
            ax.set_ylabel("difference", fontsize=7.5, color=INK_2)
            ax.annotate("this state minus unmodified", xy=(0.004, 0.86),
                        xycoords="axes fraction", ha="left", va="top",
                        fontsize=7.5, color=INK_3)
        if kind != "diff" or key != STATE_ORDER[-1]:
            ax.tick_params(labelbottom=False)

    axes[-1].tick_params(labelbottom=True)
    axes[-1].set_xlabel(f"residue position in {iso} "
                        f"({len(iso_map.sequence)} aa)",
                        fontsize=10, color=INK_2, labelpad=8)

    handles = [
        Patch(facecolor=POS, label="net positive in window"),
        Patch(facecolor=NEG, label="net negative in window"),
        Patch(facecolor=RD_SHADE,
              label=f"repeat-domain window {win.start}–{win.end} "
                    f"({win.length} aa)"),
        Patch(facecolor=DIFF, alpha=0.85, label="difference from unmodified"),
    ] + [Line2D([0], [0], linestyle="none", marker=m, markersize=7,
                markerfacecolor=c, markeredgecolor="white", label=lab)
         for c, m, lab in MOD_STYLE.values()]
    fig.legend(handles=handles, frameon=False, fontsize=8.5, ncols=4,
               loc="upper center", bbox_to_anchor=(0.5, 0.973))

    lost = (f"R2 is spliced out of {iso}, so the window is {win.length} aa "
            f"rather than 129 and no R2 block appears in the domain map."
            if win.lost_2n4r else
            f"All four repeats are present, so the window is the full "
            f"{win.length} aa.")
    fig.suptitle(f"{iso} — charge in an 8-residue sliding window, "
                 f"five states", fontsize=14, color=INK, x=0.008, ha="left",
                 y=0.999)
    fig.text(0.008, 0.055, caption(iso, lost), fontsize=7.4, color=INK_2,
             va="top", linespacing=1.6)
    fig.tight_layout(rect=(0, 0.062, 1, 0.958))
    return save(fig, f"sliding_window_{iso}")


def caption(iso: str, lost: str) -> str:
    return (
        f"Window size and method follow Diez et al. 2022 Fig 1B (EMBOSS "
        f"charge, 8 aa): charge summed within each 8-residue window, plotted "
        f"at the window centre. Computed here rather than in EMBOSS, which\n"
        f"accepts only the twenty standard amino acids and so cannot "
        f"represent a phosphoserine, an acetyl-lysine or a substituted "
        f"aspartate — it could not draw four of these five panels.\n"
        f"CHARGE CONVENTION: this project assigns histidine +0.1; EMBOSS "
        f"assigns +0.5. The difference is 0.4 per histidine — up to 4.8 "
        f"charge units on full-length 2N4R and up to 0.8 within any single\n"
        f"8-residue window. His +0.1 is the convention that reproduces Diez "
        f"et al.'s own published net charges (worst error 0.20 against 5.00 "
        f"for +0.5; see results/charge_model_validation.json).\n"
        f"SHAPES ARE COMPARABLE WITH FIGURE 1B; ABSOLUTE VALUES ARE NOT.\n"
        f"{lost}  R' denotes the pseudo-repeat region immediately following "
        f"R4 — 2N4R 368–400, a stated convention here, not a "
        f"boundary this project verified. N1, N2 and R1–R4 are verified:\n"
        f"deleting them from 2N4R reproduces each shorter isoform exactly. "
        f"Repeat-domain net charge is the sum of per-residue charge inside "
        f"the shaded window; it is composition, not arrangement.")


# --------------------------------------------------------------------------
def nup98_figure(fg: str) -> list[Path]:
    q = assign_base_charges(fg)
    x, y = window_charge(q)
    frac = float(np.count_nonzero(q)) / len(q)

    fig, ax = plt.subplots(figsize=(12.2, 3.6), facecolor=SURFACE)
    fill_trace(ax, x, y)
    ax.set_xlim(1, len(fg))
    ax.set_ylim(-5.4, 5.4)
    style_trace(ax)
    ax.set_ylabel("charge / 8 aa", fontsize=9, color=INK_2)
    ax.set_xlabel(f"residue position in Nup98 FG-domain "
                  f"({len(fg)} aa, {NUP98_ACCESSION} aa "
                  f"{FG_START}–{FG_END})",
                  fontsize=10, color=INK_2, labelpad=8)
    ax.set_title("Nup98 FG-domain — charge in an 8-residue sliding "
                 "window", fontsize=13.5, color=INK, loc="left", pad=10)
    ax.annotate(f"{frac * 100:.1f}% of residues carry charge   ·   "
                f"net charge {q.sum():+.2f}",
                xy=(0.995, 0.93), xycoords="axes fraction", ha="right",
                va="top", fontsize=9.5, color=INK,
                bbox=dict(boxstyle="round,pad=0.32", facecolor="white",
                          edgecolor=GRID, linewidth=0.8))
    ax.legend(handles=[Patch(facecolor=POS, label="net positive in window"),
                       Patch(facecolor=NEG, label="net negative in window")],
              frameon=False, fontsize=8.5, loc="lower right", ncols=2)

    fig.text(0.008, -0.02,
             f"Drawn on its own axis because the FG-domain is {len(fg)} "
             f"residues, a different length from every tau isoform, so a "
             f"shared x-axis would misalign.\n"
             f"THE FLAT TRACE IS NOT THE WHOLE STORY. Only {frac * 100:.1f}% "
             f"of these residues carry any charge at all, so there is very "
             f"little for a charge window to report. The FG-domain's barrier\n"
             f"function is attributed to hydrophobic contacts between "
             f"phenylalanine-glycine repeats, which this plot does not show "
             f"and SCD does not measure. Its near-zero z-score (+0.97) means\n"
             f"its charge arrangement is statistically indistinguishable from "
             f"a random permutation of itself. Charge model: Asp/Glu "
             f"−1, Lys/Arg +1, His +0.1, all else 0.",
             fontsize=7.4, color=INK_2, va="top", linespacing=1.6)
    return save(fig, "sliding_window_Nup98FG")


# --------------------------------------------------------------------------
# Nup98-FG architecture. The FG-domain is two FG-repeat stretches separated
# by the GLEBS (Gle2-binding sequence) region, as Diez et al. describe it.
#
# The GLEBS span below is checked against the sequence rather than assumed:
# 7 of the 8 acidic residues in the whole 498-residue domain fall inside it,
# and NOT ONE of the 39 FG dipeptides does. It really is the charged island in
# an otherwise charge-free domain.
GLEBS_SPAN = (157, 213)
NUP_DOMAINS = [
    ("FG repeats", 1, GLEBS_SPAN[0] - 1, "#cfe3f7"),
    ("GLEBS", GLEBS_SPAN[0], GLEBS_SPAN[1], "#b49ddb"),
    ("FG repeats", GLEBS_SPAN[1] + 1, 498, "#cfe3f7"),
]


def draw_nup_domain_bar(ax, fontsize: float = 10) -> None:
    for name, a, b, colour in NUP_DOMAINS:
        ax.add_patch(plt.Rectangle((a, 0.18), b - a + 1, 0.64,
                                   facecolor=colour, edgecolor="white",
                                   linewidth=0.8, zorder=2))
        ax.text((a + b) / 2, 0.5, name, ha="center", va="center",
                fontsize=fontsize, color="#2e2e2c", zorder=3)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(bottom=False, labelbottom=False)
    ax.set_facecolor(SURFACE)


def _draw_tau_poster(axd, ax, axt, iso, maps, reference, states):
    """The tau half of a poster charge map. Returns (window, rd charges)."""
    iso_map = maps[iso]
    win = map_rd_window(iso_map)
    by_key = {s.key: s for s in states}

    un = apply_with_types(by_key["unmodified"], iso_map, reference)
    x, y = window_charge(un.charges)
    applied = {k: apply_with_types(by_key[k], iso_map, reference)
               for k in REGION_STATE_ORDER}
    rd = {k: split_charge(applied[k].charges, win)[0]
          for k in REGION_STATE_ORDER}

    draw_domain_bar(axd, iso_map, fontsize=10)
    axd.axvspan(win.start, win.end, facecolor=RD_SHADE, edgecolor="none",
                zorder=0)
    axd.set_xlim(1, len(iso_map.sequence))

    ax.axvspan(win.start, win.end, facecolor=RD_SHADE, edgecolor="none",
               zorder=0)
    fill_trace(ax, x, y)
    ax.set_xlim(1, len(iso_map.sequence))
    style_trace(ax)
    ax.tick_params(labelsize=11, labelbottom=False)
    ax.set_ylabel("charge in an 8-residue window", fontsize=12, color=INK_2)

    # One row per state, markers coloured and shaped by MODIFICATION TYPE, so
    # the combined state visibly contains both kinds of mark.
    axt.axvspan(win.start, win.end, facecolor=RD_SHADE, edgecolor="none",
                zorder=0)
    n = len(REGION_STATE_ORDER)
    for i, key in enumerate(REGION_STATE_ORDER):
        yy = 1.0 - (i + 0.5) / n
        ap = applied[key]
        by_type: dict = {}
        for sm, t in zip(ap.mapped, applied_mods(ap)):
            by_type.setdefault(t, []).append(sm.pos_isoform)
        for t, xs in by_type.items():
            colour, marker, _ = MOD_STYLE[t]
            axt.plot(xs, [yy] * len(xs), linestyle="none", marker=marker,
                     markersize=11, markerfacecolor=colour,
                     markeredgecolor="white", markeredgewidth=1.0, zorder=6)
        label = STATE_SHORT[key]
        count = (f"  ({ap.n_mapped} site{'s' if ap.n_mapped != 1 else ''})"
                 if ap.n_mapped else "  (no modification)")
        axt.text(0.006, yy, label + count, transform=axt.transAxes,
                 ha="left", va="center", fontsize=10,
                 color=STATE_LABEL_COLOUR[key], fontweight="bold", zorder=6)
    axt.set_ylim(0, 1)
    axt.set_yticks([])
    for s in axt.spines.values():
        s.set_visible(False)
    axt.set_facecolor(SURFACE)
    axt.tick_params(colors=INK_2, labelsize=11, length=0)
    axt.set_xlabel(f"residue position in {iso}", fontsize=12.5, color=INK_2,
                   labelpad=6)

    short = {"unmodified": "unmodified", "kxgs": "KXGS",
             "pad12": "PAD12", "pad12_kxgs": "PAD12+KXGS"}
    ax.annotate(
        "binding-domain net charge:   " + "   ·   ".join(
            f"{short[k]} {rd[k]:+.2f}" for k in REGION_STATE_ORDER),
        xy=(0.5, 0.965), xycoords="axes fraction", ha="center", va="top",
        fontsize=12, color=INK,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="white",
                  edgecolor=GRID, linewidth=1.0))
    return win, rd, float(np.abs(y).max())


def poster_two_panel(iso: str, maps, reference, states, fg: str,
                     fg_alt: float | None = None) -> list[Path]:
    """Tau above, Nup98-FG below, on one shared charge scale."""
    fig = plt.figure(figsize=(13.4, 12.0), facecolor=SURFACE)
    gs = GridSpec(7, 1, height_ratios=[0.62, 4.0, 1.55, 0.55, 0.62, 4.0,
                                       0.52], hspace=0.10, figure=fig)
    axd = fig.add_subplot(gs[0])
    ax = fig.add_subplot(gs[1], sharex=axd)
    axt = fig.add_subplot(gs[2], sharex=axd)
    axgap = fig.add_subplot(gs[3])
    axnd = fig.add_subplot(gs[4])
    axn = fig.add_subplot(gs[5], sharex=axnd)
    axnt = fig.add_subplot(gs[6], sharex=axnd)

    axgap.set_axis_off()

    win, rd, tau_max = _draw_tau_poster(axd, ax, axt, iso, maps, reference,
                                        states)

    # ---- Nup98-FG, on the SAME charge scale as tau above ----
    q = assign_base_charges(fg)
    xn, yn = window_charge(q)
    frac = float(np.count_nonzero(q)) / len(q)

    draw_nup_domain_bar(axnd)
    axnd.axvspan(*GLEBS_SPAN, facecolor=RD_SHADE, edgecolor="none", zorder=0)
    axnd.set_xlim(1, len(fg))

    axn.axvspan(*GLEBS_SPAN, facecolor=RD_SHADE, edgecolor="none", zorder=0)
    fill_trace(axn, xn, yn)
    axn.set_xlim(1, len(fg))
    style_trace(axn)
    axn.tick_params(labelsize=11, labelbottom=False)
    axn.set_ylabel("charge in an 8-residue window", fontsize=12, color=INK_2)
    axn.annotate(
        f"Nup98-FG net charge {q.sum():+.2f}   ·   only "
        f"{frac * 100:.1f}% of residues carry any charge",
        xy=(0.5, 0.965), xycoords="axes fraction", ha="center", va="top",
        fontsize=12, color=INK,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="white",
                  edgecolor=GRID, linewidth=1.0))

    # FG motif positions, so what IS there is visible and not only what is not.
    fg_pos = [m.start() + 1 for m in re.finditer("(?=FG)", fg)]
    glfg_pos = [m.start() + 1 for m in re.finditer("(?=GLFG)", fg)]
    axnt.axvspan(*GLEBS_SPAN, facecolor=RD_SHADE, edgecolor="none", zorder=0)
    axnt.vlines(fg_pos, 0.30, 0.78, color="#2f6b16", linewidth=1.6, zorder=5)
    axnt.plot(glfg_pos, [0.54] * len(glfg_pos), linestyle="none", marker="o",
              markersize=5.5, markerfacecolor="#2f6b16",
              markeredgecolor="white", markeredgewidth=0.8, zorder=6)
    # The FG motifs start at residue 6, so unlike the tau rows above there is
    # no empty left margin to label into. The label goes in the panel legend.
    axn.legend(handles=[
        Line2D([0], [0], color="#2f6b16", linewidth=1.8,
               label=f"FG motif  ({len(fg_pos)} total)"),
        Line2D([0], [0], color="none", marker="o", markersize=6,
               markerfacecolor="#2f6b16", markeredgecolor="white",
               label=f"GLFG motif  ({len(glfg_pos)})"),
        Patch(facecolor=RD_SHADE, label=f"GLEBS  "
                                        f"{GLEBS_SPAN[0]}–"
                                        f"{GLEBS_SPAN[1]}")],
        frameon=False, fontsize=10.5, loc="lower right", ncols=3)
    axnt.set_ylim(0, 1)
    axnt.set_yticks([])
    for s in axnt.spines.values():
        s.set_visible(False)
    axnt.set_facecolor(SURFACE)
    axnt.tick_params(colors=INK_2, labelsize=11, length=0)
    axnt.set_xlabel(f"residue position in Nup98-FG "
                    f"({NUP98_ACCESSION} aa {FG_START}–{FG_END})",
                    fontsize=12.5, color=INK_2, labelpad=6)

    # One charge scale for both, so the comparison is honest.
    ylim = max(tau_max, float(np.abs(yn).max())) * 1.2
    ax.set_ylim(-ylim, ylim)
    axn.set_ylim(-ylim, ylim)

    fig.suptitle(f"Tau carries its charge in blocks; the pore protein it "
                 f"binds barely carries any  ({iso} above, Nup98-FG below)",
                 fontsize=15.5, color=INK, x=0.008, ha="left", y=0.997)

    alt = ("" if fg_alt is None else
           f" Diez et al. quote +{fg_alt:.1f} for the same aa 1–498 "
           f"construct; that figure comes from a different splice isoform of "
           f"the same gene, not a different boundary — see the methods "
           f"note.")
    fig.text(0.008, 0.052,
             f"Both panels use the same vertical scale, so the flatness of "
             f"the lower one is the point. Tau alternates long acidic and "
             f"basic stretches; Nup98-FG is almost uncharged except for one "
             f"island.\n"
             f"That island is GLEBS, shaded here the way tau's repeat domain "
             f"is shaded above. It holds 7 of the 8 acidic residues in the "
             f"whole 498-residue domain, and not one of the 39 FG "
             f"dipeptides.\n"
             f"GLEBS is where the domain's negative charge is CONCENTRATED, "
             f"not a net-negative block: it carries 7 acidic and 8 basic "
             f"residues, so its own net charge is +1.10.\n"
             f"Green ticks mark every FG motif, so what the domain does have "
             f"is visible and not only what it lacks. Its barrier function is "
             f"attributed to hydrophobic FG–FG contacts, which a charge "
             f"plot cannot show.\n"
             f"Separate x-axes: the two proteins are different lengths "
             f"({len(maps[iso].sequence)} and {len(fg)} residues), so a "
             f"shared axis would misalign them.{alt}\n"
             f"STATES, top row to bottom: "
             + "; ".join(STATE_FULL[k] for k in REGION_STATE_ORDER)
             + f". KXGS carries four sites in 4R and three in 3R, because "
               f"S293 sits in the spliced-out R2. Markers are coloured and "
               f"shaped by\nmodification type, so the combined state shows "
               f"both kinds. PAD12 approximates the P-Tau Diez et al. "
               f"measured and is the state with a published binding "
               f"comparator; PAD12 + KXGS has NO published binding data.",
             fontsize=9, color=INK_2, va="top", linespacing=1.6)
    fig.tight_layout(rect=(0, 0.095, 1, 0.952))
    return save(fig, f"poster_charge_map_{iso}")


def poster_map(iso: str, maps, reference, states) -> list[Path]:
    """One trace, one argument: physiological inside, disease-mimic outside."""
    iso_map = maps[iso]
    win = map_rd_window(iso_map)
    by_key = {s.key: s for s in states}

    un = apply_with_types(by_key["unmodified"], iso_map, reference)
    x, y = window_charge(un.charges)
    rd = {k: split_charge(
        apply_state(by_key[k], iso_map, reference).charges, win)[0]
        for k in REGION_STATE_ORDER}

    phys = apply_with_types(by_key["kxgs"], iso_map, reference)
    pad = apply_with_types(by_key["pad12"], iso_map, reference)
    phys_x = [sm.pos_isoform for sm in phys.mapped]
    pad_x = [sm.pos_isoform for sm in pad.mapped]

    # Three rows: domain map, trace, and a dedicated row for the site ticks.
    # The ticks get their own axes rather than being drawn outside the trace
    # axes, because artists outside an axes are invisible to tight_layout and
    # ended up underneath the caption.
    fig = plt.figure(figsize=(13.0, 6.9), facecolor=SURFACE)
    gs = GridSpec(3, 1, height_ratios=[0.66, 4.2, 0.95], hspace=0.10,
                  figure=fig)
    axd = fig.add_subplot(gs[0])
    ax = fig.add_subplot(gs[1], sharex=axd)
    axt = fig.add_subplot(gs[2], sharex=axd)

    draw_domain_bar(axd, iso_map, fontsize=10)
    axd.axvspan(win.start, win.end, facecolor=RD_SHADE, edgecolor="none",
                zorder=0)
    axd.set_xlim(1, len(iso_map.sequence))

    ax.axvspan(win.start, win.end, facecolor=RD_SHADE, edgecolor="none",
               zorder=0)
    fill_trace(ax, x, y)
    ax.set_xlim(1, len(iso_map.sequence))
    ymax = float(np.abs(y).max()) * 1.2
    ax.set_ylim(-ymax, ymax)
    style_trace(ax)
    ax.tick_params(labelsize=11)
    ax.set_ylabel("charge in an 8-residue window", fontsize=12, color=INK_2)
    ax.tick_params(labelbottom=False)

    pc, pm, _ = MOD_STYLE[ModType.PHOSPHO]
    ac, am, _ = MOD_STYLE[ModType.ASP_SUB]
    axt.axvspan(win.start, win.end, facecolor=RD_SHADE, edgecolor="none",
                zorder=0)
    for xs, marker, colour, y, label in (
            (phys_x, pm, pc, 0.68, f"physiological  ({len(phys_x)} sites)"),
            (pad_x, am, ac, 0.24, f"disease-mimic  ({len(pad_x)} sites)")):
        axt.plot(xs, [y] * len(xs), linestyle="none", marker=marker,
                 markersize=14, markerfacecolor=colour,
                 markeredgecolor="white", markeredgewidth=1.2, zorder=6)
        # The label sits at the far left of the same row, where no site falls
        # in any isoform.
        axt.text(0.006, y, label, transform=axt.transAxes,
                 ha="left", va="center", fontsize=11.5,
                 color=colour, fontweight="bold", zorder=6)
    axt.set_ylim(0, 1)
    axt.set_yticks([])
    for s in axt.spines.values():
        s.set_visible(False)
    axt.set_facecolor(SURFACE)
    axt.tick_params(colors=INK_2, labelsize=11, length=0)
    axt.set_xlabel(f"residue position in {iso}", fontsize=12.5, color=INK_2,
                   labelpad=6)

    short = {"unmodified": "unmodified", "kxgs": "KXGS",
             "pad12": "PAD12", "pad12_kxgs": "PAD12+KXGS"}
    ax.annotate(
        "binding-domain net charge:   " + "   ·   ".join(
            f"{short[k]} {rd[k]:+.2f}" for k in REGION_STATE_ORDER),
        xy=(0.5, 0.965), xycoords="axes fraction", ha="center", va="top",
        fontsize=12, color=INK,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="white",
                  edgecolor=GRID, linewidth=1.0))

    fig.suptitle(f"The two kinds of modification sit on opposite sides of "
                 f"the binding domain  ({iso})",
                 fontsize=16, color=INK, x=0.008, ha="left", y=0.995)
    fig.text(0.008, 0.012,
             f"Shaded band: the repeat domain, residues {win.start}–"
             f"{win.end} of {iso} ({win.length} aa) — the construct Diez "
             f"et al. 2022 showed binds Nup98 more tightly than full-length "
             f"tau. Trace is unmodified {iso}.\n"
             f"All three physiological sites fall inside that band; all "
             f"twelve disease-mimic sites fall outside it. Physiological "
             f"phosphorylation therefore lowers the binding domain's own "
             f"charge; the disease mimic leaves it untouched.",
             fontsize=9.5, color=INK_2, va="top", linespacing=1.6)
    fig.tight_layout(rect=(0, 0.115, 1, 0.945))
    return save(fig, f"poster_charge_map_{iso}")


# --------------------------------------------------------------------------
def load_nup98_fg() -> str:
    """Prefer the FASTA this run already saved; fetch only if absent."""
    local = DATA_DIR / f"nup98_{NUP98_ACCESSION}.fasta"
    text = local.read_text() if local.exists() else fetch_fasta(
        NUP98_ACCESSION)
    _, seq = parse_fasta(text)
    return seq[FG_START - 1:FG_END]


def main() -> None:
    print("=" * 80)
    print("Sliding-window charge figures (8 aa, after Diez et al. 2022 "
          "Fig 1B)")
    print("=" * 80)

    records = fetch_all_isoforms(save=False, verbose=False)
    maps = build_all_maps(records, verbose=False)
    reference = records[REFERENCE_ISOFORM]["sequence"]
    states = build_region_states()

    print(f"\nRepeat-domain window (2N4R {RD_SPAN_2N4R[0]}-"
          f"{RD_SPAN_2N4R[1]}) per isoform:")
    for iso in ISOFORM_ORDER:
        w = map_rd_window(maps[iso])
        print(f"  {iso}: {w.start}-{w.end} ({w.length} aa)"
              + (", R2 removed from inside" if w.lost_2n4r else ""))

    print("\nHistidine convention: this project +0.1 vs EMBOSS +0.5")
    for iso in ISOFORM_ORDER:
        seq = maps[iso].sequence
        nh = seq.count("H")
        q01 = np.array([PH_CHARGES.get(a, 0.0) for a in seq])
        q05 = np.array([{"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0,
                         "H": 0.5}.get(a, 0.0) for a in seq])
        _, w01 = window_charge(q01)
        _, w05 = window_charge(q05)
        d = w05 - w01
        print(f"  {iso}: {nh:>2} His -> whole-molecule difference "
              f"{0.4 * nh:+.2f}; worst single window {d.max():+.2f}; "
              f"{int(np.count_nonzero(d))} of {len(d)} windows affected")

    # Only the merged two-panel figure is regenerated. multi_panel(),
    # nup98_figure() and poster_map() are left in place as provenance: they
    # draw the five-state set (physiological_P, k174ac, pad12_k174ac) that
    # has been dropped from the figure pipeline, and their existing outputs
    # stay on disk unchanged.
    fg = load_nup98_fg()
    made: list[Path] = poster_two_panel(
        "1N4R", maps, reference, states, fg,
        fg_alt=DIEZ_NUP98_FG_NET_CHARGE)
    print("\n  not regenerated (left as provenance): "
          "sliding_window_<isoform> x6,")
    print("  sliding_window_Nup98FG, poster_charge_map_1N3R \u2014 these "
          "draw the")
    print("  five-state set that has been dropped from the figure pipeline.")

    print()
    for p in made:
        print(f"  {p.relative_to(RUN_ROOT)}")
    print(f"\n  {len(made)} files ({len(made) // 2} figures as PNG + PDF)")
    print("=" * 80)


if __name__ == "__main__":
    main()
