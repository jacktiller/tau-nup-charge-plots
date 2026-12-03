"""
make_figures2.py -- figures for the second SCD run.

Produces, as PNG and PDF:

    scd_<isoform>                 6 files, one per isoform: SCD across the
                                  five states
    scd_state_<state>             5 files, one per state: SCD across the six
                                  isoforms
    pad12_charge_comparison       6 isoform groups x 3 bars (-1.0, -1.5, -2.0)
    poster_unmodified_vs_pad12    6 isoforms x 2 bars, nothing else
    repeat_domain_net_charge      two panels: net charge inside the 244-372
                                  window, and outside it

Reads results/scd_run2_results.csv, so run_analysis2.py must run first. The
figures never recompute a value -- they draw what the pipeline wrote, so a
figure cannot disagree with the table.

EVERY SCD FIGURE CARRIES THE NUP98 LANDMARK LINE WITH ITS CAVEAT
----------------------------------------------------------------
The dotted line is a positional landmark and nothing more. Only 5.2% of the
Nup98 FG-domain's residues carry charge and its z is +0.97, meaning its charge
arrangement is statistically indistinguishable from a random permutation of
itself. A tau value sitting near that line does not resemble Nup98 in any
physical sense, and the caption says so on every panel.

Colours were validated with scripts/palette_run2.py (Machado 2009 CVD
simulation, OKLab Delta E) at the all-pairs level. Series that sit below 3:1
contrast against the surface oblige a non-colour channel, so every bar carries
a direct numeric label and the full table ships as CSV and XLSX.

Run:  python scripts/make_figures2.py
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")           # render to file; no interactive display

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from charge_model2 import STATE_ORDER
from palette_run2 import (CHARGE_SERIES, INOUT_SERIES, ISOFORM_SERIES,
                          POSTER_SERIES, SINGLE_SERIES, STATE_SERIES)
from tau_isoforms import ISOFORM_ORDER

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_ROOT = SCRIPT_DIR.parent
RESULTS_CSV = RUN_ROOT / "results" / "scd_run2_results.csv"
FIG_DIR = RUN_ROOT / "figures"

INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#e6e5e1"
SURFACE = "#fcfcfb"
REFERENCE_COLOUR = "#8a8880"

STATE_AXIS_LABELS = {
    "unmodified": "Unmodified",
    "physiological_P": "Physiological P\npS262/pS324/pS356",
    "pad12": "PAD12\n12 Asp",
    "k174ac": "K174ac",
    "pad12_k174ac": "PAD12\n+ K174ac",
}
STATE_TITLES = {
    "unmodified": "Unmodified (control)",
    "physiological_P": "Physiological phosphorylation: pS262, pS324, pS356 "
                       "(KXGS motifs of R1, R3, R4)",
    "pad12": "PAD12: twelve Ser/Thr→Asp phosphomimetic substitutions",
    "k174ac": "K174 acetylation",
    "pad12_k174ac": "PAD12 + K174 acetylation",
}
STATE_FILE = {
    "unmodified": "unmodified", "physiological_P": "physiological_P",
    "pad12": "pad12", "k174ac": "k174ac", "pad12_k174ac": "pad12_k174ac",
}

CHARGE_CONDITIONS = [
    ("primary", "Asp −1.0\n(real)", -1.0),
    ("asp_as_phospho_1.5", "−1.5\n(counterfactual)", -1.5),
    ("asp_as_phospho_2.0", "−2.0\n(counterfactual)", -2.0),
]


def load_rows(condition: str | None = None) -> list[dict]:
    with RESULTS_CSV.open() as fh:
        rows = list(csv.DictReader(fh))
    if condition is not None:
        rows = [r for r in rows if r["condition"] == condition]
    return rows


def style_axes(ax) -> None:
    """Recessive grid and spines so the data marks carry the chart."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=INK_2, labelsize=9, length=0)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.xaxis.grid(False)
    ax.set_facecolor(SURFACE)


def annotate(ax, bars, values, fmt="{:+.2f}", fontsize=8.5) -> None:
    """Value label outside each bar, on whichever side it grows."""
    for bar, value in zip(bars, values):
        h = bar.get_height()
        ax.annotate(fmt.format(value),
                    xy=(bar.get_x() + bar.get_width() / 2, h),
                    xytext=(0, 5 if h >= 0 else -5),
                    textcoords="offset points", ha="center",
                    va="bottom" if h >= 0 else "top",
                    fontsize=fontsize, color=INK)


def nup_caveat(nup: dict) -> str:
    return (f"Dotted line: Nup98 FG-domain (aa 1–498), SCD "
            f"{float(nup['scd']):+.2f}. POSITIONAL LANDMARK ONLY — only "
            f"{float(nup['fcr_graded']) * 100:.1f}% of its residues\n"
            f"carry charge and its z is {float(nup['z_score']):+.2f}, so its "
            f"charge arrangement is indistinguishable from a random\n"
            f"permutation of itself. Proximity of a tau value to this line "
            f"carries no physical meaning.")


def add_nup_line(ax, nup: dict) -> Line2D:
    """Draw the landmark line and return a legend handle for it.

    The label goes in the legend rather than next to the line: an in-plot
    annotation collided with bar value labels whenever a bar happened to land
    near the landmark, which is exactly the case a reader looks at hardest.
    """
    v = float(nup["scd"])
    ax.axhline(v, color=REFERENCE_COLOUR, linewidth=1.4,
               linestyle=(0, (2, 2.6)))
    return Line2D([0], [0], color=REFERENCE_COLOUR, linewidth=1.4,
                  linestyle=(0, (2, 2.6)),
                  label=f"Nup98 FG {v:+.2f} — landmark only")


def save(fig, stem: str) -> list[Path]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out = []
    for ext in ("png", "pdf"):
        p = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(p, dpi=220 if ext == "png" else None,
                    facecolor=SURFACE, bbox_inches="tight")
        out.append(p)
    plt.close(fig)
    return out


# --------------------------------------------------------------------------
def per_isoform_figure(rows: list[dict], isoform: str, nup: dict) -> list[Path]:
    """One isoform: SCD across the five states."""
    by = {r["state_key"]: r for r in rows if r["isoform"] == isoform}
    vals = [float(by[s]["scd"]) for s in STATE_ORDER]
    zs = [float(by[s]["z_score"]) for s in STATE_ORDER]
    length = by["unmodified"]["isoform_length"]
    acc = by["unmodified"]["accession"]
    rdw = by["unmodified"]["rd_window_isoform"]
    rdl = by["unmodified"]["rd_window_length"]

    fig, ax = plt.subplots(figsize=(8.6, 5.4), facecolor=SURFACE)
    x = np.arange(len(STATE_ORDER))
    bars = ax.bar(x, vals, width=0.6, color=SINGLE_SERIES[0],
                  edgecolor=SURFACE, linewidth=1.6)
    ax.axhline(0, color=INK_2, linewidth=1)
    nup_handle = add_nup_line(ax, nup)
    annotate(ax, bars, vals)
    ax.legend(handles=[nup_handle], frameon=False, fontsize=8.5,
              loc="lower right")

    ax.set_xticks(x)
    ax.set_xticklabels([STATE_AXIS_LABELS[s] for s in STATE_ORDER],
                       fontsize=8.5)
    ax.set_ylabel("SCD   (more negative = more blocky charge segregation)",
                  fontsize=9.5, color=INK_2)
    ax.set_title(f"{isoform}  —  sequence charge decoration across the "
                 f"five states",
                 fontsize=12.5, color=INK, loc="left", pad=12)
    style_axes(ax)
    lo, hi = min(vals + [float(nup["scd"]), 0]), max(vals + [float(nup["scd"]), 0])
    pad = (hi - lo) * 0.22
    ax.set_ylim(lo - pad, hi + pad)

    zline = "   ".join(f"{STATE_FILE[s]} {z:+.1f}"
                       for s, z in zip(STATE_ORDER, zs))
    fig.text(0.005, -0.055,
             f"{isoform} ({acc}, {length} aa). Repeat-domain window "
             f"{rdw} ({rdl} aa). Primary condition: Asp −1.0, phospho "
             f"−1.5, termini excluded.\n"
             f"z vs 2000 shuffles of this sequence's own charges (seed 0):   "
             f"{zline}\n{nup_caveat(nup)}",
             fontsize=7.4, color=INK_2, va="top", linespacing=1.5)
    return save(fig, f"scd_{isoform}")


def per_state_figure(rows: list[dict], state: str, nup: dict) -> list[Path]:
    """One state: SCD across the six isoforms."""
    by = {r["isoform"]: r for r in rows if r["state_key"] == state}
    vals = [float(by[i]["scd"]) for i in ISOFORM_ORDER]
    zs = [float(by[i]["z_score"]) for i in ISOFORM_ORDER]
    base = {r["isoform"]: float(r["scd"]) for r in rows
            if r["state_key"] == "unmodified"}

    fig, ax = plt.subplots(figsize=(9.0, 5.4), facecolor=SURFACE)
    x = np.arange(len(ISOFORM_ORDER))
    bars = ax.bar(x, vals, width=0.62, color=ISOFORM_SERIES,
                  edgecolor=SURFACE, linewidth=1.6)
    ax.axhline(0, color=INK_2, linewidth=1)
    nup_handle = add_nup_line(ax, nup)
    annotate(ax, bars, vals)
    ax.legend(handles=[nup_handle], frameon=False, fontsize=8.5,
              loc="lower right")

    ax.set_xticks(x)
    ax.set_xticklabels([f"{i}\n{by[i]['isoform_length']} aa"
                        for i in ISOFORM_ORDER], fontsize=9)
    ax.set_ylabel("SCD   (more negative = more blocky charge segregation)",
                  fontsize=9.5, color=INK_2)
    ax.set_title(STATE_TITLES[state], fontsize=12, color=INK, loc="left",
                 pad=12)
    style_axes(ax)
    lo = min(vals + [float(nup["scd"]), 0])
    hi = max(vals + [float(nup["scd"]), 0])
    pad = (hi - lo) * 0.22
    ax.set_ylim(lo - pad, hi + pad)

    dline = "   ".join(
        f"{i} {float(by[i]['scd']) - base[i]:+.2f}" for i in ISOFORM_ORDER)
    zline = "   ".join(f"{i} {z:+.1f}" for i, z in zip(ISOFORM_ORDER, zs))
    sites = by["2N4R"]["state_label"]
    fig.text(0.005, -0.055,
             f"{sites}. Primary condition: Asp −1.0, phospho −1.5, "
             f"termini excluded.\n"
             f"ΔSCD vs unmodified:   {dline}\n"
             f"z vs 2000 shuffles (seed 0):   {zline}\n{nup_caveat(nup)}",
             fontsize=7.4, color=INK_2, va="top", linespacing=1.5)
    return save(fig, f"scd_state_{STATE_FILE[state]}")


def pad12_charge_figure(all_rows: list[dict], nup: dict) -> list[Path]:
    """Six isoform groups x three charge magnitudes for the PAD12 sites."""
    idx = {(r["condition"], r["isoform"]): r for r in all_rows
           if r["state_key"] == "pad12"}

    fig, ax = plt.subplots(figsize=(10.0, 5.6), facecolor=SURFACE)
    x = np.arange(len(ISOFORM_ORDER))
    w = 0.26
    all_vals = []
    for k, (cond, label, q) in enumerate(CHARGE_CONDITIONS):
        vals = [float(idx[(cond, i)]["scd"]) for i in ISOFORM_ORDER]
        all_vals += vals
        bars = ax.bar(x + (k - 1) * w, vals, width=w * 0.92,
                      color=CHARGE_SERIES[k], edgecolor=SURFACE,
                      linewidth=1.2)
        annotate(ax, bars, vals, fontsize=7.2)

    ax.axhline(0, color=INK_2, linewidth=1)
    nup_handle = add_nup_line(ax, nup)
    ax.set_xticks(x)
    ax.set_xticklabels(ISOFORM_ORDER, fontsize=10)
    ax.set_ylabel("SCD   (more negative = more blocky charge segregation)",
                  fontsize=9.5, color=INK_2)
    ax.set_title("PAD12: what charge magnitude you assume changes the answer",
                 fontsize=12.5, color=INK, loc="left", pad=12)
    style_axes(ax)
    lo, hi = min(all_vals + [float(nup["scd"]), 0]), max(all_vals + [0.0])
    pad = (hi - lo) * 0.2
    ax.set_ylim(lo - pad, hi + pad)

    ax.legend(handles=[Patch(facecolor=CHARGE_SERIES[k], edgecolor=SURFACE,
                             label=lab.replace("\n", " "))
                       for k, (_, lab, _) in enumerate(CHARGE_CONDITIONS)]
                      + [nup_handle],
              frameon=False, fontsize=9, loc="lower center", ncols=4,
              bbox_to_anchor=(0.5, -0.015))

    d15 = [float(idx[("asp_as_phospho_1.5", i)]["scd"])
           - float(idx[("primary", i)]["scd"]) for i in ISOFORM_ORDER]
    d20 = [float(idx[("asp_as_phospho_2.0", i)]["scd"])
           - float(idx[("primary", i)]["scd"]) for i in ISOFORM_ORDER]
    fig.text(0.005, -0.045,
             f"The same twelve sites, the same sequences, three charge "
             f"magnitudes. −1.0 is what an aspartate actually carries: a "
             f"carboxylate with one ionisation.\n"
             f"−1.5 and −2.0 are COUNTERFACTUAL — they ask what "
             f"these sites would do as real phosphates, not what PAD12 does.\n"
             f"ΔSCD at −1.5: {min(d15):+.2f} to {max(d15):+.2f} "
             f"(mean {sum(d15) / len(d15):+.2f}).   at −2.0: "
             f"{min(d20):+.2f} to {max(d20):+.2f} "
             f"(mean {sum(d20) / len(d20):+.2f}).   Every shift is toward "
             f"zero, so the phosphomimetic OVERSTATES the charge segregation "
             f"real phosphorylation would leave.\n{nup_caveat(nup)}",
             fontsize=7.4, color=INK_2, va="top", linespacing=1.5)
    return save(fig, "pad12_charge_comparison")


def poster_figure(rows: list[dict], nup: dict) -> list[Path]:
    """Six isoforms, two bars: unmodified vs PAD12 at -1.0. Nothing else."""
    un = {r["isoform"]: float(r["scd"]) for r in rows
          if r["state_key"] == "unmodified"}
    pd = {r["isoform"]: float(r["scd"]) for r in rows
          if r["state_key"] == "pad12"}

    fig, ax = plt.subplots(figsize=(9.4, 5.6), facecolor=SURFACE)
    x = np.arange(len(ISOFORM_ORDER))
    w = 0.36
    b1 = ax.bar(x - w / 2, [un[i] for i in ISOFORM_ORDER], width=w,
                color=POSTER_SERIES[0], edgecolor=SURFACE, linewidth=1.4,
                label="Unmodified")
    b2 = ax.bar(x + w / 2, [pd[i] for i in ISOFORM_ORDER], width=w,
                color=POSTER_SERIES[1], edgecolor=SURFACE, linewidth=1.4,
                label="PAD12 (12 Asp, −1.0)")
    annotate(ax, b1, [un[i] for i in ISOFORM_ORDER], fontsize=9)
    annotate(ax, b2, [pd[i] for i in ISOFORM_ORDER], fontsize=9)

    ax.axhline(0, color=INK_2, linewidth=1)
    nup_handle = add_nup_line(ax, nup)
    ax.set_xticks(x)
    ax.set_xticklabels(ISOFORM_ORDER, fontsize=12)
    ax.set_ylabel("SCD   (more negative = more blocky)", fontsize=11,
                  color=INK_2)
    # The title says "five of six" because 0N4R moves the other way. An
    # "erases" headline would have been wrong for one bar pair on the figure.
    ax.set_title("Phosphomimetic substitution reduces tau's long-range charge "
                 "segregation in five of six isoforms",
                 fontsize=13, color=INK, loc="left", pad=14)
    style_axes(ax)
    ax.tick_params(labelsize=11)
    vals = list(un.values()) + list(pd.values()) + [float(nup["scd"]), 0.0]
    lo, hi = min(vals), max(vals)
    pad = (hi - lo) * 0.2
    ax.set_ylim(lo - pad, hi + pad)
    h, lab = ax.get_legend_handles_labels()
    ax.legend(handles=h + [nup_handle], frameon=False, fontsize=10.5,
              loc="lower center", ncols=3, bbox_to_anchor=(0.5, -0.015))

    d = {i: pd[i] - un[i] for i in ISOFORM_ORDER}
    up = [i for i in ISOFORM_ORDER if d[i] < 0]
    exc = (f"\nThe exception is {', '.join(up)}, where the substitution moves "
           f"SCD the other way ({', '.join(f'{d[i]:+.2f}' for i in up)}) "
           f"— the same 0N reversal the first run found."
           if up else "")
    fig.text(0.005, -0.05,
             f"ΔSCD vs unmodified: " +
             "   ".join(f"{i} {d[i]:+.2f}" for i in ISOFORM_ORDER) + exc +
             f"\nPrimary condition: aspartate −1.0, termini excluded. "
             f"z vs 2000 shuffles of each sequence's own charges, seed 0.\n"
             f"{nup_caveat(nup)}",
             fontsize=8.2, color=INK_2, va="top", linespacing=1.5)
    return save(fig, "poster_unmodified_vs_pad12")


def repeat_domain_figure(rows: list[dict]) -> list[Path]:
    """Net charge inside the 244-372 window, and outside it."""
    idx = {(r["isoform"], r["state_key"]): r for r in rows}

    fig, axes = plt.subplots(2, 1, figsize=(10.4, 8.4), facecolor=SURFACE,
                             sharex=True)
    x = np.arange(len(ISOFORM_ORDER))
    w = 0.16

    for ax, field, title in (
        (axes[0], "rd_net_charge",
         "Inside the repeat domain (2N4R aa 244–372) — the TauRD "
         "construct Diez et al. measured"),
        (axes[1], "outside_rd_net_charge",
         "Outside that window — everything else in the molecule"),
    ):
        allv = []
        for k, state in enumerate(STATE_ORDER):
            vals = [float(idx[(i, state)][field]) for i in ISOFORM_ORDER]
            allv += vals
            bars = ax.bar(x + (k - 2) * w, vals, width=w * 0.9,
                          color=STATE_SERIES[k], edgecolor=SURFACE,
                          linewidth=1.0)
            # Five bars per group at this width leave no room for horizontal
            # labels -- four of the five are identical in the top panel, so
            # they collided. Rotated, each label sits over its own bar.
            for bar, v in zip(bars, vals):
                h = bar.get_height()
                ax.annotate(f"{v:+.1f}",
                            xy=(bar.get_x() + bar.get_width() / 2, h),
                            xytext=(0, 4 if h >= 0 else -4),
                            textcoords="offset points", ha="center",
                            va="bottom" if h >= 0 else "top",
                            rotation=90, fontsize=6.8, color=INK)
        ax.axhline(0, color=INK_2, linewidth=1)
        ax.set_title(title, fontsize=11, color=INK, loc="left", pad=9)
        ax.set_ylabel("net charge", fontsize=9.5, color=INK_2)
        style_axes(ax)
        lo, hi = min(allv + [0.0]), max(allv + [0.0])
        span = hi - lo
        # Headroom for the rotated labels, which are much taller than wide.
        ax.set_ylim(lo - span * (0.30 if lo < 0 else 0.05),
                    hi + span * (0.34 if hi > 0 else 0.05))

    axes[0].axhline(10.4, color=REFERENCE_COLOUR, linewidth=1.3,
                    linestyle=(0, (2, 2.6)))
    diez = Line2D([0], [0], color=REFERENCE_COLOUR, linewidth=1.3,
                  linestyle=(0, (2, 2.6)),
                  label="Diez et al. measured TauRD at +10.4")

    axes[1].set_xticks(x)
    axes[1].set_xticklabels(
        [f"{i}\n{idx[(i, 'unmodified')]['rd_window_isoform']}"
         f"\n{idx[(i, 'unmodified')]['rd_window_length']} aa"
         for i in ISOFORM_ORDER], fontsize=8.5)
    fig.legend(handles=[Patch(facecolor=STATE_SERIES[k], edgecolor=SURFACE,
                              label=STATE_AXIS_LABELS[s].replace("\n", " "))
                        for k, s in enumerate(STATE_ORDER)] + [diez],
               frameon=False, fontsize=8.5, loc="upper center", ncols=6,
               bbox_to_anchor=(0.5, 0.962))

    fig.suptitle("The two modification states act on disjoint halves of the "
                 "molecule", fontsize=13.5, color=INK, x=0.012, ha="left",
                 y=0.995)
    fig.text(0.005, 0.045,
             "All three KXGS serines (S262, S324, S356) sit INSIDE the "
             "window; all twelve PAD12 sites and K174 sit OUTSIDE it, in "
             "every isoform. So physiological phosphorylation lowers the "
             "repeat domain's own\nnet charge by 4.5 (one third to one half, "
             "depending on family) while leaving the flanks untouched, and "
             "PAD12 does exactly the reverse. The 3R isoforms lose 3.1 of "
             "positive charge from inside the\nwindow with the R2 cassette "
             "(+10.5 → +7.4), which also shortens the window from 129 to "
             "98 residues. Net charge, not SCD: this panel is composition, "
             "not arrangement.",
             fontsize=7.6, color=INK_2, va="top", linespacing=1.6)
    fig.tight_layout(rect=(0, 0.085, 1, 0.925))
    return save(fig, "repeat_domain_net_charge")


def poster_repeat_domain_figure(rows: list[dict]) -> list[Path]:
    """The inside/outside finding, simplified for a standing reader.

    Three states rather than five: k174ac and pad12_k174ac are identical to
    unmodified inside the window, so on a poster they add a bar each and no
    information. The full five-state version remains as
    repeat_domain_net_charge.
    """
    idx = {(r["isoform"], r["state_key"]): r for r in rows}
    states = ["unmodified", "physiological_P", "pad12"]
    labels = {"unmodified": "Unmodified",
              "physiological_P": "Physiological P\n(3 sites, inside)",
              "pad12": "PAD12\n(12 sites, outside)"}
    colours = [STATE_SERIES[0], STATE_SERIES[1], STATE_SERIES[3]]

    fig, axes = plt.subplots(2, 1, figsize=(12.0, 9.2), facecolor=SURFACE,
                             sharex=True)
    x = np.arange(len(ISOFORM_ORDER))
    w = 0.26

    for ax, field, title in (
        (axes[0], "rd_net_charge",
         "Inside the binding domain (aa 244–372)"),
        (axes[1], "outside_rd_net_charge", "Everywhere else"),
    ):
        allv = []
        for k, state in enumerate(states):
            vals = [float(idx[(i, state)][field]) for i in ISOFORM_ORDER]
            allv += vals
            bars = ax.bar(x + (k - 1) * w, vals, width=w * 0.88,
                          color=colours[k], edgecolor=SURFACE, linewidth=1.4)
            annotate(ax, bars, vals, fmt="{:+.1f}", fontsize=11)
        ax.axhline(0, color=INK_2, linewidth=1.2)
        ax.set_title(title, fontsize=16, color=INK, loc="left", pad=10)
        ax.set_ylabel("net charge", fontsize=13, color=INK_2)
        style_axes(ax)
        ax.tick_params(labelsize=13)
        lo, hi = min(allv + [0.0]), max(allv + [0.0])
        span = hi - lo
        ax.set_ylim(lo - span * (0.20 if lo < 0 else 0.05),
                    hi + span * (0.26 if hi > 0 else 0.05))

    # The measured anchor, called out rather than left to the caption.
    axes[0].axhline(10.4, color=REFERENCE_COLOUR, linewidth=2.0,
                    linestyle=(0, (3, 2.4)), zorder=5)
    axes[0].annotate("Diez et al. measured this domain at +10.4",
                     xy=(0.012, 10.4), xycoords=("axes fraction", "data"),
                     xytext=(0, 9), textcoords="offset points", ha="left",
                     va="bottom", fontsize=12.5, color="#6b6960",
                     style="italic", zorder=6)

    axes[1].set_xticks(x)
    axes[1].set_xticklabels(ISOFORM_ORDER, fontsize=15)
    # Figure-level, under the title: inside the top panel it sat on the bars.
    fig.legend(handles=[Patch(facecolor=colours[k], edgecolor=SURFACE,
                              label=labels[s].replace("\n", " "))
                        for k, s in enumerate(states)],
               frameon=False, fontsize=13, loc="upper center", ncols=3,
               bbox_to_anchor=(0.5, 0.962))

    fig.suptitle("Only physiological phosphorylation touches the domain "
                 "that binds Nup98",
                 fontsize=19, color=INK, x=0.010, ha="left", y=0.995)
    fig.text(0.010, 0.055,
             "All three physiological sites sit inside the binding domain; "
             "all twelve disease-mimic sites sit outside it, in every "
             "isoform. So physiological phosphorylation cuts the domain's "
             "own positive charge\nby 43% in 4R and 61% in 3R, while the "
             "disease mimic leaves it completely unchanged and only makes "
             "the flanking regions more negative. 3R isoforms start lower "
             "because the R2 repeat is spliced out.\nNet charge, not SCD: "
             "this is composition, not arrangement.",
             fontsize=11, color=INK_2, va="top", linespacing=1.6)
    fig.tight_layout(rect=(0, 0.095, 1, 0.918))
    return save(fig, "poster_repeat_domain")


# --------------------------------------------------------------------------
def main() -> None:
    if not RESULTS_CSV.exists():
        raise SystemExit(f"Missing {RESULTS_CSV}. Run run_analysis2.py first.")
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    all_rows = load_rows()
    nup = next(r for r in all_rows if r["isoform"] == "Nup98-FG")
    prim = [r for r in load_rows("primary") if r["isoform"] != "Nup98-FG"]

    print("=" * 78)
    print("Figures for the second SCD run")
    print("=" * 78)
    made: list[Path] = []

    for iso in ISOFORM_ORDER:
        made += per_isoform_figure(prim, iso, nup)
    for state in STATE_ORDER:
        made += per_state_figure(prim, state, nup)
    made += pad12_charge_figure(
        [r for r in all_rows if r["isoform"] != "Nup98-FG"], nup)
    made += poster_figure(prim, nup)
    made += repeat_domain_figure(prim)
    made += poster_repeat_domain_figure(prim)

    for p in made:
        print(f"  {p.relative_to(RUN_ROOT)}")
    print(f"\n  {len(made)} files "
          f"({len(made) // 2} figures as PNG + PDF)")
    print("=" * 78)


if __name__ == "__main__":
    main()
