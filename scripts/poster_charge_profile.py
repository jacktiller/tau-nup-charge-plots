#!/usr/bin/env python3
"""Sliding-window charge profile for the ISP 2026 poster.

The default configuration draws 1N4R tau above the Nup98 FG domain, on one
shared charge scale, with the KXGS and PAD12 sites marked. Edit the block
marked CONFIG, then run from the repository root:

    python scripts/poster_charge_profile.py

Positions are 1-based indexes in the FASTA you point at. The bundled tau file
is UniProt P10636-7 (1N4R, 412 residues). It lacks the 29-residue N2 insert of
2N4R, so a 2N4R site number after residue 102 is 29 lower here.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# --------------------------------------------------------------------------
# CONFIG
#
# Swap TAU_FASTA for your own protein. Site tokens are "S233": the letter is
# checked against the sequence, and the number is the 1-based position.
# kind is "phospho" (Ser/Thr/Tyr -> PHOSPHO_CHARGE), "asp" (Ser/Thr ->
# ASP_CHARGE), or "acetyl" (Lys -> 0).
#
# Set COMPARE_FASTA to None to draw a single protein. Domain rows, the shaded
# span, and NOTES are optional: use an empty list or None to leave them out.
# --------------------------------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent
FIGURE_DIR = ROOT / "figures"
OUTPUT_STEM = "poster_charge_map_1N4R"

WINDOW = 8
HIS_CHARGE = 0.1
PHOSPHO_CHARGE = -1.5
ASP_CHARGE = -1.0

TAU_FASTA = ROOT / "data" / "tau_1N4R_P10636-7.fasta"
TAU_NAME = "1N4R"
# Inclusive span highlighted on the tau panels (the repeat-domain window).
TAU_SHADE = (215, 343)
TAU_SHADE_NAME = "binding-domain"

# name, start, end, color. End is inclusive. Numbering matches TAU_FASTA.
TAU_DOMAINS = [
    ("N1", 45, 73, "#f0d58c"),
    ("P1", 122, 169, "#bcd3ef"),
    ("P2", 170, 214, "#8fb6e4"),
    ("R1", 215, 245, "#d3c4ec"),
    ("R2", 246, 276, "#b49ddb"),
    ("R3", 277, 307, "#d3c4ec"),
    ("R4", 308, 338, "#b49ddb"),
    ("R'", 339, 371, "#e8e1f5"),
]

# 1N4R coordinates of the four KXGS serines (2N4R S262, S293, S324, S356).
KXGS_SITES = [
    ("S233", "phospho"),
    ("S264", "phospho"),
    ("S295", "phospho"),
    ("S327", "phospho"),
]
# 1N4R coordinates of the twelve PAD12 Ser/Thr-to-Asp sites.
PAD12_SITES = [
    ("T152", "asp"),
    ("S173", "asp"),
    ("T176", "asp"),
    ("T183", "asp"),
    ("S185", "asp"),
    ("T188", "asp"),
    ("T202", "asp"),
    ("S206", "asp"),
    ("S367", "asp"),
    ("S371", "asp"),
    ("T374", "asp"),
    ("S375", "asp"),
]


@dataclass(frozen=True)
class State:
    """One charge assignment drawn as a marker row."""

    name: str
    short: str
    color: str
    sites: tuple[tuple[str, str], ...]


STATES = (
    State("unmodified", "unmodified", "#1b4f9c", ()),
    State("KXGS", "KXGS", "#8a6a00", tuple(KXGS_SITES)),
    State("PAD12", "PAD12", "#a33208", tuple(PAD12_SITES)),
    State("PAD12 + KXGS", "PAD12+KXGS", "#e07b94",
          tuple(PAD12_SITES + KXGS_SITES)),
)

# Second sequence. Plotted residues are the inclusive slice of this FASTA.
COMPARE_FASTA = ROOT / "data" / "nup98_P52948.fasta"
COMPARE_SLICE = (1, 498)
COMPARE_NAME = "Nup98-FG"
COMPARE_AXIS = "Nup98-FG (P52948 aa 1-498)"
# Shaded span inside the plotted slice, plus the domain bar around it.
COMPARE_SHADE = (157, 213)
COMPARE_DOMAINS = [
    ("FG repeats", 1, 156, "#cfe3f7"),
    ("GLEBS", 157, 213, "#b49ddb"),
    ("FG repeats", 214, 498, "#cfe3f7"),
]

TITLE = (
    "Tau carries its charge in blocks; the pore protein it binds barely "
    "carries any  (1N4R above, Nup98-FG below)"
)

# Extra caption sentences for this example. Clear the tuple when the proteins
# change. The script adds the window, the charge model, and the state list.
NOTES = (
    "Both panels use the same vertical scale, so the flatness of the lower "
    "trace is the comparison. Tau alternates long acidic and basic stretches. "
    "Nup98-FG is almost uncharged except for one island, GLEBS, shaded the "
    "same way as the tau repeat domain.",
    "GLEBS holds 7 of the 8 acidic residues in the 498-residue domain, and "
    "none of the FG dipeptides. It contains 7 acidic residues and 8 Lys or "
    "Arg, so with histidine at +0.1 its own net charge is +1.10.",
    "Green ticks mark every FG motif. The barrier function of this domain is "
    "attributed to hydrophobic contacts between FG repeats, which a charge "
    "plot leaves out.",
    "Diez et al. quote +7.1 for this same residue 1-498 span. That value "
    "matches splice isoforms P52948-2, P52948-4, and P52948-5. This plot uses "
    "the canonical sequence, P52948-1, which sums to +9.10.",
    "KXGS carries four sites in 4R tau and three in 3R tau, because S293 sits "
    "in the spliced-out R2 repeat. PAD12 approximates the phosphorylated tau "
    "Diez et al. measured and is the state with a published binding "
    "comparator. PAD12 + KXGS has no published binding measurement.",
)

# --------------------------------------------------------------------------
# Appearance. These match the poster figure and rarely need editing.
# --------------------------------------------------------------------------

INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#e6e5e1"
SURFACE = "#fcfcfb"
POS = "#2a78d6"
NEG = "#c0392b"
SHADE = "#ece6f7"
FG_COLOR = "#2f6b16"

MARK = {
    "phospho": ("#c08400", "o", "phosphorylation"),
    "asp": ("#e07b94", "^", "aspartate substitution"),
    "acetyl": ("#6aa9ef", "s", "acetylation"),
}


def read_fasta(path: Path) -> tuple[str, str]:
    """Return (header, uppercase sequence) from a FASTA file."""
    text = path.read_text()
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise SystemExit(f"{path} has no FASTA header.")
    header = lines[0][1:].strip()
    sequence = "".join(lines[1:]).upper()
    if not sequence:
        raise SystemExit(f"{path} has no sequence.")
    return header, sequence


def slice_inclusive(sequence: str, span: tuple[int, int] | None) -> str:
    """Inclusive 1-based slice. None returns the whole sequence."""
    if span is None:
        return sequence
    start, end = span
    if start < 1 or end > len(sequence) or start > end:
        raise SystemExit(
            f"Slice {start}-{end} is outside a sequence of length "
            f"{len(sequence)}."
        )
    return sequence[start - 1:end]


def base_charges(sequence: str) -> np.ndarray:
    """Asp/Glu -1, Lys/Arg +1, His as configured, every other residue 0."""
    table = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": HIS_CHARGE}
    return np.array([table.get(aa, 0.0) for aa in sequence], dtype=float)


def parse_site(token: str) -> tuple[str, int]:
    """'S233' -> ('S', 233)."""
    if len(token) < 2 or not token[0].isalpha() or not token[1:].isdigit():
        raise SystemExit(
            f"Site {token!r} should look like 'S233' (residue letter plus "
            f"a 1-based position)."
        )
    return token[0].upper(), int(token[1:])


def apply_sites(sequence: str, sites: tuple[tuple[str, str], ...]) -> np.ndarray:
    """Copy the base charges and write each modified site."""
    charges = base_charges(sequence)
    seen: dict[int, str] = {}
    for token, kind in sites:
        if kind not in MARK:
            raise SystemExit(
                f"Unknown modification {kind!r}. Use phospho, asp, or acetyl."
            )
        expected, pos = parse_site(token)
        if not 1 <= pos <= len(sequence):
            raise SystemExit(
                f"{token} is outside a sequence of length {len(sequence)}."
            )
        actual = sequence[pos - 1]
        if actual != expected:
            raise SystemExit(
                f"{token}: the sequence has {actual} at position {pos}."
            )
        if pos in seen:
            raise SystemExit(
                f"Position {pos} is listed twice ({seen[pos]} and {kind})."
            )
        seen[pos] = kind
        if kind == "phospho":
            if actual not in "STY":
                raise SystemExit(f"{token}: phosphorylation expects Ser, Thr, or Tyr.")
            charges[pos - 1] = PHOSPHO_CHARGE
        elif kind == "asp":
            if actual not in "ST":
                raise SystemExit(f"{token}: an aspartate substitution expects Ser or Thr.")
            charges[pos - 1] = ASP_CHARGE
        else:
            if actual != "K":
                raise SystemExit(f"{token}: acetylation expects Lys.")
            charges[pos - 1] = 0.0
    return charges


def window_charge(charges: np.ndarray, window: int = WINDOW):
    """Sum of each window, and the window center in 1-based residue units."""
    if len(charges) < window:
        raise SystemExit(
            f"Sequence length {len(charges)} is shorter than the window "
            f"of {window}."
        )
    cumulative = np.concatenate(([0.0], np.cumsum(charges)))
    sums = cumulative[window:] - cumulative[:-window]
    centers = np.arange(len(sums)) + 1 + (window - 1) / 2.0
    return centers, sums


def span_charge(charges: np.ndarray, span: tuple[int, int] | None) -> float:
    """Net charge of an inclusive 1-based span, or of the whole chain."""
    if span is None:
        return float(charges.sum())
    start, end = span
    return float(charges[start - 1:end].sum())


def draw_domains(ax, domains, fontsize: float) -> None:
    for name, start, end, color in domains:
        ax.add_patch(plt.Rectangle(
            (start, 0.18), end - start + 1, 0.64,
            facecolor=color, edgecolor="white", linewidth=0.8, zorder=2,
        ))
        if end - start > 14:
            ax.text((start + end) / 2, 0.5, name, ha="center", va="center",
                    fontsize=fontsize, color="#2e2e2c", zorder=3)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(bottom=False, labelbottom=False)
    ax.set_facecolor(SURFACE)


def style_trace(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=INK_2, labelsize=11, length=0)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, linewidth=0.7)
    ax.set_facecolor(SURFACE)


def fill_trace(ax, centers, sums) -> None:
    ax.fill_between(centers, 0, sums, where=(sums >= 0), facecolor=POS,
                    alpha=0.92, interpolate=True, linewidth=0)
    ax.fill_between(centers, 0, sums, where=(sums < 0), facecolor=NEG,
                    alpha=0.92, interpolate=True, linewidth=0)
    ax.axhline(0, color=INK_2, linewidth=1.0, zorder=4)


def hide_ticks(ax) -> None:
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_facecolor(SURFACE)
    ax.tick_params(colors=INK_2, labelsize=11, length=0)


def marker_rows(ax, sequence: str, shade: tuple[int, int] | None) -> None:
    """One row per state. Marks are colored and shaped by modification kind."""
    if shade is not None:
        ax.axvspan(shade[0], shade[1], facecolor=SHADE, edgecolor="none",
                   zorder=0)
    count = len(STATES)
    for index, state in enumerate(STATES):
        height = 1.0 - (index + 0.5) / count
        by_kind: dict[str, list[int]] = {}
        for token, kind in state.sites:
            _letter, pos = parse_site(token)
            by_kind.setdefault(kind, []).append(pos)
        for kind, positions in by_kind.items():
            color, marker, _label = MARK[kind]
            ax.plot(positions, [height] * len(positions), linestyle="none",
                    marker=marker, markersize=11, markerfacecolor=color,
                    markeredgecolor="white", markeredgewidth=1.0, zorder=6)
        if state.sites:
            suffix = f"  ({len(state.sites)} site" + (
                "s)" if len(state.sites) != 1 else ")")
        else:
            suffix = "  (no modification)"
        ax.text(0.006, height, state.name + suffix, transform=ax.transAxes,
                ha="left", va="center", fontsize=10, color=state.color,
                fontweight="bold", zorder=6)
    hide_ticks(ax)
    ax.set_xlabel(f"residue position in {TAU_NAME}", fontsize=12.5,
                  color=INK_2, labelpad=6)


def join_and(items: list[str]) -> str:
    """Join a list with a comma and a final 'and'."""
    if len(items) <= 1:
        return "".join(items)
    if len(items) == 2:
        return f"{items[0]} and {items[1]}"
    return ", ".join(items[:-1]) + ", and " + items[-1]


def caption() -> str:
    """Window, charge model, and state list, followed by any NOTES."""
    kinds = []
    for key, (_color, _marker, label) in MARK.items():
        if any(kind == key for state in STATES for _token, kind in state.sites):
            kinds.append(label)
    kind_line = (
        " Marker shape follows the modification: " + join_and(kinds) + "."
        if kinds else ""
    )
    lines = [
        f"Charge is the sum inside each {WINDOW}-residue window, plotted at "
        f"the window center. Asp and Glu are -1, Lys and Arg are +1, His is "
        f"{HIS_CHARGE:+.1f}, a phosphate is {PHOSPHO_CHARGE:+.1f}, and an "
        f"aspartate substitution is {ASP_CHARGE:+.1f}.",
        "States, top row to bottom: "
        + "; ".join(state.name for state in STATES)
        + "."
        + kind_line,
    ]
    lines.extend(NOTES)
    return "\n".join(lines)


def draw(tau: str, compare: str | None) -> plt.Figure:
    """Tau on top, and the comparison sequence below when one is configured."""
    tau_base = base_charges(tau)
    tau_x, tau_y = window_charge(tau_base)
    tau_max = float(np.abs(tau_y).max())

    if compare is None:
        fig = plt.figure(figsize=(13.4, 7.2), facecolor=SURFACE)
        grid = GridSpec(3, 1, height_ratios=[0.62, 4.0, 1.55], hspace=0.10,
                        figure=fig)
        domain_ax = fig.add_subplot(grid[0])
        trace_ax = fig.add_subplot(grid[1], sharex=domain_ax)
        tick_ax = fig.add_subplot(grid[2], sharex=domain_ax)
        bottom = 0.16
    else:
        fig = plt.figure(figsize=(13.4, 12.0), facecolor=SURFACE)
        grid = GridSpec(
            7, 1, height_ratios=[0.62, 4.0, 1.55, 0.55, 0.62, 4.0, 0.52],
            hspace=0.10, figure=fig,
        )
        domain_ax = fig.add_subplot(grid[0])
        trace_ax = fig.add_subplot(grid[1], sharex=domain_ax)
        tick_ax = fig.add_subplot(grid[2], sharex=domain_ax)
        gap_ax = fig.add_subplot(grid[3])
        gap_ax.set_axis_off()
        nup_domain = fig.add_subplot(grid[4])
        nup_trace = fig.add_subplot(grid[5], sharex=nup_domain)
        nup_ticks = fig.add_subplot(grid[6], sharex=nup_domain)
        bottom = 0.20

    if TAU_SHADE is not None:
        for ax in (domain_ax, trace_ax):
            ax.axvspan(TAU_SHADE[0], TAU_SHADE[1], facecolor=SHADE,
                       edgecolor="none", zorder=0)
    draw_domains(domain_ax, TAU_DOMAINS, fontsize=10)
    domain_ax.set_xlim(1, len(tau))
    fill_trace(trace_ax, tau_x, tau_y)
    trace_ax.set_xlim(1, len(tau))
    style_trace(trace_ax)
    trace_ax.tick_params(labelbottom=False)
    trace_ax.set_ylabel(f"charge in an {WINDOW}-residue window", fontsize=12,
                        color=INK_2)
    inside = {
        state.short: span_charge(apply_sites(tau, state.sites), TAU_SHADE)
        for state in STATES
    }
    trace_ax.annotate(
        f"{TAU_SHADE_NAME} net charge:   " + "   ·   ".join(
            f"{name} {value:+.2f}" for name, value in inside.items()),
        xy=(0.5, 0.965), xycoords="axes fraction", ha="center", va="top",
        fontsize=12, color=INK,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="white",
                  edgecolor=GRID, linewidth=1.0),
    )
    marker_rows(tick_ax, tau, TAU_SHADE)
    ylim = tau_max

    if compare is not None:
        nup_q = base_charges(compare)
        nup_x, nup_y = window_charge(nup_q)
        fraction = float(np.count_nonzero(nup_q)) / len(nup_q)
        if COMPARE_SHADE is not None:
            for ax in (nup_domain, nup_trace, nup_ticks):
                ax.axvspan(COMPARE_SHADE[0], COMPARE_SHADE[1],
                           facecolor=SHADE, edgecolor="none", zorder=0)
        draw_domains(nup_domain, COMPARE_DOMAINS, fontsize=10)
        nup_domain.set_xlim(1, len(compare))
        fill_trace(nup_trace, nup_x, nup_y)
        nup_trace.set_xlim(1, len(compare))
        style_trace(nup_trace)
        nup_trace.tick_params(labelbottom=False)
        nup_trace.set_ylabel(f"charge in an {WINDOW}-residue window",
                             fontsize=12, color=INK_2)
        nup_trace.annotate(
            f"{COMPARE_NAME} net charge {nup_q.sum():+.2f}   ·   only "
            f"{fraction * 100:.1f}% of residues carry any charge",
            xy=(0.5, 0.965), xycoords="axes fraction", ha="center", va="top",
            fontsize=12, color=INK,
            bbox=dict(boxstyle="round,pad=0.45", facecolor="white",
                      edgecolor=GRID, linewidth=1.0),
        )
        fg_pos = [match.start() + 1 for match in re.finditer("(?=FG)", compare)]
        glfg_pos = [match.start() + 1
                    for match in re.finditer("(?=GLFG)", compare)]
        nup_ticks.vlines(fg_pos, 0.30, 0.78, color=FG_COLOR, linewidth=1.6,
                         zorder=5)
        nup_ticks.plot(glfg_pos, [0.54] * len(glfg_pos), linestyle="none",
                       marker="o", markersize=5.5, markerfacecolor=FG_COLOR,
                       markeredgecolor="white", markeredgewidth=0.8, zorder=6)
        shade_label = (
            f"{COMPARE_DOMAINS[1][0]}  {COMPARE_SHADE[0]}-{COMPARE_SHADE[1]}"
            if COMPARE_SHADE is not None else "shaded span"
        )
        nup_trace.legend(handles=[
            Line2D([0], [0], color=FG_COLOR, linewidth=1.8,
                   label=f"FG motif  ({len(fg_pos)} total)"),
            Line2D([0], [0], color="none", marker="o", markersize=6,
                   markerfacecolor=FG_COLOR, markeredgecolor="white",
                   label=f"GLFG motif  ({len(glfg_pos)})"),
            Patch(facecolor=SHADE, label=shade_label),
        ], frameon=False, fontsize=10.5, loc="lower right", ncols=3)
        hide_ticks(nup_ticks)
        nup_ticks.set_xlabel(f"residue position in {COMPARE_AXIS}",
                             fontsize=12.5, color=INK_2, labelpad=6)
        ylim = max(ylim, float(np.abs(nup_y).max()))

    ylim *= 1.2
    trace_ax.set_ylim(-ylim, ylim)
    if compare is not None:
        nup_trace.set_ylim(-ylim, ylim)

    fig.suptitle(TITLE, fontsize=15.5, color=INK, x=0.008, ha="left", y=0.997)
    fig.text(0.008, 0.012, caption(), fontsize=9, color=INK_2,
             va="bottom", linespacing=1.45)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.93, bottom=bottom)
    return fig


def save(fig: plt.Figure) -> list[Path]:
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    written = []
    for ext in ("png", "pdf"):
        path = FIGURE_DIR / f"{OUTPUT_STEM}.{ext}"
        fig.savefig(path, dpi=200 if ext == "png" else None,
                    facecolor=SURFACE, bbox_inches="tight")
        written.append(path)
        try:
            print(path.relative_to(ROOT))
        except ValueError:
            print(path)
    plt.close(fig)
    return written


def main() -> None:
    _header, tau = read_fasta(TAU_FASTA)
    compare = None
    if COMPARE_FASTA is not None:
        _nup_header, full = read_fasta(COMPARE_FASTA)
        compare = slice_inclusive(full, COMPARE_SLICE)

    # Touch every state once so a bad site fails before a figure is written.
    for state in STATES:
        apply_sites(tau, state.sites)

    fig = draw(tau, compare)
    save(fig)


if __name__ == "__main__":
    main()
