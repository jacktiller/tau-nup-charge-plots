"""
region_charges.py -- net charge by sequence region, four states, six isoforms.

Produces:
    figures/region_charge_3panel          inside / flanking / distal
    figures/region_charge_2panel          inside / everything else
    results/region_charges.csv            every number behind both figures
    results/region_charges.xlsx           one sheet per figure, for GraphPad

WHY THREE REGIONS RATHER THAN TWO
---------------------------------
Diez et al. (2022) varied charge in the DISTAL region by 11 units via the
N-terminal inserts -- 0N4R +14, 1N4R +7, 2N4R +3 -- and detected no difference
in binding to Nup98-FG. Their P-Tau, which DID change binding behaviour, was
phosphorylated mostly in P1, P2 and R'. Distal and flanking charge therefore
have different published consequences and should not share a panel.

THE PARTITION
-------------
Built from the domain boundaries already used for the architecture bars in
make_sliding_window.py, not from new cut points. Exact ranges are printed in
the caption and written to the workbook.

One overlap had to be resolved. The binding domain is aa 244-372, the TauRD
construct Diez et al. measured, while the R' architecture block runs 368-400.
Residues 368-372 belong to both. They are assigned to INSIDE, and R' is
truncated to 373-400 for the flanking region, so the three regions are a true
partition of 1-441. That choice is recorded rather than buried.

Run:  python scripts/region_charges.py
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import xlsxwriter
from matplotlib.patches import Patch

from charge_model2 import (REGION_CONTROL_STATE, REGION_STATE_ORDER,
                           PAD12_SITES_2N4R, ModType, apply_state,
                           build_region_states)
from make_sliding_window import DOMAINS, window_charge
from palette_qc import check
from palette_run2 import STATE_SERIES
from run_analysis2 import RD_SPAN_2N4R, RD_CITATION
from tau_isoforms import (ISOFORM_ORDER, REFERENCE_ISOFORM, build_all_maps,
                          convert_site, fetch_all_isoforms)

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_ROOT = SCRIPT_DIR.parent
RESULTS_DIR = RUN_ROOT / "results"
FIG_DIR = RUN_ROOT / "figures"

INK, INK_2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e6e5e1", "#fcfcfb"
REFERENCE_COLOUR = "#8a8880"

# Four states from the five-colour series already validated at the all-pairs
# level in palette_run2.py; any subset of a passing set also passes.
STATE_COLOURS = {
    "unmodified": STATE_SERIES[0],
    "kxgs": STATE_SERIES[1],
    "pad12": STATE_SERIES[3],
    "pad12_kxgs": STATE_SERIES[4],
}

DIEZ_TAURD_NET_CHARGE = 10.4
REF_LEN = 441


# --------------------------------------------------------------------------
# The partition, derived from the architecture-bar boundaries
# --------------------------------------------------------------------------
def build_partition() -> dict[str, list[tuple[int, int]]]:
    """Three disjoint regions covering 2N4R 1-441, from DOMAINS + RD_SPAN."""
    dom = {name: (a, b) for name, a, b, _c, _v in DOMAINS}
    rd_a, rd_b = RD_SPAN_2N4R
    p1_a, _ = dom["P1"]
    _, p2_b = dom["P2"]
    rp_a, rp_b = dom["R'"]

    # R' overlaps the binding domain by five residues; those go to INSIDE.
    flank_tail = (max(rp_a, rd_b + 1), rp_b)

    part = {
        "inside": [(rd_a, rd_b)],
        "flanking": [(p1_a, p2_b), flank_tail],
        "distal": [(1, p1_a - 1), (flank_tail[1] + 1, REF_LEN)],
    }

    # Assert it really is a partition of 1-441.
    seen: dict[int, str] = {}
    for name, spans in part.items():
        for a, b in spans:
            if a > b:
                raise ValueError(f"{name}: empty span {a}-{b}")
            for p in range(a, b + 1):
                if p in seen:
                    raise ValueError(f"position {p} in both {seen[p]} and "
                                     f"{name}")
                seen[p] = name
    missing = [p for p in range(1, REF_LEN + 1) if p not in seen]
    if missing:
        raise ValueError(f"positions not covered: {missing[:12]}")
    return part


PARTITION = build_partition()
REGION_ORDER = ["inside", "flanking", "distal"]
REGION_TITLES = {
    "inside": "Inside the binding domain",
    "flanking": "Immediately flanking",
    "distal": "Distal",
}


def span_text(spans: list[tuple[int, int]]) -> str:
    return " + ".join(f"{a}–{b}" for a, b in spans)


def region_positions(spans, iso_map) -> set[int]:
    """2N4R spans mapped into one isoform's own numbering."""
    out: set[int] = set()
    for a, b in spans:
        for p in range(a, b + 1):
            q = iso_map.position_map.get(p)
            if q is not None:
                out.add(q)
    return out


# --------------------------------------------------------------------------
def compute(maps, reference, states) -> tuple[list[dict], list[dict]]:
    by_key = {s.key: s for s in states}
    all_keys = REGION_STATE_ORDER + [REGION_CONTROL_STATE]
    rows, site_rows = [], []

    for iso in ISOFORM_ORDER:
        iso_map = maps[iso]
        pos = {r: region_positions(PARTITION[r], iso_map)
               for r in REGION_ORDER}

        # Every residue of the isoform must land in exactly one region.
        union = set().union(*pos.values())
        n = len(iso_map.sequence)
        if union != set(range(1, n + 1)):
            raise ValueError(f"{iso}: regions do not cover the isoform")
        if sum(len(v) for v in pos.values()) != n:
            raise ValueError(f"{iso}: regions overlap after mapping")

        for key in all_keys:
            st = by_key[key]
            ap = apply_state(st, iso_map, reference)
            q = ap.charges
            # pos holds 1-based residue numbers; the charge array is 0-based.
            reg = {r: float(q[[p - 1 for p in sorted(pos[r])]].sum())
                   for r in REGION_ORDER}

            # The three regions must reconstruct the total exactly.
            if not np.isclose(sum(reg.values()), q.sum(), atol=1e-9):
                raise ValueError(f"{iso}/{key}: region sum "
                                 f"{sum(reg.values()):.6f} != net "
                                 f"{q.sum():.6f}")

            counts = {t: sum(1 for m in st.modifications
                             if m.mod_type is t
                             and m.site_2n4r in {s.label for s in ap.mapped})
                      for t in ModType}
            rows.append({
                "isoform": iso, "R_family": iso[2:],
                "N_inserts": int(iso[0]),
                "isoform_length": n,
                "state_key": key, "state_label": st.label,
                "plotted": key in REGION_STATE_ORDER,
                "n_sites_requested": st.n_sites,
                "n_sites_mapped": ap.n_mapped,
                "n_phospho_mapped": counts[ModType.PHOSPHO],
                "n_aspsub_mapped": counts[ModType.ASP_SUB],
                "n_sites_unmappable": len(ap.unmappable),
                "unmapped_detail": ap.unmapped_note(),
                "net_charge_total": round(float(q.sum()), 4),
                "net_charge_inside": round(reg["inside"], 4),
                "net_charge_flanking": round(reg["flanking"], 4),
                "net_charge_distal": round(reg["distal"], 4),
                "net_charge_outside": round(reg["flanking"] + reg["distal"],
                                            4),
                "n_residues_inside": len(pos["inside"]),
                "n_residues_flanking": len(pos["flanking"]),
                "n_residues_distal": len(pos["distal"]),
            })

        # Which region does each site land in?
        for key in all_keys:
            for mod in by_key[key].modifications:
                sm = convert_site(mod.site_2n4r, iso_map, reference)
                where = ""
                if sm.ok:
                    where = next(r for r in REGION_ORDER
                                 if sm.pos_isoform in pos[r])
                site_rows.append({
                    "state_key": key, "site_2n4r": mod.site_2n4r,
                    "modification": mod.mod_type.value, "isoform": iso,
                    "position_in_isoform": sm.pos_isoform if sm.ok else "",
                    "region": where, "status": sm.status, "note": sm.note,
                })
    return rows, site_rows


def check_pad12_regions(site_rows: list[dict]) -> list[str]:
    """All twelve PAD12 sites should be flanking. Report any that are not."""
    bad = sorted({r["site_2n4r"] for r in site_rows
                  if r["state_key"] == "pad12" and r["region"]
                  and r["region"] != "flanking"})
    print("\nPAD12 site region membership")
    print("-" * 78)
    for s in PAD12_SITES_2N4R:
        regs = sorted({r["region"] for r in site_rows
                       if r["state_key"] == "pad12" and r["site_2n4r"] == s
                       and r["region"]})
        mark = "" if regs == ["flanking"] else "   <-- NOT flanking"
        print(f"  {s:>6}  {', '.join(regs):<10}{mark}")
    if bad:
        print(f"\n  !! {len(bad)} of 12 PAD12 sites are NOT in the flanking "
              f"region: {', '.join(bad)}")
        print(f"     They fall in the distal C-terminal block "
              f"({span_text([PARTITION['distal'][1]])}), because the R'")
        print(f"     architecture block used for the partition ends at "
              f"{PARTITION['flanking'][1][1]}.")
        print(f"     Reported, not reconciled: the partition uses the "
              f"pipeline's existing boundaries.")
    else:
        print("\n  all 12 PAD12 sites are in the flanking region")
    return bad


# --------------------------------------------------------------------------
def style_axes(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(GRID)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=INK_2, labelsize=10, length=0)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.xaxis.grid(False)
    ax.set_facecolor(SURFACE)


def annotate(ax, bars, vals, fontsize=7.4) -> None:
    for bar, v in zip(bars, vals):
        h = bar.get_height()
        ax.annotate(f"{v:+.1f}",
                    xy=(bar.get_x() + bar.get_width() / 2, h),
                    xytext=(0, 4 if h >= 0 else -4),
                    textcoords="offset points", ha="center",
                    va="bottom" if h >= 0 else "top", rotation=90,
                    fontsize=fontsize, color=INK)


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


def _panel(ax, rows, field, title, labels, show_diez=False):
    idx = {(r["isoform"], r["state_key"]): r for r in rows}
    x = np.arange(len(ISOFORM_ORDER))
    w = 0.2
    allv = []
    for k, st in enumerate(REGION_STATE_ORDER):
        vals = [idx[(i, st)][field] for i in ISOFORM_ORDER]
        allv += vals
        bars = ax.bar(x + (k - 1.5) * w, vals, width=w * 0.88,
                      color=STATE_COLOURS[st], edgecolor=SURFACE,
                      linewidth=1.2)
        annotate(ax, bars, vals)
    ax.axhline(0, color=INK_2, linewidth=1.1)
    if show_diez:
        ax.axhline(DIEZ_TAURD_NET_CHARGE, color=REFERENCE_COLOUR,
                   linewidth=1.6, linestyle=(0, (3, 2.4)), zorder=5)
        ax.annotate(f"Diez et al. measured TauRD at "
                    f"+{DIEZ_TAURD_NET_CHARGE}",
                    xy=(0.012, DIEZ_TAURD_NET_CHARGE),
                    xycoords=("axes fraction", "data"), xytext=(0, 7),
                    textcoords="offset points", ha="left", va="bottom",
                    fontsize=9, color="#6b6960", style="italic", zorder=6)
        allv.append(DIEZ_TAURD_NET_CHARGE)
    ax.set_title(title, fontsize=12.5, color=INK, loc="left", pad=8)
    ax.set_ylabel("net charge", fontsize=10.5, color=INK_2)
    style_axes(ax)
    lo, hi = min(allv + [0.0]), max(allv + [0.0])
    span = hi - lo
    ax.set_ylim(lo - span * (0.26 if lo < 0 else 0.05),
                hi + span * (0.30 if hi > 0 else 0.05))
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=10.5)


def figure_3panel(rows, bad_pad12) -> list[Path]:
    fig, axes = plt.subplots(3, 1, figsize=(12.6, 12.4), facecolor=SURFACE)
    labels = [f"{i}\n{r['isoform_length']} aa" for i in ISOFORM_ORDER
              for r in [next(x for x in rows if x["isoform"] == i
                             and x["state_key"] == "unmodified")]]
    for ax, reg in zip(axes, REGION_ORDER):
        _panel(ax, rows, f"net_charge_{reg}",
               f"{REGION_TITLES[reg]}  —  2N4R {span_text(PARTITION[reg])}",
               labels, show_diez=(reg == "inside"))

    handles = [Patch(facecolor=STATE_COLOURS[s], edgecolor=SURFACE,
                     label=next(r["state_label"] for r in rows
                                if r["state_key"] == s))
               for s in REGION_STATE_ORDER]
    fig.legend(handles=handles, frameon=False, fontsize=11, ncols=4,
               loc="upper center", bbox_to_anchor=(0.5, 0.955))

    note = ""
    if bad_pad12:
        note = (f"  {len(bad_pad12)} of the 12 PAD12 sites ("
                f"{', '.join(bad_pad12)}) fall in the distal C-terminal "
                f"block rather than flanking, because the R′ block ends "
                f"at {PARTITION['flanking'][1][1]}.")

    fig.suptitle("Net charge by region — four states, six isoforms",
                 fontsize=16, color=INK, x=0.008, ha="left", y=0.998)
    fig.text(0.008, 0.062,
             f"Exact ranges, 2N4R numbering: inside "
             f"{span_text(PARTITION['inside'])}; flanking "
             f"{span_text(PARTITION['flanking'])}; distal "
             f"{span_text(PARTITION['distal'])}. Boundaries are the "
             f"architecture-bar definitions already used in this pipeline; "
             f"R′ (368–400) overlaps the\nbinding domain by five "
             f"residues, which are assigned to inside, so the three regions "
             f"partition 1–441 exactly. Each region is mapped "
             f"independently into each isoform. Binding domain = "
             f"{RD_CITATION}.\n"
             f"WHY THE SPLIT: Diez et al. varied DISTAL charge by 11 units "
             f"across the N-insert series (0N4R +14, 1N4R +7, 2N4R +3) and "
             f"saw no binding difference, while their P-Tau — which did "
             f"change binding — carried most of its\nphosphate in P1, "
             f"P2 and R′. Distal and flanking charge do not have the "
             f"same published consequence.{note}\n"
             f"KXGS site count is isoform-dependent by design: four sites in "
             f"4R, three in 3R, because S293 sits in the spliced-out R2. "
             f"PAD12 is the state with a published binding comparator; "
             f"PAD12 + KXGS has none.\n"
             f"Net charge, not SCD — composition, not arrangement.",
             fontsize=8.2, color=INK_2, va="top", linespacing=1.6)
    fig.tight_layout(rect=(0, 0.085, 1, 0.945))
    return save(fig, "region_charge_3panel")


def figure_2panel(rows) -> list[Path]:
    fig, axes = plt.subplots(2, 1, figsize=(12.6, 9.0), facecolor=SURFACE)
    labels = [f"{i}\n{r['isoform_length']} aa" for i in ISOFORM_ORDER
              for r in [next(x for x in rows if x["isoform"] == i
                             and x["state_key"] == "unmodified")]]
    _panel(axes[0], rows, "net_charge_inside",
           f"Inside the binding domain  —  2N4R "
           f"{span_text(PARTITION['inside'])}", labels, show_diez=True)
    _panel(axes[1], rows, "net_charge_outside",
           "Everything else", labels)

    handles = [Patch(facecolor=STATE_COLOURS[s], edgecolor=SURFACE,
                     label=next(r["state_label"] for r in rows
                                if r["state_key"] == s))
               for s in REGION_STATE_ORDER]
    fig.legend(handles=handles, frameon=False, fontsize=11, ncols=4,
               loc="upper center", bbox_to_anchor=(0.5, 0.945))
    fig.suptitle("Net charge inside the binding domain, and everywhere else",
                 fontsize=16, color=INK, x=0.008, ha="left", y=0.998)
    fig.text(0.008, 0.055,
             f"The two-region version of the same numbers, kept so the "
             f"layout choice can be made later. 'Everything else' here is "
             f"flanking plus distal combined: 2N4R "
             f"{span_text(PARTITION['flanking'])} + "
             f"{span_text(PARTITION['distal'])}.\n"
             f"Diez et al. varied distal charge by 11 units with no binding "
             f"difference, so combining the two regions mixes a quantity "
             f"their data says matters with one it says does not. The "
             f"three-panel version separates them.\n"
             f"KXGS carries four sites in 4R and three in 3R, because S293 "
             f"sits in the spliced-out R2. PAD12 has a published binding "
             f"comparator; PAD12 + KXGS has none. Net charge, not SCD.",
             fontsize=8.4, color=INK_2, va="top", linespacing=1.6)
    fig.tight_layout(rect=(0, 0.080, 1, 0.935))
    return save(fig, "region_charge_2panel")


# --------------------------------------------------------------------------
def write_workbook(rows, site_rows, traces, nonkxgs, bad_pad12) -> Path:
    path = RESULTS_DIR / "region_charges.xlsx"
    wb = xlsxwriter.Workbook(str(path), {"nan_inf_to_errors": True})
    hdr = wb.add_format({"bold": True, "bg_color": "#104281",
                         "font_color": "#FFFFFF", "border": 1,
                         "text_wrap": True, "valign": "top"})
    txt = wb.add_format({"border": 1})
    num = wb.add_format({"border": 1, "num_format": "0.0000"})
    note = wb.add_format({"italic": True, "font_color": "#52514e"})

    def sheet(name, data, numeric=(), notes=()):
        ws = wb.add_worksheet(name[:31])
        if not data:
            ws.write(0, 0, "(no rows)")
            return
        cols = list(data[0].keys())
        for c, col in enumerate(cols):
            ws.write(0, c, col, hdr)
            width = max(len(col), *(len(str(d.get(col, ""))) for d in data))
            ws.set_column(c, c, min(max(width + 2, 10), 48))
        for r, d in enumerate(data, start=1):
            for c, col in enumerate(cols):
                v = d.get(col, "")
                if isinstance(v, bool):
                    ws.write(r, c, str(v), txt)
                elif isinstance(v, (int, float)):
                    ws.write_number(r, c, float(v),
                                    num if col in numeric else txt)
                else:
                    ws.write(r, c, str(v), txt)
        for j, line in enumerate(notes):
            ws.write(len(data) + 2 + j, 0, line, note)
        ws.freeze_panes(1, 0)
        ws.autofilter(0, 0, len(data), len(cols) - 1)

    numeric = {"net_charge_total", "net_charge_inside", "net_charge_flanking",
               "net_charge_distal", "net_charge_outside", "window_charge"}
    common = [
        "Net charge, not SCD: composition, not arrangement.",
        f"Binding domain = {RD_CITATION}",
        f"Regions (2N4R): inside {span_text(PARTITION['inside'])}; "
        f"flanking {span_text(PARTITION['flanking'])}; "
        f"distal {span_text(PARTITION['distal'])}",
        "R' (368-400) overlaps the binding domain by five residues; those "
        "are assigned to inside, so the three regions partition 1-441.",
        "KXGS site count is isoform-dependent by design: 4 sites in 4R, 3 in "
        "3R (S293 sits in the spliced-out R2).",
        "PAD12 approximates the P-Tau Diez et al. 2022 measured and is the "
        "state with a published binding comparator.",
        "PAD12 + KXGS has NO published binding data. Do not imply one.",
    ]
    if bad_pad12:
        common.append(
            f"NOTE: {len(bad_pad12)} of 12 PAD12 sites "
            f"({', '.join(bad_pad12)}) fall in the distal C-terminal block, "
            f"not flanking, because R' ends at "
            f"{PARTITION['flanking'][1][1]}.")

    plotted = [r for r in rows if r["plotted"]]
    sheet("fig_3panel", plotted, numeric, common + [
        "Panels: net_charge_inside / net_charge_flanking / net_charge_distal"])
    sheet("fig_2panel", plotted, numeric, common + [
        "Panels: net_charge_inside / net_charge_outside "
        "(= flanking + distal)"])
    sheet("fig_sliding_window", traces, numeric, [
        "8-residue sliding window, charge summed per window and recorded at "
        "the window centre.",
        "Matches Diez et al. 2022 Fig 1B window size; computed here because "
        "EMBOSS cannot represent a modified residue.",
        "Charge model: Asp/Glu -1, Lys/Arg +1, His +0.1, phospho -1.5, Asp "
        "substitution -1.0.",
        "Nup98-FG rows use canonical P52948-1. Diez et al. quote +7.1 for "
        "the same aa 1-498 construct; that corresponds to splice isoforms "
        "P52948-2/-4/-5, not a different boundary.",
    ])
    sheet("kxgs_matched3_control",
          [r for r in rows if r["state_key"] == REGION_CONTROL_STATE],
          numeric, [
              "CONTROL, NOT PLOTTED. S262, S324, S356 only, so all six "
              "isoforms carry three sites.",
              "Shown so the effect of holding site count constant is "
              "visible. The plotted kxgs state deliberately does NOT match "
              "the count, because the number of KXGS motifs is itself a "
              "consequence of splicing.",
          ])
    sheet("site_regions", site_rows, (), [
        "Which region each site lands in, per isoform.",
        "status 'unmappable' means the residue is absent from that isoform.",
    ])
    sheet("region_definitions", [
        {"region": r, "spans_2N4R": span_text(PARTITION[r]),
         "n_residues_2N4R": sum(b - a + 1 for a, b in PARTITION[r]),
         "title_on_figure": REGION_TITLES[r]} for r in REGION_ORDER], ())
    sheet("non_KXGS_sites_in_RD", nonkxgs, (), [
        "REFERENCE ONLY. None of these is included in any modelled state.",
        "Listed so the claim 'KXGS is what reaches the binding domain' is "
        "not overstated.",
    ])

    ws = wb.add_worksheet("README")
    ws.set_column(0, 0, 30)
    ws.set_column(1, 1, 112)
    meta = [("field", "value")] + [
        ("states plotted", ", ".join(REGION_STATE_ORDER)),
        ("control, not plotted", REGION_CONTROL_STATE),
        ("charge model",
         "Asp/Glu -1, Lys/Arg +1, His +0.1; phospho -1.5; Asp "
         "substitution -1.0; termini excluded"),
    ] + [(k, v) for k, v in (
        ("binding domain", RD_CITATION),
        ("inside", span_text(PARTITION["inside"])),
        ("flanking", span_text(PARTITION["flanking"])),
        ("distal", span_text(PARTITION["distal"])),
        ("kxgs sites, 4R", "S262, S293, S324, S356"),
        ("kxgs sites, 3R", "S262, S324, S356 (S293 is in the deleted R2)"),
        ("pad12 sites", ", ".join(PAD12_SITES_2N4R)),
        ("published binding comparator", "pad12 only"),
        ("no binding data", "pad12_kxgs"),
    )]
    for r, (k, v) in enumerate(meta):
        ws.write(r, 0, k, hdr if r == 0 else txt)
        ws.write(r, 1, v, hdr if r == 0 else txt)
    wb.close()
    return path


def write_csv(rows, path) -> None:
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


# --------------------------------------------------------------------------
def build_traces(maps, reference, states) -> list[dict]:
    """The sliding-window series behind the merged figure, for the workbook."""
    from charge_model2 import assign_base_charges
    from make_sliding_window import load_nup98_fg

    by_key = {s.key: s for s in states}
    out = []
    for iso in ("1N4R",):
        for key in REGION_STATE_ORDER:
            ap = apply_state(by_key[key], maps[iso], reference)
            xs, ys = window_charge(ap.charges)
            for x, y in zip(xs, ys):
                out.append({"sequence": iso, "state_key": key,
                            "window_centre": round(float(x), 1),
                            "window_charge": round(float(y), 4)})
    fg = load_nup98_fg()
    xs, ys = window_charge(assign_base_charges(fg))
    for x, y in zip(xs, ys):
        out.append({"sequence": "Nup98-FG (P52948-1 aa 1-498)",
                    "state_key": "unmodified",
                    "window_centre": round(float(x), 1),
                    "window_charge": round(float(y), 4)})
    return out


def load_nonkxgs() -> list[dict]:
    """Known phosphosites inside 244-372 that are NOT KXGS motifs."""
    from nonkxgs_sites import NON_KXGS_SITES
    return NON_KXGS_SITES


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 78)
    print("REGIONAL NET CHARGE -- four states, six isoforms, three regions")
    print("=" * 78)

    print("\nPartition (2N4R numbering), from the architecture-bar "
          "boundaries:")
    for r in REGION_ORDER:
        n = sum(b - a + 1 for a, b in PARTITION[r])
        print(f"  {REGION_TITLES[r]:<28}{span_text(PARTITION[r]):<22}"
              f"{n:>4} aa")
    print(f"  total {sum(sum(b - a + 1 for a, b in PARTITION[r]) for r in REGION_ORDER)} aa "
          f"(2N4R is {REF_LEN})")
    print(f"  R' (368-400) overlaps the binding domain by 5 residues; those "
          f"go to inside,")
    print(f"  so flanking takes R' as 373-400 and the partition is exact.")

    print("\nPalette check (four plotted states):")
    check([STATE_COLOURS[s] for s in REGION_STATE_ORDER], "light", "all",
          "4-state series")

    records = fetch_all_isoforms(save=False, verbose=False)
    maps = build_all_maps(records, verbose=False)
    reference = records[REFERENCE_ISOFORM]["sequence"]
    states = build_region_states()

    rows, site_rows = compute(maps, reference, states)
    bad = check_pad12_regions(site_rows)

    print("\nKXGS site count per isoform (isoform-dependent BY DESIGN)")
    print("-" * 78)
    for r in rows:
        if r["state_key"] == "kxgs":
            print(f"  {r['isoform']:<7}{r['n_sites_mapped']} of "
                  f"{r['n_sites_requested']} sites mapped"
                  + (f"   ({r['unmapped_detail'][:54]}...)"
                     if r["unmapped_detail"] else ""))

    print("\nNet charge inside the binding domain")
    print("-" * 78)
    print(f"  {'isoform':<8}" + "".join(f"{s:>16}"
                                        for s in REGION_STATE_ORDER))
    idx = {(r["isoform"], r["state_key"]): r for r in rows}
    for i in ISOFORM_ORDER:
        print(f"  {i:<8}" + "".join(
            f"{idx[(i, s)]['net_charge_inside']:>+16.2f}"
            for s in REGION_STATE_ORDER))

    traces = build_traces(maps, reference, states)
    nonkxgs = load_nonkxgs()

    made = figure_3panel(rows, bad) + figure_2panel(rows)
    csv_path = RESULTS_DIR / "region_charges.csv"
    write_csv(rows, csv_path)
    xlsx = write_workbook(rows, site_rows, traces, nonkxgs, bad)

    print("\nOutputs")
    print("-" * 78)
    for p in made + [csv_path, xlsx]:
        print(f"  {p.relative_to(RUN_ROOT)}")
    print("=" * 78)


if __name__ == "__main__":
    main()
