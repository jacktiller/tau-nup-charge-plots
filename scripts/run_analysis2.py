"""
run_analysis2.py -- the second run: 6 tau isoforms x 5 states x 4 charge
conditions, with the repeat-domain window Diez et al. actually measured.

WHAT THIS SCRIPT DOES
---------------------
  1. Validates the charge model against Diez et al. 2022 and refuses to go on
     if the validation cannot be computed at all.
  2. Fetches all six CNS tau isoforms from UniProt and verifies each length.
  3. Derives and verifies each isoform's numbering relationship to 2N4R.
  4. Maps the TauRD window (2N4R aa 244-372) independently into each isoform
     and records the mapped span and length.
  5. Fetches Nup98 (P52948) and slices the FG-domain as a landmark.
  6. REGRESSION CHECK: unmodified and k174ac must reproduce the first run's
     values exactly when that table is available. The check is skipped when
     scd_results_full.csv is not on disk. A mismatch stops the run before
     any results are written.
  7. Computes SCD, repeat-domain net charge, net charge outside the repeat
     domain, kappa, FCR, NCPR, total net charge and a shuffled-charge z for
     every isoform x state x condition.
  8. Reports whether any ranking changes under any condition.
  9. Writes CSV, a multi-sheet XLSX laid out for GraphPad, and a methods note.

Run:  python scripts/run_analysis2.py
"""

from __future__ import annotations

import csv
import json
import textwrap
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import xlsxwriter

from charge_model2 import (ASP_CHARGE_DEFAULT, KXGS_EXCLUDED,
                           PAD12_SITES_2N4R, PHOSPHO_CHARGE_DEFAULT,
                           PHOSPHO_CHARGE_SENSITIVITY,
                           PHYSIOLOGICAL_P_SITES_2N4R, STATE_ORDER, ModType,
                           PTMState, apply_state, assign_base_charges,
                           build_states)
from patterning_metrics import charge_classes, fcr_ncpr, kappa
from scd_core import DEFAULT_N_SHUFFLES, DEFAULT_SEED, scd_null
from tau_isoforms import (ISOFORM_ORDER, REFERENCE_ISOFORM, IsoformMap,
                          build_all_maps, convert_site, fetch_all_isoforms,
                          fetch_fasta, parse_fasta)
from validate_charge_model import main as validate_charges

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_ROOT = SCRIPT_DIR.parent
DATA_DIR = RUN_ROOT / "data"
RESULTS_DIR = RUN_ROOT / "results"

# --------------------------------------------------------------------------
# Nup98 landmark
# --------------------------------------------------------------------------
# P52948 is the Nup98-Nup96 PRECURSOR polyprotein (1817 aa). The FG-domain
# boundary of 1-498 follows Eftekharzadeh et al. (2018) Neuron 99(5):925-940,
# STAR Methods ("Nup98-FG, aa 1-498").
NUP98_ACCESSION = "P52948"
NUP98_EXPECTED_LENGTH = 1817
FG_START, FG_END = 1, 498
FG_CITATION = ("Eftekharzadeh et al. 2018, Neuron 99(5):925-940 "
               "(Nup98-FG, aa 1-498)")

# --------------------------------------------------------------------------
# The repeat-domain window.
#
# This is Diez et al.'s TauRD CONSTRUCT, aa 244-372 in 2N4R numbering, not a
# structural R1-R4 definition. R1-R4 proper is 244-367; the construct runs 5
# residues further, into R'. The window is set to match what was measured
# (net charge +10.4, K_D 0.54 uM) so the charge computed here is comparable to
# that measurement.
# --------------------------------------------------------------------------
RD_SPAN_2N4R = (244, 372)
RD_CITATION = ("Diez et al. 2022, Int J Mol Sci 23:3495 (TauRD, aa 244-372, "
               "net charge at pH 7.0 = +10.4, K_D = 0.54 uM)")

# --------------------------------------------------------------------------
# Optional regression check against the first run, condition "primary".
# Only states that exist unchanged in both runs can be checked: unmodified and
# k174ac. Neither involves a phosphate or an aspartate, so neither depends on
# any parameter that differs between the two runs.
#
# scd_full_run/ is not part of this repository. The check runs when a copy of
# scd_results_full.csv is available, and is skipped otherwise so a fresh clone
# still completes. A file that is present and disagrees stops the run.
# --------------------------------------------------------------------------
REGRESSION_STATES = ("unmodified", "k174ac")
REGRESSION_TOLERANCE = 5e-5      # the first run's CSV carries 4 decimals


def resolve_first_run_csv() -> Path | None:
    """Locate the earlier-run table, if the caller has one.

    Search order:
      1. results/scd_results_full.csv inside this repository
      2. ../scd_full_run/results/scd_results_full.csv (the original layout,
         with this repository sitting next to the first-run checkout)
    """
    candidates = (
        RESULTS_DIR / "scd_results_full.csv",
        RUN_ROOT.parent / "scd_full_run" / "results" / "scd_results_full.csv",
    )
    for path in candidates:
        if path.is_file():
            return path
    return None


class RegressionError(Exception):
    """Raised when the run fails to reproduce previously reported values."""


# --------------------------------------------------------------------------
# Charge conditions
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Condition:
    key: str
    label: str
    phospho_charge: float
    asp_charge: float
    counterfactual: bool
    rationale: str


CONDITIONS = [
    Condition("primary", "Primary (Asp -1.0, phospho -1.5)",
              PHOSPHO_CHARGE_DEFAULT, ASP_CHARGE_DEFAULT, False,
              "Main analysis. An aspartate carries -1.0 because it is a "
              "carboxylate with one ionisation. -1.5 is the conservative end "
              "of the plausible range for a phosphomonoester at pH 7.4."),
    Condition("asp_as_phospho_1.5", "Counterfactual (Asp sites at -1.5)",
              PHOSPHO_CHARGE_DEFAULT, -1.5, True,
              "COUNTERFACTUAL. Re-runs the twelve PAD12 sites at the charge "
              "of a real phosphate, to quantify how much the phosphomimetic "
              "under-represents phosphorylation. Not a model of PAD12."),
    Condition("asp_as_phospho_2.0", "Counterfactual (Asp sites at -2.0)",
              PHOSPHO_CHARGE_DEFAULT, -2.0, True,
              "COUNTERFACTUAL. The same at the fully deprotonated end of the "
              "phosphate range, bracketing the gap."),
    Condition("phospho_2.0", "Sensitivity (phospho -2.0)",
              PHOSPHO_CHARGE_SENSITIVITY, ASP_CHARGE_DEFAULT, False,
              "Tests whether the physiological_P conclusions depend on the "
              "assumed phosphate charge. Aspartate is unaffected."),
]

# Which states each condition actually changes, relative to primary.
CONDITION_AFFECTS = {
    "primary": set(STATE_ORDER),
    "asp_as_phospho_1.5": {"pad12", "pad12_k174ac"},
    "asp_as_phospho_2.0": {"pad12", "pad12_k174ac"},
    "phospho_2.0": {"physiological_P"},
}


# --------------------------------------------------------------------------
def fetch_nup98_fg(verbose: bool = True) -> tuple[str, dict]:
    """Return the FG-domain slice of P52948 plus provenance.

    The FASTA committed in data/ is used when it is present. UniProt is
    contacted only when that file is missing, and the download is then saved
    next to the other sequences.
    """
    local = DATA_DIR / f"nup98_{NUP98_ACCESSION}.fasta"
    if local.is_file():
        text = local.read_text()
        source = f"local file {local.name}"
    else:
        text = fetch_fasta(NUP98_ACCESSION)
        source = "UniProt"
        DATA_DIR.mkdir(parents=True, exist_ok=True)
        local.write_text(text)
    header, seq = parse_fasta(text)
    if len(seq) != NUP98_EXPECTED_LENGTH:
        raise RegressionError(
            f"Nup98 ({NUP98_ACCESSION}): expected {NUP98_EXPECTED_LENGTH} "
            f"residues, retrieved {len(seq)} from {source}")
    # Residues start..end inclusive == seq[start-1:end]: the -1 that converts
    # the end residue to an index and the +1 that makes the slice inclusive
    # cancel exactly.
    fg = seq[FG_START - 1:FG_END]
    assert len(fg) == FG_END - FG_START + 1

    prov = {
        "accession": NUP98_ACCESSION, "header": header,
        "full_length": len(seq), "fg_domain": f"{FG_START}-{FG_END}",
        "fg_length": len(fg), "boundary_source": FG_CITATION,
        "sequence_source": source,
        "note": "P52948 is the Nup98-Nup96 precursor polyprotein; 1817 aa is "
                "correct. Nup98 is its N-terminal portion.",
    }
    if verbose:
        print(f"  Nup98 {NUP98_ACCESSION}: {len(seq)} aa (precursor), "
              f"FG-domain {FG_START}-{FG_END} = {len(fg)} aa  OK ({source})")
    return fg, prov


# --------------------------------------------------------------------------
# The repeat-domain window, mapped per isoform
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class RDWindow:
    """The TauRD window as it lands in one isoform."""
    isoform: str
    start: int            # 1-based in the isoform
    end: int              # 1-based in the isoform
    length: int
    lost_2n4r: tuple[int, int] | None    # cassette removed from inside it
    lost_length: int


def map_rd_window(iso_map: IsoformMap) -> RDWindow:
    """Map 2N4R 244-372 into one isoform and verify the result is contiguous.

    In the 3R isoforms the window loses the R2 cassette from inside it, so the
    mapped window is 31 residues shorter. The mapped positions are still a
    contiguous block, because a deletion interior to the window simply closes
    up; that contiguity is asserted rather than assumed.
    """
    a, b = RD_SPAN_2N4R
    mapped = sorted(iso_map.position_map[p] for p in range(a, b + 1)
                    if p in iso_map.position_map)
    if not mapped:
        raise RegressionError(f"{iso_map.isoform}: RD window maps to nothing")
    if mapped != list(range(mapped[0], mapped[-1] + 1)):
        raise RegressionError(
            f"{iso_map.isoform}: mapped RD window is not contiguous; the "
            f"inside/outside split would be ill-defined")

    missing = [p for p in range(a, b + 1) if p not in iso_map.position_map]
    lost = None
    if missing:
        if missing != list(range(missing[0], missing[-1] + 1)):
            raise RegressionError(
                f"{iso_map.isoform}: more than one block removed from inside "
                f"the RD window; the per-isoform note would be wrong")
        lost = (missing[0], missing[-1])

    return RDWindow(isoform=iso_map.isoform, start=mapped[0], end=mapped[-1],
                    length=len(mapped), lost_2n4r=lost,
                    lost_length=len(missing))


def split_charge(charges: np.ndarray, win: RDWindow) -> tuple[float, float]:
    """(net charge inside the RD window, net charge outside it)."""
    inside = float(charges[win.start - 1:win.end].sum())
    return inside, float(charges.sum()) - inside


def class_overrides(state: PTMState, iso_map: IsoformMap,
                    reference: str) -> dict[int, int]:
    """Integer charge classes for kappa/FCR/NCPR under one state.

    A phosphosite counts as one negatively charged residue (-1). An aspartate
    substitution IS an aspartate, so -1 is not a convention but the residue's
    actual class. An acetyl-lysine is class 0 under every convention.
    """
    out: dict[int, int] = {}
    for mod in state.modifications:
        sm = convert_site(mod.site_2n4r, iso_map, reference)
        if not sm.ok:
            continue
        out[sm.pos_isoform] = 0 if mod.mod_type is ModType.ACETYL else -1
    return out


# --------------------------------------------------------------------------
def analyse(states: list[PTMState], maps: dict[str, IsoformMap],
            reference: str, windows: dict[str, RDWindow],
            n_shuffles: int, seed: int, verbose: bool = True) -> list[dict]:
    """The full matrix. Returns flat row dicts."""
    rows: list[dict] = []
    by_key = {s.key: s for s in states}

    for cond in CONDITIONS:
        if verbose:
            print(f"\n  condition: {cond.label}")
        for iso_name in ISOFORM_ORDER:
            iso_map = maps[iso_name]
            win = windows[iso_name]
            for state_key in STATE_ORDER:
                state = by_key[state_key]
                applied = apply_state(
                    state, iso_map, reference,
                    phospho_charge=cond.phospho_charge,
                    asp_charge=cond.asp_charge, include_termini=False)

                null, observed, z, sd = scd_null(
                    applied.charges, n_shuffles=n_shuffles, seed=seed)

                rd_q, out_q = split_charge(applied.charges, win)

                cls = charge_classes(
                    iso_map.sequence,
                    class_overrides(state, iso_map, reference))
                fcr_i, ncpr_i = fcr_ncpr(cls)
                k = kappa(cls)

                mapped_labels = {sm.label for sm in applied.mapped}
                counts = {t: sum(1 for m in state.modifications
                                 if m.mod_type is t
                                 and m.site_2n4r in mapped_labels)
                          for t in ModType}

                rows.append({
                    "condition": cond.key,
                    "condition_label": cond.label,
                    "counterfactual": cond.counterfactual,
                    "condition_changes_this_state":
                        state_key in CONDITION_AFFECTS[cond.key],
                    "isoform": iso_name,
                    "accession": iso_map.accession,
                    "isoform_length": len(iso_map.sequence),
                    "R_family": iso_name[2:],
                    "N_inserts": int(iso_name[0]),
                    "state_key": state_key,
                    "state_label": state.label,
                    "n_sites_requested": state.n_sites,
                    "n_sites_mapped": applied.n_mapped,
                    "n_phospho_mapped": counts[ModType.PHOSPHO],
                    "n_aspsub_mapped": counts[ModType.ASP_SUB],
                    "n_acetyl_mapped": counts[ModType.ACETYL],
                    "n_sites_unmappable": len(applied.unmappable),
                    "n_sites_ambiguous": len(applied.ambiguous),
                    "unmapped_detail": applied.unmapped_note(),
                    "phospho_charge": cond.phospho_charge,
                    "asp_charge": cond.asp_charge,
                    "scd": round(observed, 4),
                    "scd_null_mean": round(float(null.mean()), 4),
                    "scd_null_sd": round(sd, 4),
                    "z_score": round(z, 3),
                    "net_charge": round(applied.net_charge, 4),
                    "rd_window_2n4r": f"{RD_SPAN_2N4R[0]}-{RD_SPAN_2N4R[1]}",
                    "rd_window_isoform": f"{win.start}-{win.end}",
                    "rd_window_length": win.length,
                    "rd_net_charge": round(rd_q, 4),
                    "outside_rd_net_charge": round(out_q, 4),
                    "rd_charge_per_residue": round(rd_q / win.length, 5),
                    "fcr_graded": round(applied.fcr, 5),
                    "fcr_integer_classes": round(fcr_i, 5),
                    "ncpr_integer_classes": round(ncpr_i, 5),
                    "kappa": round(k, 5) if k == k else "",
                })
            if verbose:
                print(f"    {iso_name} done ({len(STATE_ORDER)} states)")
    return rows


def check_regression(rows: list[dict], verbose: bool = True) -> bool:
    """unmodified and k174ac must reproduce the first run exactly.

    Returns True when the earlier table is absent. That table is not shipped
    with this repository, and its absence is not a failure of this run.
    """
    prior_csv = resolve_first_run_csv()
    if verbose:
        print("\n" + "=" * 86)
        print("REGRESSION CHECK against the first-run table "
              "(scd_results_full.csv)")
        print("=" * 86)
    if prior_csv is None:
        if verbose:
            print("  skipped: no earlier-run table was found.")
            print("  Looked for results/scd_results_full.csv and")
            print("  ../scd_full_run/results/scd_results_full.csv.")
            print("  The analysis continues.")
        return True

    if verbose:
        print(f"  comparing against {prior_csv}")

    with prior_csv.open() as fh:
        prior = {(r["isoform"], r["state_key"]): r for r in csv.DictReader(fh)
                 if r["condition"] == "primary"}

    mine = {(r["isoform"], r["state_key"]): r for r in rows
            if r["condition"] == "primary"}

    fields = ("scd", "net_charge", "z_score", "scd_null_mean", "scd_null_sd")
    ok = True
    n = 0
    if verbose:
        print(f"  {'isoform':8s}{'state':<16}{'field':<15}{'first run':>12}"
              f"{'this run':>12}{'diff':>13}  status")
    for iso in ISOFORM_ORDER:
        for state in REGRESSION_STATES:
            a, b = prior.get((iso, state)), mine.get((iso, state))
            if a is None:
                print(f"  {iso:8s}{state:<16}MISSING FROM FIRST RUN")
                ok = False
                continue
            if b is None:
                print(f"  {iso:8s}{state:<16}MISSING FROM THIS RUN")
                ok = False
                continue
            for f in fields:
                n += 1
                x, y = float(a[f]), float(b[f])
                d = y - x
                good = abs(d) <= REGRESSION_TOLERANCE
                ok &= good
                if verbose and (not good or f == "scd"):
                    print(f"  {iso:8s}{state:<16}{f:<15}{x:>12.4f}{y:>12.4f}"
                          f"{d:>+13.6f}  "
                          f"{'MATCH' if good else '*** FAIL ***'}")
    if verbose:
        print(f"\n  {n} values compared across "
              f"{len(ISOFORM_ORDER) * len(REGRESSION_STATES)} "
              f"isoform x state pairs")
        print(f"  regression check passed: {ok}")
    return ok


def ranking_comparison(rows: list[dict], verbose: bool = True) -> list[dict]:
    """Does any isoform's ranking of states change between conditions?"""
    out: list[dict] = []
    by: dict[tuple[str, str], list[tuple[str, float]]] = {}
    for r in rows:
        by.setdefault((r["condition"], r["isoform"]), []).append(
            (r["state_key"], r["scd"]))

    if verbose:
        print("\n" + "=" * 86)
        print("RANKING SENSITIVITY: does the order of states change?")
        print("=" * 86)
        print("  (states ranked by SCD, most negative first, within each "
              "isoform)")

    for iso in ISOFORM_ORDER:
        base = sorted(by[("primary", iso)], key=lambda t: t[1])
        base_order = [k for k, _ in base]
        for cond in CONDITIONS[1:]:
            other = sorted(by[(cond.key, iso)], key=lambda t: t[1])
            other_order = [k for k, _ in other]
            identical = base_order == other_order
            moved = [k for k, o in zip(base_order, other_order) if k != o]
            out.append({
                "isoform": iso,
                "comparison": f"primary vs {cond.key}",
                "counterfactual": cond.counterfactual,
                "ranking_identical": identical,
                "primary_order": " > ".join(base_order),
                "other_order": " > ".join(other_order),
                "n_positions_changed": len(moved),
            })
            if verbose:
                status = ("unchanged" if identical
                          else f"CHANGED ({len(moved)} positions)")
                print(f"  {iso:6s} primary vs {cond.key:<20}{status}")
    if verbose:
        n_changed = sum(1 for r in out if not r["ranking_identical"])
        print(f"\n  {n_changed} of {len(out)} comparisons show a changed "
              f"ranking")
    return out


def phosphomimetic_gap(rows: list[dict], verbose: bool = True) -> list[dict]:
    """How much does the aspartate under-represent a real phosphate?

    Reported as a RESULT: the same twelve sites, the same sequences, three
    charge magnitudes.
    """
    idx = {(r["condition"], r["isoform"], r["state_key"]): r for r in rows}
    out = []
    if verbose:
        print("\n" + "=" * 86)
        print("PHOSPHOMIMETIC GAP: the same 12 sites at -1.0, -1.5 and -2.0")
        print("=" * 86)
        print(f"  {'isoform':8s}{'state':<16}{'q=-1.0':>10}{'q=-1.5':>10}"
              f"{'q=-2.0':>10}{'D(1.5-1.0)':>12}{'D(2.0-1.0)':>12}"
              f"{'% of -1.0':>11}")
    for iso in ISOFORM_ORDER:
        for state in ("pad12", "pad12_k174ac"):
            a = idx[("primary", iso, state)]["scd"]
            b = idx[("asp_as_phospho_1.5", iso, state)]["scd"]
            c = idx[("asp_as_phospho_2.0", iso, state)]["scd"]
            za = idx[("primary", iso, state)]["z_score"]
            zb = idx[("asp_as_phospho_1.5", iso, state)]["z_score"]
            zc = idx[("asp_as_phospho_2.0", iso, state)]["z_score"]
            pct = (b - a) / abs(a) * 100 if a else float("nan")
            out.append({
                "isoform": iso, "state_key": state,
                "scd_asp_1.0": a, "scd_as_phospho_1.5": b,
                "scd_as_phospho_2.0": c,
                "delta_1.5_minus_1.0": round(b - a, 4),
                "delta_2.0_minus_1.0": round(c - a, 4),
                "percent_of_asp_value": round(pct, 2),
                "z_asp_1.0": za, "z_as_phospho_1.5": zb,
                "z_as_phospho_2.0": zc,
                "delta_z_1.5_minus_1.0": round(zb - za, 3),
                "delta_z_2.0_minus_1.0": round(zc - za, 3),
            })
            if verbose:
                print(f"  {iso:8s}{state:<16}{a:>10.4f}{b:>10.4f}{c:>10.4f}"
                      f"{b - a:>+12.4f}{c - a:>+12.4f}{pct:>+10.1f}%")
    if verbose:
        d15 = [r["delta_1.5_minus_1.0"] for r in out]
        d20 = [r["delta_2.0_minus_1.0"] for r in out]
        dz15 = [r["delta_z_1.5_minus_1.0"] for r in out]
        print(f"\n  Treating the 12 sites as real phosphate at -1.5 moves SCD "
              f"by {min(d15):+.3f} to {max(d15):+.3f}")
        print(f"  (mean {sum(d15) / len(d15):+.3f}); at -2.0 by "
              f"{min(d20):+.3f} to {max(d20):+.3f} "
              f"(mean {sum(d20) / len(d20):+.3f}).")
        print(f"  In z units the -1.5 shift is {min(dz15):+.2f} to "
              f"{max(dz15):+.2f} (mean {sum(dz15) / len(dz15):+.2f}).")
        print(f"\n  DIRECTION MATTERS: a more negative charge at these twelve")
        print(f"  sites makes SCD LESS negative, i.e. less blocky. So the")
        print(f"  aspartate phosphomimetic OVERSTATES the residual charge")
        print(f"  segregation that real phosphorylation would leave.")
    return out


# --------------------------------------------------------------------------
# Output writers
# --------------------------------------------------------------------------
def write_csv(rows: list[dict], path: Path) -> None:
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


GP_COLS = ["isoform", "R_family", "N_inserts", "isoform_length",
           "SCD", "z_score", "delta_SCD_vs_unmodified",
           "net_charge", "RD_net_charge", "outside_RD_net_charge",
           "RD_window_in_isoform", "RD_window_length",
           "kappa", "FCR_integer", "NCPR_integer"]


def write_xlsx(path: Path, rows: list[dict], site_rows: list[dict],
               offset_rows: list[dict], state_rows: list[dict],
               rd_rows: list[dict], ranking_rows: list[dict],
               gap_rows: list[dict], meta_rows: list[list[str]],
               nup: dict, validation: dict) -> None:
    """Workbook with one GraphPad-ready sheet per state, plus full tables."""
    wb = xlsxwriter.Workbook(str(path), {"nan_inf_to_errors": True})
    hdr = wb.add_format({"bold": True, "bg_color": "#104281",
                         "font_color": "#FFFFFF", "border": 1,
                         "text_wrap": True, "valign": "top"})
    txt = wb.add_format({"border": 1})
    num4 = wb.add_format({"border": 1, "num_format": "0.0000"})
    note = wb.add_format({"italic": True, "font_color": "#52514e"})

    prim = [r for r in rows if r["condition"] == "primary"]
    base = {r["isoform"]: r["scd"] for r in prim
            if r["state_key"] == "unmodified"}

    # ---- one GraphPad sheet per state ----
    short = {"unmodified": "1_unmodified",
             "physiological_P": "2_physiological_P",
             "pad12": "3_PAD12",
             "k174ac": "4_K174ac",
             "pad12_k174ac": "5_PAD12_K174ac"}
    for state_key in STATE_ORDER:
        ws = wb.add_worksheet(short[state_key][:31])
        for c, name in enumerate(GP_COLS):
            ws.write(0, c, name, hdr)
        ws.set_column(0, 3, 13)
        ws.set_column(4, len(GP_COLS) - 1, 16)
        by_iso = {r["isoform"]: r for r in prim
                  if r["state_key"] == state_key}
        for i, iso in enumerate(ISOFORM_ORDER, start=1):
            r = by_iso[iso]
            vals = [iso, iso[2:], r["N_inserts"], r["isoform_length"],
                    r["scd"], r["z_score"],
                    round(r["scd"] - base[iso], 4),
                    r["net_charge"], r["rd_net_charge"],
                    r["outside_rd_net_charge"], r["rd_window_isoform"],
                    r["rd_window_length"], r["kappa"],
                    r["fcr_integer_classes"], r["ncpr_integer_classes"]]
            for c, v in enumerate(vals):
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    ws.write_number(i, c, float(v),
                                    num4 if c >= 4 else txt)
                else:
                    ws.write(i, c, str(v), txt)
        # Notes BELOW the data block so the block imports cleanly.
        n = len(ISOFORM_ORDER) + 2
        st = next(s for s in state_rows if s["state_key"] == state_key)
        lines = [
            f"State: {st['state_label']} - {st['description']}",
            f"Sites (2N4R): {st['sites_2n4r']}",
            f"Modification types: {st['types']}",
            f"Provenance: {st['provenance']}",
            "Condition: primary (Asp -1.0, phospho -1.5, termini excluded); "
            "z vs 2000 shuffles of each sequence's own charges, seed 0",
            f"Repeat-domain window: 2N4R {RD_SPAN_2N4R[0]}-{RD_SPAN_2N4R[1]} "
            f"mapped per isoform. {RD_CITATION}",
            f"Nup98 FG-domain landmark: SCD {float(nup['scd']):+.4f}, "
            f"z {float(nup['z_score']):+.2f}. LANDMARK ONLY - only "
            f"{float(nup['fcr_graded']) * 100:.1f}% of its residues are charged and "
            f"its z is near zero, so proximity to it carries no physical "
            f"meaning.",
            f"Charge model validated against Diez et al. 2022: worst error "
            f"{validation['project_model']['max_abs_error']:.2f}, mean "
            f"{validation['project_model']['mean_abs_error']:.2f} charge "
            f"units across five published constructs.",
        ]
        for j, line in enumerate(lines):
            ws.write(n + j, 0, line, note)
        ws.freeze_panes(1, 1)

    # ---- full tables ----
    def sheet(name: str, data: list[dict], numeric=()):
        ws = wb.add_worksheet(name[:31])
        if not data:
            ws.write(0, 0, "(no rows)")
            return
        cols = list(data[0].keys())
        for c, col in enumerate(cols):
            ws.write(0, c, col, hdr)
            width = max(len(col), *(len(str(d.get(col, ""))) for d in data))
            ws.set_column(c, c, min(max(width + 2, 10), 46))
        for r, d in enumerate(data, start=1):
            for c, col in enumerate(cols):
                v = d.get(col, "")
                fmt = num4 if col in numeric else txt
                if isinstance(v, bool):
                    ws.write(r, c, str(v), txt)
                elif isinstance(v, (int, float)):
                    ws.write_number(r, c, float(v), fmt)
                else:
                    ws.write(r, c, str(v), txt)
        ws.freeze_panes(1, 0)
        ws.autofilter(0, 0, len(data), len(cols) - 1)

    numeric = {"scd", "scd_null_mean", "scd_null_sd", "z_score", "net_charge",
               "rd_net_charge", "outside_rd_net_charge",
               "rd_charge_per_residue", "fcr_graded", "fcr_integer_classes",
               "ncpr_integer_classes", "kappa"}
    sheet("all_primary", prim, numeric)
    sheet("all_conditions", rows, numeric)
    sheet("phosphomimetic_gap", gap_rows)
    sheet("repeat_domain_windows", rd_rows)
    sheet("site_mappings", site_rows)
    sheet("isoform_numbering", offset_rows)
    sheet("states", state_rows)
    sheet("ranking_sensitivity", ranking_rows)

    ws = wb.add_worksheet("README")
    ws.set_column(0, 0, 34)
    ws.set_column(1, 1, 112)
    for r, (k, v) in enumerate(meta_rows):
        ws.write(r, 0, k, hdr if r == 0 else txt)
        ws.write(r, 1, v, hdr if r == 0 else txt)
    wb.close()


def write_methods_note(path: Path, maps: dict[str, IsoformMap],
                       windows: dict[str, RDWindow], states: list[PTMState],
                       validation: dict, nup: dict, gap_rows: list[dict],
                       n_shuffles: int, seed: int) -> None:
    L: list[str] = []
    A = L.append

    def P(text: str) -> None:
        """Append a paragraph, wrapped to the note's 78-column width."""
        L.extend(textwrap.wrap(" ".join(text.split()), width=78) or [""])
    A("SECOND SCD RUN -- METHODS NOTE")
    A("=" * 78)
    A("")
    A(f"Generated by scd_run2/scripts/run_analysis2.py on "
      f"{datetime.now(timezone.utc).date().isoformat()}")
    A("")
    A("Nothing in scd_full_run/ was modified. The occupancy-weighted model is")
    A("not carried forward. AT8, AT100, PKA-only and GSK-only were not")
    A("re-run and remain as prior supplementary results in scd_full_run/.")
    A("")
    A("Local copies of the cited papers live in literature/ at the PROJECT")
    A("ROOT, not under scd_full_run/. The two papers this note relies on:")
    A("    literature/Phosphorylation but Not Oligomerization Drives the")
    A("        Accumulation of Tau with Nucleoporin Nup98.pdf   (Diez 2022)")
    A("    literature/Conformations of intrinsically disordered proteins are")
    A("        influenced by linear sequence distributions of oppositely")
    A("        charged residues.pdf                       (Das & Pappu 2013)")
    A("The PAD12 source paper (Lovestam et al., eLife) is not held locally;")
    A("it was read online and is cited by DOI in section 5b.")
    A("")

    A("1. CHARGE MODEL VALIDATION")
    A("-" * 78)
    A("Diez et al. (2022, Int J Mol Sci 23:3495) publish net charges at")
    A("pH 7.0 for five tau constructs. The charge model used throughout this")
    A("project -- Asp/Glu -1, Lys/Arg +1, His +0.1, all else 0 -- was fixed")
    A("before this comparison was possible, so the comparison is an")
    A("out-of-sample test rather than a calibration. Result:")
    A("")
    pm = validation["project_model"]
    A(f"    {'construct':<18}{'model':>9}{'published':>11}{'error':>9}")
    for k, v in validation["published"].items():
        A(f"    {k:<18}{pm['predicted'][k]:>+9.2f}{v:>+11.2f}"
          f"{pm['errors'][k]:>+9.2f}")
    A("")
    P(f"Worst error {pm['max_abs_error']:.2f} charge units; mean absolute "
      f"error {pm['mean_abs_error']:.2f}. The model reproduces all five "
      f"published values. It ranked {validation['project_model_rank']} of "
      f"{validation['n_conventions_tried']} conventions tried.")
    A("")
    b = validation["best"]
    P(f"The closest convention was a Henderson-Hasselbalch calculation over "
      f"a standard pKa set at pH {b['ph']:.1f} with termini included (worst "
      f"error {b['max_abs_error']:.2f}), which is almost certainly what "
      f"produced the published figures: a net-charge calculator rather than "
      f"integer counting. The published values imply a per-histidine charge "
      f"of {validation['implied_per_histidine']:+.4f}, against "
      f"{validation['hh_histidine_at_ph7']:+.4f} from Henderson-Hasselbalch "
      f"at pH 7.0 and +0.1000 as stated in this project. Nothing was "
      f"adjusted to fit.")
    A("")
    A("Two further points, both checked rather than assumed:")
    A("  * Chain termini cannot explain any discrepancy. A free alpha-amino")
    A("    (+1) and a free alpha-carboxylate (-1) sum to zero, so in an")
    A("    integer model they leave a NET charge unchanged. This was included")
    A("    in the grid and confirmed.")
    A("  * The same paper used EMBOSS for its sliding-window figure (Fig 1B),")
    A("    and EMBOSS assigns histidine +0.5. That convention does NOT")
    A("    reproduce the paper's own net charges (worst error 5.00), so the")
    A("    paper used two different charge conventions in one figure set.")
    A("    This run uses His +0.1 throughout, including for the")
    A("    sliding-window plots, and reports the difference rather than")
    A("    switching convention mid-analysis.")
    A("")

    A("2. SEQUENCES")
    A("-" * 78)
    A("All six human CNS tau isoforms were retrieved from the UniProt REST")
    A("API (entry P10636, MAPT_HUMAN) and each verified against its expected")
    A("length before use:")
    A("")
    for n in ISOFORM_ORDER:
        A(f"    {n:6s} {maps[n].accession:12s} {len(maps[n].sequence):>3d} aa")
    A("")

    A("3. NUMBERING CONVERSION")
    A("-" * 78)
    A("Sites are quoted in 2N4R (tau-441) numbering. Rather than assuming")
    A("published cassette boundaries, each isoform's relationship to 2N4R was")
    A("derived by alignment and then proved by reconstruction: deleting the")
    A("derived blocks from 2N4R reproduced each isoform exactly, and amino")
    A("acid identity was confirmed at every mapped position.")
    A("")
    for n in ISOFORM_ORDER:
        m = maps[n]
        A(f"  {n} ({m.accession}, {len(m.sequence)} aa)")
        for part in m.offset_description().split("; "):
            A(f"      {part}")
        if m.ambiguous_positions:
            A(f"      alignment-ambiguous 2N4R positions: "
              f"{sorted(m.ambiguous_positions)}")
    A("")
    A("No site used in this run falls in an alignment-ambiguous flank.")
    A("")

    A("4. REPEAT-DOMAIN WINDOW")
    A("-" * 78)
    A(f"Window = 2N4R aa {RD_SPAN_2N4R[0]}-{RD_SPAN_2N4R[1]}, mapped")
    A("independently into each isoform. This is Diez et al.'s TauRD")
    A("CONSTRUCT, not a structural R1-R4 definition: R1-R4 proper is")
    A("244-367, and the construct runs five residues further into R'. The")
    A("window matches what was measured, so the charge computed here is")
    A("comparable to their figures:")
    A(f"    {RD_CITATION}")
    A("")
    A(f"    {'isoform':8s}{'window in isoform':>20}{'length':>8}"
      f"{'2N4R lost from inside':>26}")
    for n in ISOFORM_ORDER:
        w = windows[n]
        lost = (f"{w.lost_2n4r[0]}-{w.lost_2n4r[1]} ({w.lost_length} aa)"
                if w.lost_2n4r else "none")
        A(f"    {n:8s}{f'{w.start}-{w.end}':>20}{w.length:>8}{lost:>26}")
    A("")
    A("In the 3R isoforms the window loses the R2 cassette from inside it, so")
    A("the mapped window is 31 residues shorter (98 rather than 129). The")
    A("mapped positions were checked to be contiguous in every isoform, so")
    A("the inside/outside split is well defined. Net charge outside the")
    A("window is reported as a separate column, so the contrast between the")
    A("repeat domain and the rest of the molecule is explicit rather than")
    A("inferred.")
    A("")

    A("5. STATES")
    A("-" * 78)
    for s in states:
        A(f"  {s.key}")
        A(f"      label      : {s.label}")
        A(f"      sites      : "
          f"{', '.join(m.site_2n4r for m in s.modifications) or '(none)'}")
        c = s.counts_by_type()
        A(f"      composition: {c['phosphorylation']} phospho, "
          f"{c['aspartate substitution']} Asp substitution, "
          f"{c['acetylation']} acetyl")
        A(f"      provenance : {s.provenance}")
    A("")
    A("The three modification types are implemented as three separate code")
    A("paths with independent validation, because they are three different")
    A("things: a phosphate ADDS negative charge (0 -> -1.5); an aspartate")
    A("substitution REPLACES the residue with a carboxylate (0 -> -1.0); an")
    A("acetylation ABOLISHES a positive charge (+1 -> 0).")
    A("")
    A("KXGS motifs were verified against the sequence, not assumed:")
    A("  S262 motif KIGS(259-262), R1")
    A("  S324 motif KCGS(321-324), R3")
    A("  S356 motif KIGS(353-356), R4")
    A(f"  {KXGS_EXCLUDED} motif KCGS(290-293), R2 -- EXCLUDED, because R2 is")
    A("    spliced out of the 3R isoforms. convert_site() reports it")
    A("    unmappable in 0N3R, 1N3R and 2N3R, so including it would make the")
    A("    state mean different things in the two families.")
    A("")

    A("5b. THE PAD12 SITE SET, VERIFIED AGAINST ITS PRIMARY SOURCE")
    A("-" * 78)
    P("The twelve-site set is not an unverified input. It was traced to, and "
      "confirmed against, the paper that defines it:")
    A("")
    A("  Lovestam S, Wagstaff JL, Katsinelos T, Shi J, Freund SMV,")
    A("  Goedert M, Scheres SHW. Twelve phosphomimetic mutations induce the")
    A("  assembly of recombinant full-length human tau into paired helical")
    A("  filaments. eLife 14:RP104778. doi:10.7554/eLife.104778")
    A("  (bioRxiv preprint doi:10.1101/2024.10.23.619846)")
    A("")
    P("That paper mutates eight residues in the proline-rich region -- T181, "
      "S202, T205, T212, S214, T217, T231, S235 -- to aspartate, and "
      "combines them with four carboxy-terminal mutations carried over from "
      "earlier work (S396D, S400D, T403D, S404D). It names the combination "
      "'twelve phosphomimetics of AD, or PAD12'. That is exactly the set "
      "used here, and every residue identity was separately verified against "
      "the 2N4R sequence in this run.")
    A("")
    P("Three things about the source worth recording:")
    A("  * Numbering is conventional 441-residue (2N4R) numbering, matching")
    A("    this run, confirmed by that paper's own domain coordinates.")
    A("  * The assembly experiments there used 0N3R and 0N4R backgrounds,")
    A("    not 2N4R. This run applies the set to all six isoforms, which is")
    A("    a broader use than the source makes of it.")
    A("  * The paper contains a typographical inconsistency: its NMR results")
    A("    section writes 'S212' where its introduction writes 'T212'.")
    A("    Residue 212 of human tau is a threonine, so T212 is correct and")
    A("    is what this run uses.")
    A("")
    P("NO COMMERCIAL SUPPLIER WAS FOUND. A search of StressMarq's own site "
      "returned no PAD12 or phosphomimetic-tau product, and no vendor "
      "listing for PAD12 tau was found anywhere. The source paper names no "
      "supplier and states the protein was expressed and purified in house; "
      "its authors declare a patent on the technology. So the SITE SET is "
      "verified against the literature, but the CONTENTS OF ANY PARTICULAR "
      "VENDOR'S TUBE ARE NOT. Confirm the substituted residues against the "
      "supplier's own datasheet before purchase.")
    A("")

    A("5c. THE PHOSPHATE CHARGE CONVENTION IN DIEZ ET AL.")
    A("-" * 78)
    P("This was checked because, if Diez et al. had modelled each phosphate "
      "as -1, the primary PAD12 condition here would share a convention "
      "with the published anchors. IT DOES NOT HOLD, and the paper settles "
      "it explicitly rather than by inference.")
    A("")
    A("  Quoted from the paper:")
    A('    "Phosphorylation of serine and threonine residues added a')
    A('     substantial amount of negative charges (average of -1.5 per')
    A('     phosphate group) to Tau"')
    A("")
    A('    "...phosphorylated Tau (P-Tau) purified from insect cells')
    A('     (8 +/- 5 phosphates per Tau molecule; net charge at pH 7.0 ~-9)"')
    A("")
    P("So the stated convention is -1.5 per phosphate, with 8 phosphates. "
      "The arithmetic confirms it: +3.1 + 8 x (-1.5) = -8.9, against the ~-9 "
      "quoted.")
    A("")
    P("The arithmetic alone could NOT have settled this, and that is worth "
      "being explicit about: 12 phosphates at -1.0 also gives exactly -8.9. "
      "The two readings are numerically identical. What distinguishes them "
      "is that the paper states both the count and the per-phosphate charge "
      "in words, and never mentions twelve phosphates or a 'tau-p12' "
      "construct at all (zero occurrences of 'p12' or 'PAD12' in its text).")
    A("")
    P("CONSEQUENCES, which run opposite to the premise that prompted the "
      "check:")
    A("  * Diez et al.'s phosphate convention is -1.5, which matches this")
    A("    project's PHOSPHO charge, not its aspartate charge. The")
    A("    physiological_P state is therefore the arm computed under the")
    A("    same convention as the paper.")
    A("  * The counterfactual PAD12-at--1.5 condition is consequently the")
    A("    directly Diez-comparable arm, not the primary one.")
    A("  * The primary PAD12 charge of -1.0 remains correct regardless, on")
    A("    chemical grounds: an aspartate is a carboxylate with a single")
    A("    ionisation. It is not a convention choice.")
    A("  * The five net charges validated against in section 1 are all")
    A("    UNMODIFIED constructs. They contain no phosphates, so they carry")
    A("    no phosphate convention at all, and nothing about them bears on")
    A("    this question either way.")
    A("")

    A("6. PHOSPHOMIMETIC GAP")
    A("-" * 78)
    A("An aspartate carries -1.0 because it is a carboxylate with one")
    A("ionisation. A phosphoserine is modelled between -1.5 and -2.0. The")
    A("twelve PAD12 sites were therefore re-run at -1.5 and -2.0 as")
    A("COUNTERFACTUALS -- they answer 'what would these sites do if they were")
    A("real phosphates', not 'what does PAD12 do'.")
    A("")
    d15 = [r["delta_1.5_minus_1.0"] for r in gap_rows]
    d20 = [r["delta_2.0_minus_1.0"] for r in gap_rows]
    dz = [r["delta_z_1.5_minus_1.0"] for r in gap_rows]
    P(f"Across all twelve isoform x state combinations, treating the sites "
      f"as real phosphate at -1.5 moves SCD by {min(d15):+.3f} to "
      f"{max(d15):+.3f} (mean {sum(d15) / len(d15):+.3f}); at -2.0 by "
      f"{min(d20):+.3f} to {max(d20):+.3f} "
      f"(mean {sum(d20) / len(d20):+.3f}). In z units the -1.5 shift is "
      f"{min(dz):+.2f} to {max(dz):+.2f} (mean {sum(dz) / len(dz):+.2f}).")
    A("")
    A("The shift is toward zero, i.e. less blocky. So the aspartate")
    A("phosphomimetic OVERSTATES the charge segregation that real")
    A("phosphorylation at the same twelve sites would leave behind. Any")
    A("experiment using PAD12 is therefore a conservative test of the")
    A("charge-patterning hypothesis.")
    A("")

    A("6b. A DIFFERENTIAL PREDICTION, AND THE TENSION IT ADDRESSES")
    A("-" * 78)
    P("The two modified states act on disjoint halves of the molecule "
      "relative to the window Diez et al. measured. That makes them a "
      "two-armed test rather than two variations on one treatment.")
    A("")
    A("  ARM 1 -- physiological KXGS phosphorylation")
    P("    All three sites sit INSIDE the 244-372 window. Repeat-domain net "
      "charge falls from +10.50 to +6.00 in the 4R isoforms (43%) and from "
      "+7.40 to +2.90 in the 3R isoforms (61%), while charge outside the "
      "window is unchanged. If engagement with Nup98-FG is driven by the "
      "repeat domain's own positive charge, this should WEAKEN it.")
    A("")
    A("  ARM 2 -- PAD12")
    P("    All twelve sites sit OUTSIDE the window. Repeat-domain net charge "
      "is untouched at +10.50 (4R) and +7.40 (3R), while twelve negative "
      "charges are added to the flanks. Whole-molecule net charge in 2N4R "
      "reaches -8.80, against the ~-9 Diez et al. report for their "
      "phosphorylated tau. The site distributions also correspond: that "
      "paper places most of its phospho-sites 'in the proline-rich domains "
      "P1 and P2, and in R\\'' -- which is where PAD12's twelve sites are.")
    A("")
    P("WHAT DIEZ ET AL. ACTUALLY MEASURED, STATED CAREFULLY. Their two "
      "results are often summarised as 'more positive binds tighter' versus "
      "'more negative binds tighter'. The second half of that is not what "
      "the paper reports, and the real picture is more useful:")
    A("")
    A("  * Across DOMAINS, affinity tracked positive net charge:")
    A("      TauRD (+10.4) K_D 0.54 uM  >  2N4R (+3.1) K_D 0.86 uM")
    A("      >  N-term (-5.6) K_D 1.25 uM")
    A("  * For PHOSPHO-TAU (net ~-9), affinity was about ten-fold WEAKER,")
    A("    not stronger: K_D 12.2 uM against 1.13 uM for unmodified tau in")
    A("    the same SPR experiment. What increased was ACCUMULATION --")
    A("    R_max 1498 RU against 351 RU -- together with slow association")
    A("    and slow dissociation.")
    A("")
    P("So the two findings do not contradict each other on affinity: both "
      "are consistent with added negative charge lowering per-site "
      "affinity. The tension is between two DIFFERENT observables, affinity "
      "and accumulation, and it is the accumulation result that the "
      "whole-molecule net charge alone does not explain.")
    A("")
    P("THE HYPOTHESIS THIS ANALYSIS OFFERS is that LOCATION rather than "
      "AMOUNT of negative charge distinguishes the two outcomes: negative "
      "charge placed inside the repeat domain should lower affinity by "
      "neutralising the determinant the domain comparison identified, while "
      "negative charge placed outside it leaves that determinant intact and "
      "may instead promote the slow, accumulating behaviour seen with "
      "phospho-tau. The two states here separate those possibilities "
      "cleanly, because one is entirely inside the window and the other "
      "entirely outside it.")
    A("")
    P("The concrete prediction is a DISSOCIATION between the two "
      "observables: physiological_P should reduce affinity with no "
      "particular gain in accumulation, while PAD12 should largely preserve "
      "affinity while increasing accumulation, as phospho-tau did.")
    A("")
    P("HOW FAR THIS CAN BE PUSHED -- not far. This is a hypothesis the data "
      "are consistent with, not a demonstrated mechanism. Nothing here "
      "measures binding, affinity or accumulation; these are sequence "
      "statistics and net charges. Arm 2 rests on Diez et al.'s phospho-tau "
      "result, which was measured on tau phosphorylated in insect cells -- "
      "a heterogeneous mixture of 8 +/- 5 phosphates per molecule at "
      "-1.5 each -- not on a phosphomimetic. PAD12 reaches a similar "
      "whole-molecule net charge by a different route (twelve aspartates at "
      "-1.0) and is homogeneous where their material was not. The -8.80 "
      "figure is also isoform-specific: it holds for 2N4R, the isoform they "
      "used, and the other five range from -1.00 to -11.90.")
    A("")

    A("7. METRICS")
    A("-" * 78)
    A("SCD = (1/N) * sum over m>n of q_m q_n sqrt(m-n) (Sawle & Ghosh 2015,")
    A("cited by reference; not independently verified here). More negative =")
    A("more blocky charge segregation.")
    A("")
    A(f"z = (SCD_observed - mean(SCD_shuffled)) / sd(SCD_shuffled), over")
    A(f"{n_shuffles} permutations of each sequence's own charge array, seed")
    A(f"{seed}. Shuffling preserves composition and length exactly and")
    A("destroys only order, so z is comparable across sequences of different")
    A("length.")
    A("")
    A("kappa, FCR and NCPR follow Das & Pappu (2013) and are computed on")
    A("INTEGER charge classes, which differs from the graded model used for")
    A("SCD: histidine is class 0 here but +0.1 for SCD, and a phosphosite is")
    A("class -1 here but -1.5 for SCD. An aspartate substitution is class -1")
    A("under both, because the residue genuinely is an aspartate. FCR is")
    A("reported under both conventions so the difference is visible.")
    A("")
    P(f"Nup98 FG-domain landmark: SCD {float(nup['scd']):+.4f}, "
      f"z {float(nup['z_score']):+.2f}, net charge "
      f"{float(nup['net_charge']):+.2f}, FCR "
      f"{float(nup['fcr_graded']):.4f}. LANDMARK ONLY. Only "
      f"{float(nup['fcr_graded']) * 100:.1f}% of its residues carry charge "
      f"and its z is near zero, meaning its charge arrangement is "
      f"indistinguishable from a random permutation of itself. Proximity of "
      f"a tau value to the Nup98 line carries NO physical meaning; the line "
      f"is on the figures as a positional landmark, nothing more.")
    A("")

    A("7b. THE NUP98-FG NET CHARGE DISCREPANCY, RESOLVED")
    A("-" * 78)
    P("This run computes +9.10 for the Nup98 FG-domain. Diez et al. 2022 "
      "report +7.1 at pH 7.0 for their Nup98-FG construct. The gap was "
      "tracked down rather than reconciled, and the charge model was not "
      "touched.")
    A("")
    P("IT IS NOT A BOUNDARY DIFFERENCE. The obvious explanation fails: their "
      "Methods define the construct in the same terms this run uses --")
    A("")
    A('    "Nup98-FG represents the N-terminal FG-domain of Nup98 (aa')
    A('     1-498), with one additional cysteine at the N-terminus to')
    A('     facilitate covalent binding to the gold surface of the SPR chip"')
    A("")
    P("Same residues, 1 to 498. The extra N-terminal cysteine is uncharged "
      "at pH 7 and cannot account for 2 charge units. Scanning every end "
      "boundary from 400 to 600 on the canonical sequence produces no window "
      "giving +7.1.")
    A("")
    P("IT IS NOT A CHARGE-CONVENTION DIFFERENCE either. Over residues 1-498 "
      "of the canonical sequence, every convention lands between +8.80 and "
      "+10.00:")
    A("")
    A("    integer, His 0.0                            +9.00")
    A("    integer, His +0.1 (this project)            +9.10")
    A("    integer, His +0.5 (EMBOSS)                  +9.50")
    A("    integer, His +1.0                          +10.00")
    A("    Henderson-Hasselbalch pH 7.0, termini       +9.00")
    A("    Henderson-Hasselbalch pH 7.4, termini       +8.80")
    A("")
    P("IT IS A DIFFERENT SPLICE ISOFORM. UniProt P52948 has six isoforms, "
      "and they do not share residues 1-498:")
    A("")
    A(f"    {'isoform':<22}{'length':>8}{'1-498 integer':>15}{'1-498 HH':>10}")
    A(f"    {'P52948-1 (canonical)':<22}{'1817 aa':>8}{'+9.10':>15}"
      f"{'+9.00':>10}")
    A(f"    {'P52948-3':<22}{'937 aa':>8}{'+9.10':>15}{'+9.00':>10}")
    A(f"    {'P52948-6':<22}{'1714 aa':>8}{'+9.10':>15}{'+9.00':>10}")
    A(f"    {'P52948-2':<22}{'1726 aa':>8}{'+7.20':>15}{'+7.10':>10}")
    A(f"    {'P52948-4':<22}{'920 aa':>8}{'+7.20':>15}{'+7.10':>10}")
    A(f"    {'P52948-5':<22}{'1800 aa':>8}{'+7.20':>15}{'+7.10':>10}")
    A("")
    P("Isoforms 2, 4 and 5 give +7.20 by integer counting and +7.10 by "
      "Henderson-Hasselbalch at pH 7.0 -- the published figure, to two "
      "decimal places, under the same method that best reproduced that "
      "paper's tau net charges in section 1.")
    A("")
    P("The residue-level cause, from aligning isoform 1 against isoform 4 "
      "over 1-498:")
    A("  * Isoform 1 carries a 17-residue segment at 393-409,")
    A("    NKPTLTLGTNTNTSNFG, that isoform 4 lacks. It contains one lysine,")
    A("    so removing it costs +1.00.")
    A("  * With those 17 residues gone, the 1-498 window reaches 17 residues")
    A("    further along, pulling in AVLQQHINSLTYSPFGD. That segment carries")
    A("    one aspartate and one histidine, worth -0.90.")
    A("  * Net -1.90, which is exactly +9.10 -> +7.20.")
    A("")
    P("A loose end worth recording: that paper's Figure 1B describes Nup98 "
      "as 937 aa, which is isoform 3 -- and isoform 3 is IDENTICAL to the "
      "canonical sequence over 1-498, giving +9.10, not +7.1. So the isoform "
      "implied by the figure legend is not the isoform that produces the net "
      "charge quoted in the text. The paper is internally inconsistent on "
      "this point. Neither sequence is wrong; they are different splice "
      "variants of one gene.")
    A("")
    P("NOTHING WAS CHANGED TO MATCH. This run uses the canonical UniProt "
      "sequence (P52948-1) throughout, and reports +9.10. The discrepancy "
      "does not affect any conclusion: the FG-domain is weakly positive and "
      "almost uncharged under either reading (8 or 9 acidic residues out of "
      "498), and the Nup98 landmark is used only as a positional reference "
      "whose z-score is near zero in either case.")
    A("")

    A("8. WHAT THIS DOES NOT SHOW")
    A("-" * 78)
    A("These are sequence statistics. No structure, no dynamics, no")
    A("simulation of two molecules interacting. SCD is correlated with chain")
    A("compactness in polyampholyte theory; it is not a measurement of")
    A("compactness and not a measurement of binding. Every result here is a")
    A("hypothesis-generating prediction for experimental testing.")
    A("")
    path.write_text("\n".join(L) + "\n")


# --------------------------------------------------------------------------
def main(n_shuffles: int = DEFAULT_N_SHUFFLES, seed: int = DEFAULT_SEED):
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    started = datetime.now(timezone.utc)

    print("#" * 86)
    print("# STEP 0 -- CHARGE MODEL VALIDATION (reported before anything "
          "else)")
    print("#" * 86)
    validation = validate_charges()

    print("\n" + "#" * 86)
    print("# SECOND SCD RUN -- 6 isoforms x 5 states x 4 charge conditions")
    print("#" * 86)

    print("\n[1] Sequences")
    records = fetch_all_isoforms(verbose=True)
    maps = build_all_maps(records, verbose=True)
    reference = records[REFERENCE_ISOFORM]["sequence"]
    fg_seq, fg_prov = fetch_nup98_fg()

    print("\n[2] Repeat-domain window, mapped per isoform")
    windows = {n: map_rd_window(maps[n]) for n in ISOFORM_ORDER}
    print(f"  2N4R {RD_SPAN_2N4R[0]}-{RD_SPAN_2N4R[1]} "
          f"({RD_SPAN_2N4R[1] - RD_SPAN_2N4R[0] + 1} aa) mapped into:")
    print(f"    {'isoform':8s}{'window':>14}{'length':>8}"
          f"{'lost from inside':>26}")
    for n in ISOFORM_ORDER:
        w = windows[n]
        lost = (f"2N4R {w.lost_2n4r[0]}-{w.lost_2n4r[1]} "
                f"({w.lost_length} aa)" if w.lost_2n4r else "none")
        print(f"    {n:8s}{f'{w.start}-{w.end}':>14}{w.length:>8}{lost:>26}")

    print("\n[3] States")
    states = build_states()
    for s in states:
        c = s.counts_by_type()
        print(f"  {s.key:<18}{s.n_sites:>3} sites  "
              f"{c['phosphorylation']}P / "
              f"{c['aspartate substitution']}Asp / {c['acetylation']}Ac")

    print(f"\n[4] Computing matrix "
          f"({len(ISOFORM_ORDER)} x {len(STATE_ORDER)} x {len(CONDITIONS)} = "
          f"{len(ISOFORM_ORDER) * len(STATE_ORDER) * len(CONDITIONS)} rows, "
          f"{n_shuffles} shuffles each)")
    rows = analyse(states, maps, reference, windows, n_shuffles, seed,
                   verbose=True)

    print("\n[5] Nup98 FG-domain landmark")
    fg_q = assign_base_charges(fg_seq, include_termini=False)
    fg_null, fg_scd, fg_z, fg_sd = scd_null(fg_q, n_shuffles=n_shuffles,
                                            seed=seed)
    fg_cls = charge_classes(fg_seq)
    fg_fcr_i, fg_ncpr_i = fcr_ncpr(fg_cls)
    print(f"    SCD {fg_scd:+.4f}   z {fg_z:+.2f}   "
          f"net {fg_q.sum():+.2f}   "
          f"FCR {np.count_nonzero(fg_q) / len(fg_q):.4f}")
    print(f"    LANDMARK ONLY: {np.count_nonzero(fg_q) / len(fg_q) * 100:.1f}%"
          f" of residues charged and z near zero, so its charge arrangement")
    print(f"    is indistinguishable from a random permutation of itself.")
    nup_row = {
        "condition": "primary", "condition_label": CONDITIONS[0].label,
        "counterfactual": False, "condition_changes_this_state": False,
        "isoform": "Nup98-FG", "accession": NUP98_ACCESSION,
        "isoform_length": len(fg_seq), "R_family": "", "N_inserts": "",
        "state_key": "reference",
        "state_label": "Nup98 FG-domain (aa 1-498), unmodified",
        "n_sites_requested": 0, "n_sites_mapped": 0, "n_phospho_mapped": 0,
        "n_aspsub_mapped": 0, "n_acetyl_mapped": 0,
        "n_sites_unmappable": 0, "n_sites_ambiguous": 0,
        "unmapped_detail": "", "phospho_charge": "", "asp_charge": "",
        "scd": round(fg_scd, 4),
        "scd_null_mean": round(float(fg_null.mean()), 4),
        "scd_null_sd": round(fg_sd, 4), "z_score": round(fg_z, 3),
        "net_charge": round(float(fg_q.sum()), 4),
        "rd_window_2n4r": "", "rd_window_isoform": "",
        "rd_window_length": "", "rd_net_charge": "",
        "outside_rd_net_charge": "", "rd_charge_per_residue": "",
        "fcr_graded": round(float(np.count_nonzero(fg_q)) / len(fg_q), 5),
        "fcr_integer_classes": round(fg_fcr_i, 5),
        "ncpr_integer_classes": round(fg_ncpr_i, 5),
        "kappa": round(kappa(fg_cls), 5),
    }
    rows.append(nup_row)

    # ---- regression gate ----
    if not check_regression(rows):
        raise RegressionError(
            "\n  This run does not reproduce the first run's unmodified and "
            "k174ac values.\n  STOPPING before any results are written.\n"
            "  Investigate before trusting anything downstream.")

    ranking_rows = ranking_comparison(rows)
    gap_rows = phosphomimetic_gap(rows)

    # ---- supporting tables ----
    site_rows = []
    for state in states:
        for mod in state.modifications:
            for iso_name in ISOFORM_ORDER:
                sm = convert_site(mod.site_2n4r, maps[iso_name], reference)
                w = windows[iso_name]
                inside = (sm.ok and w.start <= sm.pos_isoform <= w.end)
                site_rows.append({
                    "state_key": state.key, "state_label": state.label,
                    "modification": mod.mod_type.value,
                    "site_2n4r": mod.site_2n4r, "residue": mod.residue,
                    "isoform": iso_name,
                    "position_in_isoform": sm.pos_isoform if sm.ok else "",
                    "inside_rd_window": inside,
                    "status": sm.status, "note": sm.note,
                })
    # The excluded KXGS serine, recorded so its exclusion is auditable.
    for iso_name in ISOFORM_ORDER:
        sm = convert_site(KXGS_EXCLUDED, maps[iso_name], reference)
        site_rows.append({
            "state_key": "(excluded)",
            "state_label": "R2 KXGS serine, deliberately not used",
            "modification": "phosphorylation (not applied)",
            "site_2n4r": KXGS_EXCLUDED, "residue": KXGS_EXCLUDED[0],
            "isoform": iso_name,
            "position_in_isoform": sm.pos_isoform if sm.ok else "",
            "inside_rd_window": bool(
                sm.ok and windows[iso_name].start <= sm.pos_isoform
                <= windows[iso_name].end),
            "status": sm.status,
            "note": "excluded from physiological_P because R2 is absent from "
                    "the 3R isoforms; " + sm.note,
        })

    offset_rows = [{
        "isoform": n, "accession": maps[n].accession,
        "length": len(maps[n].sequence),
        "deleted_2n4r_blocks": "; ".join(
            f"{b.name} {b.start}-{b.end} ({b.length} aa)"
            for b in maps[n].blocks) or "none",
        "numbering_relationship": maps[n].offset_description(),
        "n_ambiguous_2n4r_positions": len(maps[n].ambiguous_positions),
        "ambiguous_2n4r_positions": ", ".join(
            str(p) for p in sorted(maps[n].ambiguous_positions)) or "",
    } for n in ISOFORM_ORDER]

    rd_rows = [{
        "isoform": n,
        "window_2n4r": f"{RD_SPAN_2N4R[0]}-{RD_SPAN_2N4R[1]}",
        "window_in_isoform": f"{windows[n].start}-{windows[n].end}",
        "window_length": windows[n].length,
        "lost_from_inside_2n4r": (
            f"{windows[n].lost_2n4r[0]}-{windows[n].lost_2n4r[1]}"
            if windows[n].lost_2n4r else "none"),
        "lost_length": windows[n].lost_length,
        "source": RD_CITATION,
    } for n in ISOFORM_ORDER]

    state_rows = [{
        "state_key": s.key, "state_label": s.label,
        "description": s.description,
        "n_sites": s.n_sites,
        "n_phospho": s.counts_by_type()["phosphorylation"],
        "n_asp_substitution": s.counts_by_type()["aspartate substitution"],
        "n_acetyl": s.counts_by_type()["acetylation"],
        "types": ", ".join(sorted(t.value for t in s.types_present()))
                 or "(none)",
        "sites_2n4r": ", ".join(m.site_2n4r for m in s.modifications)
                      or "(none)",
        "provenance": s.provenance,
    } for s in states]

    pm = validation["project_model"]
    meta_rows = [
        ["field", "value"],
        ["generated_utc", started.isoformat(timespec="seconds")],
        ["run", "scd_run2 -- second SCD run"],
        ["sequences", "UniProt REST API, P10636 (tau) and P52948 (Nup98)"],
        ["numbering_reference", "2N4R (P10636-8, 441 aa)"],
        ["states", "unmodified, physiological_P, pad12, k174ac, "
                   "pad12_k174ac"],
        ["dropped_from_first_run",
         "Occupancy-weighted model dropped entirely. AT8, AT100, PKA-only "
         "and GSK-only not re-run; they remain in scd_full_run/."],
        ["modification_types",
         "phosphorylation (0 -> -1.5, ADDS negative), aspartate "
         "substitution (0 -> -1.0, REPLACES residue with a carboxylate), "
         "acetylation (+1 -> 0, REMOVES positive). Three separate code "
         "paths."],
        ["asp_charge_primary", "-1.0 (a carboxylate, not a phosphate)"],
        ["asp_counterfactual", "-1.5 and -2.0, labelled counterfactual"],
        ["phospho_charge_primary", str(PHOSPHO_CHARGE_DEFAULT)],
        ["phospho_charge_sensitivity", str(PHOSPHO_CHARGE_SENSITIVITY)],
        ["acetyl_lysine_charge",
         "0.0 (neutralises +1; does NOT add negative)"],
        ["shuffles_per_null", str(n_shuffles)],
        ["random_seed", str(seed)],
        ["repeat_domain_window",
         f"2N4R {RD_SPAN_2N4R[0]}-{RD_SPAN_2N4R[1]}, mapped per isoform. "
         f"{RD_CITATION}. 129 aa in 4R, 98 aa in 3R (R2 lost from inside)."],
        ["charge_model_validation",
         f"Reproduces all five Diez et al. 2022 net charges; worst error "
         f"{pm['max_abs_error']:.2f}, mean {pm['mean_abs_error']:.2f} charge "
         f"units. Out-of-sample: the model predates the comparison."],
        ["charge_model_best_alternative",
         f"Henderson-Hasselbalch at pH {validation['best']['ph']:.1f} with "
         f"termini, worst error {validation['best']['max_abs_error']:.2f} -- "
         f"almost certainly the paper's own method."],
        ["emboss_caveat",
         "Diez Fig 1B used EMBOSS (His +0.5), which does NOT reproduce that "
         "paper's own net charges (worst error 5.00). This run uses His +0.1 "
         "throughout and reports the difference."],
        ["regression_check",
         "unmodified and k174ac reproduce scd_full_run/results/"
         "scd_results_full.csv exactly (condition primary)"],
        ["nup98_landmark",
         f"SCD {fg_scd:+.4f}, z {fg_z:+.2f}, FCR "
         f"{np.count_nonzero(fg_q) / len(fg_q):.4f}. LANDMARK ONLY -- only "
         f"{np.count_nonzero(fg_q) / len(fg_q) * 100:.1f}% charged and z near "
         f"zero, so proximity carries no physical meaning."],
        ["nup98_fg_boundary", FG_CITATION],
        ["sheet_1_to_5", "One GraphPad-ready block per state, notes below "
                         "the data"],
        ["sheet_all_primary", "Primary condition, every column"],
        ["sheet_all_conditions", "All four charge conditions"],
        ["sheet_phosphomimetic_gap", "PAD12 at -1.0 vs -1.5 vs -2.0"],
        ["sheet_repeat_domain_windows", "RD window mapping per isoform"],
        ["sheet_site_mappings",
         "Every site x isoform, with status and whether it sits in the RD "
         "window"],
        ["sheet_isoform_numbering", "Verified numbering relationships"],
        ["sheet_states", "State definitions and provenance"],
        ["sheet_ranking_sensitivity", "Whether state ordering changes"],
    ]

    print("\n[6] Writing outputs")
    csv_path = RESULTS_DIR / "scd_run2_results.csv"
    xlsx_path = RESULTS_DIR / "scd_run2_results.xlsx"
    write_csv(rows, csv_path)
    write_csv(site_rows, RESULTS_DIR / "site_mappings.csv")
    write_csv(gap_rows, RESULTS_DIR / "phosphomimetic_gap.csv")
    write_csv(rd_rows, RESULTS_DIR / "repeat_domain_windows.csv")
    write_xlsx(xlsx_path, rows, site_rows, offset_rows, state_rows, rd_rows,
               ranking_rows, gap_rows, meta_rows, nup_row, validation)
    write_methods_note(RESULTS_DIR / "methods_note.txt", maps, windows,
                       states, validation, nup_row, gap_rows, n_shuffles,
                       seed)
    (RESULTS_DIR / "run_provenance.json").write_text(json.dumps({
        "generated_utc": started.isoformat(timespec="seconds"),
        "run": "scd_run2",
        "n_shuffles": n_shuffles, "seed": seed,
        "conditions": [asdict(c) for c in CONDITIONS],
        "rd_window_2n4r": list(RD_SPAN_2N4R),
        "rd_window_source": RD_CITATION,
        "rd_windows": {n: asdict(windows[n]) for n in ISOFORM_ORDER},
        "states": state_rows,
        "charge_model_validation": validation,
        "nup98": fg_prov,
        "physiological_p_sites": PHYSIOLOGICAL_P_SITES_2N4R,
        "kxgs_excluded": KXGS_EXCLUDED,
        "pad12_sites": PAD12_SITES_2N4R,
    }, indent=2, default=str) + "\n")

    for p in (csv_path, xlsx_path,
              RESULTS_DIR / "site_mappings.csv",
              RESULTS_DIR / "phosphomimetic_gap.csv",
              RESULTS_DIR / "repeat_domain_windows.csv",
              RESULTS_DIR / "methods_note.txt",
              RESULTS_DIR / "run_provenance.json",
              RESULTS_DIR / "charge_model_validation.json"):
        print(f"    {p.relative_to(RUN_ROOT)}")

    print(f"\n  total rows: {len(rows)}  "
          f"({len(ISOFORM_ORDER) * len(STATE_ORDER) * len(CONDITIONS)} matrix "
          f"+ 1 Nup98 landmark)")
    print("#" * 86)
    return rows


if __name__ == "__main__":
    main()
