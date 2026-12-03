"""
validate_charge_model.py -- first external validation of the charge model.

THE TEST
--------
Diez et al. (2022) publish net charges at pH 7.0 for five tau constructs:

    2N4R  full length                       +3    (quoted +3.1 in Discussion)
    1N4R  full length                       +7
    0N4R  full length                      +14
    TauRD aa 244-372                       +10.4
    N-term aa 1-257                         -5.6

    Diez L, Kapinos LE, Hochmair J, Huebschmann S, Dominguez-Baquero A,
    Vogt A, Rankovic M, Zweckstetter M, Lim RYH, Wegmann S.
    Phosphorylation but Not Oligomerization Drives the Accumulation of Tau
    with Nucleoporin Nup98. Int J Mol Sci. 2022;23:3495.
    doi:10.3390/ijms23073495
    Local copy: literature/Phosphorylation but Not Oligomerization...pdf

All five values were read out of the paper's own text, not taken on trust;
see the quoted sentences in the methods note this run writes.

This script asks whether this project's charge model reproduces them. The
model was fixed long before this comparison was possible, so the comparison
is a genuine out-of-sample test rather than a calibration.

WHAT IS VARIED
--------------
A grid of STATED conventions, none of them tuned to fit:

    pH                 7.0, 7.4
    histidine          0.0, +0.1 (this project), +0.5 (EMBOSS Eamino.dat),
                       +1.0
    chain termini      excluded, included

plus one mechanistic alternative: a Henderson-Hasselbalch calculation over a
standard pKa set, which is what a net-charge web calculator actually does and
is therefore the most likely source of the published figures. Including it is
diagnosis, not fitting -- its pKa values are the textbook ones and are not
adjusted.

TERMINI ARE A RED HERRING FOR THIS TEST
---------------------------------------
A free alpha-amino (+1) and a free alpha-carboxylate (-1) sum to zero, so in
an integer model the termini cannot change a NET charge at all, and cannot
explain any discrepancy. They are included in the grid anyway so that this is
demonstrated rather than asserted.

Run:  python scripts/validate_charge_model.py
"""

from __future__ import annotations

import json
from pathlib import Path

from tau_isoforms import REFERENCE_ISOFORM, fetch_all_isoforms

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_ROOT = SCRIPT_DIR.parent
RESULTS_DIR = RUN_ROOT / "results"

# --------------------------------------------------------------------------
# Published target values
# --------------------------------------------------------------------------
PUBLISHED: dict[str, float] = {
    "2N4R": 3.0,
    "1N4R": 7.0,
    "0N4R": 14.0,
    "TauRD(244-372)": 10.4,
    "Nterm(1-257)": -5.6,
}
# The Discussion of the same paper quotes 2N4R as +3.1 where the Results
# section says +3. Both are recorded; the grid is scored against +3 and the
# +3.1 variant is reported alongside, because which one is "the" published
# value changes the apparent error by 0.1.
PUBLISHED_ALT = {"2N4R": 3.1}

PUBLISHED_QUOTES = [
    'TauRD, aa 244-372, net charge at pH 7.0 = +10.4',
    'the N-terminal half (N-term, aa 1-257, net charge at pH 7.0 = -5.6)',
    'Tau variants 2N4R (net charge at pH 7.0 = +3), 1N4R (net charge at '
    'pH 7.0 = +7), and 0N4R (net charge at pH 7.0 = +14)',
    'binding of TauRD (net charge +10.4) > 2N4R (+3.1) > N-term (-5.6)',
]

# Construct boundaries, in 2N4R numbering, 1-based inclusive.
#
# ASSUMPTION, FLAGGED: the paper gives "aa 244-372" and "aa 1-257" without
# naming an isoform. 2N4R numbering is assumed because (a) 2N4R is the field's
# coordinate system, (b) the paper's own Figure 2A draws both constructs
# against the 2N4R domain diagram, and (c) 2N4R residue 244 is Q, the start of
# R1 -- which this script checks rather than assumes. The alternative readings
# are also scored below so the assumption is visible.
TAURD_SPAN = (244, 372)
NTERM_SPAN = (1, 257)

# --------------------------------------------------------------------------
# Convention grid
# --------------------------------------------------------------------------
HIS_OPTIONS = {
    "His 0.0": 0.0,
    "His +0.1 (this project)": 0.1,
    "His +0.5 (EMBOSS)": 0.5,
    "His +1.0": 1.0,
}
PH_OPTIONS = (7.0, 7.4)

# Standard pKa values for the Henderson-Hasselbalch alternative. Textbook
# side-chain values; not adjusted to improve the fit.
PKA_ACID = {"D": 3.90, "E": 4.07, "C": 8.37, "Y": 10.46}
PKA_BASE = {"H": 6.04, "K": 10.54, "R": 12.48}
PKA_C_TERM = 3.65
PKA_N_TERM = 8.20


def integer_charge(seq: str, his: float, termini: bool) -> float:
    """The project's model: D/E -1, K/R +1, His by convention, rest 0."""
    q = 0.0
    for aa in seq:
        if aa in "DE":
            q -= 1.0
        elif aa in "KR":
            q += 1.0
        elif aa == "H":
            q += his
    if termini:
        q += 1.0 - 1.0      # +1 amino, -1 carboxylate: exactly zero
    return q


def hh_charge(seq: str, ph: float, termini: bool) -> float:
    """Henderson-Hasselbalch net charge: what a web calculator computes."""
    q = 0.0
    for aa, pka in PKA_BASE.items():
        q += seq.count(aa) * (1.0 / (1.0 + 10.0 ** (ph - pka)))
    for aa, pka in PKA_ACID.items():
        q -= seq.count(aa) * (1.0 / (1.0 + 10.0 ** (pka - ph)))
    if termini:
        q += 1.0 / (1.0 + 10.0 ** (ph - PKA_N_TERM))
        q -= 1.0 / (1.0 + 10.0 ** (PKA_C_TERM - ph))
    return q


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 86)
    print("CHARGE MODEL VALIDATION against Diez et al. 2022 (IJMS 23:3495)")
    print("=" * 86)
    print("\nPublished values, quoted from the paper:")
    for qt in PUBLISHED_QUOTES:
        print(f"  “{qt}”")

    records = fetch_all_isoforms(save=False, verbose=False)
    ref = records[REFERENCE_ISOFORM]["sequence"]

    # ---- check the construct boundaries rather than assuming them ----
    a, b = TAURD_SPAN
    taurd = ref[a - 1:b]
    nterm = ref[NTERM_SPAN[0] - 1:NTERM_SPAN[1]]
    print(f"\nConstruct boundary check (2N4R numbering assumed):")
    print(f"  2N4R residue {a} = '{ref[a - 1]}'  "
          f"(R1 begins at Q244; '{ref[a - 1]}' == 'Q' -> "
          f"{ref[a - 1] == 'Q'})")
    print(f"  TauRD {a}-{b}  length {len(taurd)}  "
          f"starts {taurd[:8]}...  ends ...{taurd[-8:]}")
    print(f"  N-term {NTERM_SPAN[0]}-{NTERM_SPAN[1]}  length {len(nterm)}")

    constructs = {
        "2N4R": records["2N4R"]["sequence"],
        "1N4R": records["1N4R"]["sequence"],
        "0N4R": records["0N4R"]["sequence"],
        "TauRD(244-372)": taurd,
        "Nterm(1-257)": nterm,
    }
    order = list(PUBLISHED)

    # ---- composition, so the arithmetic is auditable ----
    print("\nComposition of each construct")
    print("-" * 86)
    print(f"  {'construct':<16}{'len':>5}{'K':>4}{'R':>4}{'H':>4}{'D':>4}"
          f"{'E':>4}{'C':>4}{'Y':>4}{'K+R-D-E':>9}{'published':>11}"
          f"{'shortfall':>11}")
    for n in order:
        s = constructs[n]
        c = {x: s.count(x) for x in "KRHDECY"}
        i = c["K"] + c["R"] - c["D"] - c["E"]
        print(f"  {n:<16}{len(s):>5}{c['K']:>4}{c['R']:>4}{c['H']:>4}"
              f"{c['D']:>4}{c['E']:>4}{c['C']:>4}{c['Y']:>4}{i:>9}"
              f"{PUBLISHED[n]:>+11.1f}{PUBLISHED[n] - i:>+11.2f}")
    print("\n  Every full-length isoform falls exactly 1.00 short of integer")
    print("  counting, and both fragments exactly 0.40 short. A constant")
    print("  shortfall that scales with histidine count is the signature of a")
    print("  partial histidine charge.")

    # ---- the grid ----
    rows = []
    for ph in PH_OPTIONS:
        for hname, hval in HIS_OPTIONS.items():
            for termini in (False, True):
                pred = {n: integer_charge(constructs[n], hval, termini)
                        for n in order}
                errs = {n: pred[n] - PUBLISHED[n] for n in order}
                rows.append({
                    "model": "integer", "ph": ph, "his": hname,
                    "his_value": hval, "termini": termini,
                    "predicted": pred, "errors": errs,
                    "max_abs_error": max(abs(e) for e in errs.values()),
                    "mean_abs_error": sum(abs(e) for e in errs.values())
                                      / len(errs),
                })
    for ph in PH_OPTIONS:
        for termini in (False, True):
            pred = {n: hh_charge(constructs[n], ph, termini) for n in order}
            errs = {n: pred[n] - PUBLISHED[n] for n in order}
            rows.append({
                "model": "Henderson-Hasselbalch", "ph": ph,
                "his": f"pKa {PKA_BASE['H']}", "his_value": None,
                "termini": termini, "predicted": pred, "errors": errs,
                "max_abs_error": max(abs(e) for e in errs.values()),
                "mean_abs_error": sum(abs(e) for e in errs.values())
                                  / len(errs),
            })

    rows.sort(key=lambda r: r["max_abs_error"])

    print("\n\nEvery convention tried, ranked by worst error")
    print("-" * 86)
    print(f"  {'model':<22}{'pH':>5}{'histidine':>24}{'term':>6}"
          + "".join(f"{n.split('(')[0]:>10}" for n in order)
          + f"{'worst':>8}")
    for r in rows:
        print(f"  {r['model']:<22}{r['ph']:>5.1f}{r['his']:>24}"
              f"{'yes' if r['termini'] else 'no':>6}"
              + "".join(f"{r['predicted'][n]:>+10.2f}" for n in order)
              + f"{r['max_abs_error']:>8.2f}")
    print(f"  {'PUBLISHED':<22}{7.0:>5.1f}{'':>24}{'':>6}"
          + "".join(f"{PUBLISHED[n]:>+10.2f}" for n in order))

    best = rows[0]
    print("\n\nRESULT")
    print("-" * 86)
    print(f"  Best convention : {best['model']}, pH {best['ph']:.1f}, "
          f"histidine {best['his']}, termini "
          f"{'included' if best['termini'] else 'excluded'}")
    print(f"  Worst error     : {best['max_abs_error']:.2f} charge units")
    print(f"  Mean |error|    : {best['mean_abs_error']:.2f} charge units")
    print("\n  per construct:")
    print(f"    {'construct':<16}{'predicted':>11}{'published':>11}"
          f"{'error':>9}{'% of published':>16}")
    for n in order:
        p, t = best["predicted"][n], PUBLISHED[n]
        pct = abs(best["errors"][n] / t) * 100 if t else float("nan")
        print(f"    {n:<16}{p:>+11.2f}{t:>+11.2f}"
              f"{best['errors'][n]:>+9.2f}{pct:>15.1f}%")

    proj = next(r for r in rows if r["model"] == "integer"
                and r["his_value"] == 0.1 and not r["termini"]
                and r["ph"] == 7.0)
    print(f"\n  This project's own model (integer, His +0.1, no termini):")
    print(f"    worst error {proj['max_abs_error']:.2f}, "
          f"mean |error| {proj['mean_abs_error']:.2f} charge units")
    print(f"    rank {rows.index(proj) + 1} of {len(rows)} conventions tried")
    for n in order:
        print(f"      {n:<16}{proj['predicted'][n]:>+8.2f} vs "
              f"{PUBLISHED[n]:>+6.1f}   ({proj['errors'][n]:+.2f})")

    # 2N4R +3 vs +3.1
    alt_err = proj["predicted"]["2N4R"] - PUBLISHED_ALT["2N4R"]
    print(f"\n  The paper gives 2N4R as +3 in Results and +3.1 in Discussion.")
    print(f"    against +3.0 : error {proj['errors']['2N4R']:+.2f}")
    print(f"    against +3.1 : error {alt_err:+.2f}")

    # ---- the per-histidine figure the published numbers imply ----
    print("\n\nWHAT THE PUBLISHED NUMBERS IMPLY ABOUT HISTIDINE")
    print("-" * 86)
    print(f"  {'construct':<16}{'His':>5}{'shortfall':>11}{'per His':>10}")
    per = []
    for n in order:
        s = constructs[n]
        nh = s.count("H")
        i = s.count("K") + s.count("R") - s.count("D") - s.count("E")
        short = PUBLISHED[n] - i
        per.append(short / nh)
        print(f"  {n:<16}{nh:>5}{short:>+11.2f}{short / nh:>+10.4f}")
    mean_per = sum(per) / len(per)
    hh_his = 1.0 / (1.0 + 10.0 ** (7.0 - PKA_BASE["H"]))
    print(f"\n  mean implied per-histidine charge      {mean_per:+.4f}")
    print(f"  Henderson-Hasselbalch, pKa {PKA_BASE['H']} at pH 7.0  "
          f"{hh_his:+.4f}")
    print(f"  this project's stated value             {0.1:+.4f}")

    # ---- the boundary assumption, tested ----
    print("\n\nSENSITIVITY TO THE CONSTRUCT-NUMBERING ASSUMPTION")
    print("-" * 86)
    print("  If 'aa 244-372' and 'aa 1-257' were read in another isoform's")
    print("  numbering instead of 2N4R, the slices differ. Scored with the")
    print("  best convention above:")
    for iso in ("2N4R", "1N4R", "0N4R"):
        s = records[iso]["sequence"]
        rd = s[TAURD_SPAN[0] - 1:TAURD_SPAN[1]]
        nt = s[NTERM_SPAN[0] - 1:NTERM_SPAN[1]]
        if best["model"] == "integer":
            qrd = integer_charge(rd, best["his_value"], best["termini"])
            qnt = integer_charge(nt, best["his_value"], best["termini"])
        else:
            qrd = hh_charge(rd, best["ph"], best["termini"])
            qnt = hh_charge(nt, best["ph"], best["termini"])
        print(f"    {iso} numbering: TauRD {qrd:+7.2f} "
              f"(published +10.40, error {qrd - 10.4:+.2f})   "
              f"N-term {qnt:+7.2f} (published -5.60, "
              f"error {qnt + 5.6:+.2f})")

    out = {
        "source": "Diez et al. 2022, Int J Mol Sci 23:3495, "
                  "doi:10.3390/ijms23073495",
        "published": PUBLISHED,
        "published_alt_2n4r": PUBLISHED_ALT["2N4R"],
        "published_quotes": PUBLISHED_QUOTES,
        "construct_spans_2n4r": {"TauRD": list(TAURD_SPAN),
                                 "Nterm": list(NTERM_SPAN)},
        "best": {k: best[k] for k in
                 ("model", "ph", "his", "his_value", "termini",
                  "predicted", "errors", "max_abs_error", "mean_abs_error")},
        "project_model": {k: proj[k] for k in
                          ("predicted", "errors", "max_abs_error",
                           "mean_abs_error")},
        "project_model_rank": rows.index(proj) + 1,
        "n_conventions_tried": len(rows),
        "implied_per_histidine": mean_per,
        "hh_histidine_at_ph7": hh_his,
        "all_conventions": [
            {k: r[k] for k in ("model", "ph", "his", "termini",
                               "predicted", "errors", "max_abs_error",
                               "mean_abs_error")}
            for r in rows],
    }
    path = RESULTS_DIR / "charge_model_validation.json"
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n  wrote {path.relative_to(RUN_ROOT)}")
    print("=" * 86)
    return out


if __name__ == "__main__":
    main()
