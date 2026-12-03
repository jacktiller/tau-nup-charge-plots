"""
patterning_metrics.py -- kappa, FCR and NCPR, following Das & Pappu (2013).

    Das RK, Pappu RV. Conformations of intrinsically disordered proteins are
    influenced by linear sequence distributions of oppositely charged
    residues. PNAS. 2013;110(33):13392-13397.
    Local copy in literature/.

KAPPA, AS DEFINED IN THE SOURCE
-------------------------------
Quoting the definition (reconstructed from the paper's Methods):

    sigma   = (f+ - f-)^2 / (f+ + f-)              whole-sequence asymmetry
    sigma_i = (f+ - f-)_i^2 / (f+ + f-)_i          asymmetry of blob i
    delta   = SUM_i (sigma_i - sigma)^2 / N_blob   mean squared deviation
    kappa   = delta / delta_max

where the sequence is partitioned into N_blob OVERLAPPING segments of size g,
and delta_max is the maximal delta attainable for that amino-acid
composition. The paper computes kappa at g = 5 and g = 6 and reports the
average of the two. By construction 0 <= kappa <= 1: low kappa means
well-mixed charges, kappa -> 1 means oppositely charged residues segregated
into blocks.

CHARGE CLASSES -- AN IMPORTANT DIFFERENCE FROM THE SCD MODEL
------------------------------------------------------------
kappa, FCR and NCPR are defined on COUNTS of charged residues, not on charge
magnitudes: f+ and f- are the fractions of positively and negatively charged
residues. Each residue therefore has to be assigned to one of three integer
classes (+1, -1, 0). This differs from the graded charge model used for SCD
elsewhere in this project, in two specific ways:

  * Histidine. SCD assigns +0.1 (imidazole pKa ~6.0). For kappa/FCR/NCPR it
    is assigned class 0, following the convention used for the Das & Pappu
    diagram of states, under which His is treated as uncharged at pH 7.4.
    Reporting FCR on the Das & Pappu diagram with His counted as charged
    would place points incorrectly relative to their published regions.
  * Phosphosites. SCD assigns -1.5. For kappa they are assigned class -1: the
    metric counts a negatively charged residue, and magnitude has no role in
    its definition.
  * Acetyl-lysine is class 0 under both models (the +1 is abolished).

Both conventions are reported side by side where relevant so the difference
is never hidden. FCR computed under the two conventions is NOT the same
number.

DIAGRAM OF STATES (Das & Pappu Fig. 7)
--------------------------------------
Boundaries transcribed directly from the figure legend:

    Region 1     FCR < 0.25                      weak polyampholytes and
                                                 polyelectrolytes; globules
                                                 and tadpoles
    Region 2     0.25 <= FCR <= 0.35, NCPR<=0.35 boundary between 1 and 3
    Region 3     FCR > 0.35, NCPR <= 0.35        strong polyampholytes;
                                                 coils, hairpins, chimeras
    Regions 4/5  FCR > 0.35, NCPR > 0.35         strong polyelectrolytes;
                                                 swollen coils

Note: the figure legend gives the region 4/5 threshold as NCPR > 0.35 while
the running caption text states NCPR > 0.3. The legend value (0.35) is used
here and the discrepancy is recorded rather than silently resolved.

Region 1 is where kappa is reported to matter least (globule-forming
regardless of patterning); region 3 is where conformation is governed by the
combination of FCR and kappa.

Run standalone to validate against the 30 published reference sequences:
    python scripts/patterning_metrics.py
"""

from __future__ import annotations

import numpy as np

# --------------------------------------------------------------------------
# Charge classes
# --------------------------------------------------------------------------
POSITIVE = frozenset("KR")
NEGATIVE = frozenset("DE")
# Histidine deliberately absent: class 0 under this convention (see docstring).

KAPPA_BLOB_SIZES = (5, 6)

# Das & Pappu Fig. 7 region boundaries.
FCR_LOW = 0.25      # below -> region 1
FCR_HIGH = 0.35     # above -> region 3 (or 4/5 if NCPR also high)
NCPR_HIGH = 0.35    # figure legend value; caption text says 0.3
REGION_LABELS = {
    1: "R1 weak polyampholyte/polyelectrolyte (globules, tadpoles)",
    2: "R2 boundary between R1 and R3",
    3: "R3 strong polyampholyte (coils, hairpins, chimeras)",
    45: "R4/5 strong polyelectrolyte (swollen coils)",
}


def charge_classes(sequence: str,
                   overrides: dict[int, int] | None = None) -> np.ndarray:
    """Integer charge class (+1 / -1 / 0) per residue.

    `overrides` maps 1-based residue position to a class, used to apply
    post-translational modifications (phosphosite -> -1, acetyl-Lys -> 0).
    """
    cls = np.array(
        [1 if aa in POSITIVE else (-1 if aa in NEGATIVE else 0)
         for aa in sequence], dtype=int)
    if overrides:
        for pos, val in overrides.items():
            if not (1 <= pos <= len(sequence)):
                raise ValueError(f"override position {pos} out of range")
            cls[pos - 1] = val
    return cls


def fcr_ncpr(classes: np.ndarray) -> tuple[float, float]:
    """Fraction of charged residues and net charge per residue."""
    n = len(classes)
    f_pos = float(np.count_nonzero(classes > 0)) / n
    f_neg = float(np.count_nonzero(classes < 0)) / n
    return f_pos + f_neg, f_pos - f_neg


def classify_region(fcr: float, ncpr: float) -> int:
    """Das & Pappu Fig. 7 region for a given (FCR, NCPR)."""
    if fcr < FCR_LOW:
        return 1
    if fcr <= FCR_HIGH:
        return 2
    return 45 if abs(ncpr) > NCPR_HIGH else 3


def _sigma(n_pos: int, n_neg: int) -> float:
    """Charge asymmetry (f+ - f-)^2 / (f+ + f-).

    Returns 0 for an uncharged window: with no charged residues the asymmetry
    is undefined, and 0 is the value that leaves such windows contributing
    only through their deviation from the whole-sequence sigma. This is the
    standard convention and matters for tau, where many 5-6 residue windows
    contain no charges at all.
    """
    total = n_pos + n_neg
    if total == 0:
        return 0.0
    return (n_pos - n_neg) ** 2 / total


def _delta(classes: np.ndarray, g: int) -> float:
    """Mean squared deviation of per-blob asymmetry from whole-sequence sigma."""
    n = len(classes)
    if n < g:
        raise ValueError(f"sequence shorter ({n}) than blob size ({g})")
    sigma_all = _sigma(int(np.count_nonzero(classes > 0)),
                       int(np.count_nonzero(classes < 0)))
    # Overlapping windows: N_blob = n - g + 1
    pos = (classes > 0).astype(int)
    neg = (classes < 0).astype(int)
    cp = np.concatenate(([0], np.cumsum(pos)))
    cn = np.concatenate(([0], np.cumsum(neg)))
    total = 0.0
    n_blob = n - g + 1
    for i in range(n_blob):
        total += (_sigma(int(cp[i + g] - cp[i]),
                         int(cn[i + g] - cn[i])) - sigma_all) ** 2
    return total / n_blob


def _max_segregated(classes: np.ndarray) -> np.ndarray:
    """The maximally charge-segregated sequence of the same composition.

    All negatives at one end, all positives at the other, neutrals between.
    Candidate arrangements are compared explicitly rather than assumed, and
    the one giving the largest delta is used, so delta_max is a true maximum
    over the candidates considered rather than a convention.
    """
    n_pos = int(np.count_nonzero(classes > 0))
    n_neg = int(np.count_nonzero(classes < 0))
    n_neu = len(classes) - n_pos - n_neg
    neg, pos, neu = [-1] * n_neg, [1] * n_pos, [0] * n_neu
    return [
        np.array(neg + neu + pos, dtype=int),   # neutrals in the middle
        np.array(neu + neg + pos, dtype=int),   # neutrals leading
        np.array(neg + pos + neu, dtype=int),   # neutrals trailing
    ]


def kappa(classes: np.ndarray,
          blob_sizes: tuple[int, ...] = KAPPA_BLOB_SIZES) -> float:
    """kappa for a charge-class array, averaged over the given blob sizes.

    Returns NaN when the sequence has only one sign of charge (or none): the
    maximally segregated sequence is then identical to every other
    arrangement, delta_max is 0, and kappa is undefined. That is a real
    property of the metric, not a failure, so NaN is returned rather than a
    misleading 0.
    """
    n_pos = int(np.count_nonzero(classes > 0))
    n_neg = int(np.count_nonzero(classes < 0))
    if n_pos == 0 or n_neg == 0:
        return float("nan")

    candidates = _max_segregated(classes)
    vals = []
    for g in blob_sizes:
        d = _delta(classes, g)
        d_max = max(_delta(c, g) for c in candidates)
        if d_max <= 0:
            return float("nan")
        vals.append(d / d_max)
    return float(np.mean(vals))


# --------------------------------------------------------------------------
# Validation against the published reference sequences
# --------------------------------------------------------------------------
# The 30 (Glu-Lys)25 variants of Das & Pappu Fig. 1, transcribed from the
# figure together with their published kappa values (figure column 3).
SV_SEQUENCES = [
    "EKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEKEK",
    "EEEKKKEEEKKKEEEKKKEEEKKKEEEKKKEEEKKKEEEKKKEEEKKKEK",
    "KEKKKEKKEEKKEEKEKEKEKEEKKKEEKEKEKEKKKEEKEKEEKKEEEE",
    "KEKEKKEEKEKKEEEKKEKEKEKKKEEKKKEEKEEKKEEKKKEEKEEEKE",
    "KEKEEKEKKKEEEEKEKKKKEEKEKEKEKEEKKEEKKKKEEKEEKEKEKE",
    "EEEKKEKKEEKEEKKEKKEKEEEKKKEKEEKKEEEKKKEKEEEEKKKKEK",
    "EEEEKKKKEEEEKKKKEEEEKKKKEEEEKKKKEEEEKKKKEEEEKKKKEK",
    "KKKKEEEEKKKKEEEEKKKKEEEEKKKKEEEEKKKKEEEEKKKKEEEEKE",
    "EEKKEEEKEKEKEEEEEKKEKKEKKEKKKEEKEKEKKKEKKKKEKEEEKE",
    "EKKKKKKEEKKKEEEEEKKKEEEKKKEKKEEKEKEEKEKKEKKEEKEEEE",
    "EKEKKKKKEEEKKEKEEEEKEEEEKKKKKEKEEEKEEKKEEKEKKKEEKK",
    "EKKEEEEEEKEKKEEEEKEKEKKEKEEKEKKEKKKEKKEEEKEKKKKEKK",
    "KEKKKEKEKKEKKKEEEKKKEEEKEKKKEEKKEKKEKKEEEEEEEKEEKE",
    "EKKEKEEKEEEEKKKKKEEKEKKEKKKKEKKKKKEEEEEEKEEKEKEKEE",
    "KKEKKEKKKEKKEKKEEEKEKEKKEKKKKEKEKKEEEEEEEEKEEKKEEE",
    "EKEKEEKKKEEKKKKEKKEKEEKKEKEKEKKEEEEEEEEEKEKKEKKKKE",
    "EKEKKKKKKEKEKKKKEKEKKEKKEKEEEKEEKEKEKKEEKKEEEEEEEE",
    "KEEKKEEEEEEEKEEKKKKKEKKKEKKEEEKKKEEKKKEEEEEEKKKKEK",
    "EEEEEKKKKKEEEEEKKKKKEEEEEKKKKKEEEEEKKKKKEEEEEKKKKK",
    "EEKEEEEEEKEEEKEEKKEEEKEKKEKKEKEEKKEKKKKKKKKKKKKEEE",
    "EEEEEEEEEKEKKKKKEKEEKKKKKKEKKEKKKKEKKEEEEEEKEEEKKK",
    "KEEEEKEEKEEKKKKEKEEKEKKKKKKKKKKKKEKKEEEEEEEEKEKEEE",
    "EEEEEKEEEEEEEEEEEKEEKEKKKKKKEKKKKKKKEKEKKKKEKKEEKK",
    "EEEEKEEEEEKEEEEEEEEEEEEKKKEEKKKKKEKKKKKKKEKKKKKKKK",
    "EEEEEEEEEEEKEEEEKEEKEEKEKKKKKKKKKKKKKKKKKKEEKKEEKE",
    "KEEEEEEEKEEKEEEEEEEEEKEEEEKEEKKKKKKKKKKKKKKKKKKKKE",
    "KKEKKKEKKEEEEEEEEEEEEEEEEEEEEKEEKKKKKKKKKKKKKKKEKK",
    "EKKKKKKKKKKKKKKKKKKKKKEEEEEEEEEEEEEEEEEEKKEEEEEKEK",
    "KEEEEKEEEEEEEEEEEEEEEEEEEEEKKKKKKKKKKKKKKKKKKKKKKK",
    "EEEEEEEEEEEEEEEEEEEEEEEEEKKKKKKKKKKKKKKKKKKKKKKKKK",
]
SV_PUBLISHED_KAPPA = [
    0.0009, 0.0025, 0.0139, 0.0140, 0.0245, 0.0273, 0.0450, 0.0450,
    0.0624, 0.0834, 0.0841, 0.0864, 0.0951, 0.1311, 0.1354, 0.1458,
    0.1643, 0.1677, 0.1941, 0.2721, 0.2737, 0.3218, 0.3545, 0.4456,
    0.5283, 0.6101, 0.6729, 0.7666, 0.8764, 1.0000,
]


def validate(verbose: bool = True, tol: float = 0.02) -> bool:
    """Reproduce the published kappa values for the 30 reference sequences."""
    ok = True
    diffs = []
    if verbose:
        print(f"  {'seq':>5} {'len':>4} {'published':>10} {'computed':>10} "
              f"{'diff':>9}   status")
    for i, (seq, published) in enumerate(zip(SV_SEQUENCES,
                                             SV_PUBLISHED_KAPPA), start=1):
        if len(seq) != 50:
            raise AssertionError(f"sv{i} transcribed with length {len(seq)}")
        computed = kappa(charge_classes(seq))
        d = computed - published
        diffs.append(abs(d))
        good = abs(d) <= tol
        ok &= good
        if verbose:
            print(f"  sv{i:<3} {len(seq):>4} {published:>10.4f} "
                  f"{computed:>10.4f} {d:>+9.4f}   "
                  f"{'ok' if good else '*** MISMATCH ***'}")
    if verbose:
        print(f"\n  max |difference| {max(diffs):.4f}   "
              f"mean {np.mean(diffs):.4f}   tolerance {tol}")
        r = np.corrcoef(SV_PUBLISHED_KAPPA,
                        [kappa(charge_classes(s)) for s in SV_SEQUENCES])[0, 1]
        print(f"  correlation with published values r = {r:.6f}")
    return ok


if __name__ == "__main__":
    print("=" * 78)
    print("kappa implementation -- validation against Das & Pappu 2013 Fig. 1")
    print("=" * 78)
    print(f"\n30 (Glu-Lys)25 variants, n=50, f+ = f- = 0.5, FCR = 1, NCPR = 0")
    print(f"blob sizes g = {KAPPA_BLOB_SIZES}, kappa = mean of the two\n")
    passed = validate()
    print(f"\nvalidation passed: {passed}")

    print("\n" + "-" * 78)
    print("Sanity checks on the extremes")
    print("-" * 78)
    for name, seq in (("sv1  perfectly alternating", SV_SEQUENCES[0]),
                      ("sv30 fully segregated", SV_SEQUENCES[29])):
        c = charge_classes(seq)
        f, n = fcr_ncpr(c)
        print(f"  {name:<28} kappa {kappa(c):.4f}  FCR {f:.3f}  NCPR {n:+.3f}"
              f"  region {classify_region(f, n)}")
    print("=" * 78)
