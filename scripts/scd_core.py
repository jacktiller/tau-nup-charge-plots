"""
scd_core.py -- Sequence Charge Decoration and its shuffled-charge null model.

DEFINITION
----------
    SCD = (1/N) * sum over all residue pairs m > n of  q_m * q_n * sqrt(m - n)

where N is the sequence length and q is the per-residue charge array
(Sawle & Ghosh, J Chem Phys 143:085101, 2015).

Reading the formula:
  * q_m * q_n is positive when two residues carry the SAME sign of charge and
    negative when they carry OPPOSITE signs.
  * sqrt(m - n) weights each pair by its separation along the chain, so
    distant pairs count for more than neighbours.
  * Summing over every pair and dividing by N gives one number per sequence.

SIGN CONVENTION -- easy to state backwards, so stated explicitly
----------------------------------------------------------------
  * BLOCKY polyampholyte (...EEEEE...KKKKK...): opposite charges sit far
    apart. Those distant pairs have negative q_m*q_n and carry the largest
    sqrt(m-n) weight, so they dominate. SCD is strongly NEGATIVE.
  * WELL-MIXED sequence (+-+-+-): like and unlike pairs occur at all
    separations and largely cancel. SCD sits near ZERO.
  * POLYELECTROLYTE (mostly one sign): like-charge pairs dominate at long
    range, so every term is positive. SCD is POSITIVE.

So the axis runs: positive (one-sign, self-repelling) -> ~0 (well-mixed) ->
increasingly negative (blocky, self-attracting). In polyampholyte theory, more
negative SCD corresponds to stronger intrachain electrostatic attraction and a
more compact ensemble. Magnitude, not just sign, carries the signal.

THE SHUFFLED-CHARGE NULL
------------------------
SCD is not length-normalised in a way that makes different proteins directly
comparable: the sqrt(m-n) term keeps growing with chain length, so a longer
chain tends to reach larger |SCD| partly for being longer. Comparing tau
isoforms of 352-441 residues, and comparing any of them with a 498-residue
Nup98 construct, therefore confounds "more patterned" with "longer".

Shuffling a charge array preserves its composition EXACTLY (the same multiset
of charge values) and preserves length, while destroying sequence order. Each
sequence is scored against its OWN null:

    z = (SCD_observed - mean(SCD_shuffled)) / sd(SCD_shuffled)

z answers "how unusually patterned is this sequence, given its own composition
and length?", which IS comparable across isoforms and across proteins.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

DEFAULT_N_SHUFFLES = 2000
DEFAULT_SEED = 0


# --------------------------------------------------------------------------
# Reference implementation -- slow, obvious, used to prove the fast one
# --------------------------------------------------------------------------
def scd_naive(charges) -> float:
    """Direct transcription of the formula as an explicit double loop.

    O(N^2) and deliberately unclever. Its only job is to be so plainly the
    formula that it can serve as ground truth for the vectorised version.
    """
    q = np.asarray(charges, dtype=float)
    n_res = len(q)
    total = 0.0
    # m and n are 0-based indices here; the separation (m - n) is identical
    # whether positions are counted from 0 or 1, so no offset is needed.
    for m in range(1, n_res):
        for n in range(m):
            total += q[m] * q[n] * np.sqrt(m - n)
    return total / n_res


# --------------------------------------------------------------------------
# Vectorised implementation
# --------------------------------------------------------------------------
@lru_cache(maxsize=16)
def separation_matrix(n_res: int) -> np.ndarray:
    """Lower-triangular W with W[m, n] = sqrt(m - n) for m > n, else 0.

    Building this once turns SCD into a quadratic form:

        sum over m>n of q_m q_n sqrt(m-n)  ==  q @ W @ q

    because W is zero everywhere except the strictly lower triangle, so the
    quadratic form picks out exactly the m > n pairs, each exactly once.

    Cached by length: the matrix depends only on N, and the full analysis
    scores many charge arrays of the same length. The returned array is marked
    read-only so a caller cannot corrupt the shared cache entry.
    """
    idx = np.arange(n_res)
    sep = idx[:, None] - idx[None, :]
    w = np.tril(np.sqrt(np.abs(sep)), k=-1)
    w.flags.writeable = False
    return w


def scd(charges, weights: np.ndarray | None = None) -> float:
    """SCD for a 1-D array of per-residue charges.

    `weights` is an optional precomputed separation_matrix, supplied when
    scoring many sequences of the same length (e.g. shuffles) to avoid
    rebuilding it each time.
    """
    q = np.asarray(charges, dtype=float)
    n_res = len(q)
    w = separation_matrix(n_res) if weights is None else weights
    return float(q @ w @ q) / n_res


def scd_null(charges, n_shuffles: int = DEFAULT_N_SHUFFLES,
             seed: int = DEFAULT_SEED) -> tuple[np.ndarray, float, float, float]:
    """Score a charge array against permutations of itself.

    Returns (null_values, observed_scd, z_score, null_sd).

    The permutations are generated from a seeded Generator, so results are
    bit-reproducible for a given (charges, n_shuffles, seed).
    """
    q = np.asarray(charges, dtype=float)
    n_res = len(q)
    w = separation_matrix(n_res)

    rng = np.random.default_rng(seed)
    shuffled = np.array([rng.permutation(q) for _ in range(n_shuffles)])

    # Batched quadratic form: for each row r, (r @ W) . r
    null = np.einsum("ij,ij->i", shuffled @ w, shuffled) / n_res

    observed = scd(q, weights=w)
    sd = float(null.std(ddof=1))
    # A degenerate null (all shuffles identical) arises only for a uniform
    # charge array, e.g. an all-zero sequence. z is undefined there.
    z = float((observed - null.mean()) / sd) if sd > 0 else float("nan")
    return null, observed, z, sd


# --------------------------------------------------------------------------
# Self-test
# --------------------------------------------------------------------------
def verify(verbose: bool = True) -> bool:
    """Prove the vectorised SCD equals the naive double loop, and that the
    sign convention behaves as documented."""
    rng = np.random.default_rng(42)
    cases = {
        "alternating +/-":     np.array([1.0, -1.0] * 12),
        "blocky ++++----":     np.array([1.0] * 12 + [-1.0] * 12),
        "all positive":        np.ones(20),
        "random mixed":        rng.choice([-1.0, 0.0, 1.0, 0.1], size=40),
        "with phospho -1.5":   rng.choice([-1.0, 0.0, 1.0, -1.5], size=35),
        "with acetyl (K->0)":  rng.choice([-1.0, 0.0, 1.0], size=30),
        "all neutral":         np.zeros(15),
    }
    ok = True
    if verbose:
        print(f"  {'test case':<22} {'naive':>13} {'vectorised':>13}   match")
    for name, q in cases.items():
        a, b = scd_naive(q), scd(q)
        match = bool(np.isclose(a, b, rtol=1e-12, atol=1e-12))
        ok &= match
        if verbose:
            print(f"  {name:<22} {a:>13.6f} {b:>13.6f}   "
                  f"{'OK' if match else '*** MISMATCH ***'}")

    # Sign convention: identical composition, different order.
    blocky = np.array([1.0] * 15 + [-1.0] * 15)
    alternating = np.array([1.0, -1.0] * 15)
    scrambled = np.random.default_rng(7).permutation(blocky)
    s_blocky, s_scram, s_alt = scd(blocky), scd(scrambled), scd(alternating)
    ordering_ok = s_blocky < s_scram < s_alt < 0 < scd(np.ones(20))
    ok &= ordering_ok
    if verbose:
        print(f"\n  sign convention (identical composition, zero net charge):")
        print(f"    blocky ++++----   {s_blocky:+9.4f}  (most negative)")
        print(f"    scrambled         {s_scram:+9.4f}")
        print(f"    alternating +-+-  {s_alt:+9.4f}  (closest to zero)")
        print(f"    all-positive      {scd(np.ones(20)):+9.4f}  (positive)")
        print(f"    ordering as documented: {ordering_ok}")
    return bool(ok)


if __name__ == "__main__":
    print("=" * 78)
    print("SCD implementation verification")
    print("=" * 78)
    passed = verify()
    print(f"\nall checks passed: {passed}")
    print("=" * 78)
