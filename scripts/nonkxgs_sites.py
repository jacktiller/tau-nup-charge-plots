"""
nonkxgs_sites.py -- known tau phosphosites inside the binding domain that are
NOT KXGS motifs.

REFERENCE ONLY. Nothing here is added to any modelled state. The list exists
so the written claim stays accurate: KXGS phosphorylation is not the only
modification that reaches aa 244-372, and saying so would overstate it.

The binding domain is 2N4R aa 244-372 (the TauRD construct of Diez et al.
2022). The four KXGS serines in that window are S262, S293, S324 and S356;
everything below is a non-KXGS site in the same window.

SOURCES
-------
[MS]   Abasi LS, Elathram N, Movva M, Deep A, Corbett KD, Debelouchina GT
       (2024). Phosphorylation regulates tau's phase separation behavior and
       interactions with chromatin. Commun Biol 7:251.
       doi:10.1038/s42003-024-05920-4
       Supplementary Data 1, sheet S11c: per-residue LC-MS/MS occupancy after
       PKA-only, GSK-3beta-only, and sequential PKA->GSK treatment. Local copy
       at literature/Abasi2024_SupplementaryData1_MOESM3.xlsx. Parsed directly
       for this list; the occupancies quoted are that sheet's own mean values.

[SEED] Smith ED, Vo Q, Giasson BI, Borchelt DR, Prokop S, Chakrabarty P
       (2023). Human tauopathy strains defined by phosphorylation in R1-R2
       repeat domains of tau. Acta Neuropathol Commun 11:172.
       doi:10.1186/s40478-023-01664-0
       Glu phosphomimetic substitutions at S262/T263/S289/S305 reduced seeding
       by AD-derived tau; S305E alone abrogated AD-tau seeding but not
       PSP-tau seeding.

[MARK] Phosphorylation of tau by MARK2 at non-KXGS sites, reported alongside
       the canonical KXGS targets (PubMed 24251416). S305 and S352 are
       identified as repeat-domain sites outside the KXGS motifs.
       NOT independently verified here -- taken from the search result
       summary, not from the full text.

A caution about completeness: this is what could be sourced, not a census.
PhosphoSitePlus and similar databases list further low-evidence sites in this
window that are not included here.
"""

from __future__ import annotations

# position, residue, repeat, occupancy under sequential PKA->GSK in [MS],
# and where the evidence comes from.
NON_KXGS_SITES = [
    {"site": "T245", "position": 245, "repeat": "R1",
     "pg_occupancy_percent": 0.08, "sources": "MS",
     "note": "Detected at very low occupancy; near the N-terminal edge of "
             "the window."},
    {"site": "S258", "position": 258, "repeat": "R1",
     "pg_occupancy_percent": 3.12, "sources": "MS",
     "note": "Immediately N-terminal to the R1 KXGS serine S262."},
    {"site": "T263", "position": 263, "repeat": "R1",
     "pg_occupancy_percent": 0.78, "sources": "MS, SEED",
     "note": "One of the four R1-R2 sites whose Glu phosphomimetic reduced "
             "AD-tau seeding in [SEED]."},
    {"site": "S285", "position": 285, "repeat": "R2",
     "pg_occupancy_percent": 0.00, "sources": "MS",
     "note": "Listed in tau phosphosite compilations; not detected above "
             "zero in [MS]. Present only in 4R isoforms (R2)."},
    {"site": "S289", "position": 289, "repeat": "R2",
     "pg_occupancy_percent": 0.06, "sources": "MS, SEED",
     "note": "Glu substitution reduced AD-tau seeding in [SEED]. Present "
             "only in 4R isoforms (R2)."},
    {"site": "S305", "position": 305, "repeat": "R2",
     "pg_occupancy_percent": 9.37, "sources": "MS, SEED, MARK",
     "note": "Best-characterised non-KXGS site in the window. S305E "
             "abrogated AD-tau seeding but not PSP-tau seeding in [SEED]. "
             "Present only in 4R isoforms (R2) -- it is the last residue of "
             "the R2 cassette."},
    {"site": "Y310", "position": 310, "repeat": "R3",
     "pg_occupancy_percent": 0.02, "sources": "MS",
     "note": "A tyrosine, not a Ser/Thr; phosphotyrosine, detected at trace "
             "level."},
    {"site": "T319", "position": 319, "repeat": "R3",
     "pg_occupancy_percent": 19.10, "sources": "MS",
     "note": "High occupancy in [MS] after sequential PKA->GSK treatment."},
    {"site": "S320", "position": 320, "repeat": "R3",
     "pg_occupancy_percent": 36.89, "sources": "MS",
     "note": "The highest-occupancy non-KXGS site in the window in [MS]. No "
             "functional characterisation was found in the literature "
             "searched."},
    {"site": "S352", "position": 352, "repeat": "R4",
     "pg_occupancy_percent": 49.10, "sources": "MS, MARK",
     "note": "Highest occupancy of any site in the window in [MS], KXGS "
             "included. Identified as a MARK2 target in [MARK]."},
    {"site": "T361", "position": 361, "repeat": "R4",
     "pg_occupancy_percent": 0.06, "sources": "MS",
     "note": "Trace level."},
]

KXGS_IN_WINDOW = ["S262", "S293", "S324", "S356"]
WINDOW_2N4R = (244, 372)


def summary() -> str:
    hi = [s for s in NON_KXGS_SITES if s["pg_occupancy_percent"] >= 5.0]
    return (
        f"{len(NON_KXGS_SITES)} non-KXGS phosphosites are documented inside "
        f"2N4R {WINDOW_2N4R[0]}-{WINDOW_2N4R[1]}, against "
        f"{len(KXGS_IN_WINDOW)} KXGS serines. "
        f"{len(hi)} of them exceed 5% occupancy in the Abasi et al. "
        f"LC-MS/MS data ("
        + ", ".join(f"{s['site']} {s['pg_occupancy_percent']:.1f}%"
                    for s in hi)
        + "). So KXGS phosphorylation is NOT the only modification that "
          "reaches the binding domain, and S320 and S352 in particular carry "
          "higher measured occupancy than three of the four KXGS serines.")


if __name__ == "__main__":
    print("=" * 78)
    print(f"Non-KXGS phosphosites inside 2N4R {WINDOW_2N4R[0]}-"
          f"{WINDOW_2N4R[1]}")
    print("=" * 78)
    print(f"\n  {'site':>6}{'repeat':>8}{'PG occ %':>10}  sources")
    for s in NON_KXGS_SITES:
        print(f"  {s['site']:>6}{s['repeat']:>8}"
              f"{s['pg_occupancy_percent']:>10.2f}  {s['sources']}")
    print(f"\n  KXGS serines in the same window: "
          f"{', '.join(KXGS_IN_WINDOW)}")
    import textwrap
    print()
    for line in textwrap.wrap(summary(), 76):
        print(f"  {line}")
    print("\n  REFERENCE ONLY -- none of these is in any modelled state.")
    print("=" * 78)
