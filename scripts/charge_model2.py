"""
charge_model2.py -- charge assignment and the five states of the second run.

Differences from scd_full_run/scripts/charge_model.py, which is untouched:

  * THREE modification types, not two. A phosphomimetic aspartate
    substitution is neither a phosphate nor an acetyl group, and is given its
    own type, its own validation and its own code path.
  * Five states, not nine. The occupancy-weighted model is gone entirely;
    AT8, AT100, PKA-only and GSK-only are not re-run and remain as prior
    supplementary results in scd_full_run/.
  * No dependency on the Abasi supplementary table. Every site in this run is
    a defined site from the literature, not a thresholded measurement.

THE BASE CHARGE MODEL IS UNCHANGED, AND NOW EXTERNALLY VALIDATED
----------------------------------------------------------------
    Asp, Glu     -1.0
    Lys, Arg     +1.0
    His          +0.1      imidazole pKa ~6.0, mostly unprotonated at pH 7.4
    all others    0.0

validate_charge_model.py scores this model against the five net charges Diez
et al. (2022) publish at pH 7.0 and reproduces all five with a worst error of
0.20 and a mean absolute error of 0.10 charge units. The model was fixed
before that comparison existed, so it is an out-of-sample test. See
results/charge_model_validation.json.

THREE MODIFICATION TYPES, THREE DIFFERENT THINGS
------------------------------------------------
  PHOSPHORYLATION (Ser/Thr/Tyr)
      A real phosphomonoester. At pH 7.4 the second ionisation is mostly
      complete, so the effective charge is modelled between -1.5 and -2.0.
      The residue goes from 0 to a negative value: this ADDS negative charge.
      Primary value -1.5.

  ASPARTATE SUBSTITUTION (Ser/Thr -> Asp), i.e. phosphomimetic
      Not a modification at all but a MUTATION: the residue is replaced. An
      aspartate carries -1.0, full stop -- it cannot carry -1.5, because it is
      a carboxylate with one ionisation, not a phosphate with two. Primary
      value -1.0.

      This matters for interpretation. A phosphomimetic substitution
      under-represents the charge of the phosphorylation it stands in for by
      roughly a third, and that shortfall is reported as a result of this run
      rather than buried as a parameter choice: the sweep re-runs the same
      twelve sites at -1.0, -1.5 and -2.0 so the size of the gap is explicit.

      Charges of -1.5 and -2.0 under this type are therefore COUNTERFACTUAL,
      and are labelled as such. They answer "what would these twelve sites do
      if they were real phosphates?", not "what does PAD12 do".

  ACETYLATION (Lys)
      The epsilon-amino group is capped and cannot be protonated, so the
      lysine's +1 is ABOLISHED: +1 -> 0. This REMOVES positive charge; it does
      NOT add negative charge. Not a tunable parameter.

Run standalone to print the states and a demonstration of the three paths:
    python scripts/charge_model2.py
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

import numpy as np

from tau_isoforms import IsoformMap, SiteMapping, convert_site

# --------------------------------------------------------------------------
# Base charge model (unchanged from the first run)
# --------------------------------------------------------------------------
PH_CHARGES: dict[str, float] = {
    "D": -1.0, "E": -1.0,
    "K": +1.0, "R": +1.0,
    "H": +0.1,
}
DEFAULT_CHARGE = 0.0

N_TERMINUS_CHARGE = +1.0
C_TERMINUS_CHARGE = -1.0

# Real phosphate.
PHOSPHO_CHARGE_DEFAULT = -1.5
PHOSPHO_CHARGE_SENSITIVITY = -2.0

# Aspartate. -1.0 is not a choice among plausible values -- it is what a
# carboxylate carries. The two larger magnitudes are counterfactual probes.
ASP_CHARGE_DEFAULT = -1.0
ASP_CHARGE_COUNTERFACTUAL = (-1.5, -2.0)

# Acetyl-lysine. A constant, not a parameter.
ACETYL_LYSINE_CHARGE = 0.0

PHOSPHORYLATABLE = frozenset("STY")
ASP_SUBSTITUTABLE = frozenset("ST")   # Ser/Thr -> Asp; Tyr has no Asp mimetic
ACETYLATABLE = frozenset("K")


class ModificationError(Exception):
    """Raised when a modification is chemically impossible on its residue."""


class ModType(Enum):
    PHOSPHO = "phosphorylation"
    ASP_SUB = "aspartate substitution"
    ACETYL = "acetylation"


@dataclass(frozen=True)
class Modification:
    """One modification at one site, in 2N4R numbering."""
    site_2n4r: str              # e.g. "S262", "T181", "K174"
    mod_type: ModType

    @property
    def residue(self) -> str:
        return self.site_2n4r[0]

    def validate_residue(self) -> None:
        """Check the modification is chemically possible on this residue."""
        if self.mod_type is ModType.PHOSPHO:
            if self.residue not in PHOSPHORYLATABLE:
                raise ModificationError(
                    f"{self.site_2n4r}: phosphorylation requires Ser/Thr/Tyr, "
                    f"got '{self.residue}'")
        elif self.mod_type is ModType.ASP_SUB:
            if self.residue not in ASP_SUBSTITUTABLE:
                raise ModificationError(
                    f"{self.site_2n4r}: an aspartate phosphomimetic replaces "
                    f"Ser or Thr, got '{self.residue}'")
        elif self.mod_type is ModType.ACETYL:
            if self.residue not in ACETYLATABLE:
                raise ModificationError(
                    f"{self.site_2n4r}: acetylation (as modelled here) "
                    f"applies to lysine, got '{self.residue}'")
        else:                       # pragma: no cover - ModType is exhaustive
            raise ModificationError(f"unhandled type {self.mod_type}")


@dataclass
class PTMState:
    """A named set of modifications applied together."""
    key: str
    label: str
    description: str
    modifications: list[Modification] = field(default_factory=list)
    provenance: str = ""

    @property
    def n_sites(self) -> int:
        return len(self.modifications)

    def counts_by_type(self) -> dict[str, int]:
        out = {t.value: 0 for t in ModType}
        for m in self.modifications:
            out[m.mod_type.value] += 1
        return out

    def types_present(self) -> set[ModType]:
        return {m.mod_type for m in self.modifications}


# --------------------------------------------------------------------------
# Charge assignment
# --------------------------------------------------------------------------
def assign_base_charges(sequence: str,
                        include_termini: bool = False) -> np.ndarray:
    """Unmodified per-residue charges. Index i corresponds to residue i+1."""
    q = np.array([PH_CHARGES.get(aa, DEFAULT_CHARGE) for aa in sequence],
                 dtype=float)
    if include_termini:
        q[0] += N_TERMINUS_CHARGE
        q[-1] += C_TERMINUS_CHARGE
    return q


@dataclass
class AppliedState:
    """Result of applying a state to one isoform."""
    isoform: str
    state_key: str
    charges: np.ndarray
    mapped: list[SiteMapping]
    unmappable: list[SiteMapping]
    ambiguous: list[SiteMapping]
    phospho_charge: float
    asp_charge: float
    include_termini: bool

    @property
    def n_mapped(self) -> int:
        return len(self.mapped)

    @property
    def n_requested(self) -> int:
        return len(self.mapped) + len(self.unmappable) + len(self.ambiguous)

    @property
    def net_charge(self) -> float:
        return float(self.charges.sum())

    @property
    def fcr(self) -> float:
        """Fraction of charged residues (non-zero entries)."""
        return float(np.count_nonzero(self.charges)) / len(self.charges)

    def unmapped_note(self) -> str:
        bits = [f"{sm.label}: unmappable ({sm.note})" for sm in self.unmappable]
        bits += [f"{sm.label}: ambiguous ({sm.note})" for sm in self.ambiguous]
        return "; ".join(bits)


def _terminal_extra(pos: int, n_res: int, include_termini: bool) -> float:
    """The terminal contribution at `pos`, if termini are in play."""
    if not include_termini:
        return 0.0
    extra = 0.0
    if pos == 1:
        extra += N_TERMINUS_CHARGE
    if pos == n_res:
        extra += C_TERMINUS_CHARGE
    return extra


def apply_state(state: PTMState, iso_map: IsoformMap, reference: str,
                phospho_charge: float = PHOSPHO_CHARGE_DEFAULT,
                asp_charge: float = ASP_CHARGE_DEFAULT,
                include_termini: bool = False) -> AppliedState:
    """Apply a state to one isoform, resolving every site independently.

    Sites are converted from 2N4R numbering by tau_isoforms.convert_site(),
    which verifies residue identity in BOTH isoforms before returning. Sites
    in a spliced-out cassette are collected as `unmappable`; sites in an
    alignment-ambiguous flank as `ambiguous`. Neither is silently dropped.
    """
    charges = assign_base_charges(iso_map.sequence, include_termini)
    n_res = len(charges)

    mapped: list[SiteMapping] = []
    unmappable: list[SiteMapping] = []
    ambiguous: list[SiteMapping] = []
    seen: dict[int, ModType] = {}

    for mod in state.modifications:
        mod.validate_residue()
        sm = convert_site(mod.site_2n4r, iso_map, reference)

        if sm.status == "unmappable":
            unmappable.append(sm)
            continue
        if sm.status == "ambiguous":
            ambiguous.append(sm)
            continue

        pos = sm.pos_isoform
        if pos in seen:
            raise ModificationError(
                f"{state.key}/{iso_map.isoform}: two modifications resolve to "
                f"position {pos} ({seen[pos].value} and {mod.mod_type.value})")
        seen[pos] = mod.mod_type

        aa = iso_map.sequence[pos - 1]
        extra = _terminal_extra(pos, n_res, include_termini)

        # ---- three separate code paths, one per modification type ----
        if mod.mod_type is ModType.PHOSPHO:
            if aa not in PHOSPHORYLATABLE:
                raise ModificationError(
                    f"{mod.site_2n4r} -> {iso_map.isoform} {pos}: residue "
                    f"'{aa}' cannot be phosphorylated")
            # Ser/Thr/Tyr are neutral in the base model, so this is written as
            # an assignment to make the modified residue's charge explicit.
            charges[pos - 1] = phospho_charge + extra

        elif mod.mod_type is ModType.ASP_SUB:
            if aa not in ASP_SUBSTITUTABLE:
                raise ModificationError(
                    f"{mod.site_2n4r} -> {iso_map.isoform} {pos}: residue "
                    f"'{aa}' is not Ser or Thr and cannot carry an aspartate "
                    f"phosphomimetic")
            before = charges[pos - 1]
            # Guard the chemistry: Ser and Thr are neutral, so the residue
            # being replaced must sit at exactly 0 before substitution.
            if not np.isclose(before, extra):
                raise ModificationError(
                    f"{mod.site_2n4r} -> {iso_map.isoform} {pos}: expected "
                    f"pre-substitution charge {extra:+.2f} for a neutral "
                    f"Ser/Thr, found {before:+.2f}")
            charges[pos - 1] = asp_charge + extra

        elif mod.mod_type is ModType.ACETYL:
            if aa not in ACETYLATABLE:
                raise ModificationError(
                    f"{mod.site_2n4r} -> {iso_map.isoform} {pos}: residue "
                    f"'{aa}' is not a lysine and cannot be acetylated")
            before = charges[pos - 1]
            expected_before = PH_CHARGES["K"] + extra
            if not np.isclose(before, expected_before):
                raise ModificationError(
                    f"{mod.site_2n4r} -> {iso_map.isoform} {pos}: expected "
                    f"pre-acetylation charge {expected_before:+.2f}, found "
                    f"{before:+.2f}")
            charges[pos - 1] = ACETYL_LYSINE_CHARGE + extra

        else:                       # pragma: no cover - ModType is exhaustive
            raise ModificationError(f"unhandled modification {mod.mod_type}")

        mapped.append(sm)

    return AppliedState(
        isoform=iso_map.isoform, state_key=state.key, charges=charges,
        mapped=mapped, unmappable=unmappable, ambiguous=ambiguous,
        phospho_charge=phospho_charge, asp_charge=asp_charge,
        include_termini=include_termini,
    )


# --------------------------------------------------------------------------
# The five states
# --------------------------------------------------------------------------
# All sites in 2N4R numbering, converted per isoform at run time.
#
# PHYSIOLOGICAL KXGS PHOSPHORYLATION
# Ser262, Ser324 and Ser356 are the serines of the KXGS motifs in R1, R3 and
# R4. Verified against the sequence rather than assumed: the four-residue
# motifs are KIGS(259-262), KCGS(321-324) and KIGS(353-356).
#
# S293 -- the KXGS serine of R2, motif KCGS(290-293) -- is DELIBERATELY
# EXCLUDED because R2 is spliced out of the 3R isoforms, so including it would
# make the state mean different things in 3R and 4R. convert_site() reports it
# unmappable in all three 3R isoforms, which this run records rather than
# relies on.
PHYSIOLOGICAL_P_SITES_2N4R = ["S262", "S324", "S356"]
KXGS_EXCLUDED = "S293"

# PAD12: twelve aspartate substitutions.
PAD12_SITES_2N4R = [
    "T181", "S202", "T205", "T212", "S214", "T217",
    "T231", "S235", "S396", "S400", "T403", "S404",
]

ACETYL_SITE_K174 = "K174"


def _phospho(sites: list[str]) -> list[Modification]:
    return [Modification(s, ModType.PHOSPHO) for s in sites]


def _asp(sites: list[str]) -> list[Modification]:
    return [Modification(s, ModType.ASP_SUB) for s in sites]


def _acetyl(sites: list[str]) -> list[Modification]:
    return [Modification(s, ModType.ACETYL) for s in sites]


def build_states() -> list[PTMState]:
    """The five states of this run. No external table is consulted."""
    return [
        PTMState(
            key="unmodified",
            label="Unmodified",
            description="No modifications (control).",
            modifications=[],
            provenance="Control state. Reproduces the unmodified values of "
                       "the first run exactly; see the regression check.",
        ),
        PTMState(
            key="physiological_P",
            label="Physiological P (pS262, pS324, pS356)",
            description="Phosphorylation of the KXGS-motif serines of R1, R3 "
                        "and R4. Real phosphoserine, charge -1.5 primary.",
            modifications=_phospho(PHYSIOLOGICAL_P_SITES_2N4R),
            provenance="KXGS motif serines. Motif identity verified against "
                       f"the 2N4R sequence. {KXGS_EXCLUDED} (the R2 motif) is "
                       "excluded because R2 is absent from the 3R isoforms.",
        ),
        PTMState(
            key="pad12",
            label="PAD12 (12 Asp substitutions)",
            description="Twelve Ser/Thr to Asp phosphomimetic substitutions. "
                        "Aspartate carries -1.0, not -1.5: it is a "
                        "carboxylate, not a phosphate.",
            modifications=_asp(PAD12_SITES_2N4R),
            provenance="VERIFIED against the primary source: Lovestam S, "
                       "Wagstaff JL, Katsinelos T, Shi J, Freund SMV, "
                       "Goedert M, Scheres SHW. Twelve phosphomimetic "
                       "mutations induce the assembly of recombinant "
                       "full-length human tau into paired helical filaments. "
                       "eLife 14:RP104778. doi:10.7554/eLife.104778. The "
                       "paper names eight proline-rich sites (T181, S202, "
                       "T205, T212, S214, T217, T231, S235) mutated to "
                       "aspartate, plus four carboxy-terminal sites carried "
                       "over from earlier work (S396D, S400D, T403D, S404D), "
                       "and calls the combination PAD12. Residue identity "
                       "also verified against the 2N4R sequence here, at "
                       "every site and in every isoform.",
        ),
        PTMState(
            key="k174ac",
            label="K174 acetylation",
            description="Acetylation at K174 alone. Neutralises the lysine's "
                        "+1; does NOT add negative charge.",
            modifications=_acetyl([ACETYL_SITE_K174]),
            provenance="Site supplied by the project author; see Portillo et "
                       "al. 2021. Reproduces the first run's k174ac values "
                       "exactly; see the regression check.",
        ),
        PTMState(
            key="pad12_k174ac",
            label="PAD12 + K174ac",
            description="The twelve PAD12 substitutions combined with K174 "
                        "acetylation; tests whether a phosphomimetic and an "
                        "acetylation act additively on charge patterning.",
            modifications=_asp(PAD12_SITES_2N4R) + _acetyl([ACETYL_SITE_K174]),
            provenance="Combination of the pad12 and k174ac states.",
        ),
    ]


# Canonical ordering for tables and figures.
STATE_ORDER = ["unmodified", "physiological_P", "pad12", "k174ac",
               "pad12_k174ac"]


# --------------------------------------------------------------------------
# The four states of the regional charge analysis.
#
# ADDITIVE. build_states() and STATE_ORDER above are left exactly as they
# were, so run_analysis2.py keeps producing the outputs already committed.
# Nothing below changes anything above it.
#
# The difference from physiological_P is S293, the KXGS serine of R2. That
# state excluded it deliberately, to keep the site count equal across
# isoforms. This one INCLUDES it, because the number of KXGS motifs is itself
# a consequence of splicing: 4R tau has four and 3R tau has three. Holding the
# count constant would force the 3R/4R gap to stay constant by construction.
#
# No special-casing is needed to get that. All four sites are declared, and
# convert_site() reports S293 unmappable in the three 3R isoforms because R2
# is spliced out of them, so apply_state() drops it there and records why.
# --------------------------------------------------------------------------
KXGS_SITES_2N4R = ["S262", "S293", "S324", "S356"]

# The same state with S293 removed, so every isoform carries three sites.
# A CONTROL, written to the workbook and never plotted: it shows what the
# figure looks like when site count is held constant, which is the artefact
# the main state is built to avoid.
KXGS_MATCHED3_SITES_2N4R = ["S262", "S324", "S356"]


def build_region_states() -> list[PTMState]:
    """The four plotted states, plus the matched-count control."""
    return [
        PTMState(
            key="unmodified",
            label="unmodified (recombinant reference)",
            description="No modification. This is the molecule Diez et al. "
                        "2022 measured at K_D 1.13 uM, and the anchor for "
                        "the charge-model validation.",
            modifications=[],
            provenance="Control state, and the published binding reference.",
        ),
        PTMState(
            key="kxgs",
            label="KXGS (normal microtubule release)",
            description="Phosphorylation of the KXGS-motif serines: four "
                        "sites in 4R isoforms (S262, S293, S324, S356) and "
                        "three in 3R isoforms, because S293 sits in R2. "
                        "Real phosphoserine, -1.5 each.",
            modifications=_phospho(KXGS_SITES_2N4R),
            provenance="KXGS motifs verified against the 2N4R sequence: "
                       "KIGS(259-262), KCGS(290-293), KCGS(321-324), "
                       "KIGS(353-356). Site count is isoform-dependent BY "
                       "DESIGN and is not matched across isoforms.",
        ),
        PTMState(
            key="pad12",
            label="PAD12 (flanking phosphomimetic)",
            description="Twelve Ser/Thr to Asp phosphomimetic "
                        "substitutions, -1.0 each. Approximates the P-Tau "
                        "Diez et al. measured: they report most of its "
                        "phospho-sites in P1, P2 and R' -- flanking, not "
                        "KXGS. THIS IS THE STATE WITH A PUBLISHED BINDING "
                        "COMPARATOR.",
            modifications=_asp(PAD12_SITES_2N4R),
            provenance="Lovestam et al., eLife 14:RP104778. Comparator: "
                       "Diez et al. 2022 P-Tau, insect-cell expressed, "
                       "8 +/- 5 phosphates, net charge ~-9.",
        ),
        PTMState(
            key="pad12_kxgs",
            label="PAD12 + KXGS",
            description="All PAD12 and KXGS sites together: 16 in 4R "
                        "isoforms, 15 in 3R. Closer to Alzheimer brain tau "
                        "than either alone. NO PUBLISHED BINDING DATA EXISTS "
                        "FOR THIS COMBINATION.",
            modifications=_asp(PAD12_SITES_2N4R) + _phospho(KXGS_SITES_2N4R),
            provenance="Combination of the pad12 and kxgs states. NO "
                       "published binding comparator -- do not imply one.",
        ),
        PTMState(
            key="kxgs_matched3",
            label="KXGS, site count matched (control)",
            description="S262, S324, S356 only, so all six isoforms carry "
                        "three sites. CONTROL ONLY: shows what holding the "
                        "site count constant does to the 3R/4R comparison.",
            modifications=_phospho(KXGS_MATCHED3_SITES_2N4R),
            provenance="Control for the kxgs state. Workbook only, never "
                       "plotted.",
        ),
    ]


# Plotted, in order. kxgs_matched3 is deliberately absent.
REGION_STATE_ORDER = ["unmodified", "kxgs", "pad12", "pad12_kxgs"]
REGION_CONTROL_STATE = "kxgs_matched3"


if __name__ == "__main__":
    from tau_isoforms import (ISOFORM_ORDER, REFERENCE_ISOFORM, build_all_maps,
                              fetch_all_isoforms)

    print("=" * 80)
    print("Charge model and the five states of run 2")
    print("=" * 80)

    states = build_states()
    print(f"\n  {'state':<34}{'sites':>6}  composition")
    for st in states:
        c = st.counts_by_type()
        comp = (f"{c['phosphorylation']}P + "
                f"{c['aspartate substitution']}Asp + "
                f"{c['acetylation']}Ac")
        print(f"  {st.label:<34}{st.n_sites:>6}  {comp}")

    records = fetch_all_isoforms(save=False, verbose=False)
    maps = build_all_maps(records, verbose=False)
    reference = records[REFERENCE_ISOFORM]["sequence"]

    print("\nThe three modification types are three different operations")
    print("-" * 80)
    m = maps["2N4R"]
    base = assign_base_charges(m.sequence)
    print(f"  {'state':<34}{'net q':>9}{'delta':>9}{'FCR':>9}")
    for st in states:
        ap = apply_state(st, m, reference)
        print(f"  {st.label:<34}{ap.net_charge:>+9.2f}"
              f"{ap.net_charge - base.sum():>+9.2f}{ap.fcr:>9.4f}")
    print(f"\n  physiological P : 3 phosphates x -1.5           = -4.50")
    print(f"  PAD12           : 12 aspartates x -1.0           = -12.00")
    print(f"  K174ac          : one lysine +1 -> 0             = -1.00")
    print(f"  If PAD12 were real phosphate at -1.5 it would be = -18.00,")
    print(f"  so the phosphomimetic under-represents by 6.00 charge units")
    print(f"  (one third). That gap is quantified across all six isoforms in")
    print(f"  the charge sweep.")

    print("\nSites that do not map into every isoform")
    print("-" * 80)
    for st in states:
        for iso in ISOFORM_ORDER:
            ap = apply_state(st, maps[iso], reference)
            if ap.unmappable or ap.ambiguous:
                print(f"  {st.key:<18}{iso:<7}{ap.unmapped_note()}")
    print(f"  (none above means every site in all five states maps into all "
          f"six isoforms)")
    print(f"\n  {KXGS_EXCLUDED}, excluded from physiological_P, would have "
          f"been unmappable in:")
    for iso in ISOFORM_ORDER:
        sm = convert_site(KXGS_EXCLUDED, maps[iso], reference)
        if not sm.ok:
            print(f"      {iso}: {sm.status}")
    print("=" * 80)
