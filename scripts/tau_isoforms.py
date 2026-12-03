"""
tau_isoforms.py -- fetch the six human CNS tau isoforms and derive, from the
sequences themselves, how each one's residue numbering relates to 2N4R.

WHY THIS MODULE EXISTS
----------------------
Essentially all tau post-translational-modification sites in the literature are
quoted in 2N4R (tau-441) numbering, because 2N4R is the longest CNS isoform and
serves as the field's coordinate system. Any analysis performed on a shorter
isoform must therefore convert every site, and a conversion error silently puts
the modification on the wrong residue.

The conversion is NOT a single constant offset. The six CNS isoforms differ by
three independently spliced cassettes:

    N1  exon 2   29 aa   near the N-terminus
    N2  exon 3   29 aa   immediately after N1
    R2  exon 10  31 aa   the second microtubule-binding repeat

    2N4R  441 = all three present          (reference)
    1N4R  412 = 441 - N2
    0N4R  383 = 441 - N1 - N2
    2N3R  410 = 441 - R2
    1N3R  381 = 441 - N2 - R2
    0N3R  352 = 441 - N1 - N2 - R2

So a "-29" rule derived for 1N4R does not generalise: 3R isoforms additionally
lose 31 residues in the middle of the sequence, and 0N isoforms lose 58 at the
front.

Rather than hard-coding those boundaries from the literature, this module
DERIVES them by aligning each fetched isoform against 2N4R and then PROVES the
derivation by reconstructing the isoform exactly. It additionally tests whether
each deletion boundary is unique, because the microtubule-binding repeats are
similar enough that an alignment can place the R2 deletion in several
equivalent ways (see AMBIGUITY below).

AMBIGUITY (important, and easy to miss)
---------------------------------------
Deleting 2N4R residues 275-305 and deleting 278-308 both reconstruct the 3R
sequence exactly -- the flanking residues happen to match. There are four such
equivalent placements. Consequences:

  * Sites OUTSIDE 275-308 are unaffected: the same number of residues is
    removed either way, so their mapped position is identical under every
    valid placement. These map unambiguously.
  * Sites INSIDE 278-305 are deleted under every valid placement, so they are
    genuinely absent from 3R isoforms (correctly reported unmappable).
  * Sites in 275-277 or 306-308 are AMBIGUOUS: present under some placements
    and deleted under others. These are flagged, never silently resolved.

This module adopts the canonical exon-10 boundary (275-305) for the position
map and records the ambiguous flanks so callers can flag affected sites.

Run standalone to load the bundled FASTA files, verify them, and print
the derivation. A missing file is fetched from UniProt.
    python scripts/tau_isoforms.py
"""

from __future__ import annotations

import difflib
import json
import subprocess
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_ROOT = SCRIPT_DIR.parent
DATA_DIR = RUN_ROOT / "data"

UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"

# Set once if urllib fails and the curl fallback engages (see fetch_fasta).
_URLLIB_FALLBACK_REPORTED = False
REFERENCE_ISOFORM = "2N4R"

# --------------------------------------------------------------------------
# The six CNS isoforms, keyed by the name used throughout this analysis.
#
# Accessions were confirmed by fetching every P10636 isoform record and
# matching on length; the expected lengths below are the assertion that the
# right record was retrieved. Isoforms deliberately EXCLUDED: P10636-1
# (PNS-tau, 758 aa), P10636-3 (Tau-A, 316 aa) and P10636-9 (Tau-G, 776 aa) --
# none is one of the six CNS isoforms this project concerns.
# --------------------------------------------------------------------------
ISOFORM_ACCESSIONS: dict[str, str] = {
    "0N3R": "P10636-2",   # UniProt "Fetal-tau"
    "1N3R": "P10636-4",   # UniProt "Tau-B"
    "0N4R": "P10636-6",   # UniProt "Tau-D"
    "2N3R": "P10636-5",   # UniProt "Tau-C"
    "1N4R": "P10636-7",   # UniProt "Tau-E"
    "2N4R": "P10636-8",   # UniProt "Tau-F"  <- numbering reference
}

EXPECTED_LENGTHS: dict[str, int] = {
    "0N3R": 352, "1N3R": 381, "0N4R": 383,
    "2N3R": 410, "1N4R": 412, "2N4R": 441,
}

# Display order: 3R isoforms first, then 4R, each shortest to longest.
ISOFORM_ORDER = ["0N3R", "1N3R", "2N3R", "0N4R", "1N4R", "2N4R"]

# Canonical spliced-cassette boundaries in 2N4R numbering, 1-based inclusive.
# Used ONLY to canonicalise a derived deletion among equivalent placements and
# to name the blocks; the boundaries themselves are verified against the
# sequences, never assumed.
CANONICAL_CASSETTES: dict[str, tuple[int, int]] = {
    "N1": (45, 73),     # exon 2
    "N2": (74, 102),    # exon 3
    "R2": (275, 305),   # exon 10, second microtubule-binding repeat
}


class IsoformError(Exception):
    """Raised when a fetched sequence or a derived mapping fails validation."""


# --------------------------------------------------------------------------
# Fetching
# --------------------------------------------------------------------------
def fetch_fasta(accession: str, timeout: int = 30) -> str:
    """Retrieve one isoform record from the UniProt REST API as FASTA text.

    Transport note: urllib is tried first, then curl. Python builds from
    python.org on macOS ship without a CA bundle unless the bundled
    "Install Certificates.command" has been run, so urllib raises
    SSLCertVerificationError on an otherwise healthy network while curl (which
    uses the system trust store) succeeds. Falling back keeps the script
    portable across both situations rather than requiring a specific local
    Python setup. The fallback is never silent -- it is reported once.
    """
    url = UNIPROT_FASTA_URL.format(acc=accession)
    text: str | None = None
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            if resp.status != 200:
                raise IsoformError(f"{accession}: HTTP {resp.status} from UniProt")
            text = resp.read().decode("utf-8")
    except urllib.error.URLError as exc:
        global _URLLIB_FALLBACK_REPORTED
        if not _URLLIB_FALLBACK_REPORTED:
            print(f"  note: urllib could not complete the request "
                  f"({type(exc).__name__}); falling back to curl for all "
                  f"fetches in this run")
            _URLLIB_FALLBACK_REPORTED = True
        proc = subprocess.run(
            ["curl", "-sSL", "--fail", "--max-time", str(timeout), url],
            capture_output=True, text=True,
        )
        if proc.returncode != 0:
            raise IsoformError(
                f"{accession}: both urllib and curl failed. "
                f"urllib: {exc}. curl: {proc.stderr.strip()}"
            ) from exc
        text = proc.stdout

    if not text or not text.startswith(">"):
        raise IsoformError(
            f"{accession}: response is not FASTA (no '>' header). "
            f"First 80 chars: {(text or '')[:80]!r}"
        )
    return text


def parse_fasta(text: str) -> tuple[str, str]:
    """Split FASTA text into (header, sequence). Sequence is uppercased."""
    lines = text.strip().splitlines()
    header = lines[0].lstrip(">").strip()
    seq = "".join(line.strip() for line in lines[1:]).upper()
    return header, seq


def isoform_fasta_path(name: str, accession: str | None = None) -> Path:
    """Repo-relative path of the bundled FASTA for one isoform."""
    acc = accession or ISOFORM_ACCESSIONS[name]
    return DATA_DIR / f"tau_{name}_{acc}.fasta"


def fetch_all_isoforms(save: bool = True, verbose: bool = True) -> dict[str, dict]:
    """Load all six CNS isoforms and verify each against its expected length.

    Each isoform is read from data/tau_<name>_<accession>.fasta when that
    file is present, which is the case in a clone of this repository. UniProt
    is contacted only for an isoform whose file is missing. A present file
    that fails the length check is an error: the wrong sequence would shift
    every downstream residue number.

    `save=True` writes a FASTA only for an isoform that was downloaded, and
    rewrites sequence_provenance.json only in that case. Bundled files are
    left as committed.
    """
    records: dict[str, dict] = {}
    fetched_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    downloaded: list[str] = []

    if verbose:
        print("Loading tau isoforms from data/ "
              "(UniProt only if a FASTA is missing)")
        print(f"  {'isoform':8s} {'accession':12s} {'length':>7s}  "
              f"{'expected':>8s}  status")

    for name in ISOFORM_ORDER:
        acc = ISOFORM_ACCESSIONS[name]
        local = isoform_fasta_path(name, acc)
        if local.is_file():
            text = local.read_text()
            status = "local"
        else:
            text = fetch_fasta(acc)
            status = "fetched"
            downloaded.append(name)
        header, seq = parse_fasta(text)
        expected = EXPECTED_LENGTHS[name]

        if len(seq) != expected:
            raise IsoformError(
                f"\n  !!! LENGTH CHECK FAILED for {name} ({acc}) !!!\n"
                f"      expected : {expected} residues\n"
                f"      retrieved: {len(seq)} residues  ({len(seq) - expected:+d})\n"
                f"      source   : {local if status == 'local' else 'UniProt'}\n"
                f"      The wrong record was retrieved, or the entry "
                f"changed.\n"
                f"      Header: {header}\n"
                f"      Do NOT trust any downstream residue numbering."
            )

        records[name] = {
            "isoform": name,
            "accession": acc,
            "header": header,
            "sequence": seq,
            "length": len(seq),
            "expected_length": expected,
            "source_url": UNIPROT_FASTA_URL.format(acc=acc),
            "fetched_utc": fetched_at,
        }

        if save and status == "fetched":
            DATA_DIR.mkdir(parents=True, exist_ok=True)
            local.write_text(text)

        if verbose:
            print(f"  {name:8s} {acc:12s} {len(seq):>7d}  {expected:>8d}  "
                  f"{status}")

    if save and downloaded:
        provenance = {
            "description": "Human tau CNS isoform sequences used in this analysis",
            "uniprot_entry": "P10636 (MAPT_HUMAN)",
            "api": "https://rest.uniprot.org/uniprotkb/{accession}.fasta",
            "fetched_utc": fetched_at,
            "numbering_reference": REFERENCE_ISOFORM,
            "excluded_isoforms": {
                "P10636-1": "PNS-tau, 758 aa - not a CNS isoform",
                "P10636-3": "Tau-A, 316 aa - not one of the six CNS isoforms",
                "P10636-9": "Tau-G, 776 aa - not a CNS isoform",
            },
            "isoforms": {
                n: {k: r[k] for k in
                    ("accession", "header", "length", "expected_length",
                     "source_url")}
                for n, r in records.items()
            },
        }
        (DATA_DIR / "sequence_provenance.json").write_text(
            json.dumps(provenance, indent=2) + "\n"
        )
        if verbose:
            print(f"  saved {len(downloaded)} downloaded FASTA file(s) + "
                  f"sequence_provenance.json to {DATA_DIR.name}/")

    return records


# --------------------------------------------------------------------------
# Deriving the numbering relationship
# --------------------------------------------------------------------------
@dataclass
class DeletionBlock:
    """One contiguous run of 2N4R residues absent from an isoform."""
    start: int                     # 1-based, inclusive, 2N4R numbering
    end: int                       # 1-based, inclusive, 2N4R numbering
    name: str                      # cassette name, or "unnamed"
    equivalent_starts: list[int] = field(default_factory=list)
    ambiguous_positions: set[int] = field(default_factory=set)

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class IsoformMap:
    """Verified mapping from 2N4R numbering into one isoform's numbering."""
    isoform: str
    accession: str
    sequence: str
    blocks: list[DeletionBlock]
    position_map: dict[int, int]       # 2N4R position -> isoform position
    ambiguous_positions: set[int]      # 2N4R positions with unstable mapping
    verified: bool

    @property
    def deleted_count(self) -> int:
        return sum(b.length for b in self.blocks)

    def offset_description(self) -> str:
        """Human-readable summary of the numbering relationship, for methods."""
        if not self.blocks:
            return "identical to 2N4R (reference isoform); offset 0 throughout"
        parts = []
        cumulative = 0
        prev_end = 0
        for b in self.blocks:
            if b.start - 1 > prev_end:
                parts.append(
                    f"2N4R {prev_end + 1}-{b.start - 1}: offset "
                    f"{-cumulative:+d}" if cumulative else
                    f"2N4R {prev_end + 1}-{b.start - 1}: unchanged"
                )
            cumulative += b.length
            parts.append(f"2N4R {b.start}-{b.end} ({b.name}, {b.length} aa): deleted")
            prev_end = b.end
        parts.append(f"2N4R {prev_end + 1}-441: offset {-cumulative:+d}")
        return "; ".join(parts)


def _find_equivalent_placements(ref: str, target: str, length: int,
                                other_blocks: list[tuple[int, int]]) -> list[int]:
    """All 1-based starts where deleting `length` residues reproduces target.

    `other_blocks` are the remaining deletions (0-based half-open) that must be
    applied as well, so a multi-block isoform can be tested one block at a time.
    """
    hits = []
    for s in range(len(ref) - length + 1):
        cuts = sorted(other_blocks + [(s, s + length)])
        keep, prev = [], 0
        ok = True
        for a, b in cuts:
            if a < prev:          # overlapping cuts are not a valid decomposition
                ok = False
                break
            keep.append(ref[prev:a])
            prev = b
        if not ok:
            continue
        keep.append(ref[prev:])
        if "".join(keep) == target:
            hits.append(s + 1)
    return hits


def derive_isoform_map(name: str, sequence: str, accession: str,
                       reference: str, verbose: bool = True) -> IsoformMap:
    """Derive and verify the 2N4R -> isoform numbering map for one isoform.

    Steps:
      1. Align against 2N4R and extract the deletion blocks.
      2. Confirm the alignment uses deletions ONLY (no substitutions or
         insertions) -- these are splice variants of one gene product, so
         anything else means the wrong sequence was fetched.
      3. Reconstruct the isoform by applying those deletions to 2N4R and
         require an exact match.
      4. For each block, scan for equivalent placements and record which 2N4R
         positions have an unstable (ambiguous) mapping.
      5. Canonicalise each block to the known cassette boundary when that
         boundary is among the valid placements.
      6. Build the position map.
    """
    matcher = difflib.SequenceMatcher(None, reference, sequence, autojunk=False)
    opcodes = matcher.get_opcodes()

    unexpected = [op for op in opcodes if op[0] in ("replace", "insert")]
    if unexpected:
        raise IsoformError(
            f"{name}: alignment against {REFERENCE_ISOFORM} contains "
            f"{len(unexpected)} substitution/insertion operation(s). Splice "
            f"isoforms of one gene should differ by deletions only. "
            f"First: {unexpected[0]}"
        )

    raw_blocks = [(i1, i2) for tag, i1, i2, _, _ in opcodes if tag == "delete"]

    # Step 3 -- prove the decomposition reconstructs the isoform exactly.
    keep, prev = [], 0
    for a, b in raw_blocks:
        keep.append(reference[prev:a])
        prev = b
    keep.append(reference[prev:])
    if "".join(keep) != sequence:
        raise IsoformError(
            f"{name}: deleting the derived blocks from {REFERENCE_ISOFORM} does "
            f"not reproduce the isoform. The numbering relationship is not a "
            f"pure deletion and cannot be used."
        )

    # Steps 4-5 -- ambiguity scan and canonicalisation.
    blocks: list[DeletionBlock] = []
    ambiguous_all: set[int] = set()

    for idx, (a, b) in enumerate(raw_blocks):
        others = [blk for j, blk in enumerate(raw_blocks) if j != idx]
        starts = _find_equivalent_placements(reference, sequence, b - a, others)
        if not starts:
            raise IsoformError(
                f"{name}: block {a + 1}-{b} failed its own placement scan"
            )

        length = b - a
        # Positions covered by SOME but not ALL valid placements are ambiguous.
        covered_by_all: set[int] = set(range(starts[0], starts[0] + length))
        covered_by_any: set[int] = set()
        for s in starts:
            covered_by_all &= set(range(s, s + length))
            covered_by_any |= set(range(s, s + length))
        ambiguous = covered_by_any - covered_by_all
        ambiguous_all |= ambiguous

        # Prefer the canonical cassette boundary when it is a valid placement.
        chosen = starts[0]
        block_name = "unnamed"
        for cname, (cs, ce) in CANONICAL_CASSETTES.items():
            if ce - cs + 1 == length and cs in starts:
                chosen, block_name = cs, cname
                break
        else:
            # Combined cassettes (e.g. N1+N2 deleted together in 0N isoforms).
            for c1, c2 in (("N1", "N2"),):
                s1, e1 = CANONICAL_CASSETTES[c1]
                s2, e2 = CANONICAL_CASSETTES[c2]
                if e2 - s1 + 1 == length and s1 in starts:
                    chosen, block_name = s1, f"{c1}+{c2}"
                    break

        blocks.append(DeletionBlock(
            start=chosen, end=chosen + length - 1, name=block_name,
            equivalent_starts=starts, ambiguous_positions=ambiguous,
        ))

    blocks.sort(key=lambda blk: blk.start)

    # Re-verify with the canonicalised blocks (placement choice must not change
    # the reconstructed sequence).
    keep, prev = [], 0
    for blk in blocks:
        keep.append(reference[prev:blk.start - 1])
        prev = blk.end
    keep.append(reference[prev:])
    if "".join(keep) != sequence:
        raise IsoformError(
            f"{name}: canonicalised blocks do not reconstruct the isoform"
        )

    # Step 6 -- build the position map.
    deleted: set[int] = set()
    for blk in blocks:
        deleted |= set(range(blk.start, blk.end + 1))

    position_map: dict[int, int] = {}
    cursor = 0
    for pos in range(1, len(reference) + 1):
        if pos in deleted:
            continue
        cursor += 1
        position_map[pos] = cursor

    if cursor != len(sequence):
        raise IsoformError(
            f"{name}: position map covers {cursor} residues but the isoform "
            f"has {len(sequence)}"
        )

    # Final proof: every mapped position must carry the same amino acid.
    for src, dst in position_map.items():
        if reference[src - 1] != sequence[dst - 1]:
            raise IsoformError(
                f"{name}: residue identity mismatch at 2N4R {src} -> "
                f"isoform {dst}: '{reference[src - 1]}' vs '{sequence[dst - 1]}'"
            )

    if verbose:
        desc = ", ".join(
            f"{b.name} {b.start}-{b.end}"
            + (f" [{len(b.equivalent_starts)} equivalent placements]"
               if len(b.equivalent_starts) > 1 else "")
            for b in blocks
        ) or "none"
        print(f"  {name:6s} deleted: {desc}")
        if ambiguous_all:
            lo, hi = min(ambiguous_all), max(ambiguous_all)
            print(f"  {'':6s} ambiguous 2N4R positions: "
                  f"{sorted(ambiguous_all)} (span {lo}-{hi})")

    return IsoformMap(
        isoform=name, accession=accession, sequence=sequence, blocks=blocks,
        position_map=position_map, ambiguous_positions=ambiguous_all,
        verified=True,
    )


def build_all_maps(records: dict[str, dict] | None = None,
                   verbose: bool = True) -> dict[str, IsoformMap]:
    """Fetch (if needed) and derive verified numbering maps for all isoforms."""
    if records is None:
        records = fetch_all_isoforms(verbose=verbose)
    reference = records[REFERENCE_ISOFORM]["sequence"]

    if verbose:
        print(f"\nDeriving numbering maps against {REFERENCE_ISOFORM} "
              f"({len(reference)} aa)")

    maps: dict[str, IsoformMap] = {}
    for name in ISOFORM_ORDER:
        rec = records[name]
        maps[name] = derive_isoform_map(
            name, rec["sequence"], rec["accession"], reference, verbose=verbose
        )
    return maps


# --------------------------------------------------------------------------
# Site conversion
# --------------------------------------------------------------------------
@dataclass
class SiteMapping:
    """Result of converting one 2N4R-numbered site into an isoform."""
    label: str              # e.g. "T212"
    expected_aa: str        # "T"
    pos_2n4r: int           # 212
    pos_isoform: int | None # None when the residue is absent from the isoform
    status: str             # "mapped" | "unmappable" | "ambiguous"
    note: str = ""

    @property
    def ok(self) -> bool:
        return self.status == "mapped"


def convert_site(label: str, iso_map: IsoformMap, reference: str) -> SiteMapping:
    """Convert one 2N4R site label (e.g. 'T212', 'K174') into an isoform.

    Three independent checks, all of which must pass before a site is used:
      1. the residue at that position in 2N4R matches the label's letter,
      2. the position survives splicing into this isoform, and
      3. the residue at the mapped position matches the label's letter too.

    A site that falls inside a deleted cassette is reported as "unmappable",
    never silently skipped. A site whose placement depends on which equivalent
    alignment was chosen is reported as "ambiguous".
    """
    expected_aa = label[0]
    pos = int(label[1:])

    if not (1 <= pos <= len(reference)):
        return SiteMapping(label, expected_aa, pos, None, "unmappable",
                           f"position {pos} outside 2N4R 1-{len(reference)}")

    actual_2n4r = reference[pos - 1]
    if actual_2n4r != expected_aa:
        raise IsoformError(
            f"{label}: 2N4R position {pos} is '{actual_2n4r}', not "
            f"'{expected_aa}'. The literature site label may be wrong."
        )

    if pos in iso_map.ambiguous_positions:
        return SiteMapping(
            label, expected_aa, pos, None, "ambiguous",
            f"2N4R {pos} lies in an alignment-ambiguous flank of the "
            f"deleted cassette; its presence in {iso_map.isoform} depends on "
            f"which equivalent placement is chosen"
        )

    if pos not in iso_map.position_map:
        which = next((b.name for b in iso_map.blocks if b.start <= pos <= b.end),
                     "a deleted region")
        return SiteMapping(
            label, expected_aa, pos, None, "unmappable",
            f"2N4R {pos} lies in cassette {which}, which is spliced out of "
            f"{iso_map.isoform}"
        )

    mapped = iso_map.position_map[pos]
    actual_iso = iso_map.sequence[mapped - 1]
    if actual_iso != expected_aa:
        raise IsoformError(
            f"{label}: maps to {iso_map.isoform} position {mapped}, which is "
            f"'{actual_iso}', not '{expected_aa}'."
        )

    return SiteMapping(label, expected_aa, pos, mapped, "mapped",
                       f"offset {mapped - pos:+d}")


if __name__ == "__main__":
    print("=" * 78)
    print("Tau isoform sequences and 2N4R numbering relationships")
    print("=" * 78)

    records = fetch_all_isoforms()
    maps = build_all_maps(records)
    reference = records[REFERENCE_ISOFORM]["sequence"]

    print("\nVerified numbering relationships")
    print("-" * 78)
    for name in ISOFORM_ORDER:
        m = maps[name]
        print(f"  {name}  ({m.accession}, {len(m.sequence)} aa)")
        print(f"      {m.offset_description()}")

    print("\nSpot check of representative sites")
    print("-" * 78)
    probes = ["T181", "S202", "T205", "T212", "S214", "T231", "S262",
              "S285", "S305", "S324", "S396", "S404", "K174"]
    header = f"  {'site':>6}" + "".join(f"{n:>8}" for n in ISOFORM_ORDER)
    print(header)
    for label in probes:
        row = f"  {label:>6}"
        for name in ISOFORM_ORDER:
            sm = convert_site(label, maps[name], reference)
            cell = str(sm.pos_isoform) if sm.ok else (
                "AMBIG" if sm.status == "ambiguous" else "--")
            row += f"{cell:>8}"
        print(row)
    print("\n  '--' = spliced out of that isoform;  "
          "'AMBIG' = alignment-ambiguous placement")
    print("=" * 78)
