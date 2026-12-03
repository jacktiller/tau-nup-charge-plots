# Tau and Nup98 charge profile

A small example of the sliding-window electrostatic charge profile from Jack Tiller's ISP 2026 poster. The script plots human 1N4R tau (UniProt P10636-7) above the Nup98 FG domain (P52948, residues 1-498). Both panels sum the charge in each 8-residue window and draw that sum at the window center. Marker rows show the unmodified sequence, KXGS phosphorylation, the twelve PAD12 aspartate substitutions, and the two sets together.

The charge model is Asp and Glu = -1, Lys and Arg = +1, His = +0.1, a phosphate = -1.5, and an aspartate substitution = -1.0.

## Why this is custom code

EMBOSS `charge` can draw a basic sliding-window profile of an unmodified protein. Diez et al. (2022) used that program for Figure 1B, with a window of 8 residues, the charges inside each window summed, and the sum plotted at the window center. This example follows that window.

Two criteria on the poster are outside what EMBOSS `charge` accepts, so the profile is computed in `scripts/poster_charge_profile.py`.

1. EMBOSS `charge` accepts only the twenty standard amino acids. A phosphate, an aspartate substitution, or an acetyl-lysine needs a charge written onto one chosen residue, which EMBOSS `charge` does not provide. The KXGS, PAD12, and combined rows use those assignments.
2. EMBOSS `Eamino.dat` assigns histidine +0.5. This example assigns histidine +0.1. That value reproduces the five net charges Diez et al. publish at pH 7.0 (worst error 0.20 charge units). Histidine at +0.5 misses the same five values (worst error 5.00).

## Run the example

Python 3.10 or newer. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python scripts/poster_charge_profile.py
```

On Windows, activate the environment with `.venv\Scripts\activate`.

The script reads:

- `data/tau_1N4R_P10636-7.fasta` (412 residues)
- `data/nup98_P52948.fasta`, using residues 1-498

and writes:

- `figures/poster_charge_map_1N4R.png`
- `figures/poster_charge_map_1N4R.pdf`

## Use your own protein

Edit the CONFIG block at the top of `scripts/poster_charge_profile.py`.

1. Point `TAU_FASTA` at your FASTA file, and set `TAU_NAME` to the label you want on the axis.
2. Set `WINDOW` to the number of residues summed in each window.
3. Edit `STATES`, or the `KXGS_SITES` and `PAD12_SITES` lists those states use. A site is a pair such as `("S233", "phospho")`, `("T152", "asp")`, or `("K40", "acetyl")`. The letter is checked against your sequence. The number is a 1-based position in that FASTA. An empty site list leaves a row with no marks.
4. Set `TAU_DOMAINS` to the colored blocks on the domain bar. Set `TAU_SHADE` to an inclusive span to highlight, or to `None` to leave the highlight out. `TAU_DOMAINS = []` omits the blocks.
5. Point `COMPARE_FASTA` at a second sequence, and set `COMPARE_SLICE` to the inclusive residue range to plot. Set `COMPARE_FASTA = None` to draw one protein.
6. Replace `TITLE`, and clear `NOTES`, when those sentences no longer describe your sequences. `PHOSPHO_CHARGE`, `ASP_CHARGE`, and `HIS_CHARGE` set the modified-residue charges and the histidine charge.

The bundled tau file is 1N4R. It lacks the 29-residue N2 insert of 2N4R (2N4R residues 74-102), so a 2N4R position after 102 is 29 lower in this file. The sites in the CONFIG block are already in 1N4R coordinates.

## Citation and contact

These calculations support Jack Tiller's ISP 2026 poster. A companion app for the same project is at <https://jacktiller.github.io/tau-pore/>.

The 8-residue window follows Diez et al., *Int. J. Mol. Sci.* 23:3495 (2022). The twelve aspartate sites follow Lövestam et al., *eLife* 14:RP104778. The Nup98 FG boundary, residues 1-498, follows Eftekharzadeh et al., *Neuron* 99:925-940 (2018).
