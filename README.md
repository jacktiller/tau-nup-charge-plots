# Tau and Nup98 charge profiles

Charge profiles and sequence charge decoration (SCD) for the six human central-nervous-system tau isoforms and for the Nup98 FG domain. The scripts assign a per-residue electrostatic charge, apply literature-defined phosphorylation, aspartate-substitution, and acetylation states, and plot both whole-sequence statistics and an 8-residue sliding window. The tables in `results/` and the plots in `figures/` support Jack Tiller's ISP 2026 poster.

Sequences are UniProt P10636 (MAPT) isoforms P10636-2, P10636-4, P10636-5, P10636-6, P10636-7, and P10636-8 (0N3R, 1N3R, 2N3R, 0N4R, 1N4R, and 2N4R), plus the Nup98-Nup96 precursor P52948. The FG-domain slice is residues 1-498. Sites are numbered on 2N4R (441 residues) and mapped into the shorter isoforms by an alignment that is checked by reconstructing each isoform from 2N4R.

The base charge model is Asp/Glu = -1, Lys/Arg = +1, His = +0.1, and every other residue = 0. Chain termini are excluded from that model. A phosphate is -1.5 (with a -2.0 sensitivity), an aspartate substitution is -1.0, and an acetyl-lysine is 0 (the lysine +1 is removed). `scripts/validate_charge_model.py` compares the unmodified model with the five net charges Diez et al. (2022) publish at pH 7.0. The worst error on that comparison is 0.20 charge units.

## Why the charge profiles are custom code

EMBOSS `charge` can draw a basic sliding-window charge profile of an unmodified protein sequence. Diez et al. (2022) used that program for Figure 1B, with a window of 8 residues, the charges inside each window summed, and the sum plotted at the window center. The sliding-window figures here use that same window size and the same placement of the sum.

Two criteria in this analysis are outside what EMBOSS `charge` accepts, so the profiles are computed in `scripts/make_sliding_window.py` and `scripts/region_charges.py`.

1. EMBOSS `charge` accepts only the twenty standard amino acids. It cannot assign a modified charge to a phosphoserine, an acetyl-lysine, or an aspartate substitution. Four of the five sequence states in the SCD run therefore cannot be drawn with EMBOSS.
2. EMBOSS `Eamino.dat` assigns histidine a charge of +0.5. This analysis assigns histidine +0.1 in every plot and table. That value reproduces the five published net charges (worst error 0.20). Histidine at +0.5 does not (worst error 5.00 on the same five constructs). Window shapes can be compared with Figure 1B. Absolute values use the +0.1 histidine convention throughout. The two conventions differ by 0.4 per histidine, which is up to 4.8 charge units on full-length 2N4R and up to 0.8 inside one 8-residue window.

SCD, the shuffled-charge null model, kappa, FCR, and NCPR are separate calculations in `scripts/scd_core.py` and `scripts/patterning_metrics.py`.

## What the scripts compute

SCD follows Sawle and Ghosh (2015): a pairwise sum of charge products weighted by the square root of sequence separation. Each sequence is also scored against 2,000 shuffles of its own charge array (seed 0). The z-score compares the observed SCD with that null, so isoforms of different lengths can be compared. Kappa, the fraction of charged residues (FCR), and the net charge per residue (NCPR) follow Das and Pappu (2013) and use integer charge classes (histidine counted as uncharged, a phosphate counted as -1).

The SCD matrix (`scripts/run_analysis2.py`) crosses six isoforms, five states, and four charge conditions. The five states, in 2N4R numbering, are:

| State | Sites | Charge change |
| --- | --- | --- |
| `unmodified` | none | none |
| `physiological_P` | S262, S324, and S356 | phosphate, -1.5 each |
| `pad12` | T181, S202, T205, T212, S214, T217, T231, S235, S396, S400, T403, and S404 | aspartate substitution, -1.0 each |
| `k174ac` | K174 | acetylation, +1 to 0 |
| `pad12_k174ac` | the twelve PAD12 sites plus K174 | both of the above |

S293, the KXGS serine in repeat R2, is recorded and then left out of `physiological_P`, because R2 is absent from the three 3R isoforms. The repeat-domain window is 2N4R residues 244-372, the TauRD construct of Diez et al., mapped separately into each isoform. Net charge inside that window and outside it are both reported.

The regional figure pipeline uses four states: `unmodified`, `kxgs` (S262, S293, S324, and S356, so 3R isoforms keep three sites), `pad12`, and `pad12_kxgs`. A fifth state, `kxgs_matched3`, holds the site count at three in every isoform and is written to the workbook only. The chain is partitioned into the binding domain (244-372), the immediate flanks (151-243 and 373-400), and the distal sequence (1-150 and 401-441).

## Repository layout

| Path | Contents |
| --- | --- |
| `data/` | FASTA files for the six tau isoforms and for P52948, plus `sequence_provenance.json` |
| `scripts/` | Charge model, isoform mapping, SCD, regional charges, and figure code |
| `results/` | CSV and XLSX tables, `charge_model_validation.json`, `methods_note.txt`, and `run_provenance.json` |
| `figures/` | PNG and PDF plots already produced by the scripts |

`results/methods_note.txt` is the plain-text methods note written by `run_analysis2.py`. It names the papers the calculations rely on.

## Reproduce

Python 3.10 or newer. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

python scripts/tau_isoforms.py
python scripts/validate_charge_model.py
python scripts/charge_model2.py
python scripts/scd_core.py
python scripts/patterning_metrics.py
python scripts/palette_run2.py
python scripts/nonkxgs_sites.py
python scripts/run_analysis2.py
python scripts/make_figures2.py
python scripts/region_charges.py
python scripts/make_sliding_window.py
python scripts/make_poster_script.py
```

On Windows, activate the environment with `.venv\Scripts\activate`. Run each script as `python scripts/<name>.py` from the repository root so Python can import the neighboring modules.

The FASTA files in `data/` are the sequences the scripts load. Each file is checked against its expected length: 0N3R 352, 1N3R 381, 2N3R 410, 0N4R 383, 1N4R 412, 2N4R 441, and P52948 1,817. UniProt is contacted only when a FASTA file is missing.

`run_analysis2.py` rewrites the SCD tables, the methods note, and `run_provenance.json`. It is the long step: every isoform, state, and condition is scored against 2,000 shuffles. `make_figures2.py` reads `results/scd_run2_results.csv` and rewrites the SCD bar figures (PNG and PDF). `region_charges.py` rewrites `region_charge_3panel`, `region_charge_2panel`, `region_charges.csv`, and `region_charges.xlsx`. `make_sliding_window.py` rewrites `poster_charge_map_1N4R` only. The other sliding-window figures in `figures/` (`sliding_window_<isoform>`, `sliding_window_Nup98FG`, and `poster_charge_map_1N3R`) are the committed outputs of functions that remain in that script. `make_poster_script.py` writes `POSTER_SCRIPT.docx` at the repository root, a speaking script for the poster. `nonkxgs_sites.py` prints a reference list of non-KXGS phosphosites inside residues 244-372. The list is reference only, and no modeled state includes those sites.

An optional regression compares `unmodified` and `k174ac` with the earlier private table `scd_results_full.csv`. Place that file at `results/scd_results_full.csv`, or leave it at `../scd_full_run/results/scd_results_full.csv`, to run the comparison. A mismatch stops `run_analysis2.py` before it writes. With the file absent, the check is skipped and the analysis finishes.

## Citation and contact

These calculations support Jack Tiller's ISP 2026 poster. A companion app for the same project is at <https://jacktiller.github.io/tau-pore/>.

Sequence charge decoration follows Sawle and Ghosh, *J. Chem. Phys.* 143:085101 (2015). Kappa, FCR, and NCPR follow Das and Pappu, *Proc. Natl. Acad. Sci. U.S.A.* 110:13392-13397 (2013). The published tau net charges, the TauRD window (residues 244-372), and the 8-residue window follow Diez et al., *Int. J. Mol. Sci.* 23:3495 (2022). The twelve aspartate sites follow Lövestam et al., *eLife* 14:RP104778. The Nup98 FG boundary (residues 1-498) follows Eftekharzadeh et al., *Neuron* 99:925-940 (2018).
