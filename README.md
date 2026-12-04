# Approachable but Unreachable: code and stored outputs

Code accompanying the paper:

> Fumito Chiba. "Approachable but Unreachable: Conditional Limits on Intelligences Embedded in the Universe." Manuscript, 2026.

This repository contains the scripts for the numerical checks and the figures of the paper, the stored outputs of the runs reported there, and a Lean 4 formalization of the combinatorial cores of two of its statements. With it, the numbers of the paper can be recomputed from published physical constants and cosmological parameters and, for the application to the microwave sky, from public files of the Planck 2018 release and from the public source of the code CAMB. The scientific claims are those of the paper, together with its stated assumptions and limitations; this repository adds none.

Comments and printed messages in most scripts are in Japanese. This file explains each script in English.

## Contents

| Path | What it does | Paper |
|---|---|---|
| `calc/r01_verify.py`, `calc/r01_v02.py` ... `calc/r01_v07.py`, `calc/r01_v09.py`, `calc/r01_v011_prep.py` | Numerical checks: capacity of the universe, horizon distances, entropy of the observable universe, counting inequalities, numbers of the exchange law | Appendix C (numerical checks); Sections 4 to 6 |
| `calc/r01_v06.py` | Conformal diagram for the causal wall: its numbers, and an earlier file of the figure (`fig_causal_v06`, written to `figures/` when the script is run) | Figure 3 (Appendix A) |
| `calc/r01_v012_markov_rd.py`, `calc/r01_v012_paper_numbers.py` | Bounds on the rate-distortion function of a symmetric binary Markov chain | Section 6.3 (example after Theorem 8), Figure 1, Appendix C |
| `calc/r01_v017_checks_20261130.py` | Distances in the second statement of Proposition 2 (causal wall) | Section 5.2, Appendix C |
| `calc/r01_v018_gr_checks_20261201.py` | Symbolic checks for the causal wall in general relativity with matter | Appendix B.1 |
| `calc/r01_v020_new_props_check_20261201.py`, `calc/r01_v021_checks_20261201.py`, `calc/r01_v022_checks_20261201.py` | Finite checks for the propositions on the read-out constant and on the types of questions, and for the exchange law at finite n | Appendix B.4, B.5; Supplementary Information; Appendix C |
| `calc/r01_v024_figures_20261201.py` | An earlier file of the figure of the exchange law (`fig_exchange_v024`), drawn from the stored output of `r01_v012_markov_rd.py`. Its legend names the dashed curve by the number that the exchange law had in an early version of the paper; the paper uses the file drawn by `r01_v280_figures_20261204.py` | — |
| `calc/r01_v200_cmb_catalog_20261203.py` | The microwave sky: number of coefficients, catalog by reverse water-filling, bits of the parameter values, comparison with the measured spectrum | Section 6.4, Appendix C |
| `calc/r01_v210_cmb_error_terms_20261203.py` | The microwave sky: the error terms of the lower bound counted from the proof; quoted uncertainty of the measured spectrum against the scatter of a full sky | Section 6.4, Appendix A (proof of Theorem 9), Appendix C |
| `calc/r01_v230_law_length_bound_20261204.py` | The microwave sky: compressed length of the source of a public Boltzmann code (an upper bound on the length of the law), and the errors below which the catalog exceeds it | Section 6.4, Appendix C |
| `calc/r01_v250_record_catalog_20261204.py` | The microwave sky: an idealized record with beam and noise (beam widths and noise levels of three channels of the Planck satellite, from a published table): the catalog of the record, the mutual information of sky and record, the count of the error terms in units of the noise, and how the numbers depend on the idealization. No map is read | Section 6.4 (Table 3), Appendix A (end of the proof of Theorem 9), Appendix C |
| `calc/r01_v230_fig_sky_20261204.py` | An earlier file of the figure of the catalog of the sky (`fig_sky_v230`; the same content with other lettering) | — |
| `calc/r01_v280_figures_20261204.py` | The three figures as the paper prints them (`fig_exchange_v280`, `fig_sky_v280`, `fig_causal_v280`): the content of the three earlier figure scripts, with the same inputs and checks, lettering in TrueType fonts (Arial, or the first installed font of a list in the script), and no statement number inside a figure | Figures 1 to 3 |
| `calc/r01_v250_fig_sky_20261204.py` | Another form of Figure 2, with the idealized record of one channel and two marks (`fig_sky_v250`). Versions 2.5 and 2.6 of the paper used it; the paper now gives these numbers in Table 3 | — |
| `calc/fetch_inputs.py`, `calc/data/README.md` | Fetch and check the public input files of the scripts on the sky (they are not part of this repository) | Data and code availability |
| `calc/results/` | Stored outputs of the runs reported in the paper. One further file, `r01_v020_source_transfer_exp_20261201_full.json`, is the stored output of an experiment on learning systems that is no longer part of the paper; it is kept only because the third part of `r01_v021_checks_20261201.py` reads it | Appendix C |
| `figures/` | Figures 1 to 3 as used in the paper | Figures 1 to 3 |
| `lean/ChiseiLean/TruthUnreachability.lean` | Lean 4 proofs of `bounded_description_implies_computable` and `reachable_precision_bounded` | Combinatorial cores of Theorem 14(a) and Theorem 1(a); Appendix D |

### Numbers of the statements

The statements of the paper were renumbered in its last revision: they are now numbered through the paper in the order in which they appear, 1 to 13 in the text, 14 to 23 in Appendix A and 24 to 29 in Appendix B. The comments and printed messages of the scripts written before 4 December 2026, the stored outputs and the comments in the Lean file use the old numbers.

| Old number (scripts, outputs, Lean comments) | Number in the paper | Statement |
|---|---|---|
| Theorem 0 | (not numbered; Section 3) | invariance theorem |
| Theorem 1 | Theorem 14 | dichotomy for the required description length |
| Theorem 2(a), 2(c) | Theorem 1(a), 1(b) | holding bound |
| Theorem 2(b) | Proposition 15 | reachable precision for random facts |
| Corollary 2 | Corollary 16 | shortness as a certificate |
| Proposition 1 | Proposition 2 | causal wall |
| Proposition 1′ | Proposition 24 | causal wall in general relativity with matter |
| Theorem 3 | Theorem 25 | capacity wall for microstates |
| Theorem 4, Corollary 4 | Theorem 18, Corollary 19 | synthesis |
| Theorem R0, R1 | Theorem 26, Theorem 27 | other measures of similarity |
| Theorem R2, Corollary R3 | Theorem 3, Corollary 17 | Born wall |
| Theorem 5 | Theorem 4 | slit theorem |
| Theorem 6, Corollary 6 | Theorem 5, Corollary 20 | catalog theorem |
| Theorem 7 | Theorem 6 | exchange law |
| Corollary 7 | Corollary 7 | when the exchange law is exact |
| Theorem 7′ | Theorem 8 | exchange law for correlated facts |
| Theorem 10 | Theorem 9 | exchange law for Gaussian facts |
| Theorem 8, Corollary 8 | Theorem 10, Corollary 21 | budget inequality |
| Theorem 9 | Theorem 11 | knowing one's own position |
| Proposition 2 | Proposition 23 | description-bounded understanding |
| Proposition 3 | Proposition 12 | infinitude of the description of facts |
| Proposition 4 | Proposition 22 | scope of the Chaitin barrier |
| Proposition 5 | Proposition 13 | undecidability limits proof, not holding |
| Proposition 5′ | Proposition 29 | types of questions |
| Proposition 6 | Proposition 28 | read-out constant |
| Proposition 7 | (no longer in the paper) | graded and soft forms of the exchange law |
| Proposition 8 | Proposition S3 of the Supplementary Information | exchange law at finite n |

Some headers also refer to earlier versions of the manuscript (v0.18 to v2.2), in which sections and appendices were numbered differently, and to experiments on learning systems that are no longer part of the paper.

## Requirements

- Python 3.11 with the packages pinned in `requirements.txt` (NumPy, SciPy, SymPy, mpmath, Matplotlib)
- For `lean/`: the Lean 4 toolchain named in `lean/lean-toolchain`, with Mathlib. The Mathlib commit is not pinned in this repository (the proofs were checked with Lean 4.37.0-rc1 and Mathlib at commit 31ce06e).
- The checks and figures were run on Windows 11, and rerun in a fresh copy of this folder. A fresh virtual environment built from `requirements.txt` has not been tested.

## How to reproduce

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate    macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
python -X utf8 calc/r01_verify.py
python -X utf8 calc/fetch_inputs.py                          # public input files for the scripts on the sky
python -X utf8 calc/r01_v200_cmb_catalog_20261203.py
python -X utf8 calc/r01_v230_law_length_bound_20261204.py
```

- The checks write their results to `calc/results/` and take from seconds to a few minutes each. `r01_v012_markov_rd.py` takes much longer for the largest block length.
- The scripts on the sky read the files listed in `calc/data/README.md` after checking their SHA-256 hashes. `r01_v250_record_catalog_20261204.py` and the two figure scripts need the output of `r01_v230_law_length_bound_20261204.py`, and `r01_v250_fig_sky_20261204.py` also that of `r01_v250_record_catalog_20261204.py`; `r01_v200_cmb_catalog_20261203.py` and `r01_v250_fig_sky_20261204.py` draw other forms of Figure 2 (`figures/fig_sky_v200`, `figures/fig_sky_v250`), which the paper does not use. `r01_v280_figures_20261204.py` needs the stored outputs of `r01_v012_markov_rd.py` and of `r01_v230_law_length_bound_20261204.py`; the files that the earlier figure scripts write when they are run (`fig_exchange_v024`, `fig_sky_v230`, `fig_causal_v06`) are not stored in `figures/`.
- The source archives of CAMB and forutils are read as data only; nothing in them is built or run.
- For the Lean part: `cd lean`, then `lake exe cache get` and `lake build`.

## License

- Code: [MIT License](LICENSE)
- Figures and stored outputs: the same [MIT License](LICENSE)
- The input files named in `calc/data/README.md` belong to their owners and are not redistributed here.

## How to cite

Please cite the paper above. Citation metadata for this software is in [`CITATION.cff`](CITATION.cff).

## AI assistance

The author conceived and directed the study. The scripts and the Lean formalization were written by a generative AI system (Claude, Anthropic; models Opus 5.5 and Fable 5.2, November and December 2026) under the author's direction; the statements formalized in Lean were confirmed by the author before the proofs were written. How the AI was used in the paper as a whole and how its output was checked are described in Appendix D of the paper and in Section S5 of its Supplementary Information. This README was drafted by the AI.

## Disclaimer

This repository contains research code accompanying the paper cited above. It is provided "as is", without warranty of any kind (see LICENSE). It is not actively maintained; issues are welcome, but a response is not guaranteed. The scientific claims are those of the paper, together with its stated assumptions and limitations.

## Corrections

None yet. When something is corrected, this section will list the date, what changed, why, and the new release tag.

## Contact

Please open an issue on GitHub.
