# Input files of the scripts on the microwave sky (not part of this repository)

The scripts `r01_v200_cmb_catalog_20261203.py`, `r01_v210_cmb_error_terms_20261203.py`, `r01_v230_law_length_bound_20261204.py`, `r01_v230_fig_sky_20261204.py`, `r01_v250_record_catalog_20261204.py` and `r01_v250_fig_sky_20261204.py` read public files of others (the last two only the best-fit spectrum; the beam widths and noise levels of the Planck channels that they use are six numbers of Table 4 of Planck 2018 results I, A&A 641, A1, typed into the script). They are not copied here. `python -X utf8 calc/fetch_inputs.py` fetches them into this folder and checks their hashes; every script checks the hash again before it reads a file.

| Path under `calc/data/` | What it is | Source | SHA-256 |
|---|---|---|---|
| `planck2018/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt` | Best-fit theoretical power spectra of the base ΛCDM model, Planck 2018 release (columns L, TT, TE, EE, BB, PP; D_ℓ in μK²; ℓ = 2 … 2508) | Planck Legacy Archive (ESA), release 3; fetched from the copy at NASA/IPAC, `https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/` | `50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51` |
| `planck2018/COM_PowerSpect_CMB-TT-full_R3.01.txt` | Measured temperature power spectrum, one value per multipole with its two error columns | same | `ccf3113604020536f6f13ccf51680a7316ad0f32da558eee7f625e613bdd5522` |
| `planck2018/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum_R3.01.txt` | Best-fit parameter values (among them the calibration factor calPlanck) | same | `06b64f4c97484008052bbbdd52f18f205fbcf7defb5ab33d5af30ab72f782c55` |
| `boltzmann_code/camb_2.0.5/CAMB-2.0.5.tar.gz` | Source archive of CAMB (Code for Anisotropies in the Microwave Background), release 2.0.5 | `https://codeload.github.com/cmbant/CAMB/tar.gz/refs/tags/2.0.5` (repository `github.com/cmbant/CAMB`) | `861d16f7154a83d6222eb8504751ef4de7cd0b2252825fea1f38d58d37e05e4c` |
| `boltzmann_code/forutils_1.1.3/forutils-1.1.3.tar.gz` | Source archive of the Fortran library forutils, tag 1.1.3 (commit `6741ac4f49657a52f41d98d5500513b669162d46`, to which the submodule of CAMB 2.0.5 points) | `https://codeload.github.com/cmbant/forutils/tar.gz/refs/tags/1.1.3` | `369576b56c28a5c6300a83020588084e49418b52d4d6a425d1a636cc14f1da15` |

Notes

- The spectrum files were fetched on 3 December 2026 and the two archives on 4 December 2026.
- The archives of the codes are used as data only: `r01_v230_law_length_bound_20261204.py` reads them in memory and measures the compressed length of the source files that the Makefile of the command-line program of CAMB compiles. Nothing is unpacked to disk, built or run. CAMB and forutils have their own licences (see the archives).
- An archive that GitHub generates for a tag can change its bytes over the years although the files in it stay the same. If a hash differs, compare the contents with the list printed in `calc/results/r01_v230_law_length_bound_20261204.txt`.
- Paper describing the spectra: Planck Collaboration, Planck 2018 results. V. CMB power spectra and likelihoods, A&A 641, A5 (2020). Paper of the code: A. Lewis, A. Challinor, A. Lasenby, Astrophys. J. 538, 473 (2000).
