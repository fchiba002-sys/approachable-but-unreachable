# -*- coding: utf-8 -*-
"""Paper v2.1 (English): checks for the application of Theorem 10 to the microwave sky. CPU only, about a second.

Written 2026-12-03, before running.

What is computed (decided before running)
  Inputs: the Planck 2018 temperature power spectra in calc/data/planck2018/ (see the README there), read after a
  SHA-256 check. n = 6,254,997 coefficients and m = 2499 groups for 2 <= l <= 2500, as in r01_v200_cmb_catalog_20261203.py.

  E-1  Terms of the lower bound of Theorem 10 that do not involve d_mu, counted from the proof as it stands in v2.1.
       For each group of J the description of the box needs the number beta_j, a multiple of n^-5 that is at most
       2 max(sqrt(n Delta), n^-3): at most 1 + 5 log2 n + (1/2) log2(n Delta) bits (unit: muK, as everywhere in the
       application), one bit for membership in J and one bit for the rounding of the number of cubes.
       n Delta = 4 pi e^2 for a map error of e (muK). Printed for e = 30, 10, 3, 1 muK, next to 5.5 log2 n, with the
       totals over m groups and their shares of the catalog W (from the results file of the v2.0 script).
       Expectation written before running: 119.6 / 118.0 / 116.3 / 114.7 bits for beta_j without the leading 1
       (numbers of an independent check), hence at most about 122 bits per group, below 5.5 log2 n = 124.2.
  E-2  The factor n^-3 of the only term of the lower bound through which a program for the variances enters,
       4 c n^-3 (1 + d_mu) (c: the constant of (R3)).
  E-3  Why the comparison with the measured spectrum stops at l = 1500: the quoted uncertainty of the measured
       spectrum (mean of the two error columns) divided by the scatter that a full sky has by itself,
       D_l sqrt(2 / (2l + 1)) with the best-fit D_l, at l = 500, 1000, 1500, 2000, 2500 (single multipoles and
       medians over l - 50 .. l + 50, the last window cut at 2508).
       Expectation written before running: about 1.4, 1.6, 2.0 at 500, 1000, 1500 (numbers of an independent check)
       and clearly larger at 2000 and 2500.

usage: python -I -X utf8 calc/r01_v210_cmb_error_terms_20261203.py
output: calc/results/r01_v210_cmb_error_terms_20261203.txt and .json
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "calc" / "data" / "planck2018"
RES = ROOT / "calc" / "results"
F_THEORY = DATA / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
F_MEAS = DATA / "COM_PowerSpect_CMB-TT-full_R3.01.txt"
SHA = {
    F_THEORY.name: "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51",
    F_MEAS.name: "ccf3113604020536f6f13ccf51680a7316ad0f32da558eee7f625e613bdd5522",
}

out, record = [], {}


def p(s=""):
    out.append(s)
    print(s)


def load(path, cols):
    raw = path.read_bytes()
    got = hashlib.sha256(raw).hexdigest()
    assert got == SHA[path.name], (path.name, got)
    rows = []
    for line in raw.decode("ascii").splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split()
        rows.append([float(parts[c]) for c in cols])
    return np.array(rows)


th = load(F_THEORY, (0, 1))
me = load(F_MEAS, (0, 1, 2, 3))
ell = th[:, 0].astype(int)
assert ell[0] == 2 and ell[-1] == 2508 and np.all(np.diff(ell) == 1)
assert np.array_equal(me[:, 0].astype(int), ell)

LMAX = 2500
n = (LMAX + 1) ** 2 - 4
m = LMAX - 1
assert n == 6254997 and m == 2499
log2n = math.log2(n)

# catalog sizes of the v2.0 script (results file), to express the totals as shares
prev = json.loads((RES / "r01_v200_cmb_catalog_20261203.json").read_text(encoding="utf-8"))
W = {r["e_muK"]: r["W_bits"] for r in prev["C2"]}

# ------------------------------------------------------------------------------------------------ E-1
p(f"E-1  n = {n}, m = {m}, log2 n = {log2n:.3f}, 5.5 log2 n = {5.5 * log2n:.2f} bits per group, "
  f"5.5 m log2 n = {5.5 * m * log2n:.4e} bits")
record["E1"] = {"n": n, "m": m, "log2_n": log2n, "five_point_five_log2_n": 5.5 * log2n, "rows": []}
for e in (30.0, 10.0, 3.0, 1.0):
    n_delta = 4 * math.pi * e * e                       # muK^2
    beta_core = 5 * log2n + 0.5 * math.log2(n_delta)    # log2 of the number of multiples of n^-5 up to sqrt(n Delta)
    per_group = beta_core + 1 + 2                       # factor 2 in the bound on beta_j, membership, rounding
    total = m * per_group
    p(f"     e = {e:4.1f} muK: n Delta = {n_delta:9.1f} muK^2; beta_j: {beta_core:.1f} (+1) bits; per group at most "
      f"{per_group:.1f} bits; total {total:.4e} bits = {total / W[e]:.4f} of the catalog ({W[e]:.4e}); "
      f"5.5 m log2 n is {5.5 * m * log2n / W[e]:.4f} of the catalog")
    assert per_group < 5.5 * log2n
    record["E1"]["rows"].append({"e_muK": e, "n_delta_muK2": n_delta, "beta_bits_core": beta_core,
                                 "per_group_bits": per_group, "total_bits": total, "share_of_catalog": total / W[e],
                                 "share_5p5": 5.5 * m * log2n / W[e]})

# ------------------------------------------------------------------------------------------------ E-1b
# Added 2026-12-03, for paper v2.2.
# The bound "2 max(...)" does not give "+1"; the proof gives beta_j <= (1 + n^-2) max(sqrt(n Delta), n^-3), and a
# fixed-width field whose width the decoder computes from n and a rational number between Delta and 2 Delta has
# at most 5 log2 n + (1/2) log2(n Delta) + 2 bits (ceil: +1; the factor 2 in Delta: +1/2; log2(1 + n^-2) <= 0.33).
# Per group of J: that field, one bit for membership in J and one bit for the rounding of the number of cubes.
# Expectation written before running: the values of E-1 plus one bit, i.e. 123.6 / 122.0 / 120.3 / 118.7, still
# below 5.5 log2 n = 124.2. The exact widths for Delta itself are printed as well (expected 120 / 119 / 117 / 115,
# numbers of an independent check).
p("E-1b (form used in v2.2) per group: beta_j at most 5 log2 n + (1/2) log2(n Delta) + 2 bits, plus two bits")
record["E1b"] = []
for e in (30.0, 10.0, 3.0, 1.0):
    n_delta = 4 * math.pi * e * e
    bound = 5 * log2n + 0.5 * math.log2(n_delta) + 2
    exact = math.ceil(math.log2((1 + n ** -2.0) * n ** 5.0 * math.sqrt(n_delta)))
    per_group = bound + 2
    p(f"     e = {e:4.1f} muK: beta_j at most {bound:.1f} bits (exact width for Delta itself: {exact}); "
      f"per group at most {per_group:.1f} bits; slack to 5.5 log2 n: {5.5 * log2n - per_group:.2f} bits per group, "
      f"{m * (5.5 * log2n - per_group):.0f} bits in all")
    assert per_group < 5.5 * log2n
    record["E1b"].append({"e_muK": e, "beta_bits_bound": bound, "beta_bits_exact": exact, "per_group_bits": per_group,
                          "slack_per_group": 5.5 * log2n - per_group})

# ------------------------------------------------------------------------------------------------ E-2
p(f"E-2  n^-3 = {n ** -3.0:.3e}")
record["E2"] = {"n_to_minus_3": n ** -3.0}

# ------------------------------------------------------------------------------------------------ E-3
err = 0.5 * (me[:, 2] + me[:, 3])
cv = th[:, 1] * np.sqrt(2.0 / (2 * ell + 1.0))
ratio = err / cv
p("E-3  quoted uncertainty of the measured spectrum / full-sky scatter (best-fit D_l sqrt(2/(2l+1)))")
record["E3"] = []
for l0 in (500, 1000, 1500, 2000, 2500):
    i = int(np.where(ell == l0)[0][0])
    win = (ell >= l0 - 50) & (ell <= l0 + 50)
    med = float(np.median(ratio[win]))
    p(f"     l = {l0:4d}: {ratio[i]:.2f} (median over l - 50 .. l + 50: {med:.2f})")
    record["E3"].append({"l": l0, "ratio": float(ratio[i]), "median_window": med})
upto = ell <= 1500
p(f"     largest value for 30 <= l <= 1500: {float(ratio[upto & (ell >= 30)].max()):.2f}; "
  f"median for 30 <= l <= 1500: {float(np.median(ratio[upto & (ell >= 30)])):.2f}")
record["E3_max_30_1500"] = float(ratio[upto & (ell >= 30)].max())
record["E3_median_30_1500"] = float(np.median(ratio[upto & (ell >= 30)]))
# added after the first run (2026-12-03 22:5x): the comparison of the paper starts at l = 2, so the low multipoles,
# whose error columns are asymmetric, are printed as well (no expectation was written down for them)
low = ell < 30
p(f"     for 2 <= l <= 29: smallest {float(ratio[low].min()):.2f}, largest {float(ratio[low].max()):.2f}, "
  f"median {float(np.median(ratio[low])):.2f}; largest for 2 <= l <= 1500: {float(ratio[upto].max()):.2f} "
  f"(at l = {int(ell[upto][int(np.argmax(ratio[upto]))])})")
record["E3_low_l"] = {"min": float(ratio[low].min()), "max": float(ratio[low].max()), "median": float(np.median(ratio[low]))}
record["E3_max_2_1500"] = float(ratio[upto].max())

RES.mkdir(exist_ok=True)
(RES / "r01_v210_cmb_error_terms_20261203.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
(RES / "r01_v210_cmb_error_terms_20261203.json").write_text(json.dumps(record, ensure_ascii=False, indent=1), encoding="utf-8")
print("wrote calc/results/r01_v210_cmb_error_terms_20261203.txt and .json")
