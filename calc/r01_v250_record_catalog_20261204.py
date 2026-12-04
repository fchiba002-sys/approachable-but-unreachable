# -*- coding: utf-8 -*-
"""Paper v2.5: the catalog of an idealized record of the microwave sky (beam and noise). CPU only, seconds.

Written 2026-12-04 before running.

The idealization (an approximation; it is not a model of the real maps)
  A full sky; for each frequency channel a Gaussian beam and noise that is Gaussian, white, isotropic and independent of
  the sky. Then the harmonic coefficients of the map of one channel are, in a real basis, independent Gaussian with
      V_l = b_l^2 C_l + N,   b_l = exp(-l(l+1) s^2 / 2),   s = FWHM / sqrt(8 ln 2),   N = (noise level x pi/180)^2,
  with C_l the temperature spectrum of the model (best fit of the Planck 2018 release, as in the earlier scripts).
  Beams and noise levels: Planck 2018 results I (A&A 641, A1; arXiv:1807.06205v2), Table 4, rows "Effective beam FWHM
  [arcmin]" and "Temperature noise level [muK_CMB deg]" ("scaled to 1 degree assuming that the noise is white"), read in
  the arXiv PDF on 2026-12-04 (page 8). No map is read. Foregrounds, the mask, the pixel window, the ellipticity of the
  beams, correlated and anisotropic noise are left out.

What is computed (decided before running), for the multipoles 2 <= l <= 2500 (n = 6,254,997 coefficients, m = 2499 groups)
  R-0  The channels: beam, N, the rms of the noise in these multipoles, sqrt(n N / 4 pi).
  R-1  The record of one channel (100, 143, 217 GHz), to which Theorem 9 applies as it stands with the variances V_l:
       (a) rms of the record; (b) the catalog W_rec at map errors of 30, 20, 15, 10, 5, 3, 1 muK (reverse water-filling);
       (c) the catalog at the level of the noise (water level N; map error = rms of the noise): by the formula it equals
           I = sum (2l+1) (1/2) log2(1 + b_l^2 C_l / N), the mutual information of sky and record in the Gaussian model
           (checked numerically against the general routine);
       (d) below the noise level the catalog is I + (n/2) log2(N / D): checked at 1 muK;
       (e) the map errors below which W_rec minus the counted error terms exceeds S and 2 S (S: the bound on the whole
           law, 3,462,944 bits, read from the result file of r01_v230_law_length_bound_20261204.py).
  R-2  The three channels together. With inverse-noise weights the co-added, beam-corrected record is  sky + noise  with
       N_eff,l = 1 / sum_nu (b_nu,l^2 / N_nu). In units of the standard deviation of this noise (scale factors that
       depend only on the six instrument numbers), its coefficients are independent Gaussian with variances
       1 + C_l / N_eff,l, and Theorem 9 at mean-square error 1 gives
           I_3 = sum (2l+1) (1/2) log2(1 + C_l / N_eff,l),
       again the mutual information. Also: its split over ranges of l, the multipole at which C_l = N_eff,l, the rms
       error with which the record fixes the map (posterior variance), the catalog of the model sky at that rms error
       (reverse water-filling of C_l; it cannot exceed I_3, because water-filling is the cheapest allocation), and the
       ratios to S with and without the counted error terms.
  R-3  The counted error terms. The count of Appendix A (per group: the number beta_j, a multiple of n^-5 that is at most
       2 max(sqrt(n Delta), n^-3), one bit for membership, one for rounding) depends on the unit through
       (1/2) log2(n Delta). In noise units Delta = 1; for one channel in muK at the noise level, n Delta = n N.
  R-4  How much the numbers depend on the idealization: single channels, two channels, all seven channels with a noise
       level in muK_CMB (30 to 353 GHz), noise levels 10% higher and lower, an additional Gaussian window that stands in
       for pixels of side 1.72 arcmin (Nside 2048), and lmax = 2000 and 2508 (the end of the file).

Expectations written before running (from a rough integration by hand)
  rms of the 143 GHz noise in the band about 6.8 muK; I(143 GHz) about 5 to 6 x 10^6 bits; I_3 about 6 to 8 x 10^6 bits,
  about twice S; C_l = N_eff near l = 1700 to 1900; per-group count in noise units about 127 bits (5.63 log2 n).

usage: python -I -X utf8 calc/r01_v250_record_catalog_20261204.py
output: calc/results/r01_v250_record_catalog_20261204.txt and .json
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "calc" / "results"
F_THEORY = ROOT / "calc" / "data" / "planck2018" / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
SHA_THEORY = "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51"

# Planck 2018 results I, Table 4: effective beam FWHM [arcmin], temperature noise level [muK_CMB deg]
CHANNELS = {30: (32.29, 2.5), 44: (27.94, 2.7), 70: (13.08, 3.5), 100: (9.66, 1.29), 143: (7.22, 0.55),
            217: (4.90, 0.78), 353: (4.92, 2.56)}
CMB3 = (100, 143, 217)
LMAX = 2500

out, record = [], {}


def p(s=""):
    out.append(s)
    print(s)


raw = F_THEORY.read_bytes()
assert hashlib.sha256(raw).hexdigest() == SHA_THEORY
rows = []
for line in raw.decode("ascii").splitlines():
    if not line.strip() or line.lstrip().startswith("#"):
        continue
    parts = line.split()
    rows.append((float(parts[0]), float(parts[1])))
arr = np.array(rows)
ell = arr[:, 0].astype(int)
assert ell[0] == 2 and ell[-1] == 2508 and np.all(np.diff(ell) == 1)
C = 2 * math.pi * arr[:, 1] / (ell * (ell + 1.0))          # muK^2
g = 2 * ell + 1.0
L2 = ell * (ell + 1.0)

S = json.loads((RES / "r01_v230_law_length_bound_20261204.json").read_text(encoding="utf-8"))["L1"]["S_bits"]
assert S == 3462944


def sel(lmax):
    return ell <= lmax


def n_modes(lmax):
    return int(g[sel(lmax)].sum())


def rms_of(V, lmax):
    m = sel(lmax)
    return math.sqrt(float((g[m] * V[m]).sum()) / (4 * math.pi))


def rms_error(V, lmax, theta):
    m = sel(lmax)
    return math.sqrt(float((g[m] * np.minimum(theta, V[m])).sum()) / (4 * math.pi))


def bits(V, lmax, theta):
    m = sel(lmax) & (V > theta)
    return float((g[m] * 0.5 * np.log2(V[m] / theta)).sum())


def theta_for_error(V, lmax, e):
    if e >= rms_of(V, lmax):
        return None
    lo, hi = 0.0, float(V[sel(lmax)].max())
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rms_error(V, lmax, mid) < e:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def catalog(V, lmax, e):
    th = theta_for_error(V, lmax, e)
    return None if th is None else bits(V, lmax, th)


def beam2(fwhm_arcmin, extra_sigma2=0.0):
    s = math.radians(fwhm_arcmin / 60.0) / math.sqrt(8 * math.log(2))
    return np.exp(-L2 * (s * s + extra_sigma2))


def noise(level_muK_deg, factor=1.0):
    return (factor * level_muK_deg * math.pi / 180.0) ** 2      # muK^2 sr


def info_single(nu, lmax=LMAX, factor=1.0, extra=0.0):
    fw, lev = CHANNELS[nu]
    m = sel(lmax)
    return float((g[m] * 0.5 * np.log2(1 + beam2(fw, extra)[m] * C[m] / noise(lev, factor))).sum())


def n_eff(chs, factor=1.0, extra=0.0):
    w = np.zeros_like(C)
    for nu in chs:
        fw, lev = CHANNELS[nu]
        w += beam2(fw, extra) / noise(lev, factor)
    return 1.0 / w


def info_joint(chs, lmax=LMAX, factor=1.0, extra=0.0):
    m = sel(lmax)
    return float((g[m] * 0.5 * np.log2(1 + C[m] / n_eff(chs, factor, extra)[m])).sum())


N_COEF = n_modes(LMAX)
M_GROUPS = int(sel(LMAX).sum())
assert N_COEF == 6254997 and M_GROUPS == 2499
LOG2N = math.log2(N_COEF)
TERMS_PAPER = 5.5 * M_GROUPS * LOG2N           # the count of the paper for the model sky (310,304 bits)
p(f"Inputs: best-fit spectrum of the Planck 2018 release (sha256 checked); n = {N_COEF}, m = {M_GROUPS}, log2 n = {LOG2N:.4f}; "
  f"S = {S} bits; 5.5 m log2 n = {TERMS_PAPER:.0f} bits; rms of the model sky in the band = {rms_of(C, LMAX):.2f} muK")
p()

# ------------------------------------------------------------------------------------------- R-0
p("R-0  Channels (Planck 2018 results I, Table 4): FWHM [arcmin], noise level [muK deg] -> N [muK^2 sr], rms of the noise in 2 <= l <= 2500 [muK], b_l^2 at l = 1000, 2000, 2500")
record["R0"] = {}
for nu, (fw, lev) in CHANNELS.items():
    N = noise(lev)
    b2 = beam2(fw)
    rn = math.sqrt(N_COEF * N / (4 * math.pi))
    p(f"     {nu:3d} GHz: FWHM {fw:5.2f}, level {lev:4.2f} ({lev * 60:.1f} muK arcmin) -> N = {N:.4e}, noise rms = {rn:6.2f}; "
      f"b^2 = {b2[ell == 1000][0]:.4f}, {b2[ell == 2000][0]:.4e}, {b2[ell == 2500][0]:.4e}")
    record["R0"][str(nu)] = {"fwhm_arcmin": fw, "noise_muK_deg": lev, "N_muK2_sr": N, "noise_rms_band_muK": rn}
p()

# ------------------------------------------------------------------------------------------- R-3 (needed below)
def per_group_count(n_delta):
    """bits per group of the description of the box (Appendix A, closing paragraph, as it stands since v2.2):
    the number beta_j, at most 5 log2 n + (1/2) log2(n Delta) + 2 bits; one bit for membership; one for rounding.
    [Corrected after the first run of this script (03:03): the formula first written here was that of v2.1 and gave one
    bit less; the check below, against the numbers of Appendix C, was added with the correction.]"""
    return 5 * LOG2N + 0.5 * math.log2(n_delta) + 2 + 2


# the count must reproduce the numbers of Appendix C for the model sky: 123.6, 122.0, 120.3, 118.7 bits at 30, 10, 3, 1 muK
for _e, _want in ((30.0, 123.6), (10.0, 122.0), (3.0, 120.3), (1.0, 118.7)):
    assert abs(per_group_count(4 * math.pi * _e * _e) - _want) < 0.05, (_e, per_group_count(4 * math.pi * _e * _e))


# ------------------------------------------------------------------------------------------- R-1
p("R-1  The record of one channel: V_l = b_l^2 C_l + N (Theorem 9 applies as it stands)")
record["R1"] = {}
ERRS = (30.0, 20.0, 15.0, 10.0, 5.0, 3.0, 1.0)
for nu in CMB3:
    fw, lev = CHANNELS[nu]
    N = noise(lev)
    V = beam2(fw) * C + N
    rms_rec = rms_of(V, LMAX)
    rms_noise = math.sqrt(N_COEF * N / (4 * math.pi))
    I = info_single(nu)
    at_noise = bits(V, LMAX, N)                 # water level N: every group is described (V_l > N)
    assert abs(at_noise - I) < 1e-6 * I
    assert abs(rms_error(V, LMAX, N) - rms_noise) < 1e-9 * rms_noise
    cat = {e: catalog(V, LMAX, e) for e in ERRS}
    th1 = theta_for_error(V, LMAX, 1.0)
    below = I + 0.5 * N_COEF * math.log2(N / th1)
    assert th1 < N and abs(cat[1.0] - below) < 1e-6 * below
    pg = per_group_count(N_COEF * N)
    terms = pg * M_GROUPS

    def crossing(target):
        lo, hi = 0.2, rms_rec * 0.999          # W - terms decreases with the error
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if catalog(V, LMAX, mid) - TERMS_PAPER > target:
                lo = mid
            else:
                hi = mid
        return math.sqrt(lo * hi)
    e1, e2 = crossing(S), crossing(2 * S)
    p(f"     {nu} GHz: rms of the record {rms_rec:.2f} muK; noise rms {rms_noise:.3f} muK")
    p("        catalog of the record [bits] at map errors " + ", ".join(f"{e:g}: {cat[e]:.4e}" for e in ERRS))
    p(f"        at the noise level (map error {rms_noise:.3f} muK): {at_noise:.6e} bits = mutual information I = {I:.6e} (equal by the formula; checked)")
    p(f"        ratio I / S = {I / S:.3f}; (I - 5.5 m log2 n) / S = {(I - TERMS_PAPER) / S:.3f}; per-group count at the noise level "
      f"{pg:.1f} bits (5.5 log2 n = {5.5 * LOG2N:.1f}), total {terms:.0f} bits")
    p(f"        below the noise level: catalog = I + (n/2) log2(N/D); at 1 muK: {cat[1.0]:.4e} = {I:.4e} + {cat[1.0] - I:.4e} bits of noise "
      f"(one more bit per coefficient, {N_COEF} bits, for each halving of the error)")
    p(f"        W_rec - 5.5 m log2 n exceeds S below {e1:.2f} muK and 2 S below {e2:.2f} muK")
    record["R1"][str(nu)] = {"rms_record_muK": rms_rec, "noise_rms_muK": rms_noise, "catalog_bits": {str(e): cat[e] for e in ERRS},
                             "I_bits": I, "I_over_S": I / S, "I_minus_terms_over_S": (I - TERMS_PAPER) / S,
                             "per_group_count_at_noise": pg, "noise_bits_at_1muK": cat[1.0] - I,
                             "exceeds_S_below_muK": e1, "exceeds_2S_below_muK": e2}
p()

# ------------------------------------------------------------------------------------------- R-2
p("R-2  The three channels together (100, 143, 217 GHz), co-added with inverse-noise weights, in units of the co-added noise")
Ne = n_eff(CMB3)
I3 = info_joint(CMB3)
ranges = [(2, 500), (501, 1000), (1001, 1500), (1501, 2000), (2001, 2500)]
split = {}
for a, b in ranges:
    m = (ell >= a) & (ell <= b)
    split[f"{a}-{b}"] = (float((g[m] * 0.5 * np.log2(1 + C[m] / Ne[m])).sum()), int(g[m].sum()))
snr = C / Ne
l_cross = int(ell[np.argmax(snr < 1.0)])
assert np.all(snr[ell < l_cross] >= 1.0)
Dpost = C * Ne / (C + Ne)
rms_post = rms_of(Dpost, LMAX)
w_same_error = catalog(C, LMAX, rms_post)
assert w_same_error <= I3
pg3 = per_group_count(N_COEF * 1.0)
terms3 = pg3 * M_GROUPS
V_white = 1 + C / Ne                           # the co-added record in noise units
assert abs(bits(V_white, LMAX, 1.0) - I3) < 1e-6 * I3
p(f"     I_3 = sum (2l+1)(1/2) log2(1 + C_l/N_eff,l) = {I3:.6e} bits = {I3 / N_COEF:.3f} bits per coefficient")
p("     split over l: " + "; ".join(f"{k}: {v[0]:.4e} bits ({v[0] / v[1]:.2f} per coefficient)" for k, v in split.items()))
p(f"     C_l falls below N_eff,l at l = {l_cross}; C_l/N_eff,l at l = 2, 500, 1000, 1500, 2000, 2500: "
  + ", ".join(f"{snr[ell == x][0]:.3g}" for x in (2, 500, 1000, 1500, 2000, 2500)))
p(f"     the record fixes the map of these multipoles to an rms error of {rms_post:.2f} muK (posterior variance); "
  f"the catalog of the model sky at that rms error (reverse water-filling) is {w_same_error:.4e} bits <= I_3")
p(f"     ratios: I_3 / S = {I3 / S:.3f}; counted error terms in noise units: {pg3:.1f} bits per group ({pg3 / LOG2N:.2f} log2 n), "
  f"total {terms3:.0f} bits = {100 * terms3 / I3:.1f}% of I_3; (I_3 - terms) / S = {(I3 - terms3) / S:.3f}")
record["R2"] = {"I3_bits": I3, "bits_per_coefficient": I3 / N_COEF, "split": {k: v[0] for k, v in split.items()},
                "l_where_C_equals_Neff": l_cross, "posterior_rms_muK": rms_post, "model_sky_catalog_at_that_error": w_same_error,
                "I3_over_S": I3 / S, "per_group_count_noise_units": pg3, "terms_bits": terms3,
                "I3_minus_terms_over_S": (I3 - terms3) / S}
p()

# ------------------------------------------------------------------------------------------- R-3
p("R-3  The counted error terms per group, 5 log2 n + (1/2) log2(n Delta) + 4 bits (checked against the numbers of Appendix C for the model sky)")
p(f"     noise units, Delta = 1: {pg3:.2f} bits = {pg3 / LOG2N:.3f} log2 n; total {terms3:.0f} bits (the paper's 5.5 m log2 n = {TERMS_PAPER:.0f})")
for nu in CMB3:
    pgn = per_group_count(N_COEF * noise(CHANNELS[nu][1]))
    p(f"     {nu} GHz in muK at the noise level: {pgn:.2f} bits = {pgn / LOG2N:.3f} log2 n")
record["R3"] = {"noise_units_per_group": pg3, "noise_units_total": terms3, "paper_total": TERMS_PAPER}
p()

# ------------------------------------------------------------------------------------------- R-4
p("R-4  Dependence on the idealization (mutual information, bits; ratio to S)")
PIX_SIDE = math.sqrt(4 * math.pi / (12 * 2048 ** 2))          # rad; Nside 2048
PIX_SIGMA2 = PIX_SIDE ** 2 / 12.0                              # a Gaussian window that stands in for a square pixel
variants = {
    "100 GHz alone": info_single(100), "143 GHz alone": info_single(143), "217 GHz alone": info_single(217),
    "143 + 217": info_joint((143, 217)), "100 + 143 + 217 (the number used)": I3,
    "seven channels, 30 to 353 GHz": info_joint(tuple(CHANNELS)),
    "three channels, noise levels 10% higher": info_joint(CMB3, factor=1.1),
    "three channels, noise levels 10% lower": info_joint(CMB3, factor=0.9),
    "three channels, with a pixel window (Gaussian stand-in, side 1.72 arcmin)": info_joint(CMB3, extra=PIX_SIGMA2),
    "three channels, lmax = 2000": info_joint(CMB3, lmax=2000),
    "three channels, lmax = 2508 (end of the file)": info_joint(CMB3, lmax=2508),
}
for k, v in variants.items():
    p(f"     {k}: {v:.4e} ({v / S:.3f} S; {100 * (v / I3 - 1):+.1f}% against the number used)")
p(f"     pixel side {math.degrees(PIX_SIDE) * 60:.3f} arcmin; window b_pix^2 at l = 2500: {math.exp(-2500 * 2501 * PIX_SIGMA2):.3f}")
# multipoles above 2500 (the spectrum file ends at 2508): an upper bound on what they would add, assuming only that
# C_l <= C_2500 there (the spectrum falls in the damping tail); N_eff is computed exactly from the instrument numbers
C2500 = float(C[ell == 2500][0])
lt = np.arange(2501, 20001, dtype=float)
w_t = np.zeros_like(lt)
for nu in CMB3:
    fw, lev = CHANNELS[nu]
    s = math.radians(fw / 60.0) / math.sqrt(8 * math.log(2))
    w_t += np.exp(-lt * (lt + 1.0) * s * s) / noise(lev)
tail = float(((2 * lt + 1) * 0.5 * np.log2(1 + C2500 * w_t)).sum())
p(f"     multipoles 2501 to 20000, if C_l <= C_2500 = {C2500:.3e} muK^2: at most {tail:.3e} bits more ({100 * tail / I3:.1f}% of I_3)")
variants["upper bound on the contribution of l > 2500"] = tail
record["R4"] = variants

RES.mkdir(exist_ok=True)
(RES / "r01_v250_record_catalog_20261204.txt").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
(RES / "r01_v250_record_catalog_20261204.json").write_text(json.dumps(record, indent=1), encoding="utf-8", newline="\n")
