# -*- coding: utf-8 -*-
"""Paper v2.5, Figure "The catalog of the microwave sky": the figure of v2.3 with the idealized record. CPU only, seconds.

What is drawn (fixed before running, 2026-12-04)
  - everything of fig_sky_v230, unchanged: the three curves of the model sky (lmax = 500, 1500, 2500), the line of the six
    parameter values (44.4 bits) and the line of the upper bound on the whole law (S = 3,462,944 bits);
  - new: the catalog of the idealized record of one channel (143 GHz: Gaussian beam of 7.22 arcmin, white noise of
    0.55 muK deg; Planck 2018 results I, Table 4), V_l = b_l^2 C_l + N, as a function of the map error;
  - new: a circle on that curve at the level of its noise (map error 6.77 muK), where the catalog equals the mutual
    information of sky and record;
  - new: a diamond for the three channels 100, 143 and 217 GHz together: the mutual information I_3 at the rms error
    with which the co-added record fixes the map (8.96 muK).
The numbers of the new marks are read from the result file of r01_v250_record_catalog_20261204.py and recomputed here.
Colours: slots 1 to 3 of the palette as before; the record takes slot 4 (yellow), with its own dash pattern, because
two of the four colours have a contrast below 3:1 against white (checked with the validator of the palette).

usage: python -I -X utf8 calc/r01_v250_fig_sky_20261204.py
output: figures/fig_sky_v250.pdf and .png; calc/results/r01_v250_fig_sky_20261204.txt
"""
import hashlib
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "calc" / "results"
FIG_DIR = ROOT / "figures"
F_THEORY = ROOT / "calc" / "data" / "planck2018" / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
SHA_THEORY = "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51"
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"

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
C = 2 * math.pi * arr[:, 1] / (ell * (ell + 1.0))
g = 2 * ell + 1.0
L2 = ell * (ell + 1.0)


def rms_of(V, lmax):
    m = ell <= lmax
    return math.sqrt(float((g[m] * V[m]).sum()) / (4 * math.pi))


def rms_error(V, lmax, theta):
    m = ell <= lmax
    return math.sqrt(float((g[m] * np.minimum(theta, V[m])).sum()) / (4 * math.pi))


def bits(V, lmax, theta):
    m = (ell <= lmax) & (V > theta)
    return float((g[m] * 0.5 * np.log2(V[m] / theta)).sum())


def theta_for_error(V, lmax, e):
    lo, hi = 0.0, float(V[ell <= lmax].max())
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rms_error(V, lmax, mid) < e:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


PARAMS = [(0.120, 0.001), (0.0224, 0.0001), (0.965, 0.004), (0.054, 0.007), (1.0411, 0.0003), (0.811, 0.006)]
law = sum(math.log2(v / e) for v, e in PARAMS)
assert abs(law - 44.4) < 0.05
S = json.loads((RES / "r01_v230_law_length_bound_20261204.json").read_text(encoding="utf-8"))["L1"]["S_bits"]
assert S == 3462944
w10 = bits(C, 2500, theta_for_error(C, 2500, 10.0))
w1 = bits(C, 2500, theta_for_error(C, 2500, 1.0))
assert abs(w10 - 7.786e6) < 2e3 and abs(w1 - 2.842e7) < 1e4, (w10, w1)

# the idealized record
rec = json.loads((RES / "r01_v250_record_catalog_20261204.json").read_text(encoding="utf-8"))
FWHM, LEVEL = 7.22, 0.55
sb = math.radians(FWHM / 60.0) / math.sqrt(8 * math.log(2))
N143 = (LEVEL * math.pi / 180.0) ** 2
V143 = np.exp(-L2 * sb * sb) * C + N143
n_coef = int(g[ell <= 2500].sum())
noise_rms = math.sqrt(n_coef * N143 / (4 * math.pi))
i143 = bits(V143, 2500, N143)
assert abs(i143 - rec["R1"]["143"]["I_bits"]) < 1.0 and abs(noise_rms - rec["R1"]["143"]["noise_rms_muK"]) < 1e-9
i3, post = rec["R2"]["I3_bits"], rec["R2"]["posterior_rms_muK"]
assert abs(i3 - 9.0037e6) < 1e3 and abs(post - 8.96) < 0.005

plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 9, "legend.fontsize": 7.6, "pdf.fonttype": 42,
                     "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
fig, ax = plt.subplots(figsize=(5.4, 3.7))
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(MUTED)
    ax.spines[s].set_linewidth(0.8)
ax.tick_params(colors=MUTED, labelsize=8, width=0.8, length=3)
ax.grid(True, color=GRID, linewidth=0.8)
ax.set_axisbelow(True)
es = np.geomspace(0.3, 100.0, 140)
handles = []
for lmax, col, ls in ((2500, BLUE, "-"), (1500, ORANGE, (0, (5, 2))), (500, AQUA, (0, (1.5, 1.5)))):
    s = rms_of(C, lmax)
    xs, ys = [], []
    for e in es:
        if e >= 0.98 * s:
            continue
        xs.append(float(e))
        ys.append(bits(C, lmax, theta_for_error(C, lmax, float(e))))
    (h,) = ax.plot(xs, ys, color=col, lw=2, ls=ls, label=rf"model sky, $\ell \leq {lmax}$")
    handles.append(h)
s = rms_of(V143, 2500)
xs = [float(e) for e in es if e < 0.98 * s]
ys = [bits(V143, 2500, theta_for_error(V143, 2500, e)) for e in xs]
(h,) = ax.plot(xs, ys, color=YELLOW, lw=2, ls=(0, (4, 1.2, 1, 1.2)), label="idealized record, one channel (143 GHz)")
handles.append(h)
ax.plot([noise_rms], [i143], marker="o", ms=6.5, mfc=YELLOW, mec=SURFACE, mew=1.2, ls="none", zorder=5)
handles.append(Line2D([], [], marker="o", ms=6.5, mfc=YELLOW, mec=SURFACE, mew=1.2, ls="none",
                      label=rf"that record at its noise level ($7.1 \times 10^6$ bits)"))
ax.plot([post], [i3], marker="D", ms=6, mfc=INK, mec=SURFACE, mew=1.2, ls="none", zorder=6)
handles.append(Line2D([], [], marker="D", ms=6, mfc=INK, mec=SURFACE, mew=1.2, ls="none",
                      label=rf"three channels: what the record says about the sky ($9.0 \times 10^6$ bits)"))
ax.axhline(S, color=INK, lw=1.2, ls=(0, (6, 2, 1.5, 2)))
ax.text(95, S * 1.45, "upper bound on the\nwhole law: compressed\nsource of a public code\n"
        + r"($3.5 \times 10^6$ bits)", fontsize=7.5, color=INK, ha="right", va="bottom", linespacing=1.25)   # kept clear of the two marks
ax.axhline(law, color=INK, lw=1.2, ls=(0, (3, 2)))
ax.text(0.33, law * 1.6, f"six parameters of the law at their measured precision ({law:.0f} bits)", fontsize=7.5, color=INK)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.3, 100)
ax.set_ylim(10, 3e8)
ax.set_xlabel(r"rms error of the reproduced map ($\mu$K)")
ax.set_ylabel("bits")
leg = ax.legend(handles=handles, frameon=False, loc="lower left", bbox_to_anchor=(0.01, 0.13), handlelength=2.6, labelspacing=0.35)
for t in leg.get_texts():
    t.set_color(INK)
fig.tight_layout()
fig.savefig(FIG_DIR / "fig_sky_v250.pdf")
fig.savefig(FIG_DIR / "fig_sky_v250.png", dpi=220)
msg = (f"wrote fig_sky_v250.pdf and .png: model sky for lmax = 500, 1500, 2500; lines at {law:.1f} bits and at S = {S} bits; "
       f"idealized record of the 143 GHz channel (circle at its noise level: {noise_rms:.3f} muK, {i143:.4e} bits); "
       f"three channels: {i3:.4e} bits at {post:.2f} muK; check: W(10 muK) = {w10:.4e}, W(1 muK) = {w1:.4e} for the model sky, lmax = 2500")
print(msg)
RES.mkdir(exist_ok=True)
(RES / "r01_v250_fig_sky_20261204.txt").write_text(msg + "\n", encoding="utf-8", newline="\n")
