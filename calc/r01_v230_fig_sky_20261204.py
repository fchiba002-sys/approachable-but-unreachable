# -*- coding: utf-8 -*-
"""Paper v2.3, Figure "The catalog of the microwave sky": the figure of v2.0 with one more reference line. CPU only, seconds.

What is drawn (fixed before running, 2026-12-04)
  - the three curves of fig_sky_v200 (reverse water-filling of Theorem 10 with the best-fit spectrum of the Planck 2018 release,
    for lmax = 500, 1500 and 2500), computed in the same way as in r01_v200_cmb_catalog_20261203.py;
  - the horizontal line of the six parameter values (44.4 bits; the six numbers of the abstract of Planck 2018 VI);
  - new: a horizontal line at the upper bound on the length of the whole law, the compressed source of a public code
    (S of r01_v230_law_length_bound_20261204.py, read from its result file).
Colours and line styles are those of fig_sky_v200. The script checks that its curve for lmax = 2500 reproduces the numbers of
the paper (7.79e6 bits at 10 muK, 2.84e7 bits at 1 muK).

usage: python -I -X utf8 calc/r01_v230_fig_sky_20261204.py
output: figures/fig_sky_v230.pdf and .png; calc/results/r01_v230_fig_sky_20261204.txt
"""
import hashlib
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "calc" / "results"
FIG_DIR = ROOT / "figures"
F_THEORY = ROOT / "calc" / "data" / "planck2018" / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
SHA_THEORY = "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"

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


def rms_signal(lmax):
    m = ell <= lmax
    return math.sqrt(float((g[m] * C[m]).sum()) / (4 * math.pi))


def rms_error(lmax, theta):
    m = ell <= lmax
    return math.sqrt(float((g[m] * np.minimum(theta, C[m])).sum()) / (4 * math.pi))


def bits(lmax, theta):
    m = (ell <= lmax) & (C > theta)
    return float((g[m] * 0.5 * np.log2(C[m] / theta)).sum())


def theta_for_error(lmax, e):
    lo, hi = 0.0, float(C[ell <= lmax].max())
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rms_error(lmax, mid) < e:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


PARAMS = [(0.120, 0.001), (0.0224, 0.0001), (0.965, 0.004), (0.054, 0.007), (1.0411, 0.0003), (0.811, 0.006)]
law = sum(math.log2(v / e) for v, e in PARAMS)
assert abs(law - 44.4) < 0.05
S = json.loads((RES / "r01_v230_law_length_bound_20261204.json").read_text(encoding="utf-8"))["L1"]["S_bits"]
assert S == 3462944
w10 = bits(2500, theta_for_error(2500, 10.0))
w1 = bits(2500, theta_for_error(2500, 1.0))
assert abs(w10 - 7.786e6) < 2e3 and abs(w1 - 2.842e7) < 1e4, (w10, w1)

plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 9, "legend.fontsize": 8, "pdf.fonttype": 42,
                     "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
fig, ax = plt.subplots(figsize=(5.4, 3.5))
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(MUTED)
    ax.spines[s].set_linewidth(0.8)
ax.tick_params(colors=MUTED, labelsize=8, width=0.8, length=3)
ax.grid(True, color=GRID, linewidth=0.8)
ax.set_axisbelow(True)
es = np.geomspace(0.3, 100.0, 140)
for lmax, col, ls in ((2500, BLUE, "-"), (1500, ORANGE, (0, (5, 2))), (500, AQUA, (0, (1.5, 1.5)))):
    s = rms_signal(lmax)
    xs, ys = [], []
    for e in es:
        if e >= 0.98 * s:
            continue
        xs.append(float(e))
        ys.append(bits(lmax, theta_for_error(lmax, float(e))))
    ax.plot(xs, ys, color=col, lw=2, ls=ls, label=rf"catalog, $\ell \leq {lmax}$")
ax.axhline(S, color=INK, lw=1.2, ls=(0, (6, 2, 1.5, 2)))
ax.text(95, S * 1.45, "upper bound on the whole law:\ncompressed source of a public code\n"
        + r"($3.5 \times 10^6$ bits)", fontsize=7.5, color=INK, ha="right", va="bottom", linespacing=1.25)
ax.axhline(law, color=INK, lw=1.2, ls=(0, (3, 2)))
ax.text(0.33, law * 1.6, f"six parameters of the law at their measured precision ({law:.0f} bits)", fontsize=7.5, color=INK)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.3, 100)
ax.set_ylim(10, 3e8)
ax.set_xlabel(r"rms error of the reproduced map ($\mu$K)")
ax.set_ylabel("bits")
leg = ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.01, 0.16))
for t in leg.get_texts():
    t.set_color(INK)
fig.tight_layout()
fig.savefig(FIG_DIR / "fig_sky_v230.pdf")
fig.savefig(FIG_DIR / "fig_sky_v230.png", dpi=220)
msg = (f"wrote fig_sky_v230.pdf and .png: catalog for lmax = 500, 1500, 2500; lines at {law:.1f} bits (six parameter values) "
       f"and at S = {S} bits (compressed source of a public code); check: W(10 muK) = {w10:.4e}, W(1 muK) = {w1:.4e} for lmax = 2500")
print(msg)
RES.mkdir(exist_ok=True)
(RES / "r01_v230_fig_sky_20261204.txt").write_text(msg + "\n", encoding="utf-8", newline="\n")
