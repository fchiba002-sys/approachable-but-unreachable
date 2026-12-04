# -*- coding: utf-8 -*-
"""Paper v2.8: the three figures drawn again, with nothing new computed. CPU only, about ten seconds.

Why (2026-12-04, after the pre-submission review of paper v2.7)
  - The legend of the figure of the exchange law (fig_exchange_v024) named its dashed curve by the number that the exchange
    law had in an early version of the paper. The legend now names the curve by its formula; the caption of the paper says
    which theorem it is. No figure carries the number of a statement any more.
  - The figure of the causal structure (fig_causal_v06) had its lettering in Type 3 fonts. All three figures are now written
    with TrueType fonts (pdf.fonttype 42) in Arial, or in the first sans-serif font of the list FONTS that is installed.

What is drawn is what the earlier scripts drew, from the same inputs and with the same checks:
  Figure 1 (fig_exchange_v280): as in r01_v024_figures_20261201.py, from calc/results/r01_v012_markov_rd.json;
  Figure 2 (fig_sky_v280):      as in r01_v230_fig_sky_20261204.py, from the best-fit spectrum of the Planck 2018 release and
                                from calc/results/r01_v230_law_length_bound_20261204.json;
  Figure 3 (fig_causal_v280):   as in part V19 of r01_v06.py (conformal diagram of flat LambdaCDM), with its numbers compared
                                with those recorded in calc/results/r01_v06.txt.
The earlier figure files are left as they are.

usage: python -I -X utf8 calc/r01_v280_figures_20261204.py
output: figures/fig_exchange_v280, fig_sky_v280, fig_causal_v280 (.pdf and .png);
        calc/results/r01_v280_figures_20261204.txt
"""
import hashlib
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "calc" / "results"
FIG_DIR = ROOT / "figures"
F_THEORY = ROOT / "calc" / "data" / "planck2018" / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
SHA_THEORY = "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51"

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
FONTS = ("Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans")

out = []


def p(s=""):
    out.append(s)
    print(s)


def pick_font():
    for name in FONTS:
        try:
            fm.findfont(name, fallback_to_default=False)
            return name
        except ValueError:
            continue
    raise SystemExit("none of the fonts of the list FONTS is installed")


FONT = pick_font()
RC_FONT = {"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": FONT, "mathtext.fontset": "custom", "mathtext.rm": FONT,
           "mathtext.it": FONT + ":italic", "mathtext.bf": FONT + ":bold", "mathtext.sf": FONT, "mathtext.fallback": "cm"}
RC_SMALL = dict(RC_FONT, **{"font.size": 8.5, "axes.labelsize": 9, "legend.fontsize": 8})
p(f"font of the lettering: {FONT} (TrueType, pdf.fonttype 42)")


def h2(x):
    x = np.asarray(x, dtype=float)
    y = np.zeros_like(x)
    m = (x > 0) & (x < 1)
    y[m] = -(x[m] * np.log2(x[m]) + (1 - x[m]) * np.log2(1 - x[m]))
    return y


def h2s(x):
    return float(h2(np.array([x]))[0])


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
        ax.spines[s].set_linewidth(0.8)
    ax.tick_params(colors=MUTED, labelsize=8, width=0.8, length=3)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


# ------------------------------------------------------------------------------------------ Figure 1
def figure_exchange():
    mk = json.loads((RES / "r01_v012_markov_rd.json").read_text(encoding="utf-8"))
    rows = sorted((r for r in mk["markov"] if r["L"] == 16 and abs(r["q"] - 0.1) < 1e-12), key=lambda r: r["rho"])
    assert len(rows) == 4
    hrate = rows[0]["entropy_rate_h"]
    assert abs(hrate - h2s(0.1)) < 1e-9          # the entropy rate of the symmetric Markov chain is h2(0.1)
    p("Figure 1 (fig_exchange_v280): the exchange law")
    for r in rows:
        assert r["lower_R_mu_WZ"] <= r["upper_R_mu"]
        assert r["lower_R_mu_WZ"] > hrate - h2s(r["rho"])      # the exact curve lies above the bound h - h2(rho)
        p(f"  Markov chain (L = 16): rho = {r['rho']:.4f}  lower {r['lower_R_mu_WZ']:.4f}  upper {r['upper_R_mu']:.4f}  "
          f"bound h - h2(rho) = {hrate - h2s(r['rho']):.4f}")
    with plt.rc_context(RC_SMALL):
        fig, ax = plt.subplots(figsize=(5.4, 3.5))
        style(ax)
        x = np.linspace(1e-6, 0.5, 2001)
        ax.plot(x, 1 - h2(x), color=BLUE, lw=2, label="fair-coin facts")
        xb = np.linspace(1e-6, 0.2, 801)
        ax.plot(xb, h2s(0.2) - h2(xb), color=ORANGE, lw=2, label=r"independent facts, $\theta = 0.2$")
        xm = np.linspace(1e-6, 0.1, 401)
        ax.plot(xm, hrate - h2(xm), color=AQUA, lw=2, ls=(0, (4, 2)),
                label=r"Markov chain: bound $\mathrm{h}(\mu) - \mathrm{h}_2(\rho)$")
        rr = np.array([r["rho"] for r in rows])
        lo = np.array([r["lower_R_mu_WZ"] for r in rows])
        up = np.array([r["upper_R_mu"] for r in rows])
        ax.vlines(rr, lo, up, color=AQUA, lw=2)
        ax.plot(rr, up, ls="none", marker="_", ms=9, mew=2, color=AQUA)
        ax.plot(rr, lo, ls="none", marker="_", ms=9, mew=2, color=AQUA, label=r"Markov chain: bounds on $R_\mu(\rho)$")
        ax.set_xlim(0, 0.5)
        ax.set_ylim(0, 1.02)
        ax.set_xlabel(r"density of slits $\rho$")
        ax.set_ylabel("bits per question that must be held")
        leg = ax.legend(frameon=False, loc="upper right", handlelength=2.6)
        for t in leg.get_texts():
            t.set_color(INK)
        fig.tight_layout()
        fig.savefig(FIG_DIR / "fig_exchange_v280.pdf")
        fig.savefig(FIG_DIR / "fig_exchange_v280.png", dpi=220)
        plt.close(fig)
    p(f"  check: 1 - h2(0.1) = {1 - h2s(0.1):.4f}; h2(0.2) = {h2s(0.2):.4f}")
    p("  wrote fig_exchange_v280.pdf and .png")


# ------------------------------------------------------------------------------------------ Figure 2
def figure_sky():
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

    params = [(0.120, 0.001), (0.0224, 0.0001), (0.965, 0.004), (0.054, 0.007), (1.0411, 0.0003), (0.811, 0.006)]
    law = sum(math.log2(v / e) for v, e in params)
    assert abs(law - 44.4) < 0.05
    S = json.loads((RES / "r01_v230_law_length_bound_20261204.json").read_text(encoding="utf-8"))["L1"]["S_bits"]
    assert S == 3462944
    w10 = bits(2500, theta_for_error(2500, 10.0))
    w1 = bits(2500, theta_for_error(2500, 1.0))
    assert abs(w10 - 7.786e6) < 2e3 and abs(w1 - 2.842e7) < 1e4, (w10, w1)

    with plt.rc_context(RC_SMALL):
        fig, ax = plt.subplots(figsize=(5.4, 3.5))
        style(ax)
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
        ax.text(0.33, law * 1.6, f"six parameters of the law at their measured precision ({law:.0f} bits)", fontsize=7.5,
                color=INK)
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
        fig.savefig(FIG_DIR / "fig_sky_v280.pdf")
        fig.savefig(FIG_DIR / "fig_sky_v280.png", dpi=220)
        plt.close(fig)
    p("Figure 2 (fig_sky_v280): the catalog of the microwave sky")
    p(f"  catalog for lmax = 500, 1500, 2500; lines at {law:.1f} bits (six parameter values) and at S = {S} bits "
      f"(compressed source of a public code); check: W(10 muK) = {w10:.4e}, W(1 muK) = {w1:.4e} for lmax = 2500")
    p("  wrote fig_sky_v280.pdf and .png")


# ------------------------------------------------------------------------------------------ Figure 3
def figure_causal():
    mp.mp.dps = 30
    c = mp.mpf("299792458")
    Mpc = mp.mpf("3.0856775814913673e22")
    Gly = c * mp.mpf("365.25") * 86400 * mp.mpf("1e9")      # 1 Gly (Julian years)
    H0 = mp.mpf("67.4") * 1000 / Mpc
    Om, OL, Or = mp.mpf("0.3153"), mp.mpf("0.6847"), mp.mpf("9.1e-5")
    dH = c / H0

    def inv_a2E(a):
        return 1 / mp.sqrt(Or + Om * a + OL * a**4)

    eta0 = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-4"), mp.mpf("1e-2"), 1]) / Gly
    d_eh = dH * mp.quad(inv_a2E, [1, 10, 100, mp.inf]) / Gly
    eta_inf = eta0 + d_eh
    eta_eps = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-5"), mp.mpf("1e-3")]) / Gly
    e0, einf, eeps = float(eta0), float(eta_inf), float(eta_eps)
    # the numbers recorded by r01_v06.py (calc/results/r01_v06.txt)
    assert abs(e0 - 46.1202) < 1e-4 and abs(float(d_eh) - 16.681) < 1e-3 and abs(einf - 62.8012) < 1e-4
    assert abs(eeps - 0.977045) < 1e-6 and abs(einf + eeps - 63.7782) < 1e-4
    zL, zR = 64.0, 66.0
    assert zL > einf + eeps, "the region Z does not satisfy the condition"
    gap = (zL + eeps) - einf
    gap2 = min((zL - (eeps - eta)) - (einf - eta) for eta in [eeps * k / 100 for k in range(1, 101)])
    assert abs(gap - 2.176) < 1e-3 and abs(gap2 - 0.241) < 1e-3

    with plt.rc_context(RC_FONT):
        fig, ax = plt.subplots(figsize=(6.4, 5.4))
        xmax, ymax = 80.0, einf          # conformal time ends at eta_inf (the future boundary)
        # J^-(X)
        ax.fill([0, einf, 0], [0, 0, einf], color="#9ecae1", alpha=0.55, lw=0)
        ax.plot([einf, 0], [0, einf], color="#3182bd", lw=1.4)
        ax.text(9.0, 14.0, r"$J^-(X)$", fontsize=12, color="#08519c")
        ax.text(27.0, 33.2, "event horizon of $X$", fontsize=8, color="#08519c", rotation=-45, rotation_mode="anchor")
        # the worldline of the observer and the future boundary
        ax.plot([0, 0], [0, einf], color="black", lw=2.2)
        ax.text(1.2, 52.0, r"$X$", fontsize=12)
        ax.plot([0, xmax], [einf, einf], color="black", lw=0.8)
        ax.text(xmax - 0.5, einf - 2.2, rf"future boundary $\eta = \eta_\infty = {einf:.1f}$ Gly", fontsize=8, ha="right")
        # today, and the past light cone of today
        ax.plot([0, xmax], [e0, e0], color="gray", lw=0.8, ls="--")
        ax.plot([e0, 0], [0, e0], color="gray", lw=1.0, ls=":")
        ax.text(xmax - 0.5, e0 + 0.8, rf"today ($\eta_0 = {e0:.1f}$ Gly)", fontsize=8, ha="right", color="dimgray")
        # the early Cauchy surface
        ax.plot([0, xmax], [eeps, eeps], color="#636363", lw=0.8)
        ax.text(27.0, eeps + 0.8, rf"Cauchy surface $\eta = \eta_\varepsilon = {eeps:.2f}$ Gly ($a = 10^{{-3}}$)", fontsize=8,
                ha="center", color="#404040")
        # J^+(Z) (its right part leaves the figure)
        top = ymax
        ax.fill([zL, zR, zR + (top - eeps), zL - (top - eeps)], [eeps, eeps, top, top], color="#fcbba1", alpha=0.6, lw=0)
        ax.plot([zL, zL - (top - eeps)], [eeps, top], color="#de2d26", lw=1.2)
        ax.text(40.0, 50.0, r"$J^+(Z)$", fontsize=12, color="#a50f15")
        # J^-(Z)
        ax.fill([zL, zR, zR + eeps, zL - eeps], [eeps, eeps, 0, 0], color="#fcbba1", alpha=0.9, lw=0)
        # Z
        ax.plot([zL, zR], [eeps, eeps], color="#a50f15", lw=4)
        ax.annotate(r"$Z$" + "\n" + rf"($\chi > {einf + eeps:.2f}$ Gly)", xy=((zL + zR) / 2, eeps + 0.3),
                    xytext=(67.5, 5.5), fontsize=8, color="#a50f15", ha="left",
                    arrowprops=dict(arrowstyle="->", color="#a50f15", lw=0.8))
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, ymax)
        ax.set_aspect("equal")
        ax.set_xlabel(r"comoving distance $\chi$ from $X$ (Gly)")
        ax.set_ylabel(r"conformal time $\eta$ (Gly)")
        fig.tight_layout()
        fig.savefig(FIG_DIR / "fig_causal_v280.pdf")
        fig.savefig(FIG_DIR / "fig_causal_v280.png", dpi=200)
        plt.close(fig)
    p("Figure 3 (fig_causal_v280): conformal diagram of flat LambdaCDM")
    p(f"  eta_0 = {e0:.4f} Gly, event horizon today = {float(d_eh):.3f} Gly, eta_inf = {einf:.4f} Gly, "
      f"eta_eps (a = 1e-3) = {eeps:.6f} Gly; condition on Z: chi > {einf + eeps:.4f} Gly; "
      f"distances between the boundaries: {gap:.3f} and {gap2:.3f} Gly (as recorded by r01_v06.py)")
    p("  wrote fig_causal_v280.pdf and .png")


figure_exchange()
figure_sky()
figure_causal()
RES.mkdir(exist_ok=True)
(RES / "r01_v280_figures_20261204.txt").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
