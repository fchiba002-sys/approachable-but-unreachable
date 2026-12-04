# -*- coding: utf-8 -*-
"""Figure 1 of the paper (the exchange law), drawn from the stored output of r01_v012_markov_rd.py.
In this repository the script ends after this figure: its second part drew a figure for experiments that are no longer in the paper.
Output: figures/fig_exchange_v024.pdf, .png

The header below was written during the work and is kept as it was, apart from internal labels of the working
sessions. It uses the numbers that the statements had when it was written (README.md gives the present numbers).
Usage (from the repository root):  python -X utf8 calc/r01_v024_figures_20261201.py

論文 v0.24（英語版）の図 2・図 3 を、すでにある結果のファイルから描く。新しい計算や学習はしない（CPU だけ。数秒）。

図 2（fig_exchange_v024）: 交換則の曲線。1 問あたりに持たなければならないビット数を、スリットの密度 rho の関数として。
  - 公平なコイン: 1 - h2(rho)（系7(a)、theta = 1/2）
  - 独立な事実、theta = 0.2: h2(0.2) - h2(rho)（rho <= 0.2。系7(a)）
  - 対称なマルコフ連鎖（値が変わる確率 0.1）: 定理7 の下界 h - h2(rho)（破線）と、
    正確な曲線 R_mu(rho)（定理7'）の上界・下界（calc/results/r01_v012_markov_rd.json の L = 16 の 4 点）
図 3（fig_sources_v024）:
  (a) 実験 2F（四つめの実験）の、いちばん大きいネット（幅 64・8 ビット）。負荷ごとの、覚えた量。
      数え方 2 通り（確率から・スリットから）× 事実の源 2 通り（公平なコイン・theta = 0.1）。
  (b) 実験 2G（五つめの実験）の 36 個の組。スリットの密度の「予測 − 実測」を、実測に対して。
      模型（X''-b）と、三つめの実験の予測 rho_X、その相手 rho_N・rho_M。

色は、既定のパレットの 1〜3 番（#2a78d6、#eb6834、#1baf7a。validate_palette.js の全組の点検に合格）と、
無彩色。色だけに頼らないように、線の種類と印の形も変えてある。

使い方: python -X utf8 calc\\r01_v024_figures_20261201.py
出力: figures/fig_exchange_v024.pdf・.png、
      描いた数字の控え calc/results/r01_v024_figures_20261201.txt
"""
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

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"

out = []


def p(s=""):
    out.append(s)
    print(s)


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


plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 9, "legend.fontsize": 8, "pdf.fonttype": 42,
                     "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})

# ---------------------------------------------------------------------------------------------- 図 2
p("図 2（fig_exchange_v024）: 交換則の曲線")
mk = json.loads((RES / "r01_v012_markov_rd.json").read_text(encoding="utf-8"))
rows = sorted((r for r in mk["markov"] if r["L"] == 16 and abs(r["q"] - 0.1) < 1e-12), key=lambda r: r["rho"])
assert len(rows) == 4
hrate = rows[0]["entropy_rate_h"]
assert abs(hrate - h2s(0.1)) < 1e-9          # 対称なマルコフ連鎖のエントロピー率は h2(0.1)
for r in rows:
    assert r["lower_R_mu_WZ"] <= r["upper_R_mu"]
    assert r["lower_R_mu_WZ"] > hrate - h2s(r["rho"])          # 正確な曲線は、定理7 の下界より上にある
    p(f"  マルコフ連鎖（L = 16）: rho = {r['rho']:.4f}  下界 {r['lower_R_mu_WZ']:.4f}  上界 {r['upper_R_mu']:.4f}  "
      f"定理7 の下界 h - h2(rho) = {hrate - h2s(r['rho']):.4f}")

fig, ax = plt.subplots(figsize=(5.4, 3.5))
style(ax)
x = np.linspace(1e-6, 0.5, 2001)
ax.plot(x, 1 - h2(x), color=BLUE, lw=2, label="fair-coin facts")
xb = np.linspace(1e-6, 0.2, 801)
ax.plot(xb, h2s(0.2) - h2(xb), color=ORANGE, lw=2, label=r"independent facts, $\theta = 0.2$")
xm = np.linspace(1e-6, 0.1, 401)
ax.plot(xm, hrate - h2(xm), color=AQUA, lw=2, ls=(0, (4, 2)), label="Markov chain: bound of Theorem 7")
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
fig.savefig(FIG_DIR / "fig_exchange_v024.pdf")
fig.savefig(FIG_DIR / "fig_exchange_v024.png", dpi=220)
plt.close(fig)
p(f"  点検: 公平なコインの rho = 0.1 での値 1 - h2(0.1) = {1 - h2s(0.1):.4f}、theta = 0.2 の rho = 0 での値 h2(0.2) = {h2s(0.2):.4f}")
p("  書いた: figures/fig_exchange_v024.pdf（と .png）")
p()

(RES / "r01_v024_figures_20261201.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
