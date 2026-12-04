"""Checks V19-V20 and the conformal diagram of a flat LambdaCDM universe (comoving distance versus conformal time;
Figure 3 of the paper); the inequality used in the proof of Proposition 15.
Output: calc/results/r01_v06.txt and figures/fig_causal_v06.pdf, figures/fig_causal_v06.png

Usage (from the repository root):  python -X utf8 calc/r01_v06.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp

out = []


def p(s=""):
    print(s)
    out.append(s)


ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"

# ------------------------------------------------------------------ V19
mp.mp.dps = 30
c = mp.mpf("299792458")
Mpc = mp.mpf("3.0856775814913673e22")
Gly = c * mp.mpf("365.25") * 86400 * mp.mpf("1e9")      # 1 Gly（ユリウス年）
H0 = mp.mpf("67.4") * 1000 / Mpc
Om, OL, Or = mp.mpf("0.3153"), mp.mpf("0.6847"), mp.mpf("9.1e-5")
dH = c / H0


def inv_a2E(a):
    return 1 / mp.sqrt(Or + Om * a + OL * a**4)


eta0 = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-4"), mp.mpf("1e-2"), 1]) / Gly
d_eh = dH * mp.quad(inv_a2E, [1, 10, 100, mp.inf]) / Gly
eta_inf = eta0 + d_eh
eta_eps = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-5"), mp.mpf("1e-3")]) / Gly
p("V19 図1（平坦な ΛCDM の共形図）の数値")
p(f"  η_0 = {mp.nstr(eta0, 6)} Gly、事象の地平線（今）= {mp.nstr(d_eh, 6)} Gly、η_∞ = {mp.nstr(eta_inf, 6)} Gly、η_ε（a = 1e-3）= {mp.nstr(eta_eps, 6)} Gly")
p(f"  Z が J^-(X) の因果的な影響の外にあるための条件: χ_Z > η_∞ + η_ε = {mp.nstr(eta_inf + eta_eps, 6)} Gly")

e0, einf, eeps = float(eta0), float(eta_inf), float(eta_eps)
zL, zR = 64.0, 66.0
assert zL > einf + eeps, "Z の位置が条件を満たさない"
# J^+(Z) の左の境界 χ = zL − (η − η_ε) と、J^-(X) の境界 χ = η_∞ − η の差（どの η でも一定）
gap = (zL + eeps) - einf
p(f"  Z = [{zL}, {zR}] Gly: J^+(Z) の左の境界と J^-(X) の境界の、同じ η での距離 = {gap:.3f} Gly（> 0 なら交わらない）")
# J^-(Z) の左の境界 χ = zL − (η_ε − η)（0 < η ≤ η_ε）と J^-(X) の境界 χ = η_∞ − η の差
gap2 = min((zL - (eeps - eta)) - (einf - eta) for eta in [eeps * k / 100 for k in range(1, 101)])
p(f"  J^-(Z) の左の境界と J^-(X) の境界の、0 < η ≤ η_ε での最小の距離 = {gap2:.3f} Gly（> 0 なら交わらない）")

fig, ax = plt.subplots(figsize=(6.4, 5.4))
xmax, ymax = 80.0, einf          # 共形時間は η_∞ で終わる（未来の境界）
# J^-(X)
ax.fill([0, einf, 0], [0, 0, einf], color="#9ecae1", alpha=0.55, lw=0)
ax.plot([einf, 0], [0, einf], color="#3182bd", lw=1.4)
ax.text(9.0, 14.0, r"$J^-(X)$", fontsize=12, color="#08519c")
ax.text(27.0, 33.2, "event horizon of $X$", fontsize=8, color="#08519c", rotation=-45, rotation_mode="anchor")
# 観測者の世界線と未来の境界
ax.plot([0, 0], [0, einf], color="black", lw=2.2)
ax.text(1.2, 52.0, r"$X$", fontsize=12)
ax.plot([0, xmax], [einf, einf], color="black", lw=0.8)
ax.text(xmax - 0.5, einf - 2.2, rf"future boundary $\eta = \eta_\infty = {einf:.1f}$ Gly", fontsize=8, ha="right")
# 今と、今の過去の光円錐
ax.plot([0, xmax], [e0, e0], color="gray", lw=0.8, ls="--")
ax.plot([e0, 0], [0, e0], color="gray", lw=1.0, ls=":")
ax.text(xmax - 0.5, e0 + 0.8, rf"today ($\eta_0 = {e0:.1f}$ Gly)", fontsize=8, ha="right", color="dimgray")
# 初期のコーシー面
ax.plot([0, xmax], [eeps, eeps], color="#636363", lw=0.8)
ax.text(27.0, eeps + 0.8, rf"Cauchy surface $\eta = \eta_\varepsilon = {eeps:.2f}$ Gly ($a = 10^{{-3}}$)", fontsize=8, ha="center", color="#404040")
# J^+(Z)（右は図の外へ）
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
FIG_DIR.mkdir(parents=True, exist_ok=True)
fig.savefig(FIG_DIR / "fig_causal_v06.pdf")
fig.savefig(FIG_DIR / "fig_causal_v06.png", dpi=200)
p("  図を書いた: figures/fig_causal_v06.pdf（と .png）")
p()

# ------------------------------------------------------------------ V20
p("V20 定理2(b) の導出の不等式 c1 log2 n ≤ λn/2 + c1 log2(2 c1/(e λ ln2))（n ≥ 1）")
worst = -math.inf
for c1 in [1.0, 2.0, 4.0, 8.0]:
    for lam in [1.0, 0.5, 1e-1, 1e-3, 1e-6]:
        K = c1 * math.log2(2 * c1 / (math.e * lam * math.log(2)))
        for k in range(0, 400):
            n = 10 ** (k / 20)       # 1 〜 10^20
            slack = (lam * n / 2 + K) - c1 * math.log2(n)
            worst = min(worst, slack) if worst != -math.inf else slack
p(f"  c1 ∈ {{1,2,4,8}}、λ ∈ {{1, 0.5, 0.1, 1e-3, 1e-6}}、n ∈ [1, 1e20] での（右辺 − 左辺）の最小 = {worst:.4g}（≥ 0 なら成り立つ）")
p("  → 等号に近いのは n = 2 c1 / (λ ln 2) の付近。理論どおり、どの組でも右辺が左辺以上")

(ROOT / "calc" / "results" / "r01_v06.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
