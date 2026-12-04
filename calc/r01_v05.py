"""Checks V16-V18: uncertainty of I_max from Omega_Lambda h^2 (Planck 2018 VI, eq. 15); conformal distances used in
Assumption G (flat LambdaCDM); dependence of the logarithmic term of Proposition 15 on delta.
Output: calc/results/r01_v05.txt

Usage (from the repository root):  python -X utf8 calc/r01_v05.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import math
from pathlib import Path

import mpmath as mp

out = []


def p(s=""):
    print(s)
    out.append(s)


mp.mp.dps = 30
c = mp.mpf("299792458")
hbar = mp.mpf("1.054571817e-34")
G = mp.mpf("6.67430e-11")
Mpc = mp.mpf("3.0856775814913673e22")
ly = mp.mpf("9.4607304725808e15")
Gly = ly * 10**9
lP2 = hbar * G / c**3
LN2 = mp.log(2)
H100 = 100 * 1000 / Mpc  # 100 km/s/Mpc [1/s]


def i_max_from_OLh2(OLh2):
    lam = 3 * OLh2 * H100**2 / c**2
    return 3 * mp.pi / (lam * lP2 * LN2)


# ------------------------------------------------------------------ V16
p("V16 I_max の誤差（Planck 2018 VI の式 (15): Ω_Λ h^2 = 0.3107 ± 0.0082）")
I_used = i_max_from_OLh2(mp.mpf("0.6847") * mp.mpf("0.674")**2)   # これまでの値（H0 = 67.4、Ω_Λ = 0.6847）
I_eq15 = i_max_from_OLh2(mp.mpf("0.3107"))
rel = mp.mpf("0.0082") / mp.mpf("0.3107")
p(f"  これまでの中心値（H0 = 67.4、Ω_Λ = 0.6847、Ω_Λ h^2 = {mp.nstr(mp.mpf('0.6847') * mp.mpf('0.674')**2, 6)}）: I_max = {mp.nstr(I_used, 7)} ビット")
p(f"  式 (15) の中心値（Ω_Λ h^2 = 0.3107）: I_max = {mp.nstr(I_eq15, 7)} ビット（差 {mp.nstr((I_eq15 / I_used - 1) * 100, 3)}%）")
p(f"  相対誤差: ±{mp.nstr(rel * 100, 3)}%（I_max ∝ 1/(Ω_Λ h^2) なので同じ割合）")
p(f"  幅: {mp.nstr(I_eq15 * (1 - rel), 4)} 〜 {mp.nstr(I_eq15 * (1 + rel), 4)} ビット → 「約 4.8 × 10^122 ビット（±3% 程度）」")
p()

# ------------------------------------------------------------------ V17
p("V17 仮定 G′ に要る距離（平坦な ΛCDM、共動する観測者）")
H0 = mp.mpf("67.4") * 1000 / Mpc
Om, OL, Or = mp.mpf("0.3153"), mp.mpf("0.6847"), mp.mpf("9.1e-5")
dH = c / H0


def inv_a2E(a):
    return 1 / mp.sqrt(Or + Om * a + OL * a**4)


eta0 = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-4"), mp.mpf("1e-2"), 1])        # 粒子の地平線（今）= η_0
d_eh = dH * mp.quad(inv_a2E, [1, 10, 100, mp.inf])                          # 事象の地平線（今）= η_∞ − η_0
eta_inf = eta0 + d_eh
a_eps = mp.mpf("1e-3")                                                      # 初期のコーシー面の例（z ≈ 1000）
eta_eps = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-5"), a_eps])
p(f"  η_0（今までの共形時間 = 粒子の地平線）: {mp.nstr(eta0 / Gly, 6)} Gly")
p(f"  η_∞ − η_0（事象の地平線、今）: {mp.nstr(d_eh / Gly, 6)} Gly")
p(f"  η_∞（光が全時間で進める共動距離）: {mp.nstr(eta_inf / Gly, 6)} Gly")
p(f"  η_ε（a = 1e-3 まで）: {mp.nstr(eta_eps / Gly, 6)} Gly")
rho = mp.mpf("0.001") * Gly
D_min = eta_inf + eta_eps + rho
p(f"  半径 ρ = 0.001 Gly の領域 Z を η_ε の面で D ≥ η_∞ + η_ε + ρ = {mp.nstr(D_min / Gly, 6)} Gly に置けば十分")
# 数値の確かめ: J^-(X) = {|x| < η_∞ − η}（η > 0）、J^+(Z) = {η ≥ η_ε, |x − x_Z| ≤ ρ + η − η_ε}、J^-(Z) = {0 < η ≤ η_ε, |x − x_Z| ≤ ρ + η_ε − η}
# 二つの領域が交わるのは、ある η で「観測者から x_Z までの距離 < (η_∞ − η) + (Z の側の半径)」のとき（三角不等式で最も近い点を考える）
worst = -mp.inf
for k in range(0, 2001):
    eta = eta_inf * k / 2000
    if eta <= 0:
        continue
    r_X = eta_inf - eta
    if r_X <= 0:
        continue
    r_Z = rho + abs(eta - eta_eps) if eta <= eta_inf else 0
    worst = max(worst, r_X + r_Z)
p(f"  0 < η < η_∞ での (J^-(X) の半径 + J^±(Z) の半径) の最大: {mp.nstr(worst / Gly, 6)} Gly（D_min 以下なら交わらない: {worst <= D_min}）")
p("  → 空間が平坦で、共動距離で約 63 Gly より遠くまで広がっていれば、G′ が成り立つ。事象の地平線がなければ（η_∞ = ∞）成り立たない")
p()

# ------------------------------------------------------------------ V18
p("V18 定理2(b) の O(log) の項の δ 依存。λ = log2(1/(1−δ))、A = I* + d_μ の代わりに A = 1000 で試す")
A = 1000.0
for delta in [0.5, 1e-1, 1e-3, 1e-6]:
    lam = math.log2(1 / (1 - delta))
    # λ n ≤ A + 2 log2 n を満たす最大の n を二分法で求める
    lo, hi = 1.0, 1e15
    for _ in range(200):
        mid = (lo + hi) / 2
        if lam * mid <= A + 2 * math.log2(mid):
            lo = mid
        else:
            hi = mid
    extra = lam * lo - A
    p(f"  δ = {delta:g}: λ = {lam:.6g}、最大の n = {lo:.6g}、λ n − A = {extra:.3f}（2 log2(A) = {2 * math.log2(A):.3f}、2 log2(1/λ) = {2 * math.log2(1 / lam):.3f}）")
p("  → 余分の項は 2 log2(A/λ) 程度で、λ（つまり δ）にも依存する。定数は U だけでなく δ にも依存すると書く")

Path(__file__).with_name("results").joinpath("r01_v05.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
