"""Checks V14-V15: uncertainty of I_max from the cosmological parameters; bound on the similarity ratio for fair-coin facts.
Output: calc/results/r01_v04.txt

Usage (from the repository root):  python -X utf8 calc/r01_v04.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import math
from pathlib import Path

out = []


def p(s=""):
    print(s)
    out.append(s)


# 物理定数（CODATA 2018）
hbar = 1.054571817e-34  # J s
c = 299792458.0  # m/s
G = 6.67430e-11  # m^3 kg^-1 s^-2
MPC = 3.0856775814913673e22  # m
LN2 = math.log(2)
lP2 = hbar * G / c**3


def i_max(h0_kms_mpc, omega_l):
    """宇宙の情報容量 I_max = 3π / (Λ ℓ_P^2 ln 2)、Λ = 3 Ω_Λ H0^2 / c^2。"""
    h0 = h0_kms_mpc * 1e3 / MPC
    lam = 3 * omega_l * h0**2 / c**2
    return 3 * math.pi / (lam * lP2 * LN2)


H0, sH0 = 67.4, 0.5
OL, sOL = 0.6847, 0.007

I0 = i_max(H0, OL)
p("V14 宇宙の情報容量 I_max の、宇宙論パラメータの誤差による幅")
p(f"  中心値: I_max = {I0:.6e} ビット（log10 = {math.log10(I0):.4f}、log2 = {math.log2(I0):.2f}）")
rH_plus = i_max(H0 + sH0, OL) / I0 - 1
rH_minus = i_max(H0 - sH0, OL) / I0 - 1
rL_plus = i_max(H0, OL + sOL) / I0 - 1
rL_minus = i_max(H0, OL - sOL) / I0 - 1
p(f"  H0 を ±0.5 動かす: {rH_plus*100:+.2f}% / {rH_minus*100:+.2f}%")
p(f"  Ω_Λ を ±0.007 動かす: {rL_plus*100:+.2f}% / {rL_minus*100:+.2f}%")
relH = 2 * sH0 / H0
relL = sOL / OL
quad = math.hypot(relH, relL)
lin = relH + relL
p(f"  1次の近似: H0 の寄与 {relH*100:.2f}%、Ω_Λ の寄与 {relL*100:.2f}%")
p(f"  独立とみた合成（二乗和の平方根）: ±{quad*100:.2f}%")
p(f"  同じ向きに効くとみた合成（和。相関の最悪の場合の上限）: ±{lin*100:.2f}%")
lo, hi = I0 * (1 - lin), I0 * (1 + lin)
p(f"  幅（和の場合）: {lo:.3e} 〜 {hi:.3e} ビット → 「約 4.8e122 ビット（±2% 程度）」と書いてよいかの確認")
p(f"  有効数字2桁の表記: {I0:.1e}")
p()

p("V15 原子的な事実の列の相似率の上限（公平なコイン。d と c_phys を無視。W-13）")
p("  n*_A ≈ I_max のとき、1 - s*_A ≈ 2^(-I_max) = 10^(-I_max log10 2)")
for label, I in [("中心値", I0), ("-2.5%", lo), ("+2.5%", hi)]:
    e = I * math.log10(2)
    p(f"  {label}: 1 - s*_A ≈ 10^(-{e:.4e})")
p("  → 本文の「約 10^(-1.44 × 10^122)」は中心値の丸め")

Path(__file__).with_name("results").joinpath("r01_v04.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
