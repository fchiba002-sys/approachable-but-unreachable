# -*- coding: utf-8 -*-
"""Checks V7-V9: distance to the cosmological event horizon, entropy of the observable universe versus the
Bekenstein bound of an Earth-scale memory, agreement length corresponding to a given similarity ratio.
Output: calc/results/r01_v02.txt

Usage (from the repository root):  python -X utf8 calc/r01_v02.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import pathlib
import sys

import mpmath as mp

sys.stdout.reconfigure(encoding="utf-8")

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
_lines = []


def log(s=""):
    print(s)
    _lines.append(s)


mp.mp.dps = 30
c = mp.mpf("299792458")                 # 光速 [m/s]
hbar = mp.mpf("1.054571817e-34")        # 換算プランク定数 [J s]（CODATA 2018）
G = mp.mpf("6.67430e-11")               # 万有引力定数（CODATA 2018）
Mpc = mp.mpf("3.0856775814913673e22")   # 1 メガパーセク [m]
ly = mp.mpf("9.4607304725808e15")       # 1 光年 [m]
Gly = ly * 10**9
H0 = mp.mpf("67.4") * 1000 / Mpc        # ハッブル定数（Planck 2018）
Om = mp.mpf("0.3153")                   # 物質の密度パラメータ（Planck 2018）
OL = mp.mpf("0.6847")                   # ダークエネルギー（Planck 2018。v0.1 の V2 と同じ値）
Or = mp.mpf("9.1e-5")                   # 放射（光子とニュートリノ。近似値。合計が1をわずかに超えるが影響は無視できる）
lP2 = hbar * G / c**3                   # プランク長の2乗


def inv_a2E(a):
    # 1 / (a^2 E(a))、ただし E(a) = sqrt(Or/a^4 + Om/a^3 + OL)。a→0 でも割り算が起きない形に変形
    return 1 / mp.sqrt(Or + Om * a + OL * a**4)


# ------------------------------------------------------------------ V7
log("=== V7: 因果の壁（事象の地平線と、観測可能な宇宙の半径） ===")
dH = c / H0                                                       # ハッブル距離
d_eh = dH * mp.quad(inv_a2E, [1, 10, 100, mp.inf])               # 事象の地平線（今）
d_ph = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-4"), mp.mpf("1e-2"), 1])  # 粒子の地平線（今）
log(f"パラメータ: H0 = 67.4 km/s/Mpc, Ω_m = {Om}, Ω_Λ = {OL}, Ω_r = {Or}")
log(f"事象の地平線までの距離（今）: {mp.nstr(d_eh / Gly, 5)} Gly（約 {mp.nstr(d_eh / ly / 10**8, 4)} 億光年）")
log("  → これより遠くで『今』起きる出来事の光は、未来永劫どの観測者にも届かない")
log(f"観測可能な宇宙の半径（粒子の地平線）: {mp.nstr(d_ph / Gly, 5)} Gly（約 {mp.nstr(d_ph / ly / 10**8, 4)} 億光年）")

# ------------------------------------------------------------------ V8
log("")
log("=== V8: 容量の壁（宇宙の事実の量と、宇宙の情報容量） ===")
S_obs_k = mp.mpf("3.1e104")                    # 観測可能な宇宙のエントロピー（k_B 単位。Egan & Lineweaver 2010）
S_obs_bits = S_obs_k / mp.log(2)
Lam = 3 * OL * H0**2 / c**2
I_max = 3 * mp.pi / (Lam * lP2 * mp.log(2))   # v0.1 の V2 と同じ式
log(f"観測可能な宇宙のエントロピー: 3.1×10^104 k_B（Egan & Lineweaver 2010）＝ {mp.nstr(S_obs_bits, 4)} ビット")
log(f"宇宙の情報容量 I_max（v0.1 の V2 と同じ）: {mp.nstr(I_max, 6)} ビット")
log(f"I_max ÷ 今の宇宙のエントロピー（ビット）= {mp.nstr(I_max / S_obs_bits, 4)}")
S_eh = mp.pi * d_eh**2 / lP2                    # 今の事象の地平線の面積 4πd²、エントロピー A/(4ℓ_P²)（k_B 単位）
log(f"今の事象の地平線の面積から求めたエントロピー: {mp.nstr(S_eh, 4)} k_B（Egan & Lineweaver 2010 の値は 2.6×10^122 k_B。パラメータの違いで少しずれる）")
M_earth = mp.mpf("5.9722e24")                 # 地球の質量 [kg]
R_earth = mp.mpf("6.371e6")                   # 地球の半径 [m]
I_earth = 2 * mp.pi * R_earth * M_earth * c / (hbar * mp.log(2))   # ベッケンシュタイン限界 2πRE/(ħc ln2)、E = Mc²
log(f"（参考）地球と同じ質量・大きさの記憶装置の物理的な上限（ベッケンシュタイン限界）: {mp.nstr(I_earth, 3)} ビット")
log(f"  → 宇宙の事実の量はその {mp.nstr(S_obs_bits / I_earth, 3)} 倍")

# ------------------------------------------------------------------ V9
log("")
log("=== V9: 光速のアナロジー ===")
log("  到達度 x（相似率 s または速さ v/c） | 真理: 必要な記述量（H⁺, ビット） | 光速: 必要なエネルギーの倍率 γ")
for k in (1, 2, 3, 6, 9, 12):
    x = 1 - mp.mpf(10) ** (-k)
    bits = mp.log(1 / (1 - x), 2)          # 相似率 s = 1 − 2^(−n) より n = log2(1/(1−s))
    gamma = 1 / mp.sqrt(1 - x**2)
    log(f"  x = 1 − 10^(−{k:>2}) | {mp.nstr(bits, 4):>8} ビット | γ = {mp.nstr(gamma, 4)}")
log("→ どちらも『1 に近づくほど必要な量が限りなく増え、有限の量では 1 そのものに届かない』という同じ型")
log(f"有限の宇宙容量で到達できる相似率の上限（H⁺ のもと）: 1 − s* ≈ 2^(−I_max) ＝ 10^({mp.nstr(-I_max * mp.log10(2), 4)})")
log("  → 1 との差は想像を絶するほど小さいが、ゼロにはならない")

(OUT / "r01_v02.txt").write_text("\n".join(_lines) + "\n", encoding="utf-8")
print(f"\n結果を保存しました: {OUT / 'r01_v02.txt'}")
