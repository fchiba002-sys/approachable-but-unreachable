"""Checks V10-V13: reading time of formal proofs, ratio of the entropy of the universe to an Earth-scale bound,
size of the counterexample showing that the bound on the reachable precision (Proposition 15) needs a bound on the
randomness deficiency, agreement length for s = 1 - 1e-12.
Output: calc/results/r01_v03.txt

Usage (from the repository root):  python -X utf8 calc/r01_v03.py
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
LN2 = math.log(2)

# 既出の値（calc/r01_verify.py の結果と同じ式で再計算）
G = 6.67430e-11
H0 = 67.4e3 / 3.0856775814913673e22  # 1/s
Omega_L = 0.6847
Lam = 3 * Omega_L * H0**2 / c**2
lP2 = hbar * G / c**3
I_max = 3 * math.pi / (Lam * lP2 * LN2)

p("V10 巨大な形式証明を読み通す時間（1秒1行、1日8時間 = 28,800行/日）")
per_day = 8 * 3600
for label, lines in [
    ("リーマン予想 原版（約1700万行。Lean コミュニティの声明）", 17_000_000),
    ("リーマン予想 原版（約1737万行。日本語の報道）", 17_370_000),
    ("リーマン予想 原版（約1740万行。heise など）", 17_400_000),
    ("リーマン予想 短縮版 compact（約7.6万行、2026-11-25）", 76_000),
    ("リーマン予想 短縮版 readable（約30万行）", 300_000),
    ("フェルマー（約1300万行。Anthropic の発表）", 13_000_000),
    ("フェルマー（13,499,380行。第三者の数え直し）", 13_499_380),
]:
    p(f"  {label}: {lines / per_day:,.1f} 日")
p(f"  短縮の比: 1700万 / 7.6万 = {17_000_000 / 76_000:.0f} 分の1（1740万なら {17_400_000 / 76_000:.0f} 分の1）")
p()

p("V11 事実の量と、地球規模の記憶装置の上限との比")
R_earth, M_earth = 6.371e6, 5.972e24
I_earth = 2 * math.pi * R_earth * M_earth * c / (hbar * LN2)  # ベッケンシュタイン上限 2πRE/(ħc ln2)
p(f"  地球規模のベッケンシュタイン上限: {I_earth:.5e} ビット")
S_obs_k = 3.1e104  # Egan & Lineweaver 2010 表1 の合計（単位 k_B）
for label, s in [("中央値 3.1e104 k", 3.1e104), ("下限 1.4e104 k", 1.4e104), ("上限 6.1e104 k", 6.1e104)]:
    bits = s / LN2
    p(f"  観測可能な宇宙のエントロピー（{label}）: {bits:.4e} ビット、比 {bits / I_earth:.3e}")
non_bh_k = 5.40e89 + 5.16e89 + 2e88 + 6.2e87 + 7.1e81 + 9.5e80  # 光子、ニュートリノ、WIMP、重力子、ガス、恒星
p(f"  ブラックホール以外の合計: {non_bh_k:.4e} k = {non_bh_k / LN2:.4e} ビット、比 {non_bh_k / LN2 / I_earth:.3e}")
p(f"  ブラックホールの割合: {3.1e104 / (3.1e104 + non_bh_k):.12f}")
p()

p("V12 定理2(b) の数値の上限への反例の大きさ")
p(f"  I_max = {I_max:.6e} ビット（log10 = {math.log10(I_max):.3f}）")
p(f"  m = 2^1000: log10(m) = {1000 * math.log10(2):.3f}（m > I_max: {1000 * math.log10(2) > math.log10(I_max)}）")
p("  → 先頭に 0 を m 個置いた ML ランダムな列では、到達できる一致長は m 以上になり、I_max を大きく超える")
p()

p("V13 §7.3 の「約40ビット」")
s = 1 - 1e-12
p(f"  s = 1 - 10^-12 のときの一致長 n = log2(1/(1-s)) = {math.log2(1 / (1 - s)):.2f}（これは一致長で、必要記述長ではない）")

Path(__file__).with_name("results").joinpath("r01_v03.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
