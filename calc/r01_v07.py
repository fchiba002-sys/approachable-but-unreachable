"""Checks V21-V24: numbers of the exchange law (Theorem 6) for the fair coin; the inequality 2^u C(n-u,w) <= C(n,u+w)
for u+w <= n/2 (all n <= 60); the bound log2 C(n,k) <= n h2(k/n) (all n <= 300); the thinking-time budget of Theorem 10.
Output: calc/results/r01_v07.txt

Usage (from the repository root):  python -X utf8 calc/r01_v07.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import math
from pathlib import Path

out = []


def p(s=""):
    print(s)
    out.append(s)


def h2(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -x * math.log2(x) - (1 - x) * math.log2(1 - x)


p("V21 交換則の数値（公平なコイン）: 1問あたりに要るビット 1 − h2(ρ) と、スリット1個の値段 log2((1−ρ)/ρ)")
for rho in [0.5, 0.4, 0.25, 0.1, 0.01, 0.001, 1e-6, 1e-12]:
    depth = 1 - h2(rho)
    price = math.log2((1 - rho) / rho)
    p(f"  ρ = {rho:<8g} 1 − h2(ρ) = {depth:.6f}   値段 = {price:.3f} ビット")
p(f"  外れを 10% に減らすのに要るビットの割合: {1 - h2(0.1):.4f}、1% では {1 - h2(0.01):.4f}")
p()

p("V22 不等式 2^u C(n−u, w) ≤ C(n, u+w)（u + w ≤ n/2）を n ≤ 60 のすべてで確かめる")
bad = 0
count = 0
for n in range(1, 61):
    for s in range(0, n // 2 + 1):
        for u in range(0, s + 1):
            w = s - u
            count += 1
            if (2 ** u) * math.comb(n - u, w) > math.comb(n, s):
                bad += 1
p(f"  調べた組: {count}、成り立たない組: {bad}")
p()

p("V23 二項係数の上界 log2 C(n, k) ≤ n h2(k/n) を n ≤ 300 のすべてで確かめる")
worst = math.inf
for n in range(1, 301):
    for k in range(0, n + 1):
        slack = n * h2(k / n) - math.log2(math.comb(n, k))
        worst = min(worst, slack)
p(f"  （右辺 − 左辺）の最小 = {worst:.3e}（≥ 0 なら成り立つ。k = 0, n で 0）")
p()

p("V24 予算の不等式: 考える時間 τ が効くのは log2 τ ビット")
p(f"  τ = 10^120 のとき log2 τ = {120 * math.log2(10):.2f} ビット")
p(f"  速さを 1000 倍にしたときの増分 log2 1000 = {math.log2(1000):.2f} ビット")

Path(__file__).with_name("results").joinpath("r01_v07.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
