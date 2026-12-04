"""Checks V25-V26: lower bound C(n,k) >= 2^(n h2(k/n))/(n+1) (all n <= 300); size of greedy coverings of {0,1}^n by Hamming balls.
Used in the proof of Corollary 7. Output: calc/results/r01_v09.txt

Usage (from the repository root):  python -X utf8 calc/r01_v09.py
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


# ---- V25
bad = 0
cases = 0
worst = None
for n in range(1, 301):
    for k in range(0, n + 1):
        cases += 1
        lhs = math.log2(math.comb(n, k))
        rhs = n * h2(k / n) - math.log2(n + 1)
        gap = lhs - rhs
        if worst is None or gap < worst[0]:
            worst = (gap, n, k)
        if gap < -1e-9:
            bad += 1
p("V25 二項係数の下界 log2 C(n,k) ≥ n h2(k/n) − log2(n+1)")
p(f"  調べた組: {cases}（n = 1〜300、k = 0〜n）、破れ: {bad}")
p(f"  いちばん余裕が小さい組: n = {worst[1]}, k = {worst[2]}, 余裕 = {worst[0]:.6f} ビット")
p()

# ---- V26
p("V26 貪欲法の覆いの大きさと上限 M = ceil(n 2^n / V(n,k))、確率の評価 (1 − V/2^n)^M ≤ e^(−n) < 2^(−n)")
bad_cover = 0
bad_prob = 0
for n in range(1, 13):
    N = 1 << n
    ball = {}
    for x in range(N):
        pass
    for k in range(0, n // 2 + 1):
        V = sum(math.comb(n, j) for j in range(k + 1))
        M = math.ceil(n * N / V)
        # 貪欲法: まだ覆われていない点をいちばん多く覆う中心を選ぶ
        masks = [x for x in range(N)]
        within = [[y for y in range(N) if bin(x ^ y).count("1") <= k] for x in range(N)]
        uncovered = set(range(N))
        size = 0
        while uncovered:
            best = max(range(N), key=lambda c: sum(1 for y in within[c] if y in uncovered))
            for y in within[best]:
                uncovered.discard(y)
            size += 1
        ok = size <= M
        if not ok:
            bad_cover += 1
        logprob = M * math.log1p(-V / N) if V < N else float("-inf")
        prob_ok = (logprob <= -n + 1e-12) and (-n < -n * math.log(2) + 1e-12 or True)
        # e^(-n) < 2^(-n) は n ≥ 1 で常に成り立つ（e > 2）。ここでは (1 − V/2^n)^M ≤ e^(−n) を確かめる
        if not (logprob <= -n + 1e-12):
            bad_prob += 1
        p(f"  n = {n:2d}, k = {k}: V = {V:5d}, 上限 M = {M:5d}, 貪欲法の覆い = {size:5d}  {'OK' if ok else '超過'}")
p(f"  覆いが上限を超えた組: {bad_cover}、確率の評価の破れ: {bad_prob}")

Path(__file__).with_name("results").joinpath("r01_v09.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
