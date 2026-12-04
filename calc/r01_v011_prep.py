"""Check V27: the explicit counting inequality used in the upper bound of Corollary 7(a) (covering a type class by
Hamming balls), for all n <= 150 and for 20,000 random cases with n <= 2000.
Output: calc/results/r01_v011_prep.txt

Usage (from the repository root):  python -X utf8 calc/r01_v011_prep.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import math
import random
from pathlib import Path

out = []


def p(s=""):
    print(s)
    out.append(s)


def h2(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -x * math.log2(x) - (1 - x) * math.log2(1 - x)


def lc(m, j):
    """log2 C(m, j)"""
    if j < 0 or j > m:
        return float("-inf")
    return (math.lgamma(m + 1) - math.lgamma(j + 1) - math.lgamma(m - j + 1)) / math.log(2)


def best_term(n, w, k):
    rho = k / n
    th = w / n
    r = (th - rho) / (1 - 2 * rho)
    v0 = round(n * r)
    best = float("-inf")
    arg = None
    for v in range(max(0, v0 - 3), min(n, v0 + 3) + 1):
        a0 = round(v * rho)
        for a in range(max(0, a0 - 3), min(v, a0 + 3) + 1):
            b = a + w - v
            if b < 0 or b > n - v or a + b > k:
                continue
            val = lc(v, a) + lc(n - v, b)
            if val > best:
                best, arg = val, (v, a, b)
    return best, arg


def excess(n, w, k):
    best, arg = best_term(n, w, k)
    if arg is None:
        return None, None
    L = math.log2(n * math.log(2)) + (lc(n, w) - best)  # log2 of n·ln2·C(n,w)/cap
    logM = L + math.log2(1 + 2 ** (-L)) if L > -50 else 2 ** L / math.log(2)  # log2(2^L + 1) を桁あふれなしで
    ex = logM - n * (h2(w / n) - h2(k / n))
    return ex / math.log2(n + 1), arg


worst = (float("-inf"), None)
cases = 0
missing = 0
for n in range(2, 151):
    for w in range(1, n // 2 + 1):
        for k in range(0, w):
            cases += 1
            e, arg = excess(n, w, k)
            if e is None:
                missing += 1
                continue
            if e > worst[0]:
                worst = (e, (n, w, k, arg))
p("V27a n = 2..150 のすべての (w, k)、0 ≤ k < w ≤ n/2")
p(f"  組の数: {cases}、理想の近くに整数の (v, a) が見つからなかった組: {missing}")
p(f"  超過量 / log2(n+1) の最大: {worst[0]:.3f}（n, w, k, (v, a, b) = {worst[1]}）")
p()

random.seed(20261129)
worst2 = (float("-inf"), None)
miss2 = 0
for _ in range(20000):
    n = random.randint(151, 2000)
    w = random.randint(1, n // 2)
    k = random.randint(0, w - 1)
    e, arg = excess(n, w, k)
    if e is None:
        miss2 += 1
        continue
    if e > worst2[0]:
        worst2 = (e, (n, w, k, arg))
p("V27b n = 151..2000 の乱数 20000 件（種 20261129）")
p(f"  理想の近くに整数の (v, a) が見つからなかった組: {miss2}")
p(f"  超過量 / log2(n+1) の最大: {worst2[0]:.3f}（n, w, k, (v, a, b) = {worst2[1]}）")

Path(__file__).with_name("results").joinpath("r01_v011_prep.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
