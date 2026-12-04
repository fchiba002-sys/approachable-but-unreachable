# -*- coding: utf-8 -*-
"""Finite checks for the lower bound of Proposition 29(c) for general rates of growth g.

The header below was written during the work and is kept as it was, apart from internal labels of the working
sessions. It uses the numbers that the statements had when it was written (README.md gives the present numbers).
Usage (from the repository root):  python -X utf8 calc/r01_v022_checks_20261201.py

論文 v0.22 に入れる言明の、有限の部分の確かめ（2026-12-01）。

 V22-1（命題5′ の (c) の下限を、どの増え方でも成り立つ形にする案）:
   g が減らず、g(i+1) <= 2 g(i) のとき、「下から増えるだけの和」の 2 進展開の第 j(i) = floor(log2 g(i)) 桁を、レジスタ i に持たせる。
   確かめること（証明の中で使う、有限の事実）:
    (1) レジスタ i の値が変わる回数は、g(i) 回未満（第 j 桁が変わるのは 2^j - 1 回以下で、2^j(i) <= g(i)）。
    (2) 先頭 n 個のレジスタの桁の番号 j(1..n) は、j(1) から j(n) までの整数を、全部含む（だから、先頭 n 個の最終的な値から、
        和の極限の先頭 j(n) 桁が、決まった個数〈j(1) - 1 個〉を除いて読める）。
    (3) 上界の形: log2(1 + sum_{i<=n} g(i)) <= log2 g(n) + log2 n + 1。
    (4) 先頭 n 個の最終的な値から読んだ桁が、和の極限の桁と一致する（極限が 2 進有理数でない場合の代わりに、
        最後の和の桁と比べる。模擬では、最後の和がそのまま極限である）。
   g の例: 定数 4、i + 1、(i + 2)^2 を 2 倍ずつまでに抑えたもの、2^floor(sqrt(i))、ceil(1.5^i)、2^i。
   確かめないこと: K(Omega の先頭 m 桁) >= m - O(1)（Chaitin の定理。教科書の言明）と、対数の項の定数。

使い方: python -X utf8 calc\\r01_v022_checks_20261201.py
出力: calc/results/r01_v022_checks_20261201.txt
"""
import math
import random
from fractions import Fraction
from pathlib import Path

RES = Path(__file__).resolve().parent / "results"
out = []
ok_all = True


def p(s=""):
    print(s, flush=True)
    out.append(s)


def check(name, cond, detail):
    global ok_all
    ok_all = ok_all and bool(cond)
    p(f"  [{'合う' if cond else '合わない'}] {name}: {detail}")


def ilog2(x):
    return x.bit_length() - 1                      # floor(log2 x)、x >= 1 の整数


def regular(gs):
    """減らず、g(i+1) <= 2 g(i) になっているか。"""
    return all(gs[k + 1] >= gs[k] and gs[k + 1] <= 2 * gs[k] for k in range(len(gs) - 1))


N = 14                                             # レジスタの数（桁の番号は最大 14）
G = {
    "定数 4": [4] * N,
    "i + 1": [i + 1 for i in range(1, N + 1)],
    "2^floor(sqrt(i))": [2 ** int(math.isqrt(i)) for i in range(1, N + 1)],
    "ceil(1.5^i)": [math.ceil(1.5 ** i) for i in range(1, N + 1)],
    "2^i": [2 ** i for i in range(1, N + 1)],
}
sq = [9]                                           # (i + 2)^2 を、2 倍ずつまでに抑える（i = 1 から条件を満たすように）
for i in range(2, N + 1):
    sq.append(min((i + 2) ** 2, 2 * sq[-1]))
G["(i + 2)^2"] = sq

p("V22-1 命題5′ の (c) の下限の作り方（レジスタ i に、増えるだけの和の、第 floor(log2 g(i)) 桁を持たせる）")
rng = random.Random(20261201)
for name, gs in G.items():
    assert regular(gs), name
    js = [ilog2(g) for g in gs]                    # レジスタ i（1 始まり）の桁の番号 j(i)
    bad_changes = bad_read = 0
    worst = [0] * N
    for trial in range(300):
        T = rng.randint(50, 400)
        incs = [Fraction(1, 2 ** rng.randint(1, 16)) for _ in range(T)]
        scale = Fraction(rng.randint(1, 999), 1000) / sum(incs)          # 極限が 1 未満になるように縮める
        s = Fraction(0)
        prev = [0] * N
        changes = [0] * N
        for inc in incs:
            s += inc * scale
            for k in range(N):
                dgt = (int(s * 2 ** js[k]) % 2) if js[k] >= 1 else 0     # 桁の番号 0 のレジスタは、定数 0
                if dgt != prev[k]:
                    changes[k] += 1
                    prev[k] = dgt
        for k in range(N):
            bad_changes += changes[k] >= gs[k]                           # (1) g(i) 回未満のはず
            worst[k] = max(worst[k], changes[k])
        for n in range(1, N + 1):                                        # (4) 先頭 n 個の最終的な値から、極限の桁を読む
            read = {js[k]: prev[k] for k in range(n) if js[k] >= 1}
            bad_read += any(v != int(s * 2 ** j) % 2 for j, v in read.items())
    cover_bad = ub_bad = 0
    for n in range(1, N + 1):
        have = set(js[:n])
        cover_bad += any(j not in have for j in range(js[0], js[n - 1] + 1))                  # (2)
        ub_bad += math.log2(1 + sum(gs[:n])) > math.log2(gs[n - 1]) + math.log2(n) + 1 + 1e-12  # (3)
    check(f"V22-1 g = {name}", bad_changes == 0 and bad_read == 0 and cover_bad == 0 and ub_bad == 0,
          f"j(i) = {js}。300 本の列で、g(i) 回以上変わったレジスタ {bad_changes} 件（最大の回数 {worst[:6]}…、上限は g(i) - 1 = {[g - 1 for g in gs[:6]]}…）、"
          f"読んだ桁が極限と違った場合 {bad_read} 件、桁の番号に抜けがある n {cover_bad} 個、上界の形が破れた n {ub_bad} 個")
p("   読み: 先頭 n 問の答えを持つ理論と n から、Omega の先頭 floor(log2 g(n)) 桁が（決まった個数を除いて）計算できるので、")
p("         D_omega(n) >= log2 g(n) - O(log n)。上界は log2 g(n) + log2 n + O(1)。確かめたのは、この議論の有限の部分だけ")
p()
p("まとめ: " + ("全部合う" if ok_all else "合わないものがある"))
(RES / "r01_v022_checks_20261201.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
