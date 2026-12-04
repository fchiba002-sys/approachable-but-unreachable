# -*- coding: utf-8 -*-
"""Finite checks for the propositions on the read-out constant (Proposition 28), on the types of questions (Proposition 29)
and on the exchange law at finite n (Supplementary Information), and for a proposition on graded and soft forms of the
exchange law that is no longer in the paper. The header uses the labels of the working notes.

The header below was written during the work and is kept as it was, apart from internal labels of the working
sessions. It uses the numbers that the statements had when it was written (README.md gives the present numbers).
Usage (from the repository root):  python -X utf8 calc/r01_v020_new_props_check_20261201.py

論文 v0.20 で足す命題を、小さい場合の計算で確かめる。

確かめるのは、証明の中で使う有限の事実だけである（定数や O(log n) の項を含む言明そのものは、計算では確かめられない）。
 V20-1  系7″: 不等式 2^u C(m-u, w) <= C(m, u+w)（u + w <= m/2）。全数。
 V20-2  系7″: 段階つきの継ぎ当ては、段階なしより長くならない: Π_j C(n_j, s_j) <= C(n, s)（ヴァンデルモンドの恒等式から）。
        h2 の形（Σ n_j h2(s_j/n_j) <= n h2(s/n)）。実際に符号化して復元する（段階ごとに、外れの位置を組合せの番号で書く）。
 V20-3  系7‴: 計算できる確率 nu から、長さが ceil(-log2 nu(x)) + 1 以下の接頭辞なしの符号が作れる（シャノン＝ファノ＝イライアス）。
        n = 10 の全部の列で、長さ・接頭辞なし・復号を確かめる（確率は、前の答えに依存する有理数）。
 V20-4  命題5′(c): 「いつか」型の事象の組み合わせ。最後に起きる事象の場所を覚える理論が、先頭 n 問に全部正しく答えること。
        (d): 先頭 n 個のレジスタが落ち着いた後の時刻なら、どの時刻で読んでも正しいこと。
 V20-5  命題6(a)(d)(e): 小さな「計算可能な物理」を作り、容量 I 以下の状態が 2^I 個以下で、ちょうど I ビットの番号で指せること、
        その番号から模擬した答えが系の答えと一致すること、入力つきの発展では（はじめの状態・入力の記録・歩数）から同じ答えが出ること。
 V20-6  命題7: 釣り合った測度。小さい n で、最小化する測度を反復で求め、(1) 条件 Σ_{z in B(y,k)} mu(z)/Q(B(z,k)) <= 1（最小点）と
        <= 2（少し動かしたもの）、(2) 被覆: 水準 j の集合が、(1 + n ln 2) 2^j + 1 個以下の球で覆えること（貪欲法）、
        (3) 期待値 E[Lambda] と、定理7 の式・源の球の確率から作る素朴な値との比べ、を確かめる。

使い方: python -X utf8 calc\\r01_v020_new_props_check_20261201.py
出力: calc/results/r01_v020_new_props_check_20261201.txt と .json
"""
import itertools
import json
import math
import random
from fractions import Fraction
from math import comb
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parent / "results"
NAME = "r01_v020_new_props_check_20261201"
out, summary = [], {}
ok_all = True


def p(s=""):
    print(s, flush=True)
    out.append(s)


def check(name, cond, detail=""):
    global ok_all
    ok_all = ok_all and bool(cond)
    summary[name] = dict(ok=bool(cond), detail=detail)
    p(f"  [{'合う' if cond else '合わない'}] {name}: {detail}")


def h2(x):
    return 0.0 if x <= 0 or x >= 1 else -x * math.log2(x) - (1 - x) * math.log2(1 - x)


# ---------------------------------------------------------------- V20-1
p("V20-1 系7″で使う不等式 2^u C(m-u, w) <= C(m, u+w)（u + w <= m/2）")
cnt = eq = bad = 0
for m in range(1, 121):
    for u in range(0, m // 2 + 1):
        for w in range(0, m // 2 - u + 1):
            cnt += 1
            a, b = (2 ** u) * comb(m - u, w), comb(m, u + w)
            bad += a > b
            eq += a == b
check("V20-1", bad == 0, f"m <= 120 の {cnt} 通りで破れ {bad} 件（等号 {eq} 件）")
# 条件を外すと破れることも見ておく（条件が要ることの確かめ）
viol = sum(1 for m in range(1, 41) for u in range(0, m + 1) for w in range(0, m - u + 1)
           if u + w > m / 2 and (2 ** u) * comb(m - u, w) > comb(m, u + w))
p(f"       参考: u + w > m/2 では破れる場合がある（m <= 40 で {viol} 件）。条件は要る")
p()

# ---------------------------------------------------------------- V20-2
p("V20-2 系7″: 段階つきの継ぎ当ては、段階なしより長くならない")
rng = random.Random(20261201)
bad_v = bad_h = 0
gain = []
for _ in range(20000):
    J = rng.randint(1, 6)
    ns = [rng.randint(1, 60) for _ in range(J)]
    ss = [rng.randint(0, nj) for nj in ns]
    n, s = sum(ns), sum(ss)
    prod = 1
    for nj, sj in zip(ns, ss):
        prod *= comb(nj, sj)
    bad_v += prod > comb(n, s)
    lhs = sum(nj * h2(sj / nj) for nj, sj in zip(ns, ss))
    bad_h += lhs > n * h2(s / n) + 1e-9
    gain.append(math.log2(comb(n, s)) - math.log2(prod))
check("V20-2a", bad_v == 0 and bad_h == 0,
      f"無作為の 20000 通りで、Π C(n_j, s_j) > C(n, s) が {bad_v} 件、Σ n_j h2 > n h2 が {bad_h} 件。節約の中央値 {sorted(gain)[len(gain) // 2]:.1f} ビット")


def rank_subset(pos):
    """昇順の位置の列（0 始まり）を、組合せの番号（colex）にする。"""
    return sum(comb(c, i + 1) for i, c in enumerate(pos))


def unrank_subset(r, size):
    pos = []
    for i in range(size, 0, -1):
        c = i - 1
        while comb(c + 1, i) <= r:
            c += 1
        pos.append(c)
        r -= comb(c, i)
    return sorted(pos)


bad_rt, worst_excess = 0, 0.0
for _ in range(3000):
    n = rng.randint(4, 80)
    J = rng.randint(1, 5)
    x = [rng.randint(0, 1) for _ in range(n)]
    grade = [rng.randrange(J) for _ in range(n)]
    acc = [rng.choice([0.5, 0.7, 0.9, 0.99, 0.2]) for _ in range(J)]              # 段階ごとの当たりやすさ（0.2 = 外れのほうが多い段階）
    y = [xi if rng.random() < acc[g] else 1 - xi for xi, g in zip(x, grade)]       # 理論の答え（全部に答える場合）
    # 符号化: 段階ごとに、外れの数 w_j と、その段階の問いの中での外れの位置の番号
    msg, bits = [], 0
    for j in range(J):
        idx = [i for i in range(n) if grade[i] == j]
        wrong = [t for t, i in enumerate(idx) if y[i] != x[i]]
        msg.append((len(wrong), rank_subset(wrong)))
        bits += math.ceil(math.log2(comb(len(idx), len(wrong)))) if comb(len(idx), len(wrong)) > 1 else 0
    # 復号: y と段階と msg から x を戻す
    x2 = list(y)
    for j in range(J):
        idx = [i for i in range(n) if grade[i] == j]
        w, r = msg[j]
        for t in unrank_subset(r, w):
            x2[idx[t]] = 1 - x2[idx[t]]
    bad_rt += x2 != x
    bound = sum(len([i for i in range(n) if grade[i] == j]) * h2(msg[j][0] / max(1, len([i for i in range(n) if grade[i] == j]))) for j in range(J)) + J
    worst_excess = max(worst_excess, bits - bound)
check("V20-2b", bad_rt == 0 and worst_excess <= 1e-9,
      f"段階つきの継ぎ当ての符号化と復元 3000 通り: 復元の失敗 {bad_rt} 件。位置の番号のビット数は Σ n_j h2(s_j/n_j) + J 以下（超えた分の最大 {worst_excess:.2f}）")
p()

# ---------------------------------------------------------------- V20-3
p("V20-3 系7‴: 計算できる確率から作る接頭辞なしの符号（n = 10 の全部の列）")
n = 10
rs = random.Random(7)
table = {}                                                # 条件つきの確率（1 の確率）。前の答えの列ごとに有理数


def q1(prefix):
    if prefix not in table:
        table[prefix] = Fraction(rs.randint(1, 15), 16)
    return table[prefix]


strings = list(itertools.product((0, 1), repeat=n))       # 辞書式の順
nu = []
for s in strings:
    pr = Fraction(1)
    for i in range(n):
        a = q1(s[:i])
        pr *= a if s[i] == 1 else 1 - a
    nu.append(pr)
tot = sum(nu)
code, cum = [], Fraction(0)
for s, pr in zip(strings, nu):
    L = math.ceil(-math.log2(pr)) + 1
    mid = cum + pr / 2
    word = ""
    v = mid
    for _ in range(L):
        v *= 2
        b = int(v >= 1)
        word += str(b)
        v -= b
    code.append(word)
    cum += pr
kraft = sum(Fraction(1, 2 ** len(w)) for w in code)
sw = sorted(code)
prefix_free = all(not sw[i + 1].startswith(sw[i]) for i in range(len(sw) - 1))
len_ok = all(len(w) <= -math.log2(float(pr)) + 2 + 1e-9 for w, pr in zip(code, nu))
decode_ok = len(set(code)) == len(code)
check("V20-3", tot == 1 and prefix_free and len_ok and decode_ok and kraft <= 1,
      f"確率の合計 {tot}、接頭辞なし {prefix_free}、長さ <= -log2 nu + 2 {len_ok}、符号語は全部違う {decode_ok}、クラフトの和 {float(kraft):.4f}")
p()

# ---------------------------------------------------------------- V20-4
p("V20-4 命題5′(c)(d): 問いの型")
bad_c = trials_c = wrong_beyond = 0
for _ in range(4000):
    E = rng.randint(1, 12)
    T = [rng.choice([None] * 3 + list(range(1, 60))) for _ in range(E)]            # 起きる時刻（None = 決して起きない）
    # 同じ時刻に起きる事象があってもよい（その時刻まで模擬すれば、同時の事象は全部見える）
    N = rng.randint(1, 10)
    qs = []
    for _i in range(N):
        g = rng.randint(1, 3)
        ev = [rng.randrange(E) for _ in range(g)]
        tt = [rng.randint(0, 1) for _ in range(2 ** g)]                             # 真理値表
        qs.append((ev, tt))
    slots = [e for (ev, _tt) in qs for e in ev]                                     # 場所の一覧（問いの順）
    offs = np.cumsum([0] + [len(ev) for (ev, _tt) in qs])

    def answer(i, happened):
        ev, tt = qs[i]
        k = 0
        for e in ev:
            k = 2 * k + int(happened[e])
        return tt[k]

    truth_ev = [t is not None for t in T]
    truth = [answer(i, truth_ev) for i in range(N)]
    for nn in range(1, N + 1):
        used = slots[:offs[nn]]
        fin = [(T[e], pos) for pos, e in enumerate(used) if T[e] is not None]
        if not fin:
            happened = [False] * E                                                  # 場所 0（どれも起きない）
        else:
            tmax = max(fin)[0]                                                      # 最後に起きる事象の時刻まで模擬する
            happened = [(t is not None and t <= tmax) for t in T]
        trials_c += 1
        bad_c += any(answer(i, happened) != truth[i] for i in range(nn))
        wrong_beyond += any(answer(i, happened) != truth[i] for i in range(nn, N))
check("V20-4c", bad_c == 0, f"無作為の宇宙 4000 個・精度 n ごとの {trials_c} 通りで、先頭 n 問の誤り {bad_c} 件。"
      f"理論の数は 1 + Σ g(i) 通り以下（作り方から）。n より先の問いでは {wrong_beyond} 通りで誤る（精度は n まで）")
bad_d = 0
for _ in range(2000):
    N = rng.randint(1, 10)
    changes = [sorted(rng.sample(range(1, 80), rng.randint(0, 6))) for _ in range(N)]    # 各レジスタが変わる時刻（有限個）
    init = [rng.randint(0, 1) for _ in range(N)]

    def value(i, t):
        return (init[i] + sum(1 for c in changes[i] if c <= t)) % 2

    final = [value(i, 10 ** 6) for i in range(N)]
    for nn in range(1, N + 1):
        s = max([c for i in range(nn) for c in changes[i]], default=0)                  # 先頭 n 個が落ち着く時刻
        for c in (s, s + 1, s + 17):
            bad_d += any(value(i, c) != final[i] for i in range(nn))
check("V20-4d", bad_d == 0, f"レジスタの宇宙 2000 個で、落ち着いた後の時刻で読んだ値が最終値と違う場合 {bad_d} 件")
p()

# ---------------------------------------------------------------- V20-5
p("V20-5 命題6(a)(d)(e): 小さな「計算可能な物理」での模擬")
# 状態 = 2 値の列。記憶だけの状態は "0" + mem。問いを置いた状態は "1" + 単進法の i + "0" + 単進法の t + "0" + mem。
# 容量 cap(s) = |s| + 1（長さ L の列は 2^L 個なので、cap <= I の状態は 2^I - 2 個以下）。
# 発展 F: mem に規則 30（輪）を 1 回かけ、問いを置いた状態では t を 1 増やす。done: t = 1 + (i mod 3)。ans: mem の (i mod |mem|) 番目。


def rule30(mem):
    L = len(mem)
    return "".join(str(int(mem[(j - 1) % L]) ^ (int(mem[j]) | int(mem[(j + 1) % L]))) for j in range(L))


def parse(s):
    if s[0] == "0":
        return None, None, s[1:]
    a = s.index("0", 1)
    b = s.index("0", a + 1)
    return a - 1, b - a - 1, s[b + 1:]


def valid(s):
    if len(s) < 2:
        return False
    if s[0] == "0":
        return True
    try:
        i, t, mem = parse(s)
    except ValueError:
        return False
    return len(mem) >= 1 and i >= 1


def F(s, a=None):
    i, t, mem = parse(s)
    mem = rule30(mem)
    if a is not None:
        mem = mem + a                                        # 入力: 記憶に 1 ビット足す（命題6(e) の、入力つきの発展）
    return ("0" + mem) if i is None else ("1" + "1" * i + "0" + "1" * (t + 1) + "0" + mem)


def pose(s, i):
    return "1" + "1" * i + "0" + "0" + s[1:]


def done(s):
    i, t, mem = parse(s)
    return i is not None and t == 1 + (i % 3)


def ans(s):
    i, t, mem = parse(s)
    return int(mem[i % len(mem)])


def A(s, i):
    st = pose(s, i)
    while not done(st):
        st = F(st)
    return ans(st)


def states_upto(I):
    """cap(s) = |s| + 1 <= I の状態を、長さ・辞書式の順に。"""
    res = []
    for L in range(1, I):
        for bits in itertools.product("01", repeat=L):
            s = "".join(bits)
            if valid(s):
                res.append(s)
    return res


def V(m, i):
    """命題6(a) の機械: ちょうど I ビットの番号 m から状態を取り出して、問い i の答えを模擬する。"""
    I = len(m)
    return A(states_upto(I)[int(m, 2)], i)


bad_a = total_a = 0
count_ok = True
for I in range(3, 10):
    lst = states_upto(I)
    count_ok = count_ok and len(lst) <= 2 ** I
    for pos, s in enumerate(lst):
        if s[0] != "0":
            continue                                          # 記憶だけの状態（知性の状態）について確かめる
        m = format(pos, f"0{I}b")
        for i in range(1, 9):
            total_a += 1
            bad_a += V(m, i) != A(s, i)
check("V20-5a", count_ok and bad_a == 0, f"I = 3〜9 で、cap <= I の状態は 2^I 個以下（{count_ok}）。番号からの模擬と系の答えの食い違い {bad_a} 件（{total_a} 通り）")
# (d): 状態 s が列 r を読み出す（問い i_j = j の答えが r_j）なら、r は (番号 m, |r|) から計算できる
bad_dd = 0
for I in range(3, 9):
    lst = states_upto(I)
    for pos, s in enumerate(lst):
        if s[0] != "0":
            continue
        r = [A(s, j) for j in range(1, 13)]
        m = format(pos, f"0{I}b")
        bad_dd += [V(m, j) for j in range(1, len(r) + 1)] != r
check("V20-5d", bad_dd == 0, f"状態が読み出す列 r（12 ビット）を、I ビットの番号と |r| から復元: 食い違い {bad_dd} 件")
# (e): 入力つき。（はじめの状態、入力の記録、歩数）から s_tau を作って読む = 直接の s_tau の答え。記述の長さも比べる
bad_e, rec = 0, []
for _ in range(300):
    mem0 = "".join(rng.choice("01") for _ in range(rng.randint(1, 4)))
    s0 = "0" + mem0
    tau = rng.randint(1, 40)
    o = sorted(rng.sample(range(1, tau + 1), rng.randint(0, min(3, tau))))
    sym = {t: rng.choice("01") for t in o}
    st = s0
    for t in range(1, tau + 1):
        st = F(st, sym.get(t))
    # 「記録から作り直す」側（同じ手続きを、記述だけから）
    st2 = "0" + mem0
    for t in range(1, tau + 1):
        st2 = F(st2, sym.get(t))
    bad_e += any(A(st, i) != A(st2, i) for i in range(1, 7))
    I0, Iobs = len(s0) + 1, sum(2 * math.ceil(math.log2(tau + 1)) + 2 for _ in o) + 2
    rec.append((len(st) + 1, I0 + Iobs + math.ceil(math.log2(tau + 1))))
check("V20-5e", bad_e == 0, f"入力つきの発展 300 通り: 記録から作り直した状態の答えと、直接の答えの食い違い {bad_e} 件。"
      f"（cap(s_tau) の中央値 {sorted(a for a, b in rec)[150]}、I_0 + I_obs + log2 tau の中央値 {sorted(b for a, b in rec)[150]}。小さい例なので、どちらが小さいかは場合による）")
p()

# ---------------------------------------------------------------- V20-6
p("V20-6 命題7: 釣り合った測度（小さい n）")


def hamming_matrix(n):
    xs = np.arange(2 ** n)
    x = xs[:, None] ^ xs[None, :]
    cnt = np.zeros_like(x)
    for b in range(n):
        cnt += (x >> b) & 1
    return cnt


def source(kind, n):
    xs = np.arange(2 ** n)
    bits = (xs[:, None] >> np.arange(n)[None, :]) & 1               # 列ごとのビット（下位が先）
    if kind == "bernoulli":                                         # 独立、1 の確率 0.2
        th = np.full(n, 0.2)
        return np.prod(np.where(bits == 1, th, 1 - th), axis=1)
    if kind == "alternating":                                       # 独立だが定常でない（1 の確率が 0.1 と 0.4 を交互に）
        th = np.where(np.arange(n) % 2 == 0, 0.1, 0.4)
        return np.prod(np.where(bits == 1, th, 1 - th), axis=1)
    if kind == "markov":                                            # 対称なマルコフ連鎖（反転 0.1）
        flips = (bits[:, 1:] != bits[:, :-1]).sum(axis=1)
        return 0.5 * (0.1 ** flips) * (0.9 ** (n - 1 - flips))
    raise ValueError(kind)


rows7 = []
all7 = True
for n in (8, 10):
    Hm = hamming_matrix(n)
    for kind in ("bernoulli", "alternating", "markov"):
        mu = source(kind, n)
        for k in (1, 2):
            Aind = (Hm <= k).astype(np.float64)                     # A[z, y] = 1 if d(z, y) <= k
            Q = np.full(2 ** n, 2.0 ** -n)
            for _it in range(20000):
                ball = Aind @ Q                                     # Q(B(z, k))
                lhs = Aind.T @ (mu / ball)                          # Σ_{z in B(y,k)} mu(z) / Q(B(z,k))
                Qn = Q * lhs
                if np.max(np.abs(Qn - Q)) < 1e-15:
                    Q = Qn
                    break
                Q = Qn
            ball = Aind @ Q
            lhs = Aind.T @ (mu / ball)
            kkt = float(lhs.max())                                  # 最小点では <= 1
            Qe = 0.99 * Q + 0.01 * 2.0 ** -n                        # 一様分布を少し混ぜたもの（正の値。有理数に丸める前の形）
            ball_e = Aind @ Qe
            lhs_e = float((Aind.T @ (mu / ball_e)).max())           # <= 1/0.99 < 2
            Lam = -np.log2(ball_e)
            ELam = float(mu @ Lam)
            # 被覆: 水準 j ごとに、G_j = {z: Q(B(z)) >= 2^-j} を貪欲法で覆う
            cover_ok, worst = True, 0.0
            for j in range(0, n + 1):
                G = ball_e >= 2.0 ** -j
                if not G.any():
                    continue
                uncovered = G.copy()
                used = 0
                while uncovered.any():
                    gains = Aind[uncovered].sum(axis=0)             # 中心 y が新しく覆う個数
                    y = int(np.argmax(gains))
                    uncovered &= ~(Hm[:, y] <= k)
                    used += 1
                bound = (1 + n * math.log(2)) * 2 ** j + 1
                cover_ok = cover_ok and used <= bound
                worst = max(worst, used / bound)
            ent = float(-(mu @ np.log2(mu)))
            thm7 = ent - math.log2(comb(n, k))                      # 定理7 の式の期待値（-log mu - log C(n,k)。スリットがちょうど k 個の形）
            vol = sum(comb(n, t) for t in range(k + 1))             # 球の大きさ V(n,k)（スリットが k 個以下の形で比べるなら、こちら）
            thm7v = ent - math.log2(vol)                            # どの Q でも E[-log Q(B(X,k))] >= H - log V(n,k)（ギブスの不等式）
            naive = float(mu @ (-np.log2(Aind @ mu)))               # 源の球の確率から作る値 E[-log mu(B(X,k))]
            ok = (kkt <= 1 + 1e-6 and lhs_e < 2 and cover_ok and ELam >= thm7v - 1e-9 and ELam <= ent + 1e-9
                  and naive >= ELam - 0.015)                        # 0.015 = -log2 0.99（一様分布を 1% 混ぜた分）
            all7 = all7 and ok
            rows7.append(dict(n=n, source=kind, k=k, kkt_max=kkt, balanced_max=lhs_e, E_Lambda=ELam, entropy=ent, thm7_expr_binomial=thm7,
                              thm7_expr_ball=thm7v, naive=naive, cover_worst_ratio=worst, ok=ok))
            p(f"    n {n:2d} {kind:11s} k {k}: 最小点での条件の最大 {kkt:.6f}（<= 1）、混ぜた後 {lhs_e:.4f}（< 2）、E[Lambda] {ELam:.3f}、"
              f"エントロピー {ent:.3f}、H - log V(n,k) {thm7v:.3f}（H - log C(n,k) は {thm7:.3f}）、源の球の確率から {naive:.3f}、被覆 ÷ 上界の最大 {worst:.3f}")
check("V20-6", all7, "全部の場合で、最小点の条件 <= 1、混ぜた測度は釣り合い（< 2）、被覆の個数は上界以下、H - log V(n,k) <= E[Lambda] <= 源の球の確率から作る値、E[Lambda] <= エントロピー")
p("       （はじめの版は、比べる相手を H - log C(n,k) にしていて「合わない」と出た。スリットが「k 個以下」の量 Lambda と比べるなら、")
p("        球の大きさ V(n,k) を使うのが正しい。点検の側の誤りで、命題の誤りではない。2026-12-01 03:1x に直した）")
p()
p(f"全体: {'全部合う' if ok_all else '合わないものがある'}（{sum(1 for v in summary.values() if v['ok'])}/{len(summary)}）")
(RES / f"{NAME}.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
(RES / f"{NAME}.json").write_text(json.dumps(dict(summary=summary, prop7=rows7), ensure_ascii=False, indent=1), encoding="utf-8")
