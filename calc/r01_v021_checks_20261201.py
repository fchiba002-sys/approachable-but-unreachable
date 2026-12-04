# -*- coding: utf-8 -*-
"""Checks for the example with n = 14, k = 2 of the exchange law at finite n (Supplementary Information) and for the number of
changes of a binary digit of an increasing sum (Proposition 29(c)). A third part concerns an experiment that is no longer in
the paper; it reads calc/results/r01_v020_source_transfer_exp_20261201_full.json, a stored output of that experiment,
which is kept in this repository for this purpose only.

The header below was written during the work and is kept as it was, apart from internal labels of the working
sessions. It uses the numbers that the statements had when it was written (README.md gives the present numbers).
Usage (from the repository root):  python -X utf8 calc/r01_v021_checks_20261201.py

論文 v0.21 のための確かめ（論文 v0.20 への独立の検証の指摘のうち、計算で確かめられるもの）。

 V21-1: 付録A.9 の数値例。対称なマルコフ連鎖（反転 0.1）、n = 14、k = 2 で、定理7 の式（二項係数 C(n,k) の形）の期待値
        H - log2 C(14,2) と、球の大きさ V(14,2) で数えた値 H - log2 V(14,2)。論文 v0.20 は、後者の 0.37 を「定理7 の式の期待値」と書いていた。
 V21-2: 下から単調に近づく和の 2 進展開の第 i 桁は、高々 2^i - 1 回しか変わらない（だから、論文の Ω の宇宙は、
        命題5′ の (c) の型〈変わる回数の上限 g(i) = 2^i〉に入る）。無作為の単調な列で確かめる。
 V21-3: 実験 2D の、負荷で分けた集計（負荷 1.414 以下と 2 以上）。R が 2/3〜3/2 に入る割合と、三つの予測の誤差。
使い方: python -X utf8 calc\\r01_v021_checks_20261201.py
出力: calc/results/r01_v021_checks_20261201.txt
"""
import json
import math
import random
import statistics
from fractions import Fraction
from math import comb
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


def h2(x):
    return 0.0 if x <= 0 or x >= 1 else -x * math.log2(x) - (1 - x) * math.log2(1 - x)


# ---------------------------------------------------------------- V21-1
p("V21-1 付録A.9 の数値例（対称なマルコフ連鎖、反転 0.1、n = 14、k = 2）")
n, k, flip = 14, 2, 0.1
H = 1 + (n - 1) * h2(flip)                                   # 先頭は公平、あとは反転 0.1 の対称な連鎖
vol = sum(comb(n, t) for t in range(k + 1))
a, b = H - math.log2(comb(n, k)), H - math.log2(vol)
check("V21-1", abs(a - 0.589) < 0.001 and abs(b - 0.369) < 0.001,
      f"エントロピー H = {H:.4f}。定理7 の式（スリットが k 個以下の理論の下限。二項係数の形）H - log2 C(14,2) = {a:.4f}、"
      f"球の大きさで数えた形 H - log2 V(14,2) = {b:.4f}（V = {vol}）。論文に書くのは前者の 0.59")
p()

# ---------------------------------------------------------------- V21-2
p("V21-2 下から単調に近づく和の、2 進展開の第 i 桁が変わる回数は 2^i - 1 以下")
rng = random.Random(20261201)
worst = {}
bad = 0
for trial in range(400):
    s = Fraction(0)
    T = rng.randint(50, 400)
    incs = [Fraction(1, 2 ** rng.randint(1, 14)) for _ in range(T)]
    tot = sum(incs)
    scale = Fraction(rng.randint(1, 999), 1000) / tot              # 極限が 1 未満になるように縮める
    prev = [0] * 13
    changes = [0] * 13
    for inc in incs:
        s += inc * scale
        for i in range(1, 13):
            dgt = int(s * 2 ** i) % 2
            if dgt != prev[i]:
                changes[i] += 1
                prev[i] = dgt
    for i in range(1, 13):
        bad += changes[i] > 2 ** i - 1
        worst[i] = max(worst.get(i, 0), changes[i])
check("V21-2", bad == 0, "無作為の単調な列 400 本で、第 i 桁（i = 1〜12）の変わった回数が 2^i - 1 を超えたもの "
      f"{bad} 件。見つかった最大: " + "、".join(f"i={i}: {worst[i]}（上限 {2 ** i - 1}）" for i in (1, 2, 3, 4, 6, 8)))
p("       理由: 和が増えるだけなので、先頭 i 桁を整数として読んだ値 floor(2^i S) も増えるだけで、0 から 2^i - 1 までしかとらない")
p()

# ---------------------------------------------------------------- V21-3
p("V21-3 実験 2D の、負荷で分けた集計（判定の基準には入っていない分け方。スクリプトの merge が計算していたもの）")
d = json.loads((RES / "r01_v020_source_transfer_exp_20261201_full.json").read_text(encoding="utf-8"))
cells = d["cells"]
res = {}
for name, sel in (("負荷 1.414 以下", lambda c: c["load"] < 1.5), ("負荷 2 以上", lambda c: c["load"] >= 1.5)):
    cc = [c for c in cells if c["kind"] == "c" and c["C_fair"] > 0 and sel(c)]
    bc = [c for c in cells if c["kind"] in ("b", "c") and sel(c)]
    Rs = [c["R"] for c in cc]
    inside = sum(1 for x in Rs if 2 / 3 <= x <= 1.5) / len(Rs)
    mae = {k2: statistics.fmean(abs(c["rho"] - c[f"rho_{k2}"]) for c in bc) for k2 in ("X", "N", "M")}
    res[name] = dict(n_c=len(cc), median_R=statistics.median(Rs), inside=inside, n_bc=len(bc), mae=mae)
    p(f"    {name}: 型 (c) {len(cc)} 個、R の中央値 {statistics.median(Rs):.3f}、2/3〜3/2 に入る割合 {inside:.2f}。"
      f"外れの率の予測の誤差（(b)(c) の {len(bc)} 個）: X {mae['X']:.4f}、N {mae['N']:.4f}、M {mae['M']:.4f}")
lo, hi = res["負荷 1.414 以下"], res["負荷 2 以上"]
check("V21-3", lo["mae"]["X"] < min(lo["mae"]["N"], lo["mae"]["M"]) and hi["mae"]["X"] >= hi["mae"]["N"] and lo["inside"] >= 2 / 3 and hi["inside"] < 0.2,
      "負荷 1.414 以下では X の誤差がいちばん小さく、R の 3 分の 2 以上が基準の幅に入る。負荷 2 以上では、X の誤差は N より小さくない"
      "（どの予測も、外れの率が少数派の割合に近いので、この指標はほとんど区別しない）")
p()
p(f"全体: {'全部合う' if ok_all else '合わないものがある'}")
(RES / "r01_v021_checks_20261201.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
(RES / "r01_v021_checks_20261201.json").write_text(json.dumps(dict(v21_1=dict(H=H, binomial=a, ball=b), v21_3=res), ensure_ascii=False, indent=1), encoding="utf-8")
