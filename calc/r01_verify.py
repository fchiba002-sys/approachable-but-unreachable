# -*- coding: utf-8 -*-
"""Checks V1-V6: de Sitter horizon entropy formula (symbolic), information capacity I_max of the universe
(Planck 2018 + CODATA 2018), counting lemma, small description-length experiments, reading time of large formal proofs.
Output: calc/results/r01_verify.txt

Usage (from the repository root):  python -X utf8 calc/r01_verify.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import base64
import contextlib
import io
import lzma
import math
import os
import pathlib
import sys

import mpmath as mp
import sympy as sp

sys.stdout.reconfigure(encoding="utf-8")

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
_lines = []


def log(s=""):
    print(s)
    _lines.append(s)


# ------------------------------------------------------------------ V1
log("=== V1: ド・ジッター地平のエントロピー（記号計算） ===")
Lam, lP = sp.symbols("Lambda ell_P", positive=True)
R = sp.sqrt(3 / Lam)                  # Λ>0 の宇宙の地平の半径
A = 4 * sp.pi * R**2                  # 地平の面積
S = A / (4 * lP**2)                   # ベッケンシュタイン＝ホーキングのエントロピー（k_B 単位）
N_bound = 3 * sp.pi / (Lam * lP**2)   # ブッソの N 限界
log(f"A = 4πR² = {sp.simplify(A)}")
log(f"S = A/(4ℓ_P²) = {sp.simplify(S)}")
log(f"S − 3π/(Λℓ_P²) を簡約した結果: {sp.simplify(S - N_bound)}  （0 なら一致）")

# ------------------------------------------------------------------ V2
log("")
log("=== V2: 宇宙の情報容量 I_max の数値 ===")
mp.mp.dps = 50
c = mp.mpf("299792458")                 # 光速 [m/s]（定義値）
hbar = mp.mpf("1.054571817e-34")        # 換算プランク定数 [J s]（CODATA 2018）
G = mp.mpf("6.67430e-11")               # 万有引力定数 [m^3 kg^-1 s^-2]（CODATA 2018）
Mpc = mp.mpf("3.0856775814913673e22")   # 1 メガパーセク [m]
ly = mp.mpf("9.4607304725808e15")       # 1 光年 [m]
H0 = mp.mpf("67.4") * 1000 / Mpc        # ハッブル定数 [1/s]（Planck 2018: 67.4 km/s/Mpc）
Omega_L = mp.mpf("0.6847")              # ダークエネルギーの密度パラメータ（Planck 2018）
Lam_v = 3 * Omega_L * H0**2 / c**2      # 宇宙定数 Λ [1/m^2]
lP2_v = hbar * G / c**3                 # プランク長の2乗 [m^2]
S_v = 3 * mp.pi / (Lam_v * lP2_v)       # エントロピー（ナット単位）
I_max = S_v / mp.log(2)                 # ビット単位
R_v = mp.sqrt(3 / Lam_v)
log(f"H0 = {mp.nstr(H0, 6)} 1/s")
log(f"Λ  = {mp.nstr(Lam_v, 6)} 1/m²")
log(f"ℓ_P = {mp.nstr(mp.sqrt(lP2_v), 7)} m")
log(f"地平の半径 R = √(3/Λ) = {mp.nstr(R_v, 6)} m（約 {mp.nstr(R_v / ly / 10**8, 4)} 億光年）")
log(f"S/k_B = 3π/(Λℓ_P²) = {mp.nstr(S_v, 6)}")
log(f"I_max = S/(k_B ln 2) = {mp.nstr(I_max, 6)} ビット")
log(f"log10(I_max) = {mp.nstr(mp.log10(I_max), 6)},  log2(I_max) = {mp.nstr(mp.log(I_max, 2), 6)}")

# ------------------------------------------------------------------ V3
log("")
log("=== V3: 数え上げ補題（鳩の巣原理） ===")
k, n = sp.symbols("k n", integer=True, nonnegative=True)
total = sp.summation(2**k, (k, 0, n - 1))
log(f"長さ 0〜n−1 の 0/1 列の個数 = Σ_(k=0)^(n−1) 2^k = {sp.simplify(total)}")
log(f"2^n − (その個数) = {sp.simplify(2**n - total)}")
log("→ 長さ n の 0/1 列（2^n 個）のうち、少なくとも1つは、n ビット未満のどんな記述でも表せない")
for nn in (8, 16, 20):
    count = sum(2**j for j in range(nn))        # 実際に足し合わせて確認
    assert count == 2**nn - 1
    log(f"  n={nn}: 記述の候補 {count} 個 < 列 {2**nn} 個")
for kk in (8, 20):
    log(f"  k ビット以上短く記述できる列の割合 < 2^(1−k):  k={kk} → {2.0 ** (1 - kk):.3g}")

# ------------------------------------------------------------------ V4
log("")
log("=== V4: 記述量の比較実験（周期列・√2・乱数列） ===")


def seq_periodic(m):
    return ("01" * (m // 2 + 1))[:m]


def seq_sqrt2(m):
    # √2 の2進展開の先頭 m ビット = floor(√2 × 2^(m−1)) の2進表記（整数演算なので誤差なし）
    return bin(math.isqrt(2 << (2 * (m - 1))))[2:]


def seq_random(m):
    data = os.urandom((m + 7) // 8)
    return "".join(f"{b:08b}" for b in data)[:m]


def to_bytes(bits):
    padded = bits + "0" * (-len(bits) % 8)
    return int(padded, 2).to_bytes(len(padded) // 8, "big") if padded else b""


def lzma_bits(bits):
    return 8 * len(lzma.compress(to_bytes(bits), preset=9 | lzma.PRESET_EXTREME))


# 「人間の言語（Python）」による記述。変数 n を与えると、先頭 n ビットを出力する
PROG_PERIODIC = "print(('01'*(n//2+1))[:n])"
PROG_SQRT2 = "import math;print(bin(math.isqrt(2<<2*(n-1)))[2:])"


def random_prog(bits):
    # 乱数列は、データそのものを埋め込む以外に短く書く方法がない（上限の見積もり）
    b64 = base64.b64encode(to_bytes(bits)).decode()
    return ("import base64;print(''.join(f'{x:08b}' for x in base64.b64decode('"
            + b64 + "'))[:n])")


def run_prog(src, m):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(src, {"n": m})
    return buf.getvalue().strip()


log(f"（参考）lzma は空のデータでも {lzma_bits('')} ビットの固定部分（ヘッダなど）を出力する")
log("        n | lzma:周期列 | lzma:√2 | lzma:乱数列 | プログラム:周期列 | プログラム:√2 | プログラム:乱数列")
for m in (1_000, 10_000, 100_000, 1_000_000):
    s_per, s_sq, s_rnd = seq_periodic(m), seq_sqrt2(m), seq_random(m)
    assert len(s_per) == len(s_sq) == len(s_rnd) == m
    p_rnd = random_prog(s_rnd)
    # 各プログラムを実際に実行し、出力が目的の列と一致することを確かめる
    assert run_prog(PROG_PERIODIC, m) == s_per
    assert run_prog(PROG_SQRT2, m) == s_sq
    assert run_prog(p_rnd, m) == s_rnd
    log(f"{m:>9} | {lzma_bits(s_per):>11} | {lzma_bits(s_sq):>7} | {lzma_bits(s_rnd):>11} | "
        f"{8 * len(PROG_PERIODIC):>17} | {8 * len(PROG_SQRT2):>13} | {8 * len(p_rnd):>16}")
log("単位はビット（プログラムは ASCII 1文字＝8ビットで数えた）。")
log("プログラムはすべて実行し、出力が目的の列と一致することを確認済み。")
log("注意: 圧縮器やプログラムの長さは、コルモゴロフ複雑性の『上限』にすぎない（例示であって証明ではない）。")

# ------------------------------------------------------------------ V5
log("")
log("=== V5（参考）: 総当たりで調べ尽くせる理論の長さ ===")
ops = mp.mpf(10) ** 120   # ロイド（2002）による、宇宙がこれまでに行えた演算回数の見積もり（原典未確認）
L_cl = mp.log(ops, 2)
log(f"2^L ≤ 10^120 → L ≤ {mp.nstr(L_cl, 5)} ビット（約 {mp.nstr(L_cl / 8, 3)} バイト）")
log(f"量子探索（グローバー法: 平方根の高速化）でも L ≤ {mp.nstr(2 * L_cl, 5)} ビット（約 {mp.nstr(2 * L_cl / 8, 3)} バイト）")
log("→ 長さ L ビットの理論を総当たりで全部試すには 2^L 回の試行が要る。宇宙全体の計算力を使っても、")
log("  総当たりで調べ尽くせるのは、ごく短い理論（数十〜百バイト程度）まで。")

# ------------------------------------------------------------------ V6
log("")
log("=== V6（参考）: 巨大な形式証明を人間が読み通すのにかかる時間 ===")
reading = {
    "フェルマーの最終定理（2026年9月、第三者の数え直し）": 13_499_380,
    "リーマン予想（2026年11月、報道値 約1740万行）": 17_400_000,
}
per_day = 1 * 8 * 3600   # 1秒に1行、1日8時間読むと仮定
for name, n_lines in reading.items():
    days = n_lines / per_day
    log(f"{name}: {n_lines:,} 行 → {days:,.0f} 日（約 {days / 365:.1f} 年）")
log("→ 『読み通す』だけなら年単位で可能。ただし、読み通すことと、なぜ正しいかを理解することは別。")

(OUT / "r01_verify.txt").write_text("\n".join(_lines) + "\n", encoding="utf-8")
print(f"\n結果を保存しました: {OUT / 'r01_verify.txt'}")
