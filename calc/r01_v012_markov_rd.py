# -*- coding: utf-8 -*-
"""Numerical example for Theorem 8: upper and lower bounds on the rate-distortion function of a symmetric binary Markov chain
(blocks of length L, Blahut's algorithm with its dual lower bound, and a Wyner-Ziv-type lower bound).
Output: calc/results/r01_v012_markov_rd.json. The Japanese header is kept because the script copies its paragraph on the
method into the output file.

The header below was written during the work and is kept as it was, apart from internal labels of the working
sessions. It uses the numbers that the statements had when it was written (README.md gives the present numbers).
Usage (from the repository root):  python -X utf8 calc/r01_v012_markov_rd.py

論文 v0.12 の定理7' の数値例: 相関のある事実（対称マルコフ連鎖）のレート歪み関数 R_mu(rho) を上下から挟む。

方法（すべて L ビットのブロックの上の厳密な式。浮動小数は倍精度）
- 上界: Blahut-Arimoto の出力分布 q から作った試験通信路 Q(y|x) = q(y) A(x,y) / c(x)（A = exp(s d_H)）の
  歪み D_Q と相互情報量 I(p,Q)。R_L(D_Q) <= I(p,Q)、R_mu(D_Q/L) <= R_L(D_Q)/L（劣加法性）
- 下界: Blahut の双対の下界 R_L(D) >= s D - sum_x p(x) log c(x) - log max_y sum_x p(x) A(x,y)/c(x)（任意の q と s<0 で成り立つ）
  と、ブロック版の Wyner-Ziv の下界 R_mu(rho) >= R_L(L rho)/L - (H(X^L)/L - h)
- A は1ビットごとの 2x2 行列 [[1,e^s],[e^s,1]] のクロネッカー積なので、1回の作用は O(L 2^L)
- 点検: (i) L=1 の一様な2値では R = 1 - h2(D)、(ii) 独立同分布 Bernoulli(0.2) では R = h2(0.2) - h2(D)（論文の系7(a)）

使い方: python -X utf8 calc/r01_v012_markov_rd.py
結果: calc/results/r01_v012_markov_rd.json
"""
import json
import math
import time
from pathlib import Path

import numpy as np

LN2 = math.log(2.0)


def h2(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -(x * math.log2(x) + (1 - x) * math.log2(1 - x))


def kron_apply(v, mats, L):
    """mats[l] は 2x2。v（長さ 2^L）に、軸 l ごとに mats[l] を掛ける"""
    w = v.reshape([2] * L)
    for ax in range(L):
        m = mats[ax]
        w0 = np.take(w, 0, axis=ax)
        w1 = np.take(w, 1, axis=ax)
        w = np.stack([m[0][0] * w0 + m[0][1] * w1, m[1][0] * w0 + m[1][1] * w1], axis=ax)
    return w.reshape(-1)


def source_markov(L, qflip):
    x = np.arange(2 ** L)
    bits = [(x >> (L - 1 - l)) & 1 for l in range(L)]
    p = np.full(2 ** L, 0.5)
    for l in range(L - 1):
        diff = bits[l] != bits[l + 1]
        p = p * np.where(diff, qflip, 1 - qflip)
    return p


def source_iid(L, theta):
    x = np.arange(2 ** L)
    p = np.ones(2 ** L)
    for l in range(L):
        b = (x >> l) & 1
        p = p * np.where(b == 1, theta, 1 - theta)
    return p


def blahut(p, L, s, max_iter=40000, tol_bits=1e-7, check_every=100):
    a = math.exp(s)
    M = [[1.0, a], [a, 1.0]]
    Md = [[0.0, a], [a, 0.0]]
    mats = [M] * L
    q = np.full(2 ** L, 1.0 / 2 ** L)
    it = 0
    res = None
    while True:
        c = kron_apply(q, mats, L)
        c2 = kron_apply(p / c, mats, L)
        if it % check_every == 0 or it >= max_iter:
            # 歪み: sum_x p(x) c'(x)/c(x)、c'(x) = sum_l (軸 l だけ Md の作用) q
            cd = np.zeros_like(q)
            for l in range(L):
                ml = [M] * L
                ml[l] = Md
                cd += kron_apply(q, ml, L)
            D = float(np.sum(p * cd / c))
            qprime = q * c2
            mask = qprime > 0
            I = s * D - float(np.sum(p * np.log(c))) + float(np.sum(qprime[mask] * np.log(q[mask] / qprime[mask])))
            LB = s * D - float(np.sum(p * np.log(c))) - math.log(float(np.max(c2)))
            res = {"iter": it, "D_total": D, "rho": D / L, "UB_bits_per_q": I / (L * LN2), "LB_block_bits_per_q": LB / (L * LN2)}
            if (I - LB) / (L * LN2) < tol_bits or it >= max_iter:
                res["gap_bits_per_q"] = (I - LB) / (L * LN2)
                return res
        q = q * c2
        q = q / q.sum()
        it += 1


out = {"method": __doc__.split("方法")[1][:400]}

# ---- 点検 (i): L=1、一様 ----
chk = []
for s in [-1.0, -2.0, -3.0]:
    r = blahut(np.array([0.5, 0.5]), 1, s)
    chk.append({"s": s, "rho": r["rho"], "UB": r["UB_bits_per_q"], "LB": r["LB_block_bits_per_q"], "exact_1-h2": 1 - h2(r["rho"])})
out["check_L1_uniform"] = chk

# ---- 点検 (ii): 独立同分布 Bernoulli(0.2)、L=8 ----
chk = []
for s in [-1.5, -2.5]:
    r = blahut(source_iid(8, 0.2), 8, s)
    chk.append({"s": s, "rho": r["rho"], "UB": r["UB_bits_per_q"], "LB": r["LB_block_bits_per_q"], "exact_h2(0.2)-h2(rho)": h2(0.2) - h2(r["rho"])})
out["check_iid_0.2_L8"] = chk

# ---- 本題: 対称マルコフ ----
results = []
for qflip in [0.1]:
    h = h2(qflip)
    for L in [8, 12, 14, 16]:
        p = source_markov(L, qflip)
        HL = 1 + (L - 1) * h  # H(X^L) [bits]
        wz = HL / L - h
        for s in [-1.5, -2.0, -2.5, -3.0]:
            t0 = time.time()
            r = blahut(p, L, s, max_iter=40000 if L <= 14 else 20000)
            rho = r["rho"]
            row = {
                "q": qflip, "L": L, "s_nats": s, "iter": r["iter"], "gap_bits_per_q": r["gap_bits_per_q"],
                "rho": rho,
                "upper_R_mu": r["UB_bits_per_q"],
                "lower_R_mu_WZ": r["LB_block_bits_per_q"] - wz,
                "WZ_width": wz,
                "thm7_bound_h-h2(rho)": h - h2(rho),
                "entropy_rate_h": h,
                "sec": round(time.time() - t0, 1),
            }
            results.append(row)
            print(json.dumps(row, ensure_ascii=False))
out["markov"] = results

res_dir = Path(__file__).resolve().parent / "results"
res_dir.mkdir(exist_ok=True)
(res_dir / "r01_v012_markov_rd.json").write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
print("checks:", json.dumps({k: out[k] for k in ["check_L1_uniform", "check_iid_0.2_L8"]}, ensure_ascii=False))
