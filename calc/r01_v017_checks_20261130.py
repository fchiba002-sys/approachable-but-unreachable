# -*- coding: utf-8 -*-
"""Checks V28-V29 (second statement of Proposition 2, the causal wall): the comoving distance eta_0 + eta_eps beyond
which the region Z can be taken for an observer whose worldline ends today; a random-point test of the cone inequalities.
Output: calc/results/r01_v017_checks_20261130.txt

Usage (from the repository root):  python -X utf8 calc/r01_v017_checks_20261130.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
from pathlib import Path

import mpmath as mp
import numpy as np

out = []


def p(s=""):
    print(s)
    out.append(s)


# ------------------------------------------------------------------ V28
mp.mp.dps = 30
c = mp.mpf("299792458")
Mpc = mp.mpf("3.0856775814913673e22")
Gly = c * mp.mpf("365.25") * 86400 * mp.mpf("1e9")      # 1 Gly（ユリウス年）
H0 = mp.mpf("67.4") * 1000 / Mpc
Om, OL, Or = mp.mpf("0.3153"), mp.mpf("0.6847"), mp.mpf("9.1e-5")
dH = c / H0


def inv_a2E(a):
    return 1 / mp.sqrt(Or + Om * a + OL * a**4)


eta0 = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-4"), mp.mpf("1e-2"), 1]) / Gly
d_eh = dH * mp.quad(inv_a2E, [1, 10, 100, mp.inf]) / Gly
eta_eps = dH * mp.quad(inv_a2E, [0, mp.mpf("1e-5"), mp.mpf("1e-3")]) / Gly
p("V28 世界線が今日で終わる観測者について、領域 Z をとれる共動距離（命題1 の後半）")
p(f"  η_0 = {mp.nstr(eta0, 6)} Gly、η_ε（a = 1e-3）= {mp.nstr(eta_eps, 6)} Gly")
p(f"  η_0 + η_ε = {mp.nstr(eta0 + eta_eps, 6)} Gly（小数2桁に丸めると {float(eta0 + eta_eps):.2f}）")
p(f"  比べる値（永遠に続く観測者）: η_∞ = {mp.nstr(eta0 + d_eh, 6)} Gly、η_∞ + η_ε = {mp.nstr(eta0 + d_eh + eta_eps, 6)} Gly")
p(f"  今の事象の地平線までの距離 = {mp.nstr(d_eh, 6)} Gly")
p("  η_0 + η_ε の計算には、今より後の膨張（a > 1）の積分は入っていない。")

# ------------------------------------------------------------------ V29
p()
p("V29 命題1 の後半の不等式（3次元の乱数の点）")
rng = np.random.default_rng(20261130)
e_end, e_eps = float(eta0), float(eta_eps)


def unit_vectors(n):
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def sample_violations(chi_Z, r, n=400_000):
    """J^+(Z) と J^-(Z) の点を乱数でとり、J^-(X) に入る点の数を数える。"""
    center = np.array([chi_Z, 0.0, 0.0])
    # Z の点（球の中に一様）
    z = center + unit_vectors(n) * (r * rng.random(n) ** (1 / 3))[:, None]
    # 未来側: η ∈ [η_ε, η_end]、変位の長さ ≤ η − η_ε
    eta_f = e_eps + (e_end - e_eps) * rng.random(n)
    xf = z + unit_vectors(n) * ((eta_f - e_eps) * rng.random(n) ** (1 / 3))[:, None]
    in_f = np.linalg.norm(xf, axis=1) <= (e_end - eta_f)
    # 過去側: η ∈ [0, η_ε]、変位の長さ ≤ η_ε − η
    eta_p = e_eps * rng.random(n)
    xp = z + unit_vectors(n) * ((e_eps - eta_p) * rng.random(n) ** (1 / 3))[:, None]
    in_p = np.linalg.norm(xp, axis=1) <= (e_end - eta_p)
    return int(in_f.sum()), int(in_p.sum())


def directed_violation(chi_Z, r):
    """X にいちばん近い Z の点から、X に向かって光の速さで過去へ進んだ点（η → 0）が J^-(X) に入るか。"""
    eta = 1e-9
    x = (chi_Z - r) - (e_eps - eta)       # X からの距離
    return x <= (e_end - eta)


thr = e_end + e_eps
for r in (0.5, 2.0):
    for factor in (1.001, 1.05, 1.5):
        chi_Z = thr * factor + r
        nf, npast = sample_violations(chi_Z, r)
        p(f"  r = {r} Gly、χ_Z − r = {factor} × (η_end + η_ε): J^-(X) に入った点 未来側 {nf}・過去側 {npast}（各 400,000 点）、X に向けた端の点が入るか: {directed_violation(chi_Z, r)}")
        assert nf == 0 and npast == 0 and not directed_violation(chi_Z, r)
    for factor in (0.999, 0.95):
        chi_Z = thr * factor + r
        hit = directed_violation(chi_Z, r)
        p(f"  r = {r} Gly、χ_Z − r = {factor} × (η_end + η_ε): X に向けた端の点が J^-(X) に入るか: {hit}（条件を破ると交わる）")
        assert hit
# 未来側だけなら、条件は χ_Z − r > η_end − η_ε でよい（過去側が η_ε の分だけ厳しい）
chi_Z = (e_end - e_eps) * 1.001 + 1.0
nf, npast = sample_violations(chi_Z, 1.0)
p(f"  参考: χ_Z − r = 1.001 × (η_end − η_ε) のとき、未来側 {nf} 点・過去側 {npast} 点が J^-(X) に入る（過去側の円錐が条件を決める）")
p("  結論: χ_Z − r > η_end + η_ε なら交わらず、下回ると交わる点がある。")

res = Path(__file__).resolve().parent / "results" / "r01_v017_checks_20261130.txt"
res.write_text("\n".join(out) + "\n", encoding="utf-8")
print("保存:", res)
