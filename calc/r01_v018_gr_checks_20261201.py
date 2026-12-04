# -*- coding: utf-8 -*-
"""Checks V30-V32 (Appendix B.1, the causal wall in general relativity with matter): the change of the constraint equations
under K' = K + a h (symbolic); the Jacobian determinant of the map from perfect-fluid variables to (rho, J)
(symbolic and at random points); the inverse map for dust.
Output: calc/results/r01_v018_gr_checks_20261201.txt

Usage (from the repository root):  python -X utf8 calc/r01_v018_gr_checks_20261201.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
from pathlib import Path

import numpy as np
import sympy as sp

out = []


def p(s=""):
    print(s)
    out.append(s)


# ------------------------------------------------------------------ V30
a = sp.symbols("a", real=True)
k11, k12, k13, k22, k23, k33 = sp.symbols("k11 k12 k13 k22 k23 k33", real=True)
K = sp.Matrix([[k11, k12, k13], [k12, k22, k23], [k13, k23, k33]])
Kp = K + a * sp.eye(3)


def lhs(M):
    return M.trace() ** 2 - sum(M[i, j] ** 2 for i in range(3) for j in range(3))


diff = sp.expand(lhs(Kp) - lhs(K) - (4 * a * K.trace() + 6 * a**2))
p("V30 拘束条件の差（K' = K + a h、1点の正規直交枠）")
p(f"  (tr K')^2 - |K'|^2 - [(tr K)^2 - |K|^2] - (4 a tr K + 6 a^2) = {diff}（0 なら一致）")
assert diff == 0

# ------------------------------------------------------------------ V31
mu, P, c, v1, v2, v3 = sp.symbols("mu P c v1 v2 v3", real=True)
g2 = 1 / (1 - v1**2 - v2**2 - v3**2)
# p は mu の関数。mu で微分するとき dp/dmu = c とする（P をその場の値、c をその場の傾きとして扱う）
w = (mu + P) * g2
dw_dmu = (1 + c) * g2
rho_row = [dw_dmu - c] + [sp.diff(w, vi) for vi in (v1, v2, v3)]
rows = [rho_row]
for i, vi in enumerate((v1, v2, v3)):
    row = [dw_dmu * vi] + [sp.diff(w, vj) * vi + (w if i == j else 0) for j, vj in enumerate((v1, v2, v3))]
    rows.append(row)
Jac = sp.Matrix(rows)
det = sp.simplify(Jac.det())
expected = sp.simplify(w**3 * (g2 * (1 - c) + c))
ratio = sp.simplify(det / expected)
p()
p("V31 完全流体のデータ (mu, v) -> (rho, J) のヤコビ行列")
p(f"  行列式 ÷ [w^3 (gamma^2 (1 - c) + c)] = {ratio}（定数なら、行列式はこの形）")
rng = np.random.default_rng(20261201)
f_det = sp.lambdify((mu, P, c, v1, v2, v3), Jac.det(), "numpy")
worst = np.inf
n_pts = 200_000
mus = rng.uniform(0.01, 10.0, n_pts)
Ps = rng.uniform(0.0, 1.0, n_pts) * mus          # 0 <= p <= mu
cs = rng.uniform(0.0, 1.0, n_pts)                # 0 <= dp/dmu <= 1
vs = rng.normal(size=(n_pts, 3))
vs = vs / np.linalg.norm(vs, axis=1, keepdims=True) * rng.uniform(0.0, 0.999, n_pts)[:, None]
vals = f_det(mus, Ps, cs, vs[:, 0], vs[:, 1], vs[:, 2])
gam2 = 1 / (1 - (vs**2).sum(axis=1))
ws = (mus + Ps) * gam2
bracket = gam2 * (1 - cs) + cs
p(f"  乱数の点 {n_pts:,} 個（0.01 <= mu <= 10、0 <= p <= mu、0 <= c <= 1、|v| < 0.999）:")
p(f"    行列式の符号がすべて同じ: {bool(np.all(vals > 0) or np.all(vals < 0))}、最小の |行列式| / w^3 = {np.min(np.abs(vals) / ws**3):.6f}")
p(f"    かっこの中 gamma^2 (1 - c) + c の最小値 = {bracket.min():.6f}（1 以上のはず）")
assert np.all(vals > 0) or np.all(vals < 0)
assert bracket.min() >= 1 - 1e-12

# ------------------------------------------------------------------ V32
p()
p("V32 塵（p = 0）の逆の式")
mu_d = rng.uniform(0.01, 10.0, n_pts)
gam2_d = 1 / (1 - (vs**2).sum(axis=1))
rho_d = mu_d * gam2_d
J_d = rho_d[:, None] * vs
v_back = J_d / rho_d[:, None]
mu_back = rho_d - (J_d**2).sum(axis=1) / rho_d
p(f"  v = J / rho の最大の誤差 = {np.abs(v_back - vs).max():.2e}、mu = rho - |J|^2 / rho の最大の相対誤差 = {np.abs(mu_back / mu_d - 1).max():.2e}")
p(f"  rho > |J| がすべての点で成り立つ: {bool(np.all(rho_d > np.linalg.norm(J_d, axis=1)))}")
assert np.abs(mu_back / mu_d - 1).max() < 1e-8

res = Path(__file__).resolve().parent / "results" / "r01_v018_gr_checks_20261201.txt"
res.write_text("\n".join(out) + "\n", encoding="utf-8")
print("保存:", res)
