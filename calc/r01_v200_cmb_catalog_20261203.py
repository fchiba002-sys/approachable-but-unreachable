# -*- coding: utf-8 -*-
"""Application of Theorem 9 to the microwave sky (Section 6.4, Appendix C): number of harmonic coefficients, catalog by reverse
water-filling with the best-fit spectrum of the Planck 2018 release, bits of six parameter values, comparison with the
measured spectrum. It also draws an earlier form of Figure 2 (fig_sky_v200, not used any more; see r01_v230_fig_sky_20261204.py).
Needs the files named in calc/data/README.md.

The header below was written during the work and is kept as it was, apart from internal labels of the working
sessions. It uses the numbers that the statements had when it was written (README.md gives the present numbers).
Usage (from the repository root):  python -X utf8 calc/r01_v200_cmb_catalog_20261203.py

論文 v2.0（英語版）の、空の記録（宇宙マイクロ波背景放射の温度のゆらぎ）への当てはめ。CPU だけ。数秒。

何を計算するか（走らせる前に決めたこと。2026-12-03）
  入力は、Planck 2018 の公開の温度のパワースペクトル（calc/data/planck2018/ に写しがある。入手元と確かめは、そこの README）。
    - 最良の理論曲線（base-plikHM-TTTEEE-lowl-lowE-lensing の minimum-theory）。D_l [muK^2]、l = 2..2508
    - 測定値（CMB-TT-full）。D_l と誤差、l = 2..2508（高い l では雑音が大きく、負の値もある）
  C_l = 2 pi D_l / (l (l + 1))。等方なガウス場なら、l ごとに 2l + 1 個の実数の係数が、分散 C_l の独立な成分。
  定理10 の逆向きの注水（水準 theta。成分あたりの二乗誤差は min(theta, C_l)）で、
    - 目録のビット数   W = sum_l (2l + 1) * (1/2) * max(0, log2(C_l / theta))
    - 地図の誤差の rms e = sqrt( sum_l (2l + 1) / (4 pi) * min(theta, C_l) )  [muK]
  を出す。地図は、l <= lmax に帯域を限ったもの。雑音・前景・ビームは入れていない（模型の空についての数）。

論文に書く数字
  C-1  lmax = 2500 の成分の数 N、ゆらぎの rms（理論曲線から）
  C-2  lmax = 2500 で、地図の誤差の rms を 30・10・3・1 muK にするときの、水準 theta、目録のビット数 W、1 成分あたりのビット数、
       水準より上にある（記述する）多重極の範囲
  C-3  lmax = 500・1000・1500・2000・2500 で、誤差の rms を、その帯域のゆらぎの rms の 1 割にするときの W
  C-4  法則の側: 6 個のパラメータ（Planck 2018 VI の要旨の値と 1 シグマの誤差）を、誤差の刻みで書くビット数 sum log2(値 / 誤差)
       【2026-12-03 の追記】要旨の 6 個の数のうち、sigma_8 と 100 theta_* は、基本の 6 個のパラメータ
       （omegabh2・omegach2・100 theta_MC・tau・ln(10^10 A_s)・n_s）の A_s と theta_MC の代わり（要旨に、この二つの値と誤差が無いため）
  C-5  確かめ: l <= 1500（雑音が小さい範囲）で、理論曲線の代わりに測定値を使ったときの W（C-2 の 10 muK と同じ水準 theta で）
       【同じ日の追記】入手元の説明では、理論曲線は、測定値と比べるとき、較正の係数の二乗 calPlanck^2 で割る。割った場合も出す
  C-6  図（fig_sky_v200）: 地図の誤差の rms に対する目録のビット数（lmax = 500・1500・2500）と、法則のパラメータのビット数
  C-7  【同じ日の追記】定理10 の下界の誤差の項の見積もり: 証明の中で、群ごとに beta_j を書くのに約 5.5 log2 n ビットかかるので、
       約 5.5 m log2 n ビット（m は群の数）。それが、目録のビット数に対して何割か

使い方: python -X utf8 calc\\r01_v200_cmb_catalog_20261203.py
出力: calc/results/r01_v200_cmb_catalog_20261203.txt・.json、figures/fig_sky_v200.pdf・.png
"""
import hashlib
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "calc" / "data" / "planck2018"
RES = ROOT / "calc" / "results"
FIG_DIR = ROOT / "figures"
F_THEORY = DATA / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
F_MEAS = DATA / "COM_PowerSpect_CMB-TT-full_R3.01.txt"
F_MIN = DATA / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum_R3.01.txt"
SHA = {
    F_THEORY.name: "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51",
    F_MEAS.name: "ccf3113604020536f6f13ccf51680a7316ad0f32da558eee7f625e613bdd5522",
    F_MIN.name: "06b64f4c97484008052bbbdd52f18f205fbcf7defb5ab33d5af30ab72f782c55",
}

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"

out = []
record = {}


def p(s=""):
    out.append(s)
    print(s)


def load(path, cols):
    raw = path.read_bytes()
    got = hashlib.sha256(raw).hexdigest()
    assert got == SHA[path.name], (path.name, got)
    rows = []
    for line in raw.decode("ascii").splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        parts = line.split()
        rows.append([float(parts[c]) for c in cols])
    return np.array(rows)


th = load(F_THEORY, (0, 1))          # l, D_l^TT (theory)
me = load(F_MEAS, (0, 1, 2, 3))      # l, D_l, -dD_l, +dD_l (measured)
ell = th[:, 0].astype(int)
assert ell[0] == 2 and ell[-1] == 2508 and np.all(np.diff(ell) == 1)
assert np.array_equal(me[:, 0].astype(int), ell)
C_th = 2 * math.pi * th[:, 1] / (ell * (ell + 1.0))        # muK^2
C_me = 2 * math.pi * me[:, 1] / (ell * (ell + 1.0))
g = 2 * ell + 1.0                                           # number of real coefficients at each l
assert np.all(C_th > 0)


def sel(lmax):
    return ell <= lmax


def n_modes(lmax):
    return int(g[sel(lmax)].sum())


def rms_signal(C, lmax):
    m = sel(lmax)
    return math.sqrt(float((g[m] * C[m]).sum()) / (4 * math.pi))


def rms_error(C, lmax, theta):
    m = sel(lmax)
    return math.sqrt(float((g[m] * np.minimum(theta, C[m])).sum()) / (4 * math.pi))


def bits(C, lmax, theta):
    m = sel(lmax) & (C > theta)
    return float((g[m] * 0.5 * np.log2(C[m] / theta)).sum())


def theta_for_error(C, lmax, e):
    """水準 theta を、地図の誤差の rms が e になるように決める（二分法。e がゆらぎの rms 以上なら None）。"""
    if e >= rms_signal(C, lmax):
        return None
    lo, hi = 0.0, float(C[sel(lmax)].max())
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rms_error(C, lmax, mid) < e:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------------------------------- C-1
LMAX = 2500
N = n_modes(LMAX)
assert N == (LMAX + 1) ** 2 - 4
sig = rms_signal(C_th, LMAX)
p(f"C-1  lmax = {LMAX}: 成分の数 N = {N}（= (lmax + 1)^2 - 4）。ゆらぎの rms（理論曲線、l = 2..{LMAX}）= {sig:.2f} muK")
record["C1"] = {"lmax": LMAX, "N": N, "rms_signal_muK": sig}

# ------------------------------------------------------------------------------------------- C-2
p("C-2  lmax = 2500 で、地図の誤差の rms を決めたときの、目録のビット数（理論曲線）")
record["C2"] = []
for e in (30.0, 10.0, 3.0, 1.0):
    theta = theta_for_error(C_th, LMAX, e)
    W = bits(C_th, LMAX, theta)
    act = sel(LMAX) & (C_th > theta)
    n_act = int(g[act].sum())
    l_act = ell[act]
    # 水準より上にある多重極は、l の小さい側から一続きとは限らない（音響ピークのため）ので、範囲と個数の両方を出す
    p(f"    e = {e:5.1f} muK: theta = {theta:.4e} muK^2、W = {W:.4e} ビット（= {W / N:.3f} ビット/成分、"
      f"記述する成分 {n_act} 個〈N の {n_act / N:.3f}〉、l = {int(l_act.min())}..{int(l_act.max())} のうち {len(l_act)} 個の l）。"
      f"誤差 ÷ ゆらぎ = {e / sig:.3f}")
    assert abs(rms_error(C_th, LMAX, theta) - e) < 1e-6
    record["C2"].append({"e_muK": e, "theta_muK2": theta, "W_bits": W, "bits_per_mode": W / N, "active_modes": n_act,
                         "l_min_active": int(l_act.min()), "l_max_active": int(l_act.max()), "n_l_active": int(len(l_act))})

# ------------------------------------------------------------------------------------------- C-3
p("C-3  誤差の rms を、その帯域のゆらぎの rms の 1 割にするときの、目録のビット数（理論曲線）")
record["C3"] = []
for lmax in (500, 1000, 1500, 2000, 2500):
    s = rms_signal(C_th, lmax)
    theta = theta_for_error(C_th, lmax, 0.1 * s)
    W = bits(C_th, lmax, theta)
    n = n_modes(lmax)
    p(f"    lmax = {lmax:4d}: N = {n:8d}、ゆらぎの rms = {s:6.2f} muK、誤差 = {0.1 * s:5.2f} muK、theta = {theta:.4e}、"
      f"W = {W:.4e} ビット（{W / n:.3f} ビット/成分）")
    record["C3"].append({"lmax": lmax, "N": n, "rms_signal_muK": s, "theta_muK2": theta, "W_bits": W})
ws = [r["W_bits"] for r in record["C3"]]
assert all(a < b for a, b in zip(ws, ws[1:]))          # 帯域を広げると、目録は増える

# ------------------------------------------------------------------------------------------- C-4
PARAMS = [                       # Planck 2018 VI の要旨（arXiv:1807.06209）の値と、68% の誤差
    ("Omega_c h^2", 0.120, 0.001),
    ("Omega_b h^2", 0.0224, 0.0001),
    ("n_s", 0.965, 0.004),
    ("tau", 0.054, 0.007),
    ("100 theta_*", 1.0411, 0.0003),
    ("sigma_8", 0.811, 0.006),
]
law = 0.0
p("C-4  法則の側: 6 個のパラメータを、誤差の刻みで書くビット数 log2(値 / 誤差)")
for name, val, err in PARAMS:
    b = math.log2(val / err)
    law += b
    p(f"    {name:12s} = {val} +- {err}: {b:.2f} ビット")
p(f"    合計 {law:.1f} ビット")
record["C4"] = {"law_parameter_bits": law, "params": PARAMS}
for r in record["C2"]:
    p(f"    e = {r['e_muK']:5.1f} muK の目録 ÷ パラメータのビット数 = {r['W_bits'] / law:.3e}")

# ------------------------------------------------------------------------------------------- C-5
LCHK = 1500
r10 = [r for r in record["C2"] if r["e_muK"] == 10.0][0]
theta10 = r10["theta_muK2"]
W_th = bits(C_th, LCHK, theta10)
C_me_pos = np.where(C_me > 0, C_me, 1e-300)
W_me = bits(C_me_pos, LCHK, theta10)
neg = int((me[sel(LCHK), 1] <= 0).sum())
p(f"C-5  確かめ（l <= {LCHK}、theta = {theta10:.4e}）: 理論曲線で W = {W_th:.4e}、測定値で W = {W_me:.4e} ビット"
  f"（比 {W_me / W_th:.4f}。測定値が 0 以下の l は {neg} 個）")
raw_min = F_MIN.read_bytes()
assert hashlib.sha256(raw_min).hexdigest() == SHA[F_MIN.name]
base = {}
for line in raw_min.decode("ascii", errors="replace").splitlines():
    parts = line.split()
    if len(parts) >= 3 and parts[2] in ("omegabh2", "omegach2", "theta", "tau", "logA", "ns", "calPlanck", "sigma8", "thetastar"):
        base[parts[2]] = float(parts[1])
cal = base["calPlanck"]
W_th_cal = bits(C_th / cal ** 2, LCHK, theta10)
p(f"     較正の係数 calPlanck = {cal:.6f}（最良の当てはめのファイルから）。理論曲線を calPlanck^2 で割ると W = {W_th_cal:.4e}、"
  f"測定値との比 {W_me / W_th_cal:.4f}")
p("     最良の当てはめの、基本の 6 個のパラメータの値（誤差は、このファイルには無い）: "
  + ", ".join(f"{k} = {base[k]:.6g}" for k in ("omegabh2", "omegach2", "theta", "tau", "logA", "ns"))
  + f"。導かれる量: sigma8 = {base['sigma8']:.4g}, 100 theta_* = {base['thetastar']:.6g}")
record["C5"] = {"lmax": LCHK, "theta_muK2": theta10, "W_theory": W_th, "W_measured": W_me, "ratio": W_me / W_th,
                "nonpositive_measured": neg, "calPlanck": cal, "W_theory_calibrated": W_th_cal,
                "ratio_calibrated": W_me / W_th_cal, "base_parameters_best_fit": base}

# ------------------------------------------------------------------------------------------- C-7
M_GROUPS = int(sel(LMAX).sum())
mlog = M_GROUPS * math.log2(N)
p(f"C-7  定理10 の下界の誤差の項の見積もり（lmax = {LMAX}）: 群の数 m = {M_GROUPS}、m log2 n = {mlog:.0f}、"
  f"5.5 m log2 n = {5.5 * mlog:.4e} ビット")
record["C7"] = {"m": M_GROUPS, "m_log2_n": mlog, "five_point_five_m_log2_n": 5.5 * mlog, "share": []}
for r in record["C2"]:
    share = 5.5 * mlog / r["W_bits"]
    p(f"    e = {r['e_muK']:5.1f} muK: 目録に対する割合 {share:.3f}")
    record["C7"]["share"].append({"e_muK": r["e_muK"], "share": share})

# ------------------------------------------------------------------------------------------- C-6 図
plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 9, "legend.fontsize": 8, "pdf.fonttype": 42,
                     "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
fig, ax = plt.subplots(figsize=(5.4, 3.5))
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
for s in ("left", "bottom"):
    ax.spines[s].set_color(MUTED)
    ax.spines[s].set_linewidth(0.8)
ax.tick_params(colors=MUTED, labelsize=8, width=0.8, length=3)
ax.grid(True, color=GRID, linewidth=0.8)
ax.set_axisbelow(True)
es = np.geomspace(0.3, 100.0, 140)
curve_rec = {}
for lmax, col, ls in ((2500, BLUE, "-"), (1500, ORANGE, (0, (5, 2))), (500, AQUA, (0, (1.5, 1.5)))):
    s = rms_signal(C_th, lmax)
    xs, ys = [], []
    for e in es:
        if e >= 0.98 * s:
            continue
        theta = theta_for_error(C_th, lmax, float(e))
        xs.append(float(e))
        ys.append(bits(C_th, lmax, theta))
    ax.plot(xs, ys, color=col, lw=2, ls=ls, label=rf"catalog, $\ell \leq {lmax}$")
    curve_rec[str(lmax)] = {"e_muK": xs, "W_bits": ys}
ax.axhline(law, color=INK, lw=1.2, ls=(0, (3, 2)))
ax.text(0.33, law * 1.6, f"six parameters of the law at their measured precision ({law:.0f} bits)", fontsize=7.5, color=INK)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(0.3, 100)
ax.set_ylim(10, 3e8)
ax.set_xlabel(r"rms error of the reproduced map ($\mu$K)")
ax.set_ylabel("bits")
leg = ax.legend(frameon=False, loc="upper right")
for t in leg.get_texts():
    t.set_color(INK)
fig.tight_layout()
fig.savefig(FIG_DIR / "fig_sky_v200.pdf")
fig.savefig(FIG_DIR / "fig_sky_v200.png", dpi=220)
p("C-6  図を書いた: fig_sky_v200.pdf・.png（地図の誤差の rms に対する目録のビット数。lmax = 500・1500・2500。横線は法則のパラメータ）")
record["C6"] = curve_rec

RES.mkdir(exist_ok=True)
(RES / "r01_v200_cmb_catalog_20261203.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
(RES / "r01_v200_cmb_catalog_20261203.json").write_text(json.dumps(record, ensure_ascii=False, indent=1), encoding="utf-8")
print("書いた: calc/results/r01_v200_cmb_catalog_20261203.txt・.json")
