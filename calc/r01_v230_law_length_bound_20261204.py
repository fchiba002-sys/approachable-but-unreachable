# -*- coding: utf-8 -*-
"""Paper v2.3: an upper bound on the length of the whole law of the microwave sky, and what follows for the catalog. CPU only, seconds.

What is computed (fixed before running, 2026-12-04)
  L-1  The length, in bits, of a compressed copy of the source of a public Boltzmann code that computes the angular power
       spectrum of the model from its parameters: CAMB release 2.0.5 with the library forutils 1.1.3 that it needs, and the
       parameter file of the Planck 2018 best fit that the release contains (inifiles/planck_2018.ini).
       The archives are read as data (tarfile, in memory); nothing in them is executed or unpacked to disk.
       Three sets are measured:
         (a) what the Makefile of the command-line program compiles (fortran/Makefile, fortran/Makefile_main: the files in
             SOURCEFILES and the driver inidriver.f90), the two Makefiles, all Fortran sources and the Makefile of forutils,
             and the parameter file;
         (b) set (a) and every data file in the directory fortran/ (one table: HighLExtrapTemplate_lenspotentialCls.dat,
             used for extrapolating the lensing potential);
         (c) every file of fortran/ except its subdirectory tests/ (this adds the interfaces to two other recombination
             codes, a test driver and the documentation page), with forutils and the parameter file as in (a).
       Each set is put into one stream (for each file: its path, its length, its bytes; files in the order of their paths)
       and compressed with three standard methods (xz/LZMA preset 9 extreme, bzip2 level 9, zlib level 9). The bound is the
       smallest of the three for set (b): it contains everything that the build of the command-line program and its run
       with the parameter file can read from the release.
  L-2  The catalog of the model sky (reverse water-filling of Theorem 10 with the best-fit spectrum, as in
       r01_v200_cmb_catalog_20261203.py) at errors of 30, 20, 15, 10, 5, 3 and 1 microkelvin, and the error terms of the
       lower bound that do not involve the deficiency (5.5 m log2 n, as in r01_v210_cmb_error_terms_20261203.py).
  L-3  The root-mean-square error of the map below which (i) the lower bound on every description exceeds the bound of
       L-1 (the description of the sky is longer than the whole law), and (ii) it exceeds twice that bound (a description
       that contains the law has more catalog than law). Both for the bound of L-1 and, for comparison, for sets (a), (c).
  L-4  The tail bound for the deficiency: under the measure, the deficiency exceeds k bits with probability at most 2^-k
       (Markov's inequality for the integral test of (R1)); the values of k for probabilities 1e-6, 1e-9, 1e-12.
  L-5  How much the catalog changes when all variances are multiplied by 1 + delta (delta = 0.001, 0.0064, 0.01): the
       best-fit spectrum stands in for the mean squares of the sky, and this shows the size of the effect of such a mismatch.
  L-1b [added 2026-12-04, before running] The 25 files taken from forutils in
       L-1 are all its Fortran sources and Makefiles; 12 of them belong to its unit tests (folder tests/), which the build of
       the library does not compile. Set (b) without these 12 files is measured as well (expected, from an independent
       recomputation: 3,408,928 bits with xz). The bound of the paper stays set (b), which is the larger number.

usage: python -I -X utf8 calc/r01_v230_law_length_bound_20261204.py
output: calc/results/r01_v230_law_length_bound_20261204.txt and .json
"""
import bz2
import hashlib
import io
import json
import lzma
import math
import tarfile
import zlib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "calc" / "results"
CODE = ROOT / "calc" / "data" / "boltzmann_code"
F_CAMB = CODE / "camb_2.0.5" / "CAMB-2.0.5.tar.gz"
F_FORU = CODE / "forutils_1.1.3" / "forutils-1.1.3.tar.gz"
F_THEORY = ROOT / "calc" / "data" / "planck2018" / "COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt"
SHA = {
    F_CAMB.name: "861d16f7154a83d6222eb8504751ef4de7cd0b2252825fea1f38d58d37e05e4c",
    F_FORU.name: "369576b56c28a5c6300a83020588084e49418b52d4d6a425d1a636cc14f1da15",
    F_THEORY.name: "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51",
}

# What fortran/Makefile_main of CAMB 2.0.5 compiles for the command-line program (variable SOURCEFILES with its defaults, and DRIVER)
SOURCEFILES = (
    "constants config classes MathUtils RungeKuttaDP45 DarkAge21cm DarkEnergyInterface SourceWindows massive_neutrinos "
    "model results bessels hyperspherical_bessels hyperspherical_bessels_airy hyperspherical_bessels_smallnu "
    "hyperspherical_bessels_olver recfast DarkEnergyFluid DarkEnergyPPF PowellMinimize DarkEnergyQuintessence equations "
    "reionization InitialPower halofit SPkNonLinear SecondOrderPK ExternalNonLinearRatio lensing SeparableBispectrum "
    "cmbmain camb camb_python inidriver"
).split()

out = []
record = {}


def p(s=""):
    out.append(s)
    print(s)


def read_tar(path):
    raw = path.read_bytes()
    got = hashlib.sha256(raw).hexdigest()
    assert got == SHA[path.name], (path.name, got)
    files = {}
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as tf:
        for m in tf.getmembers():
            if m.isfile():
                name = m.name.split("/", 1)[1] if "/" in m.name else m.name   # drop the top folder of the archive
                files[name] = tf.extractfile(m).read()
            else:
                assert m.isdir(), ("not a file or a folder", m.name)
    return files, len(raw)


def stream(named):
    """One decodable stream: for each file its path, its length and its bytes, in the order of the paths."""
    parts = []
    for name in sorted(named):
        data = named[name]
        parts.append(name.encode("utf-8") + b"\n" + str(len(data)).encode("ascii") + b"\n" + data)
    return b"".join(parts)


def compressed_sizes(blob):
    return {
        "xz": len(lzma.compress(blob, format=lzma.FORMAT_XZ, preset=9 | lzma.PRESET_EXTREME)),
        "bzip2": len(bz2.compress(blob, 9)),
        "zlib": len(zlib.compress(blob, 9)),
    }


# ------------------------------------------------------------------------------------------- L-1
camb, camb_bytes = read_tar(F_CAMB)
foru, foru_bytes = read_tar(F_FORU)
p("L-1  Length of a compressed copy of the source of a public Boltzmann code")
p(f"     archives: {F_CAMB.name} ({camb_bytes} bytes), {F_FORU.name} ({foru_bytes} bytes); hashes as recorded")

fortran_all = {k: v for k, v in camb.items() if k.startswith("fortran/")}
fortran_top = {k: v for k, v in fortran_all.items() if "/" not in k[len("fortran/"):]}
makefiles = {k: v for k, v in fortran_top.items() if k.split("/")[-1].startswith("Makefile")}
assert sorted(makefiles) == ["fortran/Makefile", "fortran/Makefile_main"], sorted(makefiles)
mk = makefiles["fortran/Makefile_main"].decode("utf-8")
for name in SOURCEFILES:
    assert ("fortran/" + name + ".f90") in fortran_top, name
    if name != "inidriver":
        assert name in mk, ("not named in Makefile_main", name)
compiled = {"fortran/" + name + ".f90": fortran_top["fortran/" + name + ".f90"] for name in SOURCEFILES}
data_files = {k: v for k, v in fortran_top.items() if not k.endswith(".f90") and k not in makefiles and not k.endswith(".html")}
other_top = {k: v for k, v in fortran_top.items() if k not in compiled and k not in makefiles and k not in data_files}
ini = {"inifiles/planck_2018.ini": camb["inifiles/planck_2018.ini"]}
assert b"base_plikHM_TTTEEE_lowl_lowE_lensing" in ini["inifiles/planck_2018.ini"]
foru_src = {"forutils/" + k: v for k, v in foru.items() if k.endswith(".f90") or k.split("/")[-1].startswith("Makefile")}
foru_other = sorted(k for k in foru if ("forutils/" + k) not in foru_src)

set_a = {}
set_a.update(compiled)
set_a.update(makefiles)
set_a.update(foru_src)
set_a.update(ini)
set_b = dict(set_a)
set_b.update(data_files)
set_c = dict(set_b)
set_c.update(other_top)

p(f"     compiled Fortran files of CAMB: {len(compiled)} ({sum(len(v) for v in compiled.values())} bytes); Makefiles: 2 "
  f"({sum(len(v) for v in makefiles.values())} bytes)")
p(f"     forutils: {len(foru_src)} source files and Makefiles ({sum(len(v) for v in foru_src.values())} bytes); "
  f"not counted there: {foru_other}")
p(f"     data files in fortran/: {sorted((k, len(v)) for k, v in data_files.items())}")
p(f"     other files at the top of fortran/ (only in set (c)): {sorted((k, len(v)) for k, v in other_top.items())}")
p(f"     not counted from fortran/: {sorted(k for k in fortran_all if k not in fortran_top)}")
p(f"     parameter file: inifiles/planck_2018.ini ({len(ini['inifiles/planck_2018.ini'])} bytes)")

record["L1"] = {"archives": {F_CAMB.name: {"bytes": camb_bytes, "sha256": SHA[F_CAMB.name]},
                             F_FORU.name: {"bytes": foru_bytes, "sha256": SHA[F_FORU.name]}}, "sets": {}}
bound_bits = {}
for label, s in (("a", set_a), ("b", set_b), ("c", set_c)):
    blob = stream(s)
    sizes = compressed_sizes(blob)
    best = min(sizes, key=sizes.get)
    bound_bits[label] = 8 * sizes[best]
    lines = sum(v.count(b"\n") for k, v in s.items() if k.endswith(".f90"))
    p(f"     set ({label}): {len(s)} files, {len(blob)} bytes in one stream, {lines} lines of Fortran; compressed: "
      + ", ".join(f"{k} {v} bytes" for k, v in sizes.items())
      + f"; smallest: {best}, {8 * sizes[best]} bits = {8 * sizes[best] / 1e6:.3f} x 10^6 bits")
    record["L1"]["sets"][label] = {"files": len(s), "stream_bytes": len(blob), "fortran_lines": lines,
                                   "compressed_bytes": sizes, "best": best, "bits": 8 * sizes[best]}
S = bound_bits["b"]
p(f"     bound used in the paper (set (b)): S = {S} bits = {S / 1e6:.2f} x 10^6 bits")
record["L1"]["S_bits"] = S

# L-1b: set (b) without the unit tests of forutils
tests = sorted(k for k in set_b if k.startswith("forutils/tests/"))
set_b_notests = {k: v for k, v in set_b.items() if k not in tests}
blob = stream(set_b_notests)
sizes = compressed_sizes(blob)
lines_tests = sum(set_b[k].count(b"\n") for k in tests if k.endswith(".f90"))
p(f"L-1b forutils: {len(tests)} of the {len(foru_src)} files belong to its unit tests ({lines_tests} lines of Fortran): {tests}")
p(f"     set (b) without them: {len(set_b_notests)} files, {len(blob)} bytes in one stream; compressed: "
  + ", ".join(f"{k} {v} bytes" for k, v in sizes.items()) + f"; xz: {8 * sizes['xz']} bits = {8 * sizes['xz'] / 1e6:.3f} x 10^6 bits")
record["L1b"] = {"test_files": tests, "test_fortran_lines": lines_tests, "files": len(set_b_notests),
                 "stream_bytes": len(blob), "compressed_bytes": sizes, "bits_xz": 8 * sizes["xz"]}

# ------------------------------------------------------------------------------------------- L-2
raw = F_THEORY.read_bytes()
assert hashlib.sha256(raw).hexdigest() == SHA[F_THEORY.name]
rows = []
for line in raw.decode("ascii").splitlines():
    if not line.strip() or line.lstrip().startswith("#"):
        continue
    parts = line.split()
    rows.append((float(parts[0]), float(parts[1])))
arr = np.array(rows)
ell = arr[:, 0].astype(int)
assert ell[0] == 2 and ell[-1] == 2508 and np.all(np.diff(ell) == 1)
LMAX = 2500
sel = ell <= LMAX
ell = ell[sel]
C = 2 * math.pi * arr[sel, 1] / (ell * (ell + 1.0))     # muK^2
g = 2 * ell + 1.0
n = int(g.sum())
m = int(len(ell))
assert n == (LMAX + 1) ** 2 - 4 == 6254997 and m == 2499


def rms_error(theta, var=C):
    return math.sqrt(float((g * np.minimum(theta, var)).sum()) / (4 * math.pi))


def bits(theta, var=C):
    act = var > theta
    return float((g[act] * 0.5 * np.log2(var[act] / theta)).sum())


def theta_for_error(e, var=C):
    lo, hi = 0.0, float(var.max())
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if rms_error(mid, var) < e:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def catalog(e, var=C):
    return bits(theta_for_error(e, var), var)


E_TERMS = 5.5 * m * math.log2(n)
p()
p(f"L-2  Catalog of the model sky (n = {n}, m = {m}); error terms of the lower bound without the deficiency: "
  f"5.5 m log2 n = {E_TERMS:.0f} bits")
record["L2"] = {"n": n, "m": m, "error_terms_bits": E_TERMS, "rows": []}
for e in (30.0, 20.0, 15.0, 10.0, 5.0, 3.0, 1.0):
    w = catalog(e)
    lower = w - E_TERMS
    p(f"     error {e:5.1f} muK: catalog W = {w:.4g} bits; lower bound W - terms = {lower:.4g} bits; "
      f"(W - terms) / S = {lower / S:.2f}; (W - terms - S) / S = {(lower - S) / S:.2f}")
    record["L2"]["rows"].append({"error_muK": e, "W_bits": w, "lower_bits": lower, "lower_over_S": lower / S})

# ------------------------------------------------------------------------------------------- L-3


def error_where_lower_bound_is(target):
    """The rms error e at which W(e) - E_TERMS = target (W decreases as e grows)."""
    lo, hi = 1e-6, rms_error(float(C.max())) * 0.999999
    if catalog(hi) - E_TERMS > target:
        return None
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if catalog(mid) - E_TERMS > target:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


p()
p("L-3  Errors below which the lower bound on every description exceeds the bound on the law")
record["L3"] = {}
for label in ("b", "a", "c"):
    sb = bound_bits[label]
    e1 = error_where_lower_bound_is(sb)
    e2 = error_where_lower_bound_is(2 * sb)
    p(f"     set ({label}), S = {sb / 1e6:.3f} x 10^6 bits: W - terms > S for errors below {e1:.2f} muK; "
      f"W - terms > 2 S for errors below {e2:.2f} muK")
    record["L3"][label] = {"S_bits": sb, "error_longer_than_law_muK": e1, "error_more_catalog_than_law_muK": e2}

# ------------------------------------------------------------------------------------------- L-4
p()
p("L-4  Tail of the deficiency under the measure: probability that it exceeds k bits is at most 2^-k")
record["L4"] = {}
for prob in (1e-6, 1e-9, 1e-12):
    k = math.ceil(math.log2(1 / prob))
    p(f"     probability at most {prob:g} for k = {k} bits (2^-{k} = {2.0 ** -k:.3g})")
    record["L4"][f"{prob:g}"] = k

# ------------------------------------------------------------------------------------------- L-5
p()
p("L-5  Change of the catalog at a fixed error when all variances are multiplied by 1 + delta")
record["L5"] = []
for delta in (0.001, 0.0064, 0.01):
    for e in (10.0, 1.0):
        w0 = catalog(e)
        w1 = catalog(e, C * (1 + delta))
        p(f"     delta = {delta}: error {e:4.1f} muK: {w1 - w0:+.4g} bits ({(w1 - w0) / w0 * 100:+.3f}% of the catalog; "
          f"{(w1 - w0) / E_TERMS:.3f} of the error terms)")
        record["L5"].append({"delta": delta, "error_muK": e, "change_bits": w1 - w0})

RES.mkdir(parents=True, exist_ok=True)
(RES / "r01_v230_law_length_bound_20261204.txt").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
(RES / "r01_v230_law_length_bound_20261204.json").write_text(json.dumps(record, indent=1), encoding="utf-8", newline="\n")
