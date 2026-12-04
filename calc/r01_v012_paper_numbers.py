# -*- coding: utf-8 -*-
"""Extracts and rounds the numbers quoted in the paper from calc/results/r01_v012_markov_rd.json.
Output: calc/results/r01_v012_paper_numbers.json

Usage (from the repository root):  python -X utf8 calc/r01_v012_paper_numbers.py
Comments and printed messages are in Japanese and use the numbers that the statements had in earlier versions
of the paper; README.md explains each script in English and gives the present numbers.
"""
import json
import math
from pathlib import Path

base = Path(__file__).resolve().parent / "results"
d = json.loads((base / "r01_v012_markov_rd.json").read_text(encoding="utf-8"))


def h2(x):
    return -(x * math.log2(x) + (1 - x) * math.log2(1 - x))


row = [r for r in d["markov"] if r["L"] == 16 and r["s_nats"] == -1.5][0]
rho = row["rho"]
h = row["entropy_rate_h"]
out = {
    "source": "symmetric Markov chain, flip probability 0.1, L = 16, s = -1.5 nats",
    "rho": rho,
    "entropy_rate": h,
    "R_lower": row["lower_R_mu_WZ"],
    "R_upper": row["upper_R_mu"],
    "thm7_bound": row["thm7_bound_h-h2(rho)"],
    "h2_rho_savings_if_independent": h2(rho),
    "savings_upper_bound_h_minus_R_lower": h - row["lower_R_mu_WZ"],
    "gap_within_block_bits": row["gap_bits_per_q"],
    "checks": {
        "L1_uniform_max_abs_err": max(abs(c["UB"] - c["exact_1-h2"]) for c in d["check_L1_uniform"]),
        "iid_0.2_L8_max_abs_err": max(abs(c["UB"] - c["exact_h2(0.2)-h2(rho)"]) for c in d["check_iid_0.2_L8"]),
    },
    "rounded_for_paper": {
        "rho": round(rho, 4),
        "entropy_rate": round(h, 3),
        "R_lower": round(row["lower_R_mu_WZ"], 3),
        "R_upper": round(row["upper_R_mu"], 3),
        "thm7_bound": round(row["thm7_bound_h-h2(rho)"], 3),
        "h2_rho": round(h2(rho), 2),
        "savings_upper": round(h - row["lower_R_mu_WZ"], 2),
    },
}
(base / "r01_v012_paper_numbers.json").write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
print(json.dumps(out, ensure_ascii=False, indent=1))
