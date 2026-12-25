"""b09 384 K：删通道、停留时间阈值、能垒误差对产物分布的影响（只用总账表 2 / 表 6 的 DFT 自由能）。

用法：python benchmarks/afir_mc/b09_channel_value.py --out <DIR>
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

T = 384.0
R_KCAL = 1.987204e-3
RT = R_KCAL * T
KT_H = 2.083661912e10 * T  # k_B T / h, 1/s
STATES = ["R", "(2+1)", "(4+1)"]
# 1 M 标准态 dG（kcal/mol，相对孤立 ald6O + dmc）：总账表 2；(2+1) = M0342，(4+1) = r41_sA_r55_F
G_MIN = {"R": 0.0, "(2+1)": -18.58, "(4+1)": -30.00}
# TS：dG、正向起点、去向权重（表 3 的 200 对射击；TS-2OMe-cis 等为单一去向）
TS = {
    "hcA_r38": (21.41, "R", {"(2+1)": 1.0}),
    "cis_r154": (22.16, "R", {"(2+1)": 1.0}),
    "hcB_r1": (24.74, "R", {"(2+1)": 1.0}),
    "TS-2OMe": (26.80, "R", {"(2+1)": 0.559, "(4+1)": 0.441}),
    "TS-2OMe-cis": (27.98, "R", {"(2+1)": 1.0}),
    "r41_sA_r55": (27.19, "R", {"(4+1)": 1.0}),
    "r208_6": (7.45, "(2+1)", {"(4+1)": 1.0}),
    "TS-2OMe-2": (19.17, "(2+1)", {"(4+1)": 1.0}),
}
STAGES = [
    ("只有船式 TS-2OMe", ["TS-2OMe"]),
    ("+ TS-2OMe-2", ["TS-2OMe", "TS-2OMe-2"]),
    ("+ 半椅入口", ["TS-2OMe", "TS-2OMe-2", "hcA_r38", "cis_r154", "hcB_r1"]),
    ("+ 直接 (4+1)、船式 cis",
     ["TS-2OMe", "TS-2OMe-2", "hcA_r38", "cis_r154", "hcB_r1", "r41_sA_r55", "TS-2OMe-cis"]),
    ("+ r208_6（全网）", list(TS)),
]
TIMES = [10.0, 60.0, 600.0, 21600.0]
P0 = np.array([1.0, 0.0, 0.0])
EPS = 0.05


def rate(dg):
    return KT_H * np.exp(-dg / RT)


def matrix(names, shift=None):
    m = np.zeros((3, 3))
    for n in names:
        g, src, probs = TS[n]
        g += (shift or {}).get(n, 0.0)
        i = STATES.index(src)
        for dst, w in probs.items():
            j = STATES.index(dst)
            fwd, rev = w * rate(g - G_MIN[src]), w * rate(g - G_MIN[dst])
            m[j, i] += fwd
            m[i, i] -= fwd
            m[i, j] += rev
            m[j, j] -= rev
    return m


def pop(m, t):
    return expm(m * t) @ P0


def residence(m, t):
    """各状态在 [0, t] 内的停留时间（s）。"""
    b = np.zeros((6, 6))
    b[:3, :3], b[:3, 3:] = m, np.eye(3)
    return expm(b * t)[:3, 3:] @ P0


def tv(a, b):
    return 0.5 * float(np.abs(a - b).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    out = Path(ap.parse_args().out)
    out.mkdir(parents=True, exist_ok=True)
    ref = {t: pop(matrix(TS), t) for t in TIMES}
    entry = {n: rate(v[0]) for n, v in TS.items() if v[1] == "R"}
    rng = np.random.default_rng(0)
    noise = {}
    for sigma in (1.0, 2.0):
        d = np.array([
            [tv(pop(matrix(TS, dict(zip(TS, rng.normal(0, sigma, len(TS))))), t), ref[t])
             for t in TIMES] for _ in range(1000)])
        noise[f"sigma_{sigma:g}"] = {"median": np.median(d, 0).tolist(),
                                     "q95": np.quantile(d, 0.95, 0).tolist()}
    stages = []
    for t in (60.0, 21600.0):
        for label, names in STAGES:
            m = matrix(names)
            tau = residence(m, t)
            stages.append({"t_s": t, "network": label, "pop": pop(m, t).tolist(),
                           "residence_s": tau.tolist(),
                           "dG_star": (RT * np.log(KT_H * tau / EPS)).tolist()})
    res = {
        "temp_K": T, "eps": EPS, "states": STATES, "times_s": TIMES,
        "G_min": G_MIN, "G_ts": {n: v[0] for n, v in TS.items()},
        "pop_full": {str(t): p.tolist() for t, p in ref.items()},
        "leave_one_out_tv": {
            n: [tv(pop(matrix([x for x in TS if x != n]), t), ref[t]) for t in TIMES] for n in TS},
        "entry_share": {n: k / sum(entry.values()) for n, k in entry.items()},
        "stages": stages, "ts_energy_noise_tv": noise,
        "half_life_21_s": {lab: float(np.log(2) / rate(g)) for lab, g in (
            ("r208_6 对 M0342 (26.03)", 26.03), ("TS-2OMe-2 对 SI (2+1) (29.6)", 29.6),
            ("TS-2OMe-2 对 M0342 (37.75)", 37.75))},
    }
    (out / "channel_value.json").write_text(json.dumps(res, ensure_ascii=False, indent=1))
    for n, v in res["leave_one_out_tv"].items():
        print(f"{n:12s}", " ".join(f"{x:.4f}" for x in v))
    for s in stages:
        print(int(s["t_s"]), s["network"], [round(x, 1) for x in s["dG_star"]])
    print(res["half_life_21_s"], noise)


if __name__ == "__main__":
    main()
