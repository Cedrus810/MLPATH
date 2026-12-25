"""b09 回放第 1 步：两个种子的 TS 表重合多少，命中次数能否预测漏掉的 TS（只读，不调模型）。

同一 TS 的判据：|dE| <= 0.05 eV（basin_energy_eV），且按元素对排序的原子间距 RMS 差 <= --dtol（对置换和镜像不变）。
用法：python benchmarks/afir_mc/b09_ts_overlap.py --out <DIR> [--dtol 0.05]
"""
import argparse
import collections
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NET = HERE / "results/2026-12-22/network_access"


def load(seed):
    d = NET / f"b09_{seed}"
    ts = json.loads((d / "ts_table.json").read_text())["ts"]
    mins = {m["min_id"]: m for m in json.loads((d / "min_table.json").read_text())["mins"]}
    return ts, mins


def fingerprint(pos, numbers):
    x = np.asarray(pos, float)
    i, j = np.triu_indices(len(numbers), 1)
    d = np.linalg.norm(x[i] - x[j], axis=1)
    a, b = np.minimum(numbers[i], numbers[j]), np.maximum(numbers[i], numbers[j])
    return d[np.lexsort((d, b, a))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--dtol", type=float, default=0.05)
    args = ap.parse_args()
    from ase.io import read

    numbers = read(HERE.parent / "carbene_ambimodal/results/2026-12-12/b09_qm_optts/hcA_r38.xyz").numbers
    data = {}
    for s in ("sA", "sB"):
        ts, mins = load(s)
        for t in ts:
            t["fp"] = fingerprint(t["positions"], numbers)
            ids = [mins[m]["identity"] for m in t["min_sides"]] if t["min_sides"] else None
            t["channel"] = tuple(sorted(ids)) if ids else None
        data[s] = ts
    A, B = data["sA"], data["sB"]
    E = np.abs(np.subtract.outer([t["energy_eV"] for t in A], [t["energy_eV"] for t in B]))
    D = np.array([[np.sqrt(((a["fp"] - b["fp"]) ** 2).mean()) for b in B] for a in A])
    D[E > 0.05] = np.inf
    near = np.sort(D[np.isfinite(D)])
    res = {"nearest_pairs": near[:80].round(4).tolist(), "dtol": args.dtol}

    def overlap(sel):
        ia = [i for i, t in enumerate(A) if sel(t)]
        ib = [j for j, t in enumerate(B) if sel(t)]
        sub = D[np.ix_(ia, ib)] if ia and ib else np.full((len(ia), len(ib)), np.inf)
        ma = [i for k, i in enumerate(ia) if sub.shape[1] and sub[k].min() <= args.dtol]
        mb = [j for k, j in enumerate(ib) if sub.shape[0] and sub[:, k].min() <= args.dtol]
        m = min(len(ma), len(mb))
        return {"nA": len(ia), "nB": len(ib), "A_in_B": len(ma), "B_in_A": len(mb),
                "lincoln_petersen": round(len(ia) * len(ib) / m, 1) if m else None}

    layer = {"gen0": lambda t: t["source_exp"] == "gen0", "network": lambda t: t["source_exp"] != "gen0"}
    conn = lambda t: t["link_status"] == "connected"  # noqa: E731
    res["overlap"] = {"all": overlap(lambda t: True), "connected": overlap(conn),
                      **{k: overlap(f) for k, f in layer.items()}}
    # 命中次数 -> 另一种子里也有的比例
    by = collections.defaultdict(lambda: [0, 0])
    for ts, mat in ((A, D), (B, D.T)):
        for i, t in enumerate(ts):
            h = t["hits"]
            k = "1" if h == 1 else "2" if h == 2 else "3-5" if h <= 5 else ">=6"
            by[k][0] += 1
            by[k][1] += bool(mat[i].min() <= args.dtol)
    res["replicated_by_hits"] = {k: by[k] for k in ("1", "2", "3-5", ">=6")}
    ca = collections.Counter(t["channel"] for t in A if t["channel"] and conn(t))
    cb = collections.Counter(t["channel"] for t in B if t["channel"] and conn(t))
    both = set(ca) & set(cb)
    res["channels"] = {"nA": len(ca), "nB": len(cb), "both": len(both),
                       "ts_in_shared_A": sum(ca[c] for c in both), "ts_in_shared_B": sum(cb[c] for c in both)}
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / f"overlap_d{args.dtol:g}.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=None))


if __name__ == "__main__":
    main()
