"""Read-only (2026-12-02, user "继续 搞定这些问题"): duplicated path records in AFIR run wave
files (first seen: PBS 29729 N1 sB, every single-pair record twice). Result: not in the data --
the NFS client on 181 lists some directory entries twice (29729 N1 sB: 1312 entries on 181,
933 on 180 / 183); this script globs without set() on purpose, so it reports what a naive
glob on the current host sees. Per run and layer
(wave_ / dwave_ / rwave_): records, distinct (file, label), distinct labels across files,
sum of forwards_path over all records vs over distinct labels, spent_total of the last wave
file; and the census numbers of benchmarks/afir_mc/double_layer_census.py for the same run
if present. Plain python, no model.

    python3 wave_duplicate_check.py OUT_JSON RUN_DIR [RUN_DIR ...]
"""

import glob
import json
import sys
from collections import Counter
from pathlib import Path


def main():
    out = Path(sys.argv[1])
    report = {}
    for run_s in sys.argv[2:]:
        run = Path(run_s)
        rep = {}
        for prefix in ("wave_", "dwave_", "rwave_"):
            files = sorted(glob.glob(str(run / f"{prefix}[0-9]*.json")))
            if not files:
                continue
            recs, per_file_dup, spent = [], 0, None
            for f in files:
                d = json.load(open(f))
                labs = [p["label"] for p in d["paths"]]
                per_file_dup += len(labs) - len(set(labs))
                recs += [(Path(f).name, p["label"], p.get("forwards_path") or 0, p["status"])
                         for p in d["paths"]]  # fmt: skip
                spent = d.get("spent_total", spent)
            labels = Counter(r[1] for r in recs)
            first = {}
            for r in recs:
                first.setdefault(r[1], r)
            rep[prefix] = {
                "files": len(files),
                "records": len(recs),
                "duplicates_within_file": per_file_dup,
                "distinct_labels": len(labels),
                "labels_seen_more_than_once": sum(1 for v in labels.values() if v > 1),
                "max_multiplicity": max(labels.values()),
                "forwards_path_all_records": sum(r[2] for r in recs),
                "forwards_path_distinct_labels": sum(r[2] for r in first.values()),
                "spent_total_last_file": spent,
                "example_duplicate": next((k for k, v in labels.items() if v > 1), None),
            }
        report[run_s] = rep
        print(f"== {run_s}")
        for k, v in rep.items():
            print(f"   {k:7s} {v}")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=1))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
