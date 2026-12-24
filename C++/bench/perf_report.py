#!/usr/bin/env python3
"""Prints Markdown tables from the CSVs that perf_history.sh writes.

Usage: perf_report.py OUT_DIR THREADS REF [REF...]

Times are sums of per-case median times (bench_golden's time_ms), in
seconds. The last column compares the first REF with the last.
"""
import collections
import csv
import os
import sys

METHODS = ["rigid", "tps_l2", "tps_kc", "grbf_l2", "grbf_kc", "em_tps", "em_grbf"]
GROUPS = ["synthetic", "road", "neuropal-within", "neuropal-across", "dragon", "bunny"]


def load(out, ref, job):
    path = os.path.join(out, f"{ref.replace('/', '_')}_{job}.csv")
    if not os.path.exists(path):
        return []
    with open(path) as f:
        rows = list(csv.reader(f))
    head, result = rows[0], []
    for r in rows[1:]:
        if len(r) == len(head) + 1:  # a case name with a comma (older bench_golden)
            r = [r[0], r[1] + "," + r[2]] + r[3:]
        result.append(dict(zip(head, r)))
    return result


def group_of(row):
    return "dragon" if row["group"].startswith("dragon") else row["group"]


def fmt(x):
    if x is None:
        return "-"
    return f"{x:.1f}" if x >= 10 else f"{x:.2f}"


def ratio(a, b):
    return f"{a / b:.1f}×" if a and b else "-"


def header(first, refs):
    print(f"| {first} | " + " | ".join(refs) + f" | {refs[0]} → {refs[-1]} |")
    print("| --- |" + " --- |" * (len(refs) + 1))


def totals_table(out, refs, job, key, keys, title):
    tot = {}
    for ref in refs:
        t = collections.defaultdict(float)
        for r in load(out, ref, job):
            t[key(r)] += float(r["time_ms"]) / 1000
        tot[ref] = t
    print(f"\n#### {title}\n")
    header("Method" if key is not group_of else "Group", refs)
    for k in keys:
        cells = [tot[ref].get(k) for ref in refs]
        print(f"| {k} | " + " | ".join(fmt(c) for c in cells) + f" | {ratio(cells[0], cells[-1])} |")
    if key is not group_of:
        sums = [sum(tot[ref].values()) for ref in refs]
        print("| **all** | " + " | ".join(f"**{fmt(s)}**" for s in sums) +
              f" | **{ratio(sums[0], sums[-1])}** |")


def scaling_table(out, refs, threads):
    rows = {}
    for ref in refs:
        for job in ("scaling", "emscaling"):
            for r in load(out, ref, job):
                if r["ok"] == "1":
                    rows[(r["method"], int(r["case"].split()[-1]), ref)] = float(r["time_ms"]) / 1000
    sizes = sorted({k[1] for k in rows})
    print(f"\n#### Scaling cases, {threads} threads (seconds per registration)\n")
    print("| Method | Points | " + " | ".join(refs) + f" | {refs[0]} → {refs[-1]} |")
    print("| --- | --- |" + " --- |" * (len(refs) + 1))
    for m in METHODS:
        for n in sizes:
            cells = [rows.get((m, n, ref)) for ref in refs]
            if all(c is None for c in cells):
                continue
            print(f"| {m} | {n} | " + " | ".join(fmt(c) for c in cells) +
                  f" | {ratio(cells[0], cells[-1])} |")


def accuracy_tables(out, refs, job):
    acc = {}
    data = {ref: load(out, ref, job) for ref in refs}
    for ref, rows in data.items():
        for r in rows:
            g = group_of(r)
            if g in ("dragon", "bunny"):
                continue
            acc.setdefault((g, r["method"]), {}).setdefault(ref, []).append(float(r["rms"]))
    print("\n#### Mean RMS where versions differ (other group/method pairs are identical)\n")
    print("| Group | Method | " + " | ".join(refs) + " |")
    print("| --- | --- |" + " --- |" * len(refs))
    for (g, m), d in sorted(acc.items()):
        means = [sum(d[ref]) / len(d[ref]) if ref in d else float("nan") for ref in refs]
        if max(means) - min(means) >= 0.005:
            print(f"| {g} | {m} | " + " | ".join(f"{x:.2f}" for x in means) + " |")
    print("\n#### Rigid 3-D successes (rotation error < 16.22°)\n")
    print("| Cases | " + " | ".join(refs) + " |")
    print("| --- |" + " --- |" * len(refs))
    for grp in ["dragon-24", "dragon-48", "dragon-72", "dragon-96", "bunny"]:
        cells = []
        for ref in refs:
            rs = [r for r in data[ref] if r["group"] == grp]
            ok = sum(1 for r in rs
                     if r["ok"] == "1" and float(r["id_accuracy_or_rotation_error"]) < 16.22)
            cells.append(f"{ok}/{len(rs)}")
        print(f"| {grp} | " + " | ".join(cells) + " |")


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    out, threads, refs = sys.argv[1], sys.argv[2], sys.argv[3:]
    totals_table(out, refs, "default", lambda r: r["method"], METHODS,
                 f"Default groups, {threads} threads: total time per method (s)")
    totals_table(out, refs, "default", group_of, GROUPS,
                 f"Default groups, {threads} threads: total time per group (s)")
    totals_table(out, refs, "default1", lambda r: r["method"], METHODS,
                 "Default groups, 1 thread: total time per method (s)")
    scaling_table(out, refs, threads)
    accuracy_tables(out, refs, "default")


if __name__ == "__main__":
    main()
