#!/usr/bin/env python3
"""Tag name-sorted single-end Bowtie2 -k SAM records with reported alignment multiplicity (NH) and best-score multiplicity (ZB)."""
import argparse
import sys
from collections import defaultdict

def parse_args():
    p = argparse.ArgumentParser(description="Add NH and ambiguity tags to name-sorted Bowtie2 -k SAM.")
    p.add_argument("--k", type=int, required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--summary", required=True)
    return p.parse_args()

def get_int_tag(fields, tag):
    prefix = tag + ":i:"
    for x in fields[11:]:
        if x.startswith(prefix):
            try:
                return int(x[len(prefix):])
            except ValueError:
                return None
    return None

def strip_tags(fields, tags):
    prefixes = tuple(t + ":" for t in tags)
    return fields[:11] + [x for x in fields[11:] if not x.startswith(prefixes)]

def process_group(lines, k, counters):
    parsed = [ln.rstrip("\n").split("\t") for ln in lines]
    if any((int(f[1]) & 0x1) != 0 for f in parsed):
        raise RuntimeError("Paired-end record detected; this workflow is intentionally single-end.")

    aligned = [f for f in parsed if (int(f[1]) & 0x4) == 0 and (int(f[1]) & 0x800) == 0]
    counters["total_read_groups"] += 1

    if not aligned:
        counters["unmapped_read_groups"] += 1
        return parsed

    counters["mapped_read_groups"] += 1
    n_aln = len(aligned)
    as_scores = [get_int_tag(f, "AS") for f in aligned]
    valid = [x for x in as_scores if x is not None]

    if valid:
        best_as = max(valid)
        n_best = sum(x == best_as for x in valid)
    else:
        n_best = 1

    reached_cap = int(n_aln >= k)

    if n_aln == 1:
        category = "reported_unique"
        counters["reported_unique_groups"] += 1
    elif n_best >= 2:
        category = "multi_equal_best"
        counters["multi_groups"] += 1
        counters["equal_best_multi_groups"] += 1
    else:
        category = "multi_lower_score_alt"
        counters["multi_groups"] += 1
        counters["lower_score_alt_multi_groups"] += 1

    if reached_cap:
        counters["reached_k_groups"] += 1

    out = []
    for f in parsed:
        flag = int(f[1])
        if (flag & 0x4) == 0 and (flag & 0x800) == 0:
            f = strip_tags(f, {"NH", "ZB", "ZC", "ZE"})
            f.extend([
                f"NH:i:{n_aln}",
                f"ZB:i:{n_best}",
                f"ZC:i:{reached_cap}",
                f"ZE:Z:{category}",
            ])
        out.append(f)
    return out

def write_summary(path, sample, dataset, k, c):
    mapped = c["mapped_read_groups"]
    pct_multi = 100.0 * c["multi_groups"] / mapped if mapped else 0.0
    pct_equal = 100.0 * c["equal_best_multi_groups"] / mapped if mapped else 0.0
    pct_cap = 100.0 * c["reached_k_groups"] / mapped if mapped else 0.0
    cols = [
        "dataset","sample_id","bowtie2_k","total_read_groups","mapped_read_groups",
        "unmapped_read_groups","reported_unique_groups","multi_groups",
        "equal_best_multi_groups","lower_score_alt_multi_groups","reached_k_groups",
        "pct_multi_of_mapped","pct_equal_best_of_mapped","pct_reached_k_of_mapped"
    ]
    vals = [
        dataset,sample,k,c["total_read_groups"],c["mapped_read_groups"],
        c["unmapped_read_groups"],c["reported_unique_groups"],c["multi_groups"],
        c["equal_best_multi_groups"],c["lower_score_alt_multi_groups"],c["reached_k_groups"],
        f"{pct_multi:.6f}",f"{pct_equal:.6f}",f"{pct_cap:.6f}"
    ]
    with open(path, "w") as out:
        out.write("\t".join(cols) + "\n")
        out.write("\t".join(map(str, vals)) + "\n")

def main():
    args = parse_args()
    counters = defaultdict(int)
    current = None
    group = []
    for line in sys.stdin:
        if line.startswith("@"):
            sys.stdout.write(line)
            continue
        if not line.strip():
            continue
        qname = line.split("\t", 1)[0]
        if current is None:
            current = qname
        if qname != current:
            try:
                processed = process_group(group, args.k, counters)
            except RuntimeError as e:
                print("ERROR:", e, file=sys.stderr)
                sys.exit(2)
            for fields in processed:
                sys.stdout.write("\t".join(fields) + "\n")
            group = []
            current = qname
        group.append(line)

    if group:
        try:
            processed = process_group(group, args.k, counters)
        except RuntimeError as e:
            print("ERROR:", e, file=sys.stderr)
            sys.exit(2)
        for fields in processed:
            sys.stdout.write("\t".join(fields) + "\n")

    write_summary(args.summary, args.sample, args.dataset, args.k, counters)

if __name__ == "__main__":
    main()
