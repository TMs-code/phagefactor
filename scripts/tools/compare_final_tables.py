#!/usr/bin/env python3
"""compare_final_tables.py — diff two phageFACTor final tables.

Compares two final_annotations_table.csv files gene by gene and reports every change in the
fields a user sees (name, category, source, review flag, FoldSeek tier/DB).

usage: compare_final_tables.py <before.csv> <after.csv> [--out changes.csv]
Exit code 0 always; read the summary.
"""
import argparse
import sys

import pandas as pd

FIELDS = ["final_product", "final_function", "annotation_source", "curation_action", "needs_review",
          "fs_confidence", "fs_db", "agreement"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("baseline")
    ap.add_argument("new")
    ap.add_argument("--out", default=None, help="write the per-gene changes as CSV")
    a = ap.parse_args()
    b = pd.read_csv(a.baseline, dtype=str).fillna("")
    n = pd.read_csv(a.new, dtype=str).fillna("")
    key = "locus_tag"
    only_b, only_n = set(b[key]) - set(n[key]), set(n[key]) - set(b[key])
    m = b.merge(n, on=key, suffixes=("_base", "_new"))
    fields = [f for f in FIELDS if f + "_base" in m.columns and f + "_new" in m.columns]
    rows = []
    for f in fields:
        d = m[m[f + "_base"] != m[f + "_new"]]
        for _, r in d.iterrows():
            rows.append({key: r[key], "prophage": r.get("prophage_base", ""), "field": f,
                         "baseline": r[f + "_base"], "new": r[f + "_new"]})
    ch = pd.DataFrame(rows, columns=[key, "prophage", "field", "baseline", "new"])
    print(f"genes: baseline {len(b)}, new {len(n)}, common {len(m)}; only in baseline {len(only_b)}, only in new {len(only_n)}")
    is_hyp = lambda s: s.str.strip().str.lower().isin(["", "hypothetical protein"])
    print(f"named genes: baseline {int((~is_hyp(m['final_product_base'])).sum())} -> new {int((~is_hyp(m['final_product_new'])).sum())}")
    if ch.empty:
        print("NO CHANGES in", ", ".join(fields))
    else:
        print("\nchanged genes per field:")
        print(ch.groupby("field")[key].nunique().to_string())
        print(f"\ngenes with any change: {ch[key].nunique()}")
        with pd.option_context("display.width", 250, "display.max_colwidth", 70, "display.max_rows", 400):
            print(ch[ch.field.isin(["final_product", "final_function", "needs_review", "annotation_source"])]
                  .sort_values([key, "field"]).to_string(index=False))
    if a.out:
        ch.to_csv(a.out, index=False)
        print("\nwritten:", a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
