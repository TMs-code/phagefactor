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


def _pair_by_position(b, n):
    """Pair rows by their order within each prophage; None if that cannot be trusted.

    Returns the same shape as a locus_tag merge (``*_base`` / ``*_new`` columns), so
    the caller treats both paths alike. Refuses when the two tables describe
    different prophages, or when a prophage's gene count differs by more than 2 %:
    pairing row 5 with row 5 is only meaningful if the gene calls agree."""
    if "prophage" not in b.columns or "prophage" not in n.columns:
        return None
    pb, pn = list(dict.fromkeys(b["prophage"])), list(dict.fromkeys(n["prophage"]))
    if set(pb) != set(pn):
        return None
    left, right = [], []
    for p in pb:
        gb = b[b["prophage"] == p].reset_index(drop=True)
        gn = n[n["prophage"] == p].reset_index(drop=True)
        if abs(len(gb) - len(gn)) > max(1, 0.02 * max(len(gb), len(gn))):
            return None
        k = min(len(gb), len(gn))
        left.append(gb.iloc[:k])
        right.append(gn.iloc[:k])
    if not left:
        return None
    L = pd.concat(left, ignore_index=True).add_suffix("_base")
    R = pd.concat(right, ignore_index=True).add_suffix("_new")
    m = pd.concat([L, R], axis=1)
    # the caller reports per-gene changes under `key`: use the baseline's tag
    m["locus_tag"] = m["locus_tag_base"]
    return m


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
    how = "locus_tag"
    if m.empty:
        # Pharokka gives each run a random locus-tag prefix, so two separate
        # genome-mode runs of the same input share no tags even though they called
        # the same genes in the same order. Position within a prophage IS the
        # correspondence there; aa_length verifies it.
        m = _pair_by_position(b, n)
        how = "position within prophage (locus tags differ between runs)"
        if m is None:
            sys.exit("cannot pair the two tables: no shared locus_tag, and pairing by "
                     "position does not line up (different prophages, or gene counts "
                     "that differ by more than 2%). Compare runs of the same input.")
        bad = ((m["aa_length_base"] != m["aa_length_new"]).sum()
               if {"aa_length_base", "aa_length_new"} <= set(m.columns) else 0)
        if bad:
            print(f"WARNING: {bad} of {len(m)} paired genes differ in aa_length — the gene "
                  f"calls are not identical, so some rows may be mispaired.", file=sys.stderr)
    print(f"paired on: {how}")
    fields = [f for f in FIELDS if f + "_base" in m.columns and f + "_new" in m.columns]
    rows = []
    for f in fields:
        d = m[m[f + "_base"] != m[f + "_new"]]
        for _, r in d.iterrows():
            rows.append({key: r[key], "prophage": r.get("prophage_base", ""), "field": f,
                         "baseline": r[f + "_base"], "new": r[f + "_new"]})
    ch = pd.DataFrame(rows, columns=[key, "prophage", "field", "baseline", "new"])
    if how == "locus_tag":
        print(f"genes: baseline {len(b)}, new {len(n)}, paired {len(m)}; "
              f"only in baseline {len(only_b)}, only in new {len(only_n)}")
    else:
        # the locus tags are unrelated between the runs, so an "only in" count on
        # them would just be both table sizes and mean nothing
        print(f"genes: baseline {len(b)}, new {len(n)}, paired {len(m)}; "
              f"unpaired {len(b) - len(m)} / {len(n) - len(m)}")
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
