#!/usr/bin/env python3
"""
check_databases.py -- inventory which databases are installed, and what each
one unlocks. Run it before a DB download so you only fetch what is missing.

  phagefactor check            (or: python scripts/tools/check_databases.py)

Paths follow scripts/lib/config.py, so PHAGEFACTOR_DB_ROOT, PHAROKKA_DB,
FOLDSEEK_DB_ROOT and the location recorded by `phagefactor databases` are honoured.
"""
import os
import sys
from pathlib import Path



def human(n):
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.0f}{u}"
        n /= 1024
    return f"{n:.0f}PB"


def dir_size(p: Path, cap_files=4000, glob="*"):
    """Approximate: stop after cap_files entries so a large DB does not take
    a minute just to be measured. `glob` narrows it to one database's own files,
    so a shared bank holding several is not reported as the size of each."""
    tot = n = 0
    try:
        for f in (p.rglob(glob) if glob == "*" else p.glob(glob)):
            if f.is_file():
                tot += f.stat().st_size
                n += 1
                if n >= cap_files:
                    return tot, True
    except OSError:
        pass
    return tot, False


TAX_OK, TAX_ZERO, TAX_NO_MAPPING, TAX_NO_TAXONOMY = "ok", "taxid=0", "no _mapping", "no _taxonomy"


def taxonomy_state(db: Path, budget=8 << 20):
    """How a FoldSeek target DB is wired for taxonomy, as step 02 needs it.

    Step 02 asks convertalis for taxid/taxname/taxlineage as soon as a
    `<prefix>_taxonomy` file exists. But the taxids themselves come from
    `<prefix>_mapping` column 2, so a bank built without the accession -> taxid
    join answers every hit with taxid 0 / unclassified while still looking
    correctly installed. Both are therefore checked, and the mapping is sampled
    (head + middle, `budget` bytes each) rather than read whole: afdb50's is GBs.

    Returns (state, n_lines_sampled, n_nonzero_seen).
    """
    if not Path(str(db) + "_taxonomy").exists():
        return TAX_NO_TAXONOMY, 0, 0
    mapping = Path(str(db) + "_mapping")
    try:
        size = mapping.stat().st_size
    except OSError:
        return TAX_NO_MAPPING, 0, 0
    if size == 0:
        return TAX_NO_MAPPING, 0, 0

    seen = nonzero = 0
    try:
        with mapping.open("rb") as fh:
            spans = [0] if size <= budget else [0, size // 2]
            for start in spans:
                fh.seek(start)
                if start:
                    fh.readline()          # drop the partial line
                read = 0
                for raw in fh:
                    read += len(raw)
                    if read > budget:
                        break
                    parts = raw.split(b"\t")
                    if len(parts) < 2:
                        continue
                    seen += 1
                    if parts[1].strip() not in (b"", b"0"):
                        nonzero += 1
                        if nonzero >= 5:   # enough to call it wired
                            return TAX_OK, seen, nonzero
    except OSError:
        return TAX_NO_MAPPING, seen, nonzero
    if seen == 0:
        return TAX_NO_MAPPING, 0, 0
    return (TAX_OK if nonzero else TAX_ZERO), seen, nonzero


def main():
    # Import config the way the pipeline does, so this reports the paths the
    # pipeline will ACTUALLY use rather than a second guess at them.
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
    import config as C
    pharokka = Path(C.PHAROKKA_DB)

    print(f"  DB root        : {C.DB_ROOT}")
    print(f"  FoldSeek DBs   : {C.FOLDSEEK_DB_ROOT}")
    print()

    # The FoldSeek entries come from databases.foldseek_local_dbs, so a project
    # pointing at a shared bank with its own naming is reported on ITS paths
    # rather than on the layout `phagefactor databases` happens to create.
    fs_meta = {
        "pdb100":         ("~6 GB",   "experimental structures", "--pdb100"),
        "afdb-swissprot": ("~2 GB",   "curated SwissProt AFDB", "--swissprot"),
        "afdb50":         ("~550 GB", "THE important one: most FoldSeek-derived calls come from it",
                           "--afdb50"),
    }
    checks = [
        ("pharokka_db", pharokka, pharokka / "phrog_annot_v4.tsv", "~2 GB",
         "genome mode (gene calling + PHROG/CARD/VFDB)", "--pharokka", "*"),
    ]
    for name, db in C.FOLDSEEK_LOCAL_DBS.items():
        db = Path(db)
        approx, what, flag = fs_meta.get(name, ("", f"FoldSeek database '{name}'", "--" + name))
        # a FoldSeek DB is <dir>/<prefix> plus <prefix>.dbtype beside it
        checks.append((name, db.parent, db.parent / f"{db.name}.dbtype",
                       approx, what, flag, f"{db.name}*"))
    checks.append(
        ("taxdump", Path(C.TAXDUMP_DIR), Path(C.TAXDUMP_DIR) / "nodes.dmp", "~220 MB",
         "hit domain without a FoldSeek lineage (webapi mode)", "--taxdump", "*"))

    print(f"  {'database':<16}{'status':<12}{'size':>10}   unlocks")
    print(f"  {'-'*16}{'-'*12}{'-'*10}   {'-'*40}")
    missing = []
    tax = {}
    for name, d, marker, approx, what, flag, size_glob in checks:
        present = d.is_dir() and (marker.exists() or any(d.glob(f"{marker.name}*")))
        if present and name in C.FOLDSEEK_LOCAL_DBS:
            tax[name] = taxonomy_state(Path(C.FOLDSEEK_LOCAL_DBS[name]))
        if present:
            sz, capped = dir_size(d, glob=size_glob)
            size = f"{'>' if capped else ''}{human(sz)}"
            status = "INSTALLED"
        else:
            size, status = approx, "missing"
            missing.append((name, flag, approx))
        print(f"  {name:<16}{status:<12}{size:>10}   {what}")

    # --- taxonomy wiring of the installed FoldSeek DBs ----------------------
    if tax:
        broken = {n: s for n, (s, _, _) in tax.items() if s != TAX_OK}
        print()
        print("  FoldSeek taxonomy (taxid of each hit, from <db>_mapping):")
        for name, (state, seen, nonzero) in sorted(tax.items()):
            filt = C.FOLDSEEK_TAXON_FILTER.get(name, "")
            note = f"taxon filter '{filt}'" if filt else "no taxon filter configured"
            detail = (f"{nonzero} non-zero in {seen} sampled rows" if state == TAX_OK
                      else f"all 0 in {seen} sampled rows" if state == TAX_ZERO
                      else "nothing to read the taxid from")
            print(f"    {name:<16}{state:<14}{detail}  ({note})")
        if broken:
            print()
            print("  Taxonomy is NOT usable for: " + ", ".join(sorted(broken)))
            print("  A bank built without the accession -> taxid join answers every hit")
            print("  with taxid 0 / unclassified. The run still completes, but three")
            print("  features are inert, silently:")
            print("    - the per-DB taxon keep-filter  (databases.foldseek_taxon_filter)")
            print("    - the eukaryote-only downgrade  (review: euka-only-unsupported)")
            print("    - the same-host ranking boost   (foldseek.host_boost)")
            zeroed = sorted(n for n, s in broken.items() if s == TAX_ZERO)
            if zeroed:
                m = str(Path(C.FOLDSEEK_LOCAL_DBS[zeroed[0]])) + "_mapping"
                print("  Confirm at the source:")
                print(f"    cut -f2 {m} | sort -u | head")
                print("  Expected: a list of taxids. A single 0 means the join is missing.")

    print()
    if not missing:
        if tax and any(s != TAX_OK for s, _, _ in tax.values()):
            print("  All databases present, but see the taxonomy note above.")
            return 0
        print("  All databases present — local search can use every DB.")
        return 0

    print("  MISSING:")
    for name, flag, approx in missing:
        print(f"    {name:<16}{flag:<14}{approx}")

    small = [f for n, f, _ in missing if n in ("pdb100", "afdb-swissprot", "pharokka_db")]
    if small:
        print("\n  Laptop-friendly set (~8 GB for the two FoldSeek DBs) — enough for a")
        print("  full reproducible run, though they supply far fewer hits than afdb50:")
        print(f"    phagefactor databases {' '.join(small)}")
    if any(n == "afdb50" for n, _, _ in missing):
        print("\n  afdb50 is where the annotations actually come from, but with its index")
        print("  it is ~550 GB indexed and wants a fat-memory node. Cluster only:")
        print("    phagefactor databases --afdb50")
        print('    sbatch --mem=200G --time=04:00:00 --wrap "phagefactor databases --index"')
    print("\n  Restrict a run to the DBs you have:")
    print('    phagefactor run --config foldseek_dbs="afdb-swissprot pdb100"')
    return 0


if __name__ == "__main__":
    sys.exit(main())
