# Database setup (local FoldSeek search mode)

WebAPI search mode (`02w`) needs no local FoldSeek databases; Pharokka and Phold
still need theirs (and the optional taxdump).

## What you need

All installed by `phagefactor databases`, controlled by flags so you only
download what you need (`--all` = everything except the afdb50 index):

| DB | Purpose | Approx size | Flag |
|---|---|---|---|
| **pharokka_db** | Pharokka annotation (genome mode) | ~2 GB | `--pharokka` |
| **phold_db** | PHold structural search (otherwise phold's own default location) | ~2 GB | `--phold` |
| **pdb100** | experimental PDB structures | ~6 GB | `--pdb100` |
| **afdb-swissprot** | curated SwissProt AFDB predictions | ~2 GB | `--swissprot` |
| **afdb50** | bacterial/archaeal/viral AFDB depth (UniProt50-minimal) | ~210 GB | `--afdb50` |
| **afdb50 index** | `afdb50_ss.idx` (3Di, ~196 GB, loaded into RAM by the search) + `afdb50.idx` (AA, ~140 GB) | ~340 GB | `--index` |
| **taxdump** | NCBI taxonomy: hit domain when FoldSeek gives no lineage (web-API mode). Optional | ~220 MB | `--taxdump` |

Sizes are what `phagefactor check` reports on a full install; they drift as the
upstream databases grow, so treat them as the order of magnitude and run
`phagefactor check` for your own figures.

> **afdb50 is the big one: budget ~600 GB.** Indexed, the `afdb50_db/` directory
> measures **~550 GB** — ~210 GB of database and ~340 GB of index. The download also
> needs room to unpack before it settles, so leave headroom.
> `du -sh <foldseek_dbs>/afdb50_db` gives your own figure.

```bash
phagefactor databases /data/phagefactor_db --pharokka --phold --pdb100 --swissprot --afdb50 --taxdump
sbatch --mem=200G --time=04:00:00 --wrap "phagefactor databases --index"   # afdb50 index, fat node
phagefactor check                                                          # what is installed
```

> **Install the afdb50 index if you will run afdb50 more than once.** It is not part of
> `--all` because it needs a large-memory job of its own, but it is built once and reused by
> every later search. Without it FoldSeek rebuilds the k-mer table in RAM at the start of
> every search, which is the single most time-consuming part of a run — and it saves no
> memory, since the table is the same size either way.

The directory is recorded in `~/.config/phagefactor/settings.yaml` and used by every
project (`<dir>/pharokka_db`, `<dir>/phold_db`, `<dir>/foldseek_dbs`); later calls
without a directory add to it. A project can override it in `config/config.yaml →
databases` (or with `PHAGEFACTOR_DB_ROOT`, `FOLDSEEK_DB_ROOT`, ...); confirm the
per-DB relative paths in `databases.foldseek_local_dbs`.

> **Critical:** each value must be the FoldSeek **DB root**, NOT the `*_ca` file.
> FoldSeek auto-discovers `_ss` / `_h` from the root name. phageFACTor never reads
> the `_ca` (Cα coordinate) data, so it can be deleted where a download ships it —
> the AlphaFold/UniProt50 set does not.

## Taxonomy & the taxon filter

Each FoldSeek hit gets a domain (`kingdom`) and its source (`kingdom_source`), from
the first available of (`scripts/lib/taxonomy.py`):

1. **lineage**: FoldSeek's `taxlineage` (local search; afdb50, afdb-swissprot and
   pdb100 have taxonomy).
2. **taxid**: walked up the NCBI taxdump (web-API mode, or hits without a lineage).
   `phagefactor databases --taxdump`; optional.
3. **name**: organism-name keywords (`lexicon.py`), which miss many eukaryotes.

Otherwise the domain is Unknown, never treated as eukaryotic. The 02 log counts
each source.

`databases.foldseek_taxon_filter` is a per-DB keep-list of domain taxids (2 =
Bacteria, 2157 = Archaea, 10239 = Viruses, 2759 = Eukaryota); afdb50 keeps
`2,2157,10239`, dropping hits of a known other domain at parse time.

### Checking a shared bank's taxonomy

Step 02 asks FoldSeek for `taxid` / `taxname` / `taxlineage` as soon as a
`<prefix>_taxonomy` file exists beside the DB, but the taxids themselves come from
column 2 of `<prefix>_mapping`. A bank built without the accession → taxid join has
the `_taxonomy` file and still answers every hit with `taxid 0` /
`unclassified`: the run completes normally while the taxon filter, the
eukaryote-only downgrade and the same-host ranking boost are all inert.

`phagefactor check` reports this per database — `ok`, `taxid=0`, `no _mapping` or
`no _taxonomy` — sampling the mapping rather than reading it whole. To confirm at
the source:

```bash
cut -f2 <foldseek_dbs>/afdb50_db/afdb50_mapping | sort -u | head
```

A list of taxids is correct; a single `0` means the join is missing and the bank
needs regenerating.

## RAM

The afdb50 search needs a large-memory node. Two things keep it there and not higher:

1. **Precomputed index** (recommended): build once with
   `foldseek createindex <db> <tmp> --index-exclude 2 --threads 16`.
   This produces both `<db>.idx` (AA) and `<db>_ss.idx` (3Di) — FoldSeek then
   searches in low-RAM mode instead of building the k-mer table in memory.
   (`phagefactor databases --index` does this.)
2. **`--sort-by-structure-bits 0`**: when supported, FoldSeek does not load Cα into
   RAM (~151 GB → ~35 GB for afdb50). `02d` auto-detects support and adds it.

> **Do not request less RAM than the index size.** `foldseek_search` requests 256 GB
> (`resources:` in `workflow.yaml`) because the afdb50 3Di index is ~196 GB and is loaded
> fully into RAM for the prefilter. Below that the index is read from disk and the search
> becomes orders of magnitude slower; mmap (`--db-load-mode 2`) does not avoid this. Without
> a large-memory node, use WebAPI search mode.

## Note on the query DB

`02d` builds the query DB with the official ProstT5 `foldseek tsv2db` recipe (AA +
3Di + headers, no `_ca`). This works on FoldSeek 10.x without a ProstT5-enabled
build, as long as no Cα-derived output column is requested (the format string is
sequence-only by design).
