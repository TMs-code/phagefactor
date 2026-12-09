# Changelog

Versions follow [semantic versioning](https://semver.org). Entries for v1.3.0 onward
record every user-visible change; earlier releases are summarised.

## v1.3.1

Cluster-run reliability, plus one changed default. `04_output/final_annotations_table.csv`
is byte-identical to v1.3.0 on the same run — no rule, threshold or name is affected.

### Changed
- **Phynteny is now opt-in** (`phynteny: true`, or `--config phynteny=true`); it was on
  by default. Costs a 32 GB step plus a one-off 2.5 GB ESM2 model download for an optional
  enrichment. Enabling it also enables the C1/Cro synteny hints — step 07 derives them
  from phynteny's table, so the two come together. Without it there is no
  `05_phynteny/final_annotations_integrated.csv` and no synteny column.

### Fixed
- **A job whose work succeeded is no longer failed by its bookkeeping.** Jobs of one
  rule share a failure-record directory, and a job starting could remove it while
  another was running, every access now re-creates the directory.
- **The early abort no longer fires on a resumed run.** Finished units are now recorded as succeeded at launch.
- **`phagefactor check` reads `databases.foldseek_local_dbs`.** It assumed the layout
  `phagefactor databases` creates.
- **`compare_final_tables.py` pairing by position when comparing different pharokka runs**

### Added
- **`phagefactor check` reports whether each FoldSeek bank's taxonomy is wired.** Step 02
  requests `taxid`/`taxname`/`taxlineage` as soon as a `<prefix>_taxonomy` file exists,
  but the taxids come from `<prefix>_mapping` column 2. Reported per database as `ok`, `taxid=0`, `no _mapping` or
  `no _taxonomy`, with the affected features named.

## v1.3.0

A curation-layer release. The pipeline, inputs and run layout are unchanged; what
changes is how FoldSeek evidence is weighed and what the tool refuses to name.

### Added
- **Target coverage as a naming gate.** Step 02 requests the FoldSeek target length, in
  new columns `foldseek_tlen` / `foldseek_tcov_frac` (best hit) and `fs_tlen` /
  `fs_tcov_frac` (final table). An m8 written before this is detected by its column
  count and re-searched.
- `scripts/tools/rerun_curation_local.sh` and `scripts/tools/compare_final_tables.py`:
  re-run the curation layer on a copy of a finished run with no database or GPU, and
  diff every changed annotation.

### Changed
- **A name taken from a target much longer than the query describes a fragment**, so it
  is flagged for review and not merged with phold's, with exemptions for domain-level
  names and for phold agreement. Configurable under `foldseek.coverage`.
- **Borderline FoldSeek-only genes are resolved** on target coverage and top-3
  concordance instead of becoming `hypothetical protein` with nothing recorded. Each
  outcome carries its reason and goes to review.
- **Score alone no longer sets a confidence tier:** a raw bitscore tracks query length
  and database size, and the e-value corrects for both.
- **Genome mode no longer needs `input/prophage_list.txt`.** Without it the prophage
  names are the `<NAME>.fasta` file names in `input/fasta/`, sorted. A list file still
  overrides that, which is how a subset or a fixed order is run.

## v1.2.0

Adopted the [Snakemake workflow catalog](https://snakemake.github.io/snakemake-workflow-catalog)
layout: phageFACTor can be deployed with `snakedeploy`, run with plain Snakemake, or
included in another workflow as a module. Every rule gained a `conda:` env, so
`--sdm conda` builds the environments itself. Results are unchanged — v1.1.0 and v1.2.0
give byte-identical final tables on the same run, and v1.1 run dirs continue without
re-running finished steps.

## v1.1.0

Replaced the shell-script pipeline (`submit_all.sh`, `config.sh`, `steps/*.sh`) with the
Snakemake workflow and the `phagefactor` CLI, and added the interactive HTML report, the
layered configuration system and the mock-tool test suite.

## v1.0.0

First release: pharokka + phold annotation, FoldSeek 3Di structural search of the
remaining hypotheticals against AlphaFold DB and the PDB, and the curation layer that
reconciles the evidence into one table.
