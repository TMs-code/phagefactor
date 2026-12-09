# Output reference

## Folder layout

```
04_output/
├── final_annotations_table.csv     # deliverable table
├── final_annotations_table.xlsx    # colour-coded
├── updated_prophages.gb            # curated GenBank (not produced in pangenome sub-mode)
├── pangenome_reference.csv         # pangenome sub-mode only: one row per group
├── pangenome_reference.xlsx        #   (see below)
├── pangenome_reference.faa         #   DIAMOND/MMseqs-ready reference FASTA
└── curation/
    ├── curated_annotations.csv     # written by 04_curate_annotations.py
    └── review_suggested.csv        # written by 05_build_output.py
                                     # (both in the curate step)
05_phynteny/                        # only when phynteny: true (genome mode)
├── phynteny.tsv  phynteny.gbk  phynteny_predictions.csv
├── final_annotations_integrated.csv  # phynteny merged into final_function
├── final_with_synteny.gb             # GBK with synteny/phynteny notes
└── run/
    ├── phynteny_run.log            # phynteny_transformer's verbose log
    └── phynteny_input.fasta        # the FASTA phynteny wrote (relocated here)
```

## `04_output/final_annotations_table.{csv,xlsx}`

One row per CDS. XLSX is colour-coded (resolved = green, still-hypothetical =
orange). Key columns:

**Identity & answer**
- `prophage`, `locus_tag`, `aa_length`
- `short_name` — concise label (see naming rules)
- `final_product`, `final_function` — the curated call
- `was_hypothetical` — was this a Pharokka hypothetical (i.e. a pipeline target)?
- `annotation_source` — evidence category (see below)
- `best_hit_kingdom` — Bacteria/Archaea/Virus/Eukaryote/Unknown (from the FoldSeek
  lineage, else the taxid, else the organism name; `all_hits.csv` has it per hit as
  `kingdom` + `kingdom_source`)

**Pharokka**: `pharokka_product`, `pharokka_function`
**Phold**: `phold_product`, `phold_function_cat`, `phold_confidence`, `phold_phrog`,
`accession_phrog`, `phold_evalue`
**Curation**: `agreement` (from step 03, carried verbatim), `curation_action` (which
rule resolved the gene), `curation_explanation` (its stated reasoning — always
deterministic and rule-based; no LLM/AI is involved in generating these)
**Custom FoldSeek** (`fs_*` in the final table; the `foldseek_*` spellings are the
intermediate names used in `03_comparison/` and `curated_annotations.csv`):
`fs_description`, `fs_accession`, `fs_db`, `fs_taxname`, `fs_confidence`, `fs_score`,
`fs_evalue`, `fs_pident`, `fs_qcov_frac`, `fs_tlen`, `fs_tcov_frac` (target length and
the fraction of it the match covers — how transferable the name is), `fs_same_host`,
`fs_top3`, `fs_top3_kingdoms` — the kingdom (Bacteria/Archaea/Viruses/Eukaryota/Unknown)
of each of the FoldSeek top-3 hits, positionally parallel to `fs_top3`
**Provenance**: `note` (`pipeline=phagefactor; source=…; …; original_pharokka=hypothetical protein`)

### Evidence categories (`annotation_source`)
| Value | Meaning |
|---|---|
| `both agree` | Phold and custom-FoldSeek concur (strong/partial) |
| `merged` | combined into one more-specific call |
| `foldseek` | FoldSeek-only: named from the FoldSeek hits, no informative Phold call |
| `phold` | Phold-only: Phold call, no FoldSeek support |
| `pharokka` | non-hypothetical, kept from Pharokka |
| `manual_review` / `curation_suggestion` | needs_review rows (reviewer-edited / rule engine's suggestion accepted as-is) |
| `structural-uncharacterised` | **only in `05_phynteny/final_annotations_integrated.csv`**, never in this table: a CONFIDENT/GOOD fold match to an **unnamed** target (written by `07_integrate`). `final_product` keeps the target's header (often a DUF), so the fold is recorded — but the FUNCTION is unknown. **Do not count these as annotated.** |
| `no_informative_hit` | still hypothetical: hits, but none naming a function |
| `no_hit` | still hypothetical: no hit |

## `04_output/updated_prophages.gb`
GenBank with curated `/product`, `/function`, and `/note` provenance per CDS.
Built by one of three paths (update Pharokka GBK / concat per-prophage GBKs /
build from coords for the pre-CDS sub-mode). Not produced in pangenome sub-mode
(no genome coordinates).

## `04_output/pangenome_reference.{csv,xlsx,faa}` (pangenome sub-mode)
Built after curation in pangenome mode, from the id map
(`<run>/split/pangenome/pangenome_id_map.csv`). Rejoins the final table (keyed on the
clean `pang_NNNNN` ids) back to the biological group names + sequences.

- `.csv` / `.xlsx` — one row per pan-genome group: `group_id`,
  `representative_locus`, `clean_id`, `aa_length`, `aa_sequence`, `final_product`,
  `short_name`, `annotation_source`, `agreement` (plus any evidence columns present).
- `.faa` — the same representatives as a FASTA, header `>group_id  final_product`.
  Ready for `diamond makedb` / `mmseqs createdb`; a homology hit's `sseqid` **is**
  the `group_id`, so annotation transfer to a larger protein set is a plain join
  back to the CSV.

## Phynteny step (`05_phynteny/`)
Opt-in (`phynteny: true`, genome mode only); absent from a default run. The files are
listed in the layout above. What they add: a synteny category + probability (≥0.8) per
gene, merged into `final_function` with phynteny priority on confident gaps, plus a
`synteny_hint` column (C1/Cro switch, lysis cassette, integration module,
late/structural operon). `04_output/final_annotations_table.csv` is left unchanged.

## `04_output/curation/review_suggested.csv`
Genes flagged for review, with the proposed name (`final_annotation`) and the reason
(`curation_explanation`). To change a call, add a row to `input/overrides.tsv` and
re-run (only curation re-runs; the review flag is cleared).

The explanation ends with a bracketed tag naming the reason:

| tag | meaning |
|---|---|
| `[review: partial-target]` | the FoldSeek name comes from a target much longer than the query, so it describes a fragment |
| `[review: borderline-rescue]` | a borderline FoldSeek-only name kept because the match covers its target and the top-3 agree |
| `[review: borderline-unsupported]` | borderline and withheld: partial target, or no two top-3 hits in the same category |
| `[review: euka-only-unsupported]` | eukaryote-specific evidence with no prokaryotic or viral support |
| `[review: borderline-no-coverage]` | borderline, but the run has no target length so transferability cannot be assessed |
| `[review: head-tail-conflict]` | two confident calls place the protein on the head and the tail |

## Interactive report (`04_output/report.html`)

One self-contained HTML file (data embedded, opens offline, can be emailed): genome
map per prophage coloured by function (genes in input order when the run has no
GenBank), a searchable/filterable table, and per gene the evidence (Phold, FoldSeek
best hit + top-3 with links to AlphaFold DB / RCSB, curation reason, phynteny).
"Export visible rows" saves the current selection as CSV. Built by the Snakemake
`report` rule, or for any run dir: `python scripts/09_report.py --run_dir <run_dir>`.
