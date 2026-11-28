# phageFACTor — where the curated word-lists / patterns live in the code

Companion to the scoring diagram in [`architecture.md`](architecture.md). Paths are
relative to the repo root.

Two files:

- **`scripts/lib/lexicon.py`** — all vocabulary (word-lists, patterns, the
  category↔keyword map). The definition site: `config.py`,
  `foldseek_scoring.py`, `utils.py`, `03_compare_annotations.py` and
  `04_curate_annotations.py` import from it and define no vocabulary of their own.
- **`scripts/lib/rules.py`** — the ordered rules that consume it (name upgrades,
  description → PHROG category, `short_name` generation).

`config.py` holds paths and thresholds, and re-exports `UNINFORMATIVE_STRINGS`,
`GENERIC_WORDS` and `COMPLEMENTARY_CATEGORY_MAP`.

Search the symbol name rather than trusting a line number.

## lexicon.py, by section

| § | What it controls | Symbols |
|---|---|---|
| **A · informativeness** | the gate that drops most hits, plus the three ranking maluses | `UNINFORMATIVE_STRINGS` (exact blocklist) · `UNCHAR_PATTERN` (hypothetical / DUF / bare folds / accession-shaped names) · `GENERIC_DOMAIN` (×0.60, "family protein", "domain-containing", "repeat protein", bare "X-like", "motif") · `GENERIC_NAMES` (×0.60, UPF/Yabc/orf labels, TnpV) · `GENERIC_STRUCTURAL_PRODUCTS` (real but unspecific: `endolysin`, `major capsid protein`) · `GENERIC_WORDS` (tokens dropped before the Jaccard) · `GENERIC_DESCRIPTORS` (exact-membership set for the generic-vs-specific gate) |
| **B · taxonomy** | name-keyword fallback for a hit's domain, used only when the hit has no FoldSeek lineage and no taxid in the NCBI taxdump (`lib/taxonomy.py`) | `BACTERIA_KEYWORDS` · `EUKARYOTE_KEYWORDS` · `ARCHAEA_KEYWORDS` · `VIRUS_KEYWORDS` · `EUKARYOTIC_DESC` (description-level euka signal) · `is_eukaryotic_taxname()` (word-boundary matcher, the last fallback of `taxonomy.hit_kingdom`) |
| **C · phage terms** | the boosts and the wrapper malus | `PHAGE_SPECIFIC` (×2.0; `repressor` only with a phage marker — phage/prophage, CI/C1/C2, Cro, lambda, 434, P22 — plus antirepressors and DicA, so host LexA/MarR/TetR repressors are not boosted; tail sheath/tube/terminator included) · `PHAGE_CONTEXT` (×1.5) · `GP_WRAPPER` (×0.40) · `PHAGE_WRAPPER_ONLY` (anchored: blocks a bare `gpNN` from winning) |
| **D · defense** | one vocabulary, two term groups | `DEFENSE_SYSTEM_TERMS` (defense in the broad sense: anti-phage / immune systems and counter-defense — restriction alleviation, anti-restriction, anti-CRISPR, immunity → category `defense`) · `DEFENSE_TA_TERMS` (toxin-antitoxin families → category `rules.TA_CATEGORY`) · `DEFENSE_ANY` = both = the FoldSeek defense flag (step 02) and the curation check `_desc_is_defense` (step 04) · `EUKA_RESCUE` (keeps Sir2/TIR/cGAS/Argonaute-type names that look eukaryotic). The defense/TA rows of `rules.CATEGORY_RULES` are built from the same two term groups. |
| **E · promiscuous folds** | fold ≠ function: flag + cap at BORDERLINE | `PROMISCUOUS_FOLDS` |
| **F · PDB titles** | "Crystal structure of X" → X; drop ORF/DARPin/SeMet titles | `PDB_CRYSTAL_PREFIX` · `PDB_TRAILING_QUAL` · `PDB_UNINFORMATIVE` · `PDB_TITLE` · `extract_pdb_description()` |
| **G · characterized domains** | the positive counterpart of E — domain-level folds that *do* carry a corroborated activity (SPOR, PIN, LysM, HNH, GIY-YIG…), each with activity + PMID | `RELEVANT_DOMAINS` · `relevant_domain()` |
| **H · curation gates** | the two deliberately different widths used in step 04 | `FS_GENERIC` (narrow) · `FS_GENERIC_BROAD` (wide, a superset of `PHAGE_WRAPPER_ONLY`) · `GENE_LABEL` (subset of `GENERIC_NAMES`; drives an upgrade, not a malus). The wrapper patterns are built from shared fragments, so they stay nested. |
| **I · functional equivalence** | one category ↔ keyword map, two uses: the `complementary` agreement label and the synonym groups of `_shares_function`; and, coarser, whether two independent hits point at the same KIND of protein (`rules.same_function()` separates proteins inside one category) | `COMPLEMENTARY_CATEGORY_MAP` · `categories_of()` · `shares_category()` |
| **J · domain-level names** | a name that already claims only a domain, not a whole protein; exempts the target-coverage review flag when query coverage is high | `DOMAIN_LEVEL_TERMS` · `DOMAIN_LEVEL_NAME` · `is_domain_level_name()` |

Public API: `classify(desc) -> (tier, tags)` and `is_informative_desc(desc)`.
`tier` (0 uninformative / 1 low / 2 proper) matches the three levels of
[inPhormer](https://github.com/Mila-MP/inPhormer). It is read only by the
FoldSeek-only low-information gate and the top-3 majority vote; every other
predicate reads `tags`, because the callers need different widths and each width
drives a different consequence (drop vs low-information malus ×0.60 vs upgrade vs gate).
`classify` is cached per description, so repeated hits cost one evaluation.

## Ordered rules: `scripts/lib/rules.py`

The other half. A lexicon entry is a set member — order is irrelevant, and adding
one widens a test by exactly that one string. A rule is (pattern → action) and
**first match wins**, so a rule added at the top can shadow every rule below it.

| Symbol | Used by | What it does |
|---|---|---|
| `UPGRADE_RULES` | step 04 | (desc pattern, top-3 pattern, replacement) — swap a generic winning name for a specific one already present in the top-3 hits. Supports `\1` backreferences. |
| `CATEGORY_RULES` · `category_from_text()` · `phrog_category()` · `PHROG_CANON` | steps 04, 05, 07 | description → PHROG category, one ordered map (specific phrases first, generic enzyme classes last). Step 04 uses it when PHold leaves the category unknown, step 05 for pharokka passthrough rows. |
| `FINAL_CATEGORY_RULES` · `category_for_final()` | step 04 | ordered, first-match-wins refinement of the PHROG category, applied to the FINAL name only. Used when PHold gives no category or the catch-all `other`; the curation gates are untouched by it. |
| `make_short_name()` (`_HEAD_NOUNS` · `_DEFENSE_SHORT` · `_DECORATION` · `_LEADING` · `_GENE_SYMBOL`) | steps 05, 07 | `final_product` → a concise `short_name`. A pure post-pass: it cannot change *which* annotation was chosen. Manual exceptions go in `input/overrides.tsv`. |

## Elsewhere on purpose

| Symbol | File | Why it stays |
|---|---|---|
| `_RE_REG` · `_RE_INT` · `_RE_STR` · `_RE_REP` · `_RE_REG_EXCLUDE` · `_RE_UNANNOT` · `_is_unannotated()` · `MAX_CDS_BETWEEN_SWITCH` | `scripts/lib/synteny_hint.py` | neighbourhood classes, the unannotated-partner test and the intervening-CDS limit for the optional C1/Cro synteny hint; used nowhere else. |
| `_SUBDB_SOURCES` · `_SUBDB_FILE_RE` | `01p_merge_phold_proteins.py` · `03_compare_annotations.py` | phold sub-DB filenames, i.e. an interface to another tool. |

## Notes

- Section A is where *most* hits are removed (every hypothetical / DUF / unknown
  structural homolog).
- A dropped hit and a demoted hit are not the same thing: C's boosts and A's
  ×0.60 (low-information) / ×0.40 (wrapper) maluses are multiplicative on the ranking score only; E caps confidence;
  B and D set flags or demote one step.
- Eukaryotic hits: domain from `lib/taxonomy.py`; dropped from afdb50, otherwise
  unboosted and capped or demoted (`curation_gates.md` §3–4). `EUKARYOTIC_DESC` flags
  eukaryote-specific descriptions; `EUKA_RESCUE` keeps defence names (Sir2, TIR, cGAS,
  Argonaute). Keywords match on word boundaries.
