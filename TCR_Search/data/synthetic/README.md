# Synthetic inputs: 13/14/17 aa and 0%/0.6%/6% GQE

The original experiment categories are retained. Sequences, IDs, query categories
and truth rows are unchanged from the verified synthetic v2 inputs.
These are artificial amino-acid stress tests, not observed TCRs or a model of
V(D)J recombination.

## Folder structure

```text
synthetic/
├── sequence_length_comparison/
│   ├── length13/
│   ├── length14/
│   └── length17/
├── length13_gqe_frequency/
├── length14_gqe_frequency/
├── length17_gqe_frequency/
└── edge_cases/
```

## Comparing sequence lengths

Each sequence_length_comparison/length*/ folder has reference.tsv, queries.tsv,
edit_history.jsonl, generation_report.json and three truth files. There are
1,000 references and 61 ordinary queries per length. As in the original layout,
these references use the 0% GQE control. They are exact copies of the corresponding
0% condition in the GQE-frequency folders; they are not additional independent datasets.

The 61 queries comprise 5 exact copies, 15 substitutions, 15 insertions,
15 deletions, 6 short queries and 5 candidate negatives. Source distances 1, 2
and 3 are checked for each edit type. Source distance is not the complete search result.

## Comparing GQE frequencies

Each length*_gqe_frequency/ folder contains all three conditions for that length:

| GQE | Reference file | Ordinary query file | GQE-positive references |
| --- | --- | --- | --- |
| 0% | reference_gqe_0pct.tsv | queries_0pct.tsv | 0 |
| 0.6% | reference_gqe_0p6pct.tsv | queries_0p6pct.tsv | 6 |
| 6% | reference_gqe_6pct.tsv | queries_6pct.tsv | 60 |

Each reference has 1,000 unique sequences. Ordinary query sequences are shared
across the three proportions of a length, while their IDs include the original
condition label. Use each query file with its corresponding ordinary truth files:
truth_matches_0pct.tsv / truth_summary_0pct.tsv, and likewise 0p6pct and 6pct.
Generation reports and edit histories use the same percentage suffix.

queries_gqe.tsv contains ten distinct GQE queries shared across all three
references of that length. Use truth_matches_gqe.tsv and truth_summary_gqe.tsv
for these queries, selecting the reference_set and threshold. All 30 common
GQE queries are preserved across the three length folders.

Each GQE query has one substitution outside GQE and has no exact match in any
of the three references. Six shared positive templates are reused to generate
ten queries per length; these are not ten independent biological samples.

From the TCR_Search directory, with Python 3.10 or newer:

```bash
python3 main.py search \
  --reference data/synthetic/length14_gqe_frequency/reference_gqe_0p6pct.tsv \
  --queries data/synthetic/length14_gqe_frequency/queries_gqe.tsv \
  --k 3 --d 2 --strategy spread
```

Repeat with reference_gqe_0pct.tsv and reference_gqe_6pct.tsv, keeping the query
file and search settings fixed. For these central motifs, k=3, d=2 and spread
select GQE as one seed. This is a targeted shared-seed experiment, not evidence
that these search settings are optimal. Compare other settings and record seeds
and fallback behavior.

## Parameter basis

The 111,414 unique human TRB references have nearest-rank P10/P50/P90 lengths
13/14/17 aa. GQE occurs in 637 sequences (0.5717%). At size 1,000, the nearest
whole count is six (0.6%); 6% is an artificial tenfold enrichment of that rounded
baseline. The pooled proportions are held constant across lengths and do not
reproduce each length group's precise frequency. See parameter_basis.json.

## Truth, boundary cases and regeneration

Truth uses unit-cost global Levenshtein distance for d=0,1,2,3. The condition
labels in IDs and reference_set remain unchanged, for example
L14_motif0p6_n1000. Compare every (reference_id, distance) pair for the chosen
reference_set and threshold. The summary retains zero-hit queries; search output
retains them with matches=[]. The search validate command calculates its own
exhaustive result rather than automatically reading saved truth TSVs.

edge_cases/ retains the independent 14-reference, 8-query hand-check dataset,
including short true matches, threshold boundaries and a verified no-match query.

The supplied synthetic truth was computed with the group's independent full-matrix
DP in draft/Verification/verification_basic.py. The input generator only checks
source-query distances and does not regenerate full-library truth.

Run from the repository root to generate inputs into a fresh directory:

```bash
python3 -m draft.Input_Source.prepare_synthetic \
  --out TCR_Search/data/synthetic_new \
  --size 1000 --lengths 13 14 17 --motif-percentages 0 0.6 6 \
  --anchors 5 --max-edits 3 --probe-count 10
```

The generator uses the restored categories. It writes length-comparison controls
when 0% is requested. Sizes and other parameters are configurable; regenerate
matching truth whenever inputs change. Do not mix legacy queries or truth with
these inputs. See generation_report.json, validation_report.json and checksums.json.
