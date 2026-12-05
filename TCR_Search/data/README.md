# Data

Use the supplied files for search and benchmarks. Regeneration is optional.
Paths below are relative to this directory.

## Source and cleaning

Real references come from `vdjdb.slim.txt` in the
[VDJdb 2026-06-03 release](https://github.com/antigenomics/vdjdb-db/releases/download/2026-06-03/vdjdb-2026-06-03.zip).
Keep human (`HomoSapiens`) TRB records, trim whitespace, convert CDR3 sequences
to uppercase and remove empty or invalid sequences. Valid letters are
`ACDEFGHIKLMNPQRSTVWY`. Deduplicate sequences while retaining all annotations.
This gives 120,575 records and 111,414 unique references. The source license
is included in the release archive.

## Files

Counts exclude TSV headers.

| File | Records | Purpose |
| --- | --- | --- |
| `real/reference_all.tsv` | 111,414 | All cleaned, unique real references. |
| `real/reference_n{1000,10000,100000}.tsv` | 1,000 / 10,000 / 100,000 | Nested subsets from one shuffle. |
| `real/queries.tsv` | 100 | Constructed queries shared by all real-data runs. |
| `real/annotations.jsonl.gz` | 111,414 | Annotation groups keyed by reference ID. |
| `synthetic/query_length_comparison/reference.tsv` | 1,000 | Mixed-length references (10–20 aa), shared by all query groups. |
| `synthetic/query_length_comparison/queries_len{13,14,17}.tsv` | 30 each | Queries grouped by final length after editing. |
| `synthetic/length14_gqe_frequency/reference_gqe_{0,0p6,6}pct.tsv` | 1,000 each | Length-14 references; 0, 6 or 60 contain GQE. |
| `synthetic/length14_gqe_frequency/queries_gqe.tsv` | 30 | Shared length-14 GQE queries. |
| `synthetic/similar_sequences/reference.tsv` | 1,000 | Mixed-length references with ten single-substitution neighbors around each of five templates. |
| `synthetic/similar_sequences/queries.tsv` | 30 | The unchanged length-14 queries, used for the distance-threshold experiment. |
| `synthetic/similar_sequences/expected_matches.json` | 5 queries | Predefined matching IDs and edit distances for the template queries, valid through `d=4`. |

## Query construction

**Queries from real sequences.** Ten templates from the 1,000-reference subset
produce 10 exact copies and 30 queries each with substitutions, insertions or
deletions at source distances 1, 2 and 3. Edited queries have no exact match in the full reference.
The same query file is used across all real-reference sizes.

Synthetic references have C/F ends and random interior amino acids.

**Query length.** Final lengths 13, 14 and 17 match the 10th, 50th and 90th
percentiles of the cleaned VDJdb lengths. Each group has five queries per case:
exact copy, one substitution, two substitutions, one insertion, one deletion
and no match. All groups share the same reference. At `d=2`, each group has
25 queries with one match and five with no matches.

**GQE frequency.** The 0.6% baseline rounds the whole-database GQE frequency
of 637/111,414 (about 0.57%); 0% is a control and 6% is ten times the baseline.
Positive synthetic references contain a central GQE. Six templates shared by
both positive-GQE libraries each supply five queries with one substitution
outside GQE. All 30 queries have no exact match in any of the three libraries.

**Distance threshold.** Copy the query-length reference and replace 50 unused
length-14 references with ten single-substitution neighbors of each of the five
exact-copy templates. Keep the size, length distribution and all query sources.
Reuse the 30 length-14 queries unchanged. Each exact-copy query has one match at
`d=0` and eleven at `d=1–4`. Save the template and neighbor IDs with their known
distances (0 or 1) in `expected_matches.json`; reject any other reference within
distance 4 of a template. The original query-length dataset remains unchanged.

## Fields

- Reference TSVs require `reference_id` and `sequence`.
- Query TSVs require `query_id` and `sequence`.
- Annotation JSONL contains `reference_id` and `records`, retaining source line numbers and original VDJdb fields.
- Expected JSON contains `max_distance` and `queries`, mapping query IDs to reference IDs and their known distances.

Extra query columns are `category`, `source_id`, `source_sequence`,
`applied_edits` and `source_distance`. IDs are unique within each file.
`source_distance` refers only to the named template. Exhaustive search defines
the complete match set; controlled template queries are also checked against
predefined answers. Join annotations by `reference_id` after retrieval.

## Reproduce

Preparation code is in [data_preparation](../data_preparation/README.md).
Run from `TCR_Search/` with Python 3.10+. Use fresh output directories and
replace the source path below.

Real references, queries and annotations:

```powershell
python -m data_preparation.prepare_real `
  --input "path/to/vdjdb.slim.txt" --out data/real_new `
  --species HomoSapiens --gene TRB --sizes 1000 10000 100000 `
  --queries 100 --max-edits 3 --seed 20261111
```

Synthetic references and queries:

```powershell
python -m data_preparation.prepare_synthetic `
  --out data/synthetic_new --size 1000 --lengths 13 14 17 --gqe-length 14 `
  --motif-percentages 0 0.6 6 --anchors 5 --max-edits 2 --probe-count 30 `
  --seed 20262111 --probe-seed 20261113
```
