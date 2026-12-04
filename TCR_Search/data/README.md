# Data

Use the supplied files for normal search and benchmark runs. Regenerate data
only when changing the input settings. Run the commands below from TCR_Search/.

## Source and cleaning

The real references come from vdjdb.slim.txt in VDJdb release 2026-06-03.
The release archive includes the source license.
[Download the pinned release](https://github.com/antigenomics/vdjdb-db/releases/download/2026-06-03/vdjdb-2026-06-03.zip).

We select species=HomoSapiens and gene=TRB, trim outer whitespace and convert
CDR3 amino-acid sequences to uppercase. Empty sequences and sequences containing
letters outside ACDEFGHIKLMNPQRSTVWY are excluded. Identical cleaned CDR3
sequences share one reference ID, with all original annotation rows retained.
This gives 120,575 valid records and 111,414 unique sequences.

## Files

Paths below are relative to this directory. Counts exclude TSV headers.

| File | Records | Purpose |
| --- | --- | --- |
| real/reference_all.tsv | 111,414 | All cleaned, unique real references. |
| real/reference_n{1000,10000,100000}.tsv | 1,000 / 10,000 / 100,000 | Nested subsets for comparing database sizes in tenfold steps. |
| real/queries.tsv | 100 | Shared queries for all real-reference subsets. |
| real/annotations.jsonl.gz | 111,414 | Gzip-compressed annotation groups, keyed by reference ID. |
| synthetic/query_length_comparison/reference.tsv | 1,000 | Mixed-length references (10–20 aa, 0% GQE), shared by all three query lengths. |
| synthetic/query_length_comparison/queries_len{13,14,17}.tsv | 30 each | Queries grouped by their final length after editing. |
| synthetic/length14_gqe_frequency/reference_gqe_{0,0p6,6}pct.tsv | 1,000 each | Length-14 references with 0, 6 or 60 sequences containing GQE. |
| synthetic/length14_gqe_frequency/queries_gqe.tsv | 30 | One shared query set for all three GQE proportions. |
| synthetic/similar_sequences/reference.tsv | 11 | One 14-residue template and ten single-substitution neighbors, each edited at a different position. |
| synthetic/similar_sequences/queries.tsv | 1 | The template itself. At `d=0` it matches one reference. At `d=1` it matches all eleven (one exact match and ten at distance 1). |

The real subsets are created with one shuffle. Every smaller subset is
contained in the larger subsets. Ten templates from the smallest subset each
produce one exact copy and nine edited queries, covering substitution,
insertion and deletion at source distances 1, 2 and 3. This gives 10 exact
copies and 30 queries of each edited type. Edited queries have no exact match
anywhere in reference_all.tsv. Use the same queries for each k and for both
prefix and spread.

For the query-length comparison, use the same reference file and search settings
for all three groups. Each group has five exact copies, five one-substitution
queries, five two-substitution queries, five single insertions, five single
deletions and five verified no-match queries. To produce a query of length L,
an insertion starts with an L−1 template and a deletion starts with an L+1
template. The generator verifies the distance to the source and checks the
rest of the reference set. At d=2, each group has 25 single-hit queries and
five with zero hits. Five of the hits are exactly on the distance boundary.
Each length group has 455 length-eligible references per query at d=2.

The [short-query test](../tests/test_short_query.py) uses `AA` to check fallback.
Use similar_sequences to check retrieval of multiple full-length neighbors.

The 30 GQE queries are distinct and each has length 14. Six GQE templates
contribute five variants each, with one substitution outside GQE. These
templates occur in both positive-GQE references. All 30 queries have no exact
match in any of the three GQE references.

## Fields

Reference TSV columns are reference_id and sequence. Query TSVs contain the
following columns. The search reader uses query_id and sequence.

| Query field | Meaning |
| --- | --- |
| query_id | Unique query identifier. |
| sequence | Query amino-acid sequence. |
| category | Exact copy, edit type, verified no-match or motif probe. |
| source_id | Identifier of the template used to generate the query. |
| source_sequence | Template sequence. |
| applied_edits | Number of edits applied to the template. |
| source_distance | DP-checked edit distance between the query and its template. |

IDs are unique within each file. Sequences use the 20 uppercase amino-acid
letters. Metadata fields are empty when no template applies.
source_distance describes the named template. Exhaustive distance calculation
defines the complete set of matches for each chosen d.

Each annotation JSON line contains reference_id and records. Each record
retains source_line and the original VDJdb fields. Join annotations to retrieved
matches by reference_id. Antigen annotations support biological interpretation
after retrieval.

## Generation settings

Synthetic references have C/F ends, with other positions sampled from the
20 amino acids. GQE is placed centrally in positive sequences. Edits use
interior positions. These are controlled amino-acid test cases.

The final query lengths 13, 14 and 17 are the nearest-rank P10, P50 and P90 of the cleaned
real-reference lengths. The GQE experiment fixes length at the median of 14 aa.

GQE stands for three consecutive amino acids, glycine (G), glutamine (Q)
and glutamic acid (E), in that order. The percentage counts references that
contain GQE at least once. Across **all lengths** in the cleaned, deduplicated real database,
637 of 111,414 references contain GQE (0.572%). In a synthetic library of
1,000, that rounds to 6 references, giving the **0.6% baseline**. Among
14-aa real references alone, the observed frequency is 178/36,703 (0.485%).
The 0% library is a negative control. The 6% library contains 60 GQE-positive
references, ten times the baseline count.

| Setting | Value |
| --- | --- |
| Real-data seed | 20261111; template sampling uses seed+1 and editing uses seed+2. |
| Synthetic base seed | 20262111; the script derives separate seeds for each length and operation. |
| GQE-query seed | 20261113. |
| Maximum source-query edit distance | 2 in the query-length experiment, 3 in the real queries and 1 in the GQE queries. |

Keep the query file, reference size, length and search settings fixed when
comparing GQE proportions. Six source templates supply the 30 GQE variants.

## Reproduce

The preparation code is in
[../data_preparation/](../data_preparation/README.md).
The commands use fresh output directories. Keep the pinned source file and
seeds to reproduce the supplied sequences.

Clean VDJdb and generate the real-derived queries with
[prepare_real.py](../data_preparation/prepare_real.py).

```bash
python3 -m data_preparation.prepare_real \
  --input /path/to/vdjdb.slim.txt --out data/real_new \
  --species HomoSapiens --gene TRB --sizes 1000 10000 100000 \
  --queries 100 --max-edits 3 --seed 20261111
```

Generate the length, GQE and multi-hit inputs with
[prepare_synthetic.py](../data_preparation/prepare_synthetic.py).

```bash
python3 -m data_preparation.prepare_synthetic \
  --out data/synthetic_new --size 1000 --lengths 13 14 17 --gqe-length 14 \
  --motif-percentages 0 0.6 6 --anchors 5 --max-edits 2 --probe-count 30 \
  --seed 20262111 --probe-seed 20261113
```

[common.py](../data_preparation/common.py) checks sequences, assigns stable IDs
and writes the TSV files. See the [project README](../README.md) for search,
validation and benchmark commands.
