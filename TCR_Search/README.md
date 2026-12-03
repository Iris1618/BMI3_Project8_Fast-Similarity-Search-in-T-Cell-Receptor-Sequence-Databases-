# TCR Similarity Search

Requires Python 3.10 or newer. No additional packages are needed.
Run the commands below from TCR_Search/.

## Data structure

```text
data_preparation/
├── prepare_real.py
├── prepare_synthetic.py
├── common.py
└── README.md
data/
├── real/
│   ├── annotations.jsonl.gz
│   ├── queries.tsv
│   ├── reference_all.tsv
│   ├── reference_n1000.tsv
│   ├── reference_n5000.tsv
│   └── reference_n10000.tsv
└── synthetic/
    ├── length14_gqe_frequency/
    │   ├── queries_gqe.tsv
    │   ├── reference_gqe_0pct.tsv
    │   ├── reference_gqe_0p6pct.tsv
    │   └── reference_gqe_6pct.tsv
    └── sequence_length_comparison/
        ├── length13/  # reference.tsv and queries.tsv
        ├── length14/  # reference.tsv and queries.tsv
        └── length17/  # reference.tsv and queries.tsv
```

real/ contains 111,414 deduplicated human TRB references, nested subsets and
100 shared queries derived from 10 templates sampled from the smallest subset.
Each template occurs in all three subsets and contributes ten queries.

| Query type | Count | Distance to its source |
| --- | --- | --- |
| Exact copy | 10 | 0 |
| Substitution | 30 | 10 each at 1, 2 and 3 |
| Insertion | 30 | 10 each at 1, 2 and 3 |
| Deletion | 30 | 10 each at 1, 2 and 3 |

Every template covers all ten conditions. Use the same query file for each
seed length and for both `prefix` and `spread`, so the edited sequences and
edit positions are identical across runs.

The edited queries are controlled artificial changes to real sequences. Their
source distances are checked by DP, and none exactly matches any reference in
the full real database. source_distance is the distance to the source template;
other references can be closer. Use exhaustive validation for the complete result.
annotations.jsonl.gz retains the source annotation rows grouped by reference_id.
The current search output leaves annotations empty; join them by reference_id
after retrieval.

Each synthetic reference has 1,000 sequences. Each ordinary queries.tsv has
61 queries: 5 exact, 15 substitution, 15 insertion, 15 deletion, 6 short and
5 candidate-negative queries. The length-comparison references use 0% GQE.

The GQE experiment fixes length 14. Its three references contain 0, 6 and 60
GQE-positive sequences. Ordinary queries remain in sequence_length_comparison/;
All three libraries use the same queries_gqe.tsv. Its 30 distinct queries are
each 14 residues long and contain GQE. Each of six templates contributes five
queries, each with one substitution outside GQE and no exact reference match.

## Why these settings?

The lengths come from the 111,414 unique human TRB sequences in our cleaned
[VDJdb 2026-06-03 release](https://github.com/antigenomics/vdjdb-db/releases/tag/2026-06-03).
After sorting their lengths, the nearest-rank 10th, 50th and 90th percentiles
are **13, 14 and 17 amino acids**. These cover shorter, median and longer
references in this dataset. They are experimental settings for this benchmark.

For the GQE-frequency experiment, we fix the length at **14 aa**, the real-data
median. Keeping reference length, database size, queries and search parameters
fixed allows us to compare the effect of changing GQE prevalence.

GQE occurs in 637 of the 111,414 real sequences, or **0.5717%**. In a synthetic
library of 1,000 references, this corresponds to about 5.72 sequences. Rounding
to six gives the **0.6%** baseline.

| GQE proportion | Count in 1,000 references | Reason |
| --- | --- | --- |
| 0% | 0 | Control with no GQE. |
| 0.6% | 6 | Rounded real-data baseline. |
| 6% | 60 | Artificial tenfold enrichment of that baseline. |

The same motif alone does not make two complete sequences close in edit distance.
This experiment tests how a shared short pattern affects candidate generation.

The nested real-reference sizes of 1,000/5,000/10,000 and the 100 shared queries
are configurable starting workloads for testing scale. Using the same queries
across subsets keeps the query workload fixed as the database grows.

## Run

With no arguments, search the length-14 comparison inputs using d=1 and k=3:

```bash
python3 main.py
```

For the GQE experiment:

```bash
python3 main.py search \
  --reference data/synthetic/length14_gqe_frequency/reference_gqe_0p6pct.tsv \
  --queries data/synthetic/length14_gqe_frequency/queries_gqe.tsv \
  --k 3 --d 2 --strategy spread
```

Repeat with reference_gqe_0pct.tsv and reference_gqe_6pct.tsv, keeping the query
file and settings fixed. k=3, d=2 and spread select the central GQE seed in these
inputs; compare other settings as part of the benchmark.

For real data:

```bash
python3 main.py search --reference data/real/reference_n1000.tsv \
  --queries data/real/queries.tsv --d 1 --k 3
```

--d is the maximum edit distance; --k is seed length. --method exhaustive selects
the exhaustive search. --output saves results to a new file. Existing output
files are not overwritten.

## Input, output and validation

Reference TSVs require reference_id and sequence. Query TSVs require query_id
and sequence; extra metadata columns are allowed. IDs must be unique and contain
no whitespace. Sequences use the 20 uppercase amino-acid letters.

Search prints one JSON object per query, with matching reference IDs, sequences,
edit distances and an annotations field. No hits are returned as matches=[].
The data directory contains no saved truth or reports. Run main.py validate to
compare indexed results with exhaustive search; run main.py benchmark to measure
performance. Both accept the same --reference, --queries, --d and --k arguments.

[Input generation and parameter basis](data_preparation/README.md).
