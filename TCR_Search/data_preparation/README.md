# Input preparation

Run from TCR_Search/ with Python 3.10 or newer. The scripts use Python
standard-library modules and the DP verifier in tcr_search/verification.py.

[Data sources, cleaning rules and file descriptions](../data/README.md).

- common.py checks sequences, assigns stable IDs and writes tables.
- prepare_real.py cleans VDJdb, retains annotations and makes exact and edited queries.
- prepare_synthetic.py writes the three length comparisons and one GQE experiment.

## Real data

Source: [VDJdb, Shugay et al. (2018)](https://doi.org/10.1093/nar/gkx760).
Download the [2026-06-03 release, including its source license](https://github.com/antigenomics/vdjdb-db/releases/download/2026-06-03/vdjdb-2026-06-03.zip)
and use vdjdb.slim.txt.

```bash
python3 -m data_preparation.prepare_real \
  --input /path/to/vdjdb.slim.txt --out data/real_new \
  --sizes 1000 5000 10000 --queries 100 --max-edits 3 --seed 20261111
```

Defaults select HomoSapiens and TRB. Missing or invalid CDR3 sequences are excluded;
outer whitespace is removed and lowercase becomes uppercase. Identical sequences
share one reference ID, with every source annotation row retained. The pinned data
have 120,575 valid human TRB rows and 111,414 unique sequences.

The default output has six files: reference_all.tsv, reference_n1000.tsv,
reference_n5000.tsv, reference_n10000.tsv, queries.tsv and annotations.jsonl.gz.
A single shuffle creates nested reference subsets. We sample 10 templates
from the smallest subset so all three subsets contain every template.
Each template supplies one exact copy and nine edited queries, one for each
combination of edit type (substitution, insertion, deletion) and source
distance (1, 2, 3). This gives 100 queries from 10 source sequences.
All seed settings use the same file, enabling comparisons on identical queries.

The references are observed VDJdb sequences; the edited queries are controlled
artificial perturbations of those sequences. The script reuses edit_sequence
from prepare_synthetic.py, including the group's DP source-distance check.
Edited queries are distinct and have no exact match anywhere in reference_all.tsv.
Their source_distance is not the minimum distance over the database: exhaustive
search must determine every match and its distance.

--queries sets the total count, and --max-edits sets the largest source distance.
For complete sets of templates, choose a query count divisible by
`1 + 3 * max_edits`. Other totals stop partway through the final template.
Use --max-edits 0 for exact-copy-only queries. Template selection uses seed+1;
editing uses seed+2. --species and --gene change the real-data selection.

## Synthetic data

```bash
python3 -m data_preparation.prepare_synthetic \
  --out data/synthetic_new \
  --size 1000 --lengths 13 14 17 --gqe-length 14 \
  --motif-percentages 0 0.6 6 --anchors 5 --max-edits 3 --probe-count 30
```

The default output has ten files:

- sequence_length_comparison/length13, length14 and length17 each contain
  reference.tsv and queries.tsv, using the 0% GQE control.
- length14_gqe_frequency contains reference_gqe_0pct.tsv, reference_gqe_0p6pct.tsv,
  reference_gqe_6pct.tsv and shared queries_gqe.tsv. Ordinary queries stay in
  sequence_length_comparison/.

Only the chosen --gqe-length receives a frequency experiment. If omitted, it is
the middle of the requested lengths. Each reference has 1,000 unique sequences.
Each ordinary query file contains 61 queries: 5 exact copies, 15 substitutions,
15 insertions, 15 deletions, 6 short queries and 5 candidate negatives.
--anchors and --max-edits control this count; --probe-count controls GQE queries.
The generation seed is 20262111 and the GQE query seed is 20261113.

Lengths 13/14/17 are the nearest-rank P10/P50/P90 lengths of the 111,414 unique
human TRB inputs. GQE occurs in 637 sequences (0.5717%). At size 1,000, the
rounded baseline is six references (0.6%); 6% is artificial tenfold enrichment.
The GQE-frequency experiment fixes length at 14 aa because it is the real-data
median. Keep length, reference count, queries and search settings fixed when
comparing the three GQE proportions. The length comparison uses the 0% control
at all three lengths.
Synthetic references have C/F ends and central GQE in positive sequences. Edits
are amino-acid stress tests at interior positions, without inferred V/D/J junctions.

The three libraries share one file of 30 distinct 14-residue queries. Each of
the six GQE templates contributes five variants with one substitution outside
GQE. None exactly matches any of the three references. The source_distance
column gives the distance to the template.

## Use the inputs

[Data structure and search commands](../README.md).
Reference columns are reference_id and sequence. Query columns are query_id,
sequence, category, source_id, source_sequence, applied_edits and source_distance.
Empty metadata means it does not apply. Annotation rows can be joined after
retrieval by reference_id; antigen annotations do not define correct matches.

The scripts write inputs only. They do not save truth, histories, reports or
checksums. The group's search and benchmark modules perform result validation.
Use a fresh output directory for regeneration. Sizes and query counts are
parameters: the supplied sizes are starting settings and can be increased.
Keep fixed seeds and the same source file to reproduce sequences and IDs.

From the repository root, use `python3 -m TCR_Search.data_preparation.prepare_real`
or `python3 -m TCR_Search.data_preparation.prepare_synthetic` and adjust the
input and output paths for that working directory.

## English pseudocode

```text
READ VDJdb and SELECT the requested species and chain
CLEAN CDR3 sequences and GROUP duplicates, retaining annotations
SHUFFLE once and SAVE nested references
SAMPLE source templates from the smallest subset
FOR each template
    COPY it once
    FOR each edit type and each distance from 1 to max_edits
        CREATE a distinct query and CHECK its distance to the template
        RETRY if the edited query exactly matches any reference
    STOP when the requested query count is reached
SAVE the queries in the existing query table
```

```text
FOR each length
    GENERATE a no-GQE reference and edited ordinary queries
    IF this is the selected GQE experiment length
        MIX references at each requested GQE proportion
        SAVE shared edited GQE queries
```

AI assistance was used to draft and simplify these scripts and documentation.
Follow the module's rules for any coursework submission.
