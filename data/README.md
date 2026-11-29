# Project 8 inputs

## Current synthetic data

Start with [synthetic_v2/README.md](synthetic_v2/README.md). The current inputs
are available as individual files on GitHub:

- Lengths **13, 14, 17 aa** and GQE percentages **0%, 0.6%, 6%**.
- Nine libraries, each with 1,000 unique references and 61 ordinary queries.
- Ten common GQE queries per length: [L13](synthetic_v2/motif_probes/L13/queries.tsv),
  [L14](synthetic_v2/motif_probes/L14/queries.tsv), [L17](synthetic_v2/motif_probes/L17/queries.tsv).
- Full-DP truth for d=0,1,2,3 beside the corresponding queries.
- [Parameter basis](synthetic_v2/parameter_basis.json) and
  [validation report](synthetic_v2/validation_report.json).

`motif0p6` means **0.6%**, not 6%. At size 1,000 the GQE counts are 0, 6 and 60.
The 6% condition is tenfold enrichment, not a measured natural frequency.

From the repository root with Python 3.10 or newer:

```bash
python3 TCR_Search/main.py search \
  --reference data/synthetic_v2/L14_motif0p6/reference.tsv \
  --queries data/synthetic_v2/motif_probes/L14/queries.tsv \
  --k 3 --d 2 --strategy spread
```

Repeat with L14_motif000 and L14_motif006, keeping the query file and settings fixed.
To regenerate inputs, see [draft/Input_Source/README.md](../draft/Input_Source/README.md).
Parameters can be changed when the group needs a larger dataset.

## Real data and legacy package

[Project8_Input_Data.zip](Project8_Input_Data.zip) is the original complete package
(about 9.4 MiB). It contains the prepared real data and the **legacy** synthetic
lengths 8/12/18 with GQE percentages 0/50/90. Its synthetic data are not v2.

The real inputs contain 111,414 unique human TRB sequences, nested
1,000/5,000/10,000-reference subsets, 100 common queries, annotations and cleaning
reports. Unpack from the repository root:

```bash
python3 -m zipfile -e data/Project8_Input_Data.zip .

python3 TCR_Search/main.py search \
  --reference data/real/reference_n1000.tsv \
  --queries data/real/queries.tsv --d 1 --k 3
```

The archive extracts to data/real/ and the old data/synthetic/, leaving
synthetic_v2/ separate. [Legacy GQE query guide](synthetic/motif_probes/README.md).
Keep the real annotations and source license with those data. Attach annotations
by reference_id after retrieval; they do not determine correct matches.

Source: [VDJdb 2026-06-03 release](https://github.com/antigenomics/vdjdb-db/releases/tag/2026-06-03).
The original ZIP contains 96 files, including 95 internal checksums. Its SHA-256:

```text
f434be751925d3b20012edd3216634c0a71217a068c8705a7e36ff898597cf7b
```

## Check the matching truth

Use queries and truth from the same data version. Select the exact reference_set
and threshold, then compare every query's (reference_id, distance) pairs.
The summary retains zero-hit queries; the search output must retain them with
matches=[]. The main.py validate command computes its own exhaustive comparison;
it does not automatically read the saved truth TSV files.
