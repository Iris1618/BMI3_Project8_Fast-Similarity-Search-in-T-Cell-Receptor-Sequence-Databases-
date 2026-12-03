# Input preparation

Run from TCR_Search/ with Python 3.10 or newer. The scripts use Python
standard-library modules and the DP verifier in tcr_search/verification.py.

## Scripts

- [prepare_real.py](prepare_real.py) cleans VDJdb, retains annotations and generates queries.
- [prepare_synthetic.py](prepare_synthetic.py) generates the length and GQE experiments.
- [common.py](common.py) checks sequences, assigns stable IDs and writes tables.

## Run

Data sources, cleaning rules, file descriptions and complete generation
commands are in the [data README](../data/README.md).

Show all options and their defaults with the help commands.

```bash
python3 -m data_preparation.prepare_real --help
python3 -m data_preparation.prepare_synthetic --help
```

From the repository root, use the module names
`TCR_Search.data_preparation.prepare_real` and
`TCR_Search.data_preparation.prepare_synthetic`, and adjust input/output paths
for that working directory.

## Parameters

| Script | Parameter | Purpose |
| --- | --- | --- |
| Both | --out | New output directory. |
| Both | --max-edits | Largest ordinary source-query edit distance. |
| Both | --seed | Base random seed. |
| Real | --input | Path to vdjdb.slim.txt. |
| Real | --species, --gene | Select the species and receptor chain. |
| Real | --sizes | Nested reference sizes. |
| Real | --queries | Total query count. |
| Synthetic | --size | Reference count in each library. |
| Synthetic | --lengths | Reference sequence lengths in amino acids. |
| Synthetic | --gqe-length | Length used for the GQE-frequency experiment. |
| Synthetic | --motif-percentages | Percentages of references containing GQE. |
| Synthetic | --anchors | Number of templates per ordinary query set. |
| Synthetic | --probe-count | Number of shared GQE queries. |
| Synthetic | --probe-seed | Random seed for GQE queries. |

For real queries, each complete template contributes `1 + 3 * max_edits`
queries. Choose a total divisible by this number for complete template sets.
Other totals stop partway through the final template. Use --max-edits 0 for
exact-copy-only real queries.

A fresh output directory is required. Keep the source file and seeds fixed
to reproduce a dataset. Use the [project commands](../README.md#run) to search
and benchmark the prepared files.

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
