# Project 8 input data

All ready-to-use inputs are under TCR_Search/data/.

- real/: deduplicated human TRB references, nested 1,000/5,000/10,000 subsets,
  100 common queries, annotations, cleaning reports and saved truth.
- [synthetic/](synthetic/README.md): current 13/14/17 aa and 0%/0.6%/6% inputs,
  organised as sequence_length_comparison/ and length*_gqe_frequency/.
- examples/: the application's small demonstration inputs.
- sources/: the VDJdb license.
- legacy/: the original ZIP and old standalone 8/12/18 GQE queries.

## Run from TCR_Search

```bash
python3 main.py search \
  --reference data/real/reference_n1000.tsv \
  --queries data/real/queries.tsv --d 1 --k 3

python3 main.py search \
  --reference data/synthetic/sequence_length_comparison/length14/reference.tsv \
  --queries data/synthetic/sequence_length_comparison/length14/queries.tsv \
  --d 2 --k 3
```

For GQE experiments, use the same queries_gqe.tsv against all three references
in a length*_gqe_frequency/ folder. [Details and truth instructions](synthetic/README.md).

Source: [VDJdb 2026-06-03](https://github.com/antigenomics/vdjdb-db/releases/tag/2026-06-03).
Keep every annotation row grouped by reference_id, and attach annotations only
after retrieval. Antigen annotations do not determine correct sequence matches.

The legacy ZIP has its old internal data/ paths. It is retained as an archive;
the current files are already unpacked here and no extraction is needed.
See [input preparation](../../draft/Input_Source/README.md) for regeneration.
