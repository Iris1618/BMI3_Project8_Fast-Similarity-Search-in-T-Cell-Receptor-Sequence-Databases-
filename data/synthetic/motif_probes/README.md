# Legacy GQE queries: lengths 8, 12 and 18

These files belong to the original 0%/50%/90% experiment. The current experiment
uses lengths 13/14/17 and 0%/0.6%/6%:
[use the v2 inputs and queries](../../synthetic_v2/README.md).
Do not pair these legacy queries or their old truth with the v2 reference libraries.

These are the 30 original queries from `data/Project8_Input_Data.zip`, copied
byte for byte so they can be viewed directly on GitHub.

| Length | Count | Query file |
| --- | --- | --- |
| 8 aa | 10 | [L8/queries.tsv](L8/queries.tsv) |
| 12 aa | 10 | [L12/queries.tsv](L12/queries.tsv) |
| 18 aa | 10 | [L18/queries.tsv](L18/queries.tsv) |

Every query contains GQE and has one substitution outside GQE relative to its
source template. None is an exact match in the three corresponding reference
libraries. These queries are separate from the 61 ordinary queries per library.

For each length, use its query file with all three reference libraries of the
same length: `L{length}_motif000`, `L{length}_motif050`, `L{length}_motif090`.
Keep the query file, k, d and seed strategy fixed when comparing proportions.
Queries of different lengths have different files.

Search reads `query_id` and `sequence`. The other columns record the query
category, source template and edit information.

## Run the length-12 comparison

First unpack the complete data package from the repository root:

```bash
python3 -m zipfile -e data/Project8_Input_Data.zip .
```

With Python 3.10 or newer, run:

```bash
python3 TCR_Search/main.py search \
  --reference data/synthetic/L12_motif050/reference.tsv \
  --queries data/synthetic/motif_probes/L12/queries.tsv \
  --k 3 --d 2 --strategy spread
```

Repeat with `L12_motif000` and `L12_motif090`, keeping the query file unchanged.
At this setting, the spread seeds include GQE. Shorter queries or different
parameters may select different seeds or trigger fallback; record the actual
seeds and fallback status.

After unpacking, each `L8`, `L12` and `L18` query directory also contains
`truth_matches.tsv` and `truth_summary.tsv` for d=0,1,2,3. Select the exact
reference set and threshold, then compare every query's hit IDs and distances.
For example, use `reference_set=L12_motif050_n1000` and `threshold=2` for the
command above. A summary count of zero means the output should contain that
query with `matches=[]`.
