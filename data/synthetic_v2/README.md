# Synthetic v2: 13/14/17 aa and 0%/0.6%/6% GQE

These are the current synthetic inputs. The original 8/12/18 and 0/50/90 data
remain as legacy inputs. These artificial amino-acid strings are not observed
TCRs or a model of V(D)J recombination.

## Parameter basis

The 111,414 unique human TRB references have nearest-rank 10th/50th/90th length
percentiles **13/14/17 aa**. GQE occurs in 637 sequences (**0.5717%**).
At size 1,000, the nearest whole count is six (**0.6%**).

| GQE percentage | GQE-positive references | Purpose |
| --- | --- | --- |
| 0% | 0 | No-GQE control. |
| 0.6% | 6 | Approximate the pooled real-data baseline at this size. |
| 6% | 60 | Tenfold enrichment relative to the six-reference baseline. |

The 6% condition is artificial enrichment, not a natural frequency. The same
percentages are used at each length to control this factor; they do not reproduce
each real length group's exact frequency. Other residue patterns are random.
[parameter_basis.json](parameter_basis.json) records the source checksum and calculations.

## Reference libraries and ordinary queries

Each library has 1,000 unique references and 61 ordinary queries.
`motif0p6` means 0.6%. References start with C, end with F, and positive references
contain central GQE. IDs depend on sequence content.

| Length | GQE | References | Ordinary queries |
| --- | --- | --- | --- |
| 13 | 0% | [reference](L13_motif000/reference.tsv) | [queries](L13_motif000/queries.tsv) |
| 13 | 0.6% | [reference](L13_motif0p6/reference.tsv) | [queries](L13_motif0p6/queries.tsv) |
| 13 | 6% | [reference](L13_motif006/reference.tsv) | [queries](L13_motif006/queries.tsv) |
| 14 | 0% | [reference](L14_motif000/reference.tsv) | [queries](L14_motif000/queries.tsv) |
| 14 | 0.6% | [reference](L14_motif0p6/reference.tsv) | [queries](L14_motif0p6/queries.tsv) |
| 14 | 6% | [reference](L14_motif006/reference.tsv) | [queries](L14_motif006/queries.tsv) |
| 17 | 0% | [reference](L17_motif000/reference.tsv) | [queries](L17_motif000/queries.tsv) |
| 17 | 0.6% | [reference](L17_motif0p6/reference.tsv) | [queries](L17_motif0p6/queries.tsv) |
| 17 | 6% | [reference](L17_motif006/reference.tsv) | [queries](L17_motif006/queries.tsv) |

The 61 queries are 5 exact copies, 15 substitutions, 15 insertions, 15 deletions,
6 short queries and 5 candidate negatives. Each edit type includes source
distances 1, 2 and 3 from each of five background templates. Those templates and
ordinary query sequences are shared across proportions of the same length;
query IDs include the library label. Source distance does not describe all hits.

## Common GQE queries: separate from the 61 ordinary queries

Each file below contains ten distinct GQE-containing queries. Use the same file
against all three reference libraries of its length.

| Length | Common query file |
| --- | --- |
| 13 | [motif_probes/L13/queries.tsv](motif_probes/L13/queries.tsv) |
| 14 | [motif_probes/L14/queries.tsv](motif_probes/L14/queries.tsv) |
| 17 | [motif_probes/L17/queries.tsv](motif_probes/L17/queries.tsv) |

Each query has one substitution outside GQE relative to its source, and is not
an exact copy of any reference in the three libraries. The six GQE templates in
the 0.6% library also occur in the 6% library. Templates are reused in turn to
make ten different queries from six sources. These are a controlled workload,
not ten independent biological samples.

From the repository root, with Python 3.10 or newer:

```bash
python3 TCR_Search/main.py search \
  --reference data/synthetic_v2/L14_motif0p6/reference.tsv \
  --queries data/synthetic_v2/motif_probes/L14/queries.tsv \
  --k 3 --d 2 --strategy spread
```

Repeat with L14_motif000 and L14_motif006, keeping the query file and settings fixed.
For these centrally placed motifs, k=3, d=2 and spread select GQE as one seed.
This is a targeted shared-seed test, not evidence that those search parameters
are optimal. Compare other k, d and strategies, recording seeds and fallback.

## Truth and reproducibility

Each library has truth_matches.tsv and truth_summary.tsv for its ordinary
queries. Each motif_probes/L* directory has the corresponding truth for its GQE
queries against all three references. Thresholds are d=0,1,2,3, with unit-cost
global Levenshtein distance. Select the reference_set and threshold, for example
`L14_motif0p6_n1000` and `2`, then compare all (reference_id, distance) pairs.
The summary includes zero hits and exact minimum distances; zero-hit outputs
must retain the query with matches=[].

Truth uses the group's independent full-matrix DP in
`draft/Verification/verification_basic.py`. Candidate negatives retain their
candidate_no_match label; supplied truth records their actual status at the
tested thresholds. The input generator checks source distances only and does
not automatically create full-library truth.

See generation_report.json, checksums.json and validation_report.json for
settings and checks. Regenerate inputs into a fresh directory:

```bash
python3 -m draft.Input_Source.prepare_synthetic \
  --out data/synthetic_new \
  --size 1000 --lengths 13 14 17 --motif-percentages 0 0.6 6 \
  --anchors 5 --max-edits 3 --probe-count 10
```

The sizes are configurable. If the group needs larger datasets, change the
parameters and regenerate inputs and matching truth. Do not mix old ZIP truth
with these queries, or use truth from a different generation run.
