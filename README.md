# TCR similarity search

Search T-cell receptor CDR3 beta amino-acid sequences within a chosen edit distance.

- [Run the search program and use the data](TCR_Search/README.md).
- [Data sources, files and generation settings](TCR_Search/data/README.md).
- [Prepare new input data](TCR_Search/data_preparation/README.md).

The real-data benchmark uses nested VDJdb subsets. The query-length experiment
uses one reference database and three groups of 30 queries (13, 14 and 17 aa).
Separate synthetic inputs test GQE frequency and multiple hits. The
[short-query test](TCR_Search/tests/test_short_query.py) checks fallback with `AA`.
Data-preparation code is in TCR_Search/data_preparation/. The earlier
draft/Input_Source entry points forward to these scripts.
