# TCR similarity search

Search T-cell receptor CDR3 beta amino-acid sequences within a chosen edit distance.

- [Run the search program and use the data](TCR_Search/README.md).
- [Data sources, files and generation settings](TCR_Search/data/README.md).
- [Prepare new input data](TCR_Search/data_preparation/README.md).

The data directory contains 18 input files and a README. There are six real-data
files, four files for the length-14 GQE experiment, three reference/query
pairs for comparing lengths 13, 14 and 17, and one pair for testing multiple
matches. GQE proportions are 0%, 0.6% and 6%.
Data-preparation code is in TCR_Search/data_preparation/. The earlier
draft/Input_Source entry points forward to these scripts.
