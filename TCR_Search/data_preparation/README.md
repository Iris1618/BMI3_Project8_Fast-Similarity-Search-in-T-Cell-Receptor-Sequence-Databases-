# Input preparation

- [prepare_real.py](prepare_real.py) cleans VDJdb records and writes the nested reference sets, queries and annotations.
- [prepare_synthetic.py](prepare_synthetic.py) generates references and queries for the sequence-length and GQE-frequency experiments.
- [common.py](common.py) checks sequences, assigns reference IDs and writes TSV files.

To rebuild the datasets, run the [generation commands](../data/README.md#reproduce)
from `TCR_Search/` with Python 3.10 or newer.
