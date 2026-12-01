# data_input.py

Read prepared reference/query TSV files and return a dictionary mapping each ID
to its amino-acid sequence. This module uses Python's built-in csv module.

## Input format

Files use UTF-8, with tabs between columns and a header on the first line.
UTF-8 files with a leading encoding marker (BOM) are also accepted.

Reference example:

```tsv
reference_id	sequence
R001	CASSLG
R002	CDSSLG
```

Query files require query_id and sequence columns instead. Column order may
vary. Extra columns are allowed but are not included in the returned dictionary.

## Validation rules

- IDs must be nonempty strings and unique within each file.
- No whitespace is allowed anywhere in an ID: spaces, tabs, line breaks and
  other whitespace recognised by str.isspace() are rejected.
- R001 and R_001 are valid; an ID such as R 001 is rejected. IDs are not rewritten.
- File sequences must be nonempty and contain only these uppercase letters:
  ACDEFGHIKLMNPQRSTVWY.
- Required columns must exist, column names must be unique, and each data row
  must have the same number of columns as the header.
- Completely blank lines are skipped.
- Repeated sequences with different IDs are allowed. This reader checks ID
  uniqueness; sequence deduplication belongs to data preparation.

The same check_id function is used by the index module, so IDs passed directly
to the index must follow the same whitespace rule.

## Functions

| Function | Purpose |
| --- | --- |
| require_integer(value, name, minimum) | Require an integer at least minimum; reject booleans. |
| check_id(identifier) | Require a nonempty string with no whitespace anywhere. |
| check_sequence(sequence, allow_empty=False) | Check the amino-acid letters; empty strings require allow_empty=True. |
| read_sequences(path, id_column) | Read and validate a TSV, then return {ID: sequence}. |

read_sequences always rejects empty file sequences. The allow_empty option is
available only to callers of check_sequence.

## Usage

Run this Python code from the TCR_Search directory:

```python
from tcr_search.data_input import read_sequences

references = read_sequences("data/synthetic/sequence_length_comparison/length14/reference.tsv", "reference_id")
queries = read_sequences("data/synthetic/sequence_length_comparison/length14/queries.tsv", "query_id")
```

For the two-row reference example above, the return value is:

```python
{"R001": "CASSLG", "R002": "CDSSLG"}
```

## Error messages

Input-format errors raise ValueError with the file path and line number.
For example, an ID containing an internal space on line 2 produces:

```text
reference.tsv:2: ID must not contain whitespace
```

Direct helper calls raise ValueError without a file location. File access
failures, such as a missing path, raise OSError or one of its subclasses.

## Pseudocode

```text
OPEN the TSV file and READ the header
CHECK required columns and reject duplicate column names
FOR each nonblank data row
    CHECK the number of fields
    CHECK the ID type, contents and uniqueness
    CHECK the amino-acid sequence
    STORE the ID and sequence in a dictionary
RETURN the dictionary
```
