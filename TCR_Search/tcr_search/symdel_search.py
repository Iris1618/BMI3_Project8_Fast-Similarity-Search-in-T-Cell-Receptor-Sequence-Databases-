"""Search a batch of queries with Pyrepseq's optional symmetric-deletion index."""


def symdel_matches(references, queries, d):
    """Return {query_id: {reference_id: distance}}, including queries with no hits."""
    try:
        from pyrepseq.nn import SymdelDB
    except ModuleNotFoundError as error:
        if error.name != "pyrepseq":
            raise
        raise ValueError("Symdel search requires Pyrepseq. Install it with "
                         "python -m pip install pyrepseq==1.6") from error

    reference_ids = list(references)
    query_ids = list(queries)
    index = SymdelDB(list(references.values()), max_edits=d)
    matches = {query_id: {} for query_id in query_ids}
    for ref_pos, query_pos, distance in index.lookup(list(queries.values()), output_type="triplets"):
        matches[query_ids[query_pos]][reference_ids[ref_pos]] = distance
    return matches
