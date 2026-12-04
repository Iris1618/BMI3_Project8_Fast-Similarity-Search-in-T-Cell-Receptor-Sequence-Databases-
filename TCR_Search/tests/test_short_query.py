"""Check fallback when the query is shorter than one seed."""

import sys
import unittest
from pathlib import Path

# Allow this test to run directly from the repository or from TCR_Search/.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from main import indexed_matches
from tcr_search.inverted_index import InvertedIndex


class ShortQueryTest(unittest.TestCase):
    def test_query_shorter_than_seed(self):
        references = {"R1": "AA", "R2": "AC", "R3": "CC"}
        index = InvertedIndex(references, k=3)

        candidates = index.generate_candidates("AA", d=1)
        self.assertEqual(candidates.mode, "fallback")
        # AA is exact, AC needs one edit, and CC needs two.
        self.assertEqual(indexed_matches(index, "AA", d=1), {"R1": 0, "R2": 1})


if __name__ == "__main__":
    unittest.main()
