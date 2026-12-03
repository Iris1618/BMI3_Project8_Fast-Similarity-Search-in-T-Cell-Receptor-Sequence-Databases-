"""Forward the earlier entry point to the data-preparation package."""

from TCR_Search.data_preparation.prepare_synthetic import (
    MOTIF, edit_sequence, main, make_pool, make_probes, prepare,
    save_references, write_queries,
)


if __name__ == "__main__":
    main()
