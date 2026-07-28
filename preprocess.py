"""
CELL-RESET v8.0
================

Phase 2 entry point: preprocessing.

Responsibilities
----------------
- Initialize logging.
- Run the preprocessing pipeline against Phase 1's outputs.
- Report fatal pipeline errors.

Mirrors main.py's structure exactly (Phase 1's entry point is locked and
untouched by this file; this is a new, separate entry point for Phase 2
rather than a modification of main.py).

Usage
-----
python preprocess.py
"""

from __future__ import annotations

import logging
import sys
from datetime import datetime

from cellreset.constants import (
    PROCESSED_DIR,
    PROJECT_NAME,
    PROJECT_VERSION,
    RESULTS_DIR,
    SINGLE_CELL_SUBDIR,
)

from cellreset.preprocessing import run_preprocessing_pipeline
from cellreset.preprocessing.exceptions import CellResetError


logger = logging.getLogger(PROJECT_NAME)


# ============================================================================
# LOGGING CONFIGURATION
# ============================================================================

def _configure_logging() -> None:
    """
    Attach a file handler (in addition to console output) so runs leave
    a persistent record under results/logs/.

    Deliberately not run at import time -- only python preprocess.py
    (the __main__ entry point below) should write log files; importing
    this module (e.g. for testing) must stay side-effect-free.
    """

    log_dir = RESULTS_DIR / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"cellreset_preprocess_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logging.basicConfig(
        level=logging.INFO,
        format="[%(levelname)s] %(message)s",
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(),
        ],
        force=True,
    )


# ============================================================================
# MAIN FUNCTION
# ============================================================================

def main() -> None:
    """
    Execute the CELL-RESET Phase 2 preprocessing pipeline.
    """

    _configure_logging()

    logger.info(
        "%s %s Phase 2 (preprocessing) starting...",
        PROJECT_NAME,
        PROJECT_VERSION,
    )

    input_dir = PROCESSED_DIR / SINGLE_CELL_SUBDIR

    logger.info("Phase 1 single-cell outputs: %s", input_dir)

    #
    # Verify that Phase 1 has actually produced output to preprocess.
    #

    if not input_dir.exists():

        logger.error(
            "Could not find Phase 1 output directory: %s (run main.py first)",
            input_dir,
        )

        sys.exit(1)

    #
    # Execute pipeline.
    #

    summary = run_preprocessing_pipeline(input_dir)

    logger.info(
        "%s Phase 2 finished: %d/%d datasets successful.",
        PROJECT_NAME,
        summary["successful"],
        summary["total"],
    )


# ============================================================================
# ENTRY POINT
# ============================================================================

if __name__ == "__main__":

    try:

        main()

    except KeyboardInterrupt:

        logger.error(
            "\nPipeline interrupted by user."
        )

        sys.exit(1)

    except CellResetError as error:

        logger.error(
            "Pipeline failed: %s",
            error,
        )

        sys.exit(1)

    except Exception as error:

        logger.exception(
            "Unexpected fatal error: %s",
            error,
        )

        sys.exit(1)
