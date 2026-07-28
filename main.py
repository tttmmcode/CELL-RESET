"""
CELL-RESET v8.0
================

Main entry point for the CELL-RESET project.

Responsibilities
----------------
- Initialize logging.
- Run the ingestion pipeline.
- Report fatal pipeline errors.

This is the ONLY file that should be run manually.

Usage
-----
python main.py
"""

from __future__ import annotations

import logging
import sys
from datetime import datetime
from pathlib import Path

from cellreset.constants import (
    PROJECT_NAME,
    PROJECT_VERSION,
    RAW_DIR,
    RESULTS_DIR,
)

from cellreset.ingestion import run_pipeline
from cellreset.ingestion.exceptions import (
    CellResetError,
)


logger = logging.getLogger(PROJECT_NAME)


# ============================================================================
# LOGGING CONFIGURATION
# ============================================================================

def _configure_logging() -> None:
    """
    Attach a file handler (in addition to console output) so runs leave
    a persistent record under results/logs/.

    Deliberately not run at import time -- only python main.py (the
    __main__ entry point below) should write log files; importing this
    module (e.g. for testing) must stay side-effect-free.
    """

    log_dir = RESULTS_DIR / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"cellreset_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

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
    Execute the CELL-RESET pipeline.
    """

    _configure_logging()

    logger.info(
        "%s %s starting...",
        PROJECT_NAME,
        PROJECT_VERSION,
    )

    logger.info(
        "Raw data directory: %s",
        RAW_DIR,
    )

    #
    # Verify that the data directory exists.
    #

    if not RAW_DIR.exists():

        logger.error(
            "Could not find directory: %s",
            RAW_DIR,
        )

        sys.exit(1)

    #
    # Execute pipeline.
    #

    run_pipeline(RAW_DIR)

    logger.info(
        "%s finished successfully.",
        PROJECT_NAME,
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