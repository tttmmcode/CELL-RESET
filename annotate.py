"""
CELL-RESET v8.0
================

Phase 3 entry point: cell-state annotation.

Responsibilities
----------------
- Initialize logging.
- Run the cell-state annotation pipeline against Phase 2's integrated
  output.
- Report fatal pipeline errors.

Mirrors preprocess.py's structure exactly (Phase 1's main.py and Phase
2's preprocess.py are locked and untouched by this file; this is a new,
separate entry point for Phase 3 rather than a modification of either).

Usage
-----
python annotate.py
"""

from __future__ import annotations

import logging
import sys
from datetime import datetime

from cellreset.annotation import run_annotation_pipeline
from cellreset.annotation.exceptions import AnnotationError
from cellreset.annotation.pipeline import DEFAULT_INPUT_PATH
from cellreset.constants import PROJECT_NAME, PROJECT_VERSION, RESULTS_DIR


logger = logging.getLogger(PROJECT_NAME)


# ============================================================================
# LOGGING CONFIGURATION
# ============================================================================

def _configure_logging() -> None:
    """
    Attach a file handler (in addition to console output) so runs leave
    a persistent record under results/logs/.

    Deliberately not run at import time -- only python annotate.py
    (the __main__ entry point below) should write log files; importing
    this module (e.g. for testing) must stay side-effect-free.
    """

    log_dir = RESULTS_DIR / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"cellreset_annotate_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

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
    Execute the CELL-RESET Phase 3 cell-state annotation pipeline.
    """

    _configure_logging()

    logger.info(
        "%s %s Phase 3 (cell-state annotation) starting...",
        PROJECT_NAME,
        PROJECT_VERSION,
    )

    logger.info("Phase 2 integrated output: %s", DEFAULT_INPUT_PATH)

    if not DEFAULT_INPUT_PATH.exists():
        logger.error(
            "Could not find Phase 2 integrated output: %s (run preprocess.py first)",
            DEFAULT_INPUT_PATH,
        )
        sys.exit(1)

    #
    # Execute pipeline.
    #

    summary = run_annotation_pipeline()

    logger.info(
        "%s Phase 3 finished: %d cells, %d clusters, %d malignant cells.",
        PROJECT_NAME,
        summary["n_cells"],
        summary["n_clusters"],
        summary["n_malignant_cells"],
    )
    logger.info("Single most important finding: %s", summary["single_most_important_finding"])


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

    except AnnotationError as error:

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
