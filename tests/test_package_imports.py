"""
Smoke tests guarding against the exact class of bug that previously made
this package impossible to import or run: misnamed __init__ files,
broken relative imports, and function names that didn't match what
callers expected.
"""

import importlib
import subprocess
import sys


def test_import_cellreset():
    import cellreset

    assert cellreset.PROJECT_NAME == "CELL-RESET"
    assert cellreset.__version__


def test_import_ingestion_package_public_api():
    import cellreset.ingestion as ingestion

    assert hasattr(ingestion, "run_pipeline")
    assert callable(ingestion.run_pipeline)
    assert hasattr(ingestion, "DatasetInfo")
    assert hasattr(ingestion, "FileType")
    assert hasattr(ingestion, "DatasetCategory")


def test_import_pipeline_entry_point_directly():
    from cellreset.ingestion.pipeline import run_pipeline

    assert callable(run_pipeline)


def test_import_all_ingestion_submodules():
    modules = [
        "cellreset.ingestion.types",
        "cellreset.ingestion.exceptions",
        "cellreset.ingestion.detect",
        "cellreset.ingestion.discover",
        "cellreset.ingestion.loaders",
        "cellreset.ingestion.validate",
        "cellreset.ingestion.metadata",
        "cellreset.ingestion.save",
        "cellreset.ingestion.pipeline",
    ]

    for name in modules:
        importlib.import_module(name)


def test_import_config():
    from cellreset.config import load_config, load_dataset_registry, infer_dataset_category

    assert callable(load_config)
    assert callable(load_dataset_registry)
    assert callable(infer_dataset_category)


def test_import_ctp_placeholder_package():
    import cellreset.ctp  # noqa: F401 -- placeholder until the CTP phase


def test_main_module_imports_without_error():
    import main  # noqa: F401 -- exercises main.py's own import chain


def test_main_module_import_has_no_side_effects(tmp_path, monkeypatch):
    """
    Regression test: main.py's logging setup used to run at import time,
    writing a log file to results/logs/ as a side effect of merely
    importing the module (as this test suite does). It must now only
    happen when main() is actually called.
    """

    import importlib
    import main

    importlib.reload(main)

    monkeypatch.setattr(main, "RESULTS_DIR", tmp_path)
    log_dir = tmp_path / "logs"

    assert not log_dir.exists()

    main._configure_logging()

    assert log_dir.exists()
    assert list(log_dir.glob("cellreset_*.log"))


def test_cellreset_config_importable_standalone_in_fresh_process():
    """
    Regression test for a real circular import: cellreset.config used to
    import cellreset.ingestion.types at module level, but
    cellreset.ingestion's package __init__ imports .pipeline, which
    imports cellreset.config for load_config/load_dataset_registry.

    Importing `cellreset.ingestion` (directly or via any other test in
    this suite) BEFORE `cellreset.config` masks the cycle by pre-populating
    sys.modules -- so this must run in a fresh subprocess where
    cellreset.config is the very first cellreset import, to actually
    exercise the failing order.
    """

    result = subprocess.run(
        [sys.executable, "-c", "import cellreset.config"],
        capture_output=True,
        text=True,
        timeout=60,
    )

    assert result.returncode == 0, result.stderr
