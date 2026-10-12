import pandas as pd
import pytest

from cellreset.grn.network import run_smoke_test
from cellreset.grn.types import NetworkConfig

from .conftest import make_grn_adata


def test_run_smoke_test_produces_valid_network_structure():
    adata = make_grn_adata(n_cells=150, n_genes=30, n_tfs=8, seed=3)

    stats = run_smoke_test(adata, n_cells=100, n_tfs=8, n_targets=20, config=NetworkConfig(random_state=0))

    assert stats["success"] is True
    assert stats["n_edges_run1"] > 0
    assert set(stats["output_columns"]) >= {"TF", "target", "importance"}
    assert stats["n_cells"] == 100
    assert stats["n_tfs"] == 8


def test_run_smoke_test_is_deterministic_with_fixed_seed():
    adata = make_grn_adata(n_cells=150, n_genes=30, n_tfs=8, seed=3)

    stats = run_smoke_test(adata, n_cells=100, n_tfs=8, n_targets=20, config=NetworkConfig(random_state=0))

    # Same input, same seed, run twice inside run_smoke_test itself.
    assert stats["edge_set_identical_across_runs"] is True
    assert stats["importance_correlation_across_runs"] is not None
    assert stats["importance_correlation_across_runs"] > 0.9


def test_network_config_defaults_to_all_cores():
    # n_jobs=-1 must remain the default so every prior run in this
    # project's history (all of which omitted n_jobs) is unaffected.
    assert NetworkConfig().n_jobs == -1


def test_run_smoke_test_with_serial_n_jobs_matches_parallel_result():
    # n_jobs is a pure execution-strategy knob (process count), not a
    # statistical parameter -- same seed, same data, serial (n_jobs=1)
    # must give the same fitted importances as the default parallel run.
    adata = make_grn_adata(n_cells=150, n_genes=30, n_tfs=8, seed=3)

    stats_parallel = run_smoke_test(adata, n_cells=100, n_tfs=8, n_targets=20, config=NetworkConfig(random_state=0, n_jobs=-1))
    stats_serial = run_smoke_test(adata, n_cells=100, n_tfs=8, n_targets=20, config=NetworkConfig(random_state=0, n_jobs=1))

    edges_parallel = pd.DataFrame(stats_parallel["top_5_edges_run1"]).sort_values(["TF", "target"]).reset_index(drop=True)
    edges_serial = pd.DataFrame(stats_serial["top_5_edges_run1"]).sort_values(["TF", "target"]).reset_index(drop=True)
    pd.testing.assert_frame_equal(edges_parallel, edges_serial)
