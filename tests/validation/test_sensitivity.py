from cellreset.validation.sensitivity import run_threshold_sensitivity, sweep_malignant_threshold, sweep_resistance_percentile
from cellreset.validation.types import SensitivityConfig

from .conftest import annotated_fixture  # noqa: F401


def test_sweep_malignant_threshold_is_monotonic_non_increasing(annotated_fixture):
    result = sweep_malignant_threshold(annotated_fixture["adata"], SensitivityConfig())
    counts = [r["n_malignant"] for r in result["sweep"]]  # sweep is ordered by increasing threshold
    assert all(counts[i] >= counts[i + 1] for i in range(len(counts) - 1))
    # Baseline (perturbation_fraction == 0.0) must match Phase 3's actual is_malignant count.
    baseline_row = next(r for r in result["sweep"] if r["perturbation_fraction"] == 0.0)
    assert baseline_row["agreement_with_baseline"] == 1.0


def test_sweep_resistance_percentile_is_monotonic_non_increasing(annotated_fixture):
    result = sweep_resistance_percentile(annotated_fixture["adata"], SensitivityConfig())
    n_resistant = [r["n_resistant_like"] for r in result["sweep"]]
    assert all(n_resistant[i] >= n_resistant[i + 1] for i in range(len(n_resistant) - 1))


def test_run_threshold_sensitivity_returns_all_three_sweeps(annotated_fixture):
    result = run_threshold_sensitivity(annotated_fixture["adata"], SensitivityConfig())
    assert set(result.keys()) >= {"malignant_threshold", "resistance_percentile", "hybrid_margin"}
    assert result["malignant_count_range"][0] <= result["malignant_count_range"][1]
