from cellreset.config import load_config, load_dataset_registry, infer_dataset_category
from cellreset.ingestion.types import DatasetCategory


def test_load_config_missing_file_returns_defaults(tmp_path):
    config = load_config(path=tmp_path / "missing.yaml")

    assert "paths" in config
    assert "raw_dir" in config["paths"]
    assert "logging" in config
    assert "ingestion" in config


def test_load_config_merges_overrides_over_defaults(tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text("paths:\n  raw_dir: custom/raw\n")

    config = load_config(path=config_path)

    assert config["paths"]["raw_dir"] == "custom/raw"
    # Untouched keys within the overridden section still fall back to defaults.
    assert "processed_dir" in config["paths"]


def test_load_config_empty_file_returns_defaults(tmp_path):
    config_path = tmp_path / "config.yaml"
    config_path.write_text("")

    config = load_config(path=config_path)

    assert "paths" in config


def test_load_dataset_registry_missing_file(tmp_path):
    assert load_dataset_registry(path=tmp_path / "missing.yaml") == []


def test_load_dataset_registry_reads_datasets(tmp_path):
    registry_path = tmp_path / "datasets.yaml"
    registry_path.write_text(
        "datasets:\n"
        "  - name: MyDataset\n"
        "    category: reference_table\n"
    )

    registry = load_dataset_registry(path=registry_path)

    assert len(registry) == 1
    assert registry[0]["name"] == "MyDataset"


def test_infer_dataset_category_from_registry():
    registry = [{"name": "MyRef", "category": "reference_table"}]

    assert infer_dataset_category("MyRef_table", registry) == DatasetCategory.REFERENCE_TABLE


def test_infer_dataset_category_filename_heuristic():
    assert infer_dataset_category("CRISPRGeneEffect", registry=[]) == DatasetCategory.REFERENCE_TABLE
    assert infer_dataset_category("sample_info", registry=[]) == DatasetCategory.REFERENCE_TABLE
    assert infer_dataset_category("GSE138267_sample", registry=[]) == DatasetCategory.SINGLE_CELL
