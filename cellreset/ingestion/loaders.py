"""
CELL-RESET v8.0
================

Dataset loading engine.

Purpose
-------
Load discovered datasets (see discover.py) into memory as standardized
in-memory objects:

- DatasetCategory.SINGLE_CELL      -> anndata.AnnData
- DatasetCategory.REFERENCE_TABLE  -> pandas.DataFrame

Supported single-cell formats:
- 10x Genomics directories (matrix.mtx + barcodes.tsv + features/genes.tsv)
- 10x Genomics .tar.gz / .tgz archives (extracted into data/interim/)
- 10x Genomics filtered_feature_bc_matrix.h5
- Standardized .h5ad (passthrough)
- Cell x gene expression CSV/TSV

This module does NOT validate, transform, or save data -- see validate.py
and save.py. Unsupported/corrupt input raises LoaderError; the pipeline
orchestrator is responsible for catching that per-dataset so one bad
dataset doesn't abort the whole run.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, List, Optional, Union
import gzip
import logging
import tarfile

import numpy as np
import pandas as pd
from scipy import sparse

import anndata
import scanpy as sc

if TYPE_CHECKING:
    from anndata import AnnData

from .types import DatasetInfo, FileType, DatasetCategory
from .detect import classify_10x_member
from .exceptions import LoaderError

logger = logging.getLogger(__name__)


CSV_CHUNK_ROWS = 2000


# ============================================================================
# Archive extraction (path-traversal safe)
# ============================================================================

def _safe_extract(archive: tarfile.TarFile, destination: Path) -> None:
    """
    Extract a tar archive, rejecting any member whose resolved path would
    land outside `destination` (a "tar slip" / path-traversal guard).
    """

    destination = destination.resolve()

    for member in archive.getmembers():

        member_path = (destination / member.name).resolve()

        if not member_path.is_relative_to(destination):
            raise LoaderError(
                f"Refusing to extract unsafe archive member: {member.name}"
            )

    archive.extractall(destination)


def _find_10x_root(directory: Path) -> Path:
    """
    Locate the directory that actually holds the matrix file -- some
    archives nest the 10x bundle a level or two below the extraction root.
    """

    for candidate in (directory, *sorted(p for p in directory.rglob("*") if p.is_dir())):

        names = [f.name for f in candidate.iterdir() if f.is_file()]

        if any(classify_10x_member(name) == "matrix" for name in names):
            return candidate

    return directory


def _normalize_10x_filenames(directory: Path) -> None:
    """
    Rename matrix/barcodes/features files to their canonical 10x names
    (matrix.mtx[.gz], barcodes.tsv[.gz], genes.tsv[.gz]/features.tsv[.gz])
    so scanpy.read_10x_mtx can read directories that used nonstandard
    naming -- a sample-name prefix ("SC53cis.matrix.mtx") or a ".txt"
    extension ("matrix.txt") instead of the canonical names, both of
    which show up in this project's real GEO deposits.
    """

    canonical_stem = {
        "matrix": "matrix.mtx",
        "barcodes": "barcodes.tsv",
        "features": "features.tsv" if _prefers_features_name(directory) else "genes.tsv",
    }

    for file in list(directory.iterdir()):

        if not file.is_file():
            continue

        role = classify_10x_member(file.name)

        if role is None:
            continue

        is_gz = file.name.lower().endswith(".gz")
        target_name = canonical_stem[role] + (".gz" if is_gz else "")
        target = directory / target_name

        if file.name == target_name or target.exists():
            continue

        logger.info("Normalizing 10x filename: %s -> %s", file.name, target_name)
        file.rename(target)


def _prefers_features_name(directory: Path) -> bool:
    """
    Preserve the genes.tsv-vs-features.tsv distinction (2-column old
    format vs 3-column new format) based on which keyword the original
    filename used, rather than collapsing everything to one name.
    """

    for file in directory.iterdir():
        if file.is_file() and classify_10x_member(file.name) == "features":
            return "feature" in file.name.lower()

    return False


def extract_10x_archive(
    archive_path: Path,
    interim_dir: Path,
    dataset_name: str,
) -> Path:
    """
    Extract a 10x .tar.gz/.tgz archive into data/interim/<dataset_name>/.

    Idempotent: if a matrix file already exists at the target, extraction
    is skipped and the existing directory is reused.
    """

    target = interim_dir / dataset_name

    if target.exists() and any(target.rglob("matrix.mtx*")):
        logger.info("Archive already extracted: %s", target)
        return _find_10x_root(target)

    target.mkdir(parents=True, exist_ok=True)

    logger.info("Extracting archive %s -> %s", archive_path, target)

    try:
        with tarfile.open(archive_path, mode="r:gz") as archive:
            _safe_extract(archive, target)

    except (tarfile.TarError, OSError) as exc:
        raise LoaderError(f"Failed to extract archive: {archive_path}") from exc

    return _find_10x_root(target)


# ============================================================================
# Single-cell loaders
# ============================================================================

def _open_text(path: Path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _is_matrix_market_file(path: Path) -> bool:
    try:
        with _open_text(path) as f:
            first_line = f.readline()
    except OSError:
        return False

    return first_line.startswith("%%MatrixMarket")


def _load_dense_10x_directory(path: Path, matrix_path: Path) -> "AnnData":
    """
    Load a 10x-style directory whose "matrix" file is a dense
    tab-delimited gene x cell table rather than sparse MatrixMarket --
    a real format variation seen in some GEO deposits (e.g. a subset of
    GSE138267's samples ship matrix.txt instead of matrix.mtx).
    """

    genes_path = path / "features.tsv" if (path / "features.tsv").exists() else path / "genes.tsv"
    barcodes_path = path / "barcodes.tsv"

    genes = pd.read_csv(genes_path, sep="\t", header=None)
    gene_names = (genes.iloc[:, 1] if genes.shape[1] > 1 else genes.iloc[:, 0]).astype(str)

    barcodes = pd.read_csv(barcodes_path, sep="\t", header=None)[0].astype(str)

    chunks: List[sparse.csr_matrix] = []

    for chunk in pd.read_csv(matrix_path, sep="\t", header=None, chunksize=CSV_CHUNK_ROWS):
        chunks.append(sparse.csr_matrix(chunk.to_numpy(dtype=np.float32)))

    if not chunks:
        raise LoaderError(f"Dense matrix is empty: {matrix_path}")

    # rows=genes, cols=cells on disk -- transpose to the AnnData
    # convention of rows=cells, cols=genes.
    gene_by_cell = sparse.vstack(chunks, format="csr")

    if gene_by_cell.shape != (len(gene_names), len(barcodes)):
        raise LoaderError(
            f"Dense matrix shape {gene_by_cell.shape} does not match "
            f"{len(gene_names)} genes x {len(barcodes)} barcodes: {matrix_path}"
        )

    adata = anndata.AnnData(X=gene_by_cell.T.tocsr())
    adata.obs_names = barcodes.tolist()
    adata.var_names = gene_names.tolist()
    adata.var_names_make_unique()

    return adata


def load_10x_directory(path: Path) -> "AnnData":
    """
    Load an unpacked 10x Genomics directory.

    Normally a thin wrapper over scanpy's sparse MatrixMarket reader, but
    falls back to a dense tab-delimited reader when the "matrix" file
    doesn't actually contain a MatrixMarket banner (see
    _load_dense_10x_directory).
    """

    logger.info("Loading 10x directory: %s", path)

    _normalize_10x_filenames(path)

    matrix_path = next(
        (path / name for name in ("matrix.mtx", "matrix.mtx.gz") if (path / name).exists()),
        None,
    )

    if matrix_path is not None and not _is_matrix_market_file(matrix_path):
        logger.info("Matrix file has no MatrixMarket banner -- loading as dense: %s", matrix_path)
        try:
            return _load_dense_10x_directory(path, matrix_path)
        except Exception as exc:
            raise LoaderError(f"Failed to load dense 10x directory: {path}") from exc

    try:
        adata = sc.read_10x_mtx(path, var_names="gene_symbols", cache=False)

    except Exception as exc:
        raise LoaderError(f"Failed to load 10x directory: {path}") from exc

    adata.var_names_make_unique()

    return adata


def load_10x_archive(path: Path, dataset_name: str, interim_dir: Path) -> "AnnData":
    """
    Extract then load a 10x .tar.gz/.tgz archive.
    """

    logger.info("Loading 10x archive: %s", path)

    extracted_root = extract_10x_archive(path, interim_dir, dataset_name)

    return load_10x_directory(extracted_root)


def load_10x_h5(path: Path) -> "AnnData":
    """
    Load a 10x Genomics filtered_feature_bc_matrix.h5 file.
    """

    logger.info("Loading 10x H5: %s", path)

    try:
        adata = sc.read_10x_h5(path)

    except Exception as exc:
        raise LoaderError(f"Failed to load 10x H5: {path}") from exc

    adata.var_names_make_unique()

    return adata


def load_h5ad(path: Path) -> "AnnData":
    """
    Load an already-standardized .h5ad file.
    """

    logger.info("Loading H5AD: %s", path)

    try:
        return anndata.read_h5ad(path)

    except Exception as exc:
        raise LoaderError(f"Failed to load H5AD: {path}") from exc


def _first_row_is_ragged(path: Path, separator: str, sample_lines: int = 20) -> bool:
    """
    Check whether a CSV's first line has a different field count than the
    lines that follow it -- the corruption pattern seen in at least one
    raw GEO CSV in this project, where the first row is truncated.
    """

    import csv as csv_module

    with path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv_module.reader(f, delimiter=separator)

        try:
            first_len = len(next(reader))
        except StopIteration:
            return False

        for _ in range(sample_lines):
            try:
                row = next(reader)
            except StopIteration:
                return False

            if len(row) != first_len:
                return True

    return False


def _parse_numeric_row(values: List[str]) -> np.ndarray:
    """
    Parse a row of string values to float32, tolerating occasional
    non-numeric entries (coerced to 0.0, matching the
    pd.to_numeric(errors="coerce").fillna(0.0) convention used
    elsewhere in this module) without paying pandas' per-element
    overhead on the common all-numeric case.
    """

    try:
        return np.array(values, dtype=np.float32)
    except ValueError:
        return np.array(
            [_coerce_float(v) for v in values],
            dtype=np.float32,
        )


def _coerce_float(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


def _load_genes_by_cells_csv_dropping_first_row(
    path: Path,
    separator: str,
    chunk_rows: int,
) -> "AnnData":
    """
    Load a headerless gene x cell CSV, dropping a malformed/truncated
    first row.

    Uses Python's csv module + numpy directly rather than
    pandas.read_csv(header=None, ...): on this project's real data
    (a 58,069-column file), pandas' C tokenizer proved unreliable under
    realistic memory conditions -- an intermittent "out of memory"
    tokenizer error reproduced both in isolated testing and during a
    real end-to-end pipeline run with no competing processes, even
    though the same file loads fine via pandas once a real header row
    is present (see load_reference_table's CCLE/CRISPR loads, ~19-20k
    columns each). This is scoped narrowly to the headerless recovery
    path rather than changing the normal (real-header) CSV route.

    No cell-barcode identifiers exist in this format (row labels are
    gene identifiers; there is no column-name row at all), so cells are
    given positional names ("cell_0", "cell_1", ...). The drop is
    recorded in adata.uns["cellreset_dropped_rows"] for traceability.
    """

    import csv as csv_module

    gene_names: List[str] = []
    row_buffer: List[np.ndarray] = []
    chunks: List[sparse.csr_matrix] = []

    try:
        with path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
            reader = csv_module.reader(handle, delimiter=separator)
            next(reader)  # drop the malformed first row

            for row in reader:
                gene_names.append(row[0])
                row_buffer.append(_parse_numeric_row(row[1:]))

                if len(row_buffer) >= chunk_rows:
                    chunks.append(sparse.csr_matrix(np.vstack(row_buffer)))
                    row_buffer = []

            if row_buffer:
                chunks.append(sparse.csr_matrix(np.vstack(row_buffer)))

    except Exception as exc:
        raise LoaderError(f"Failed to load CSV matrix (post row-drop): {path}") from exc

    if not chunks:
        raise LoaderError(f"No usable rows remained after dropping the malformed first row: {path}")

    gene_by_cell = sparse.vstack(chunks, format="csr")
    n_genes, n_cells = gene_by_cell.shape

    adata = anndata.AnnData(X=gene_by_cell.T.tocsr())
    adata.obs_names = [f"cell_{i}" for i in range(n_cells)]
    adata.var_names = gene_names
    adata.var_names_make_unique()

    adata.uns["cellreset_dropped_rows"] = {
        "rows_dropped": 1,
        "reason": (
            "First row had a different column count than the rest of the "
            "file (truncated/corrupted in the raw download) and was dropped."
        ),
    }

    logger.warning(
        "Dropped 1 malformed row from %s; loaded as genes x cells "
        "(%d genes x %d cells). No cell-barcode identifiers were present "
        "in this file, so cell names are positional.",
        path, n_genes, n_cells,
    )

    return adata


def load_csv_matrix(path: Path, chunk_rows: int = CSV_CHUNK_ROWS) -> "AnnData":
    """
    Load a cell x gene expression CSV/TSV into a sparse AnnData object.

    Reads in row chunks and sparsifies each chunk immediately, so peak
    memory stays bounded regardless of file size (some raw CSVs in this
    project are well over a gigabyte as dense text but are >95% zeros).

    If the first row's column count doesn't match the rest of the file
    (a real corruption pattern seen in this project's raw data -- the
    first row truncated mid-write), falls back to treating the file as
    a headerless genes x cells matrix with that row dropped, rather than
    failing the whole dataset.
    """

    logger.info("Loading CSV matrix (chunked, sparse): %s", path)

    separator = "\t" if path.suffix.lower() == ".tsv" else ","

    if _first_row_is_ragged(path, separator):
        logger.warning(
            "First row of %s has a different column count than the rows "
            "that follow -- treating it as a truncated/corrupted row.",
            path,
        )
        return _load_genes_by_cells_csv_dropping_first_row(path, separator, chunk_rows)

    chunks: List[sparse.csr_matrix] = []
    obs_names: List[str] = []
    var_names: Optional[pd.Index] = None

    try:
        for chunk in pd.read_csv(
            path,
            sep=separator,
            index_col=0,
            chunksize=chunk_rows,
            low_memory=False,
        ):
            chunk = chunk.apply(pd.to_numeric, errors="coerce").fillna(0.0)

            if var_names is None:
                var_names = chunk.columns

            obs_names.extend(chunk.index.astype(str).tolist())
            chunks.append(sparse.csr_matrix(chunk.to_numpy(dtype=np.float32)))

    except Exception as exc:
        raise LoaderError(f"Failed to load CSV matrix: {path}") from exc

    if not chunks or var_names is None:
        raise LoaderError(f"CSV matrix is empty: {path}")

    matrix = sparse.vstack(chunks, format="csr")

    adata = anndata.AnnData(X=matrix)
    adata.obs_names = obs_names
    adata.var_names = var_names.astype(str)
    adata.var_names_make_unique()

    return adata


# ============================================================================
# Reference table loader
# ============================================================================

def load_reference_table(path: Path) -> pd.DataFrame:
    """
    Load a bulk reference table (e.g. DepMap CCLE/CRISPR data) as a plain
    DataFrame. No AnnData conversion -- these aren't per-cell matrices,
    and they're consumed later by the functional-validation stage.
    """

    logger.info("Loading reference table: %s", path)

    separator = "\t" if path.suffix.lower() == ".tsv" else ","

    try:
        df = pd.read_csv(path, sep=separator, index_col=0, low_memory=False)

    except Exception as exc:
        raise LoaderError(f"Failed to load reference table: {path}") from exc

    if df.shape[0] == 0 or df.shape[1] == 0:
        raise LoaderError(f"Reference table is empty: {path}")

    return df


# ============================================================================
# Dispatcher
# ============================================================================

def load_dataset(
    dataset: DatasetInfo,
    interim_dir: Path,
) -> Union["AnnData", pd.DataFrame]:
    """
    Load a discovered dataset into memory.

    Dispatches on `dataset.category` first (set by the pipeline
    orchestrator via cellreset.config before this is called), then on
    `dataset.file_type`.
    """

    path = dataset.path

    if dataset.category == DatasetCategory.REFERENCE_TABLE:
        return load_reference_table(path)

    if dataset.file_type == FileType.TENX:
        return load_10x_directory(path)

    if dataset.file_type == FileType.TENX_ARCHIVE:
        return load_10x_archive(path, dataset.name, interim_dir)

    if dataset.file_type == FileType.H5:
        return load_10x_h5(path)

    if dataset.file_type == FileType.H5AD:
        return load_h5ad(path)

    if dataset.file_type in (FileType.CSV, FileType.TSV):
        return load_csv_matrix(path)

    raise LoaderError(f"Unsupported file type {dataset.file_type} for {path}")


__all__ = [
    "extract_10x_archive",
    "load_10x_directory",
    "load_10x_archive",
    "load_10x_h5",
    "load_h5ad",
    "load_csv_matrix",
    "load_reference_table",
    "load_dataset",
]
