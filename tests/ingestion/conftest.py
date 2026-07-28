"""
Shared fixtures for cellreset.ingestion tests.
"""

from __future__ import annotations

from pathlib import Path
import tarfile


def write_minimal_10x_dir(directory: Path, n_genes: int = 3, n_cells: int = 2) -> Path:
    """
    Write a minimal, valid, old-format (genes.tsv) 10x Genomics matrix
    bundle that scanpy.read_10x_mtx can actually parse.
    """

    directory.mkdir(parents=True, exist_ok=True)

    genes = [f"GENE{i}" for i in range(1, n_genes + 1)]
    barcodes = [f"AAAA{i}-1" for i in range(1, n_cells + 1)]

    (directory / "genes.tsv").write_text(
        "\n".join(f"ENSG{i:08d}\t{gene}" for i, gene in enumerate(genes, start=1)) + "\n"
    )
    (directory / "barcodes.tsv").write_text("\n".join(barcodes) + "\n")

    # One nonzero entry per cell (diagonal-ish), so the matrix isn't
    # entirely empty. MatrixMarket triplets are (gene_row, cell_col, value).
    entries = [
        (min(i + 1, n_genes), i + 1, 1)
        for i in range(n_cells)
    ]

    lines = [
        "%%MatrixMarket matrix coordinate integer general",
        f"{n_genes} {n_cells} {len(entries)}",
    ] + [f"{gene} {cell} {value}" for gene, cell, value in entries]

    (directory / "matrix.mtx").write_text("\n".join(lines) + "\n")

    return directory


def write_prefixed_10x_dir(directory: Path, prefix: str, n_genes: int = 3, n_cells: int = 2) -> Path:
    """
    Write a 10x bundle using sample-name-prefixed filenames
    (e.g. "SC53cis.matrix.mtx"), mirroring GSM4851437/GSM4851438 in the
    real GSE138267 deposit.
    """

    directory.mkdir(parents=True, exist_ok=True)

    genes = [f"GENE{i}" for i in range(1, n_genes + 1)]
    barcodes = [f"AAAA{i}-1" for i in range(1, n_cells + 1)]

    (directory / f"{prefix}.genes.tsv").write_text(
        "\n".join(f"ENSG{i:08d}\t{gene}" for i, gene in enumerate(genes, start=1)) + "\n"
    )
    (directory / f"{prefix}.barcodes.tsv").write_text("\n".join(barcodes) + "\n")

    entries = [(min(i + 1, n_genes), i + 1, 1) for i in range(n_cells)]
    lines = [
        "%%MatrixMarket matrix coordinate integer general",
        f"{n_genes} {n_cells} {len(entries)}",
    ] + [f"{gene} {cell} {value}" for gene, cell, value in entries]

    (directory / f"{prefix}.matrix.mtx").write_text("\n".join(lines) + "\n")

    return directory


def write_dense_10x_dir(directory: Path, n_genes: int = 3, n_cells: int = 2) -> Path:
    """
    Write a 10x-style bundle whose "matrix" file is a dense tab-delimited
    gene x cell table with NO MatrixMarket banner, using the ".txt"
    naming convention -- mirroring GSM4104163-166 in the real GSE138267
    deposit.
    """

    directory.mkdir(parents=True, exist_ok=True)

    genes = [f"GENE{i}" for i in range(1, n_genes + 1)]
    barcodes = [f"AAAA{i}-1" for i in range(1, n_cells + 1)]

    (directory / "genes.txt").write_text(
        "\n".join(f"ENSG{i:08d}\t{gene}" for i, gene in enumerate(genes, start=1)) + "\n"
    )
    (directory / "barcodes.txt").write_text("\n".join(barcodes) + "\n")

    rows = []
    for gene_idx in range(n_genes):
        row = ["0"] * n_cells
        row[gene_idx % n_cells] = "1"
        rows.append("\t".join(row))

    (directory / "matrix.txt").write_text("\n".join(rows) + "\n")

    return directory


def make_10x_archive(archive_path: Path, source_dir: Path) -> Path:
    """
    Tar+gzip a 10x directory's contents (flat, no wrapper folder), as
    the real GSE138267 archives are shipped.
    """

    archive_path.parent.mkdir(parents=True, exist_ok=True)

    with tarfile.open(archive_path, "w:gz") as tar:
        for file in source_dir.iterdir():
            tar.add(file, arcname=file.name)

    return archive_path
