"""Reproduce the main scRNA-seq coursework figures from public GEO GSE103967.

This reproduces the heatmap, PCA and UMAP sections using the documented
21 GEO sample tables and the original public cell-group annotation file.
The optional bulk RNA-seq bonus requires missing inputs and is not run.
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import platform
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import anndata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

SAMPLES = (
    ("7017", "1395"), ("7018", "1396"), ("7019", "1398"),
    ("7020", "1458"), ("7021", "1459"), ("7022", "1539"),
    ("7023", "1540"), ("7024", "1541"), ("7025", "1542"),
    ("7026", "1544"), ("7027", "1545"), ("7028", "1546"),
    ("7029", "1646"), ("7030", "1647"), ("7031", "1648"),
    ("7032", "1649"), ("7033", "1751"), ("7034", "1753"),
    ("7035", "1792"), ("7036", "1793"), ("7037", "1795"),
)
METADATA_URL = (
    "https://drive.google.com/uc?export=download"
    "&id=1OaqaGULwMUlQ7SkdADOFMW5NrQbGtA3G"
)
MARKERS = (
    "Ctsl", "Psmb11", "Prss16", "Ascl1", "Sox4", "Ccl21a",
    "Apoe", "Ly6a", "Ccl21c", "Aire", "Hdc", "Ubd",
    "Cd52", "Ccl20", "Serpinb6a", "Ly6d", "Pigr", "Car8",
    "Lcn2", "Trpm5", "Avil", "Gnb3", "Lrmp",
)
SEED = 42


def download(url: str, attempts: int = 3) -> bytes:
    request = Request(url, headers={"User-Agent": "Mozilla/5.0 (GEO reproducibility analysis)"})
    for attempt in range(attempts):
        try:
            with urlopen(request, timeout=120) as response:
                return response.read()
        except (HTTPError, URLError, TimeoutError) as exc:
            if attempt + 1 == attempts:
                raise RuntimeError(f"Unable to download required source {url}") from exc
            time.sleep(3 * (attempt + 1))
    raise AssertionError("Unreachable retry loop")


def load_annotations() -> pd.DataFrame:
    raw = download(METADATA_URL)
    if raw.lstrip().lower().startswith((b"<!doctype html", b"<html")):
        raise RuntimeError("Annotation URL returned a web page, not TSV data")
    ann = pd.read_csv(io.BytesIO(raw), sep="\t", index_col=0)
    if not {"clust", "group"}.issubset(ann.columns):
        raise ValueError(f"Unexpected annotation columns: {ann.columns.tolist()}")
    if not ann.index.is_unique or ann["group"].isna().any():
        raise ValueError("Cell annotations contain duplicate IDs or missing groups")
    ann.index = ann.index.astype(str)
    print(f"Annotation rows: {len(ann)}", flush=True)
    return ann


def load_counts(annotations: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Load one count table at a time and retain only annotated cells."""
    frames = []
    source_urls = []
    selected = set(annotations.index)
    for gsm, batch in SAMPLES:
        accession = f"GSM278{gsm}"
        url = (
            f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2787nnn/"
            f"{accession}/suppl/{accession}_AB{batch}.txt.gz"
        )
        raw = gzip.decompress(download(url))
        # GEO files have a header of well IDs; the leading column in data rows
        # contains gene identifiers. pandas correctly infers it as the index.
        header = raw.split(b"\n", 1)[0].decode("utf-8-sig").rstrip("\r").split("\t")
        # GEO well identifiers have no leading gene-name column in the header;
        # the data rows include it. Supply the missing index header explicitly.
        names = ["gene"] + header
        counts = pd.read_csv(
            io.BytesIO(raw), sep="\t", skiprows=1, header=None,
            names=names, index_col="gene",
            dtype={well: np.int32 for well in header},
        )
        if not counts.index.is_unique or not counts.columns.is_unique:
            raise ValueError(f"Duplicate genes or cell IDs in {accession}")
        keep = sorted(selected.intersection(map(str, counts.columns)))
        if keep:
            frames.append(counts.loc[:, keep].copy())
        source_urls.append(url)
        print(
            f"{accession}: {len(counts.index)} genes, {len(counts.columns)} cells, "
            f"annotated overlap={len(keep)}", flush=True
        )
    if not frames:
        raise ValueError("No overlap between the annotation cell IDs and GEO counts")
    matrix = pd.concat(frames, axis=1)
    if not matrix.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("Repeated gene or cell IDs after joining batches")
    if len(matrix.columns) < 1000:
        raise ValueError(
            f"Unexpectedly low annotation overlap: {len(matrix.columns)} cells"
        )
    if set(matrix.columns) - set(annotations.index):
        raise AssertionError("Unannotated cells included in matrix")
    matrix = matrix.sort_index(axis=1)
    print(f"Joined matrix: {matrix.shape[0]} genes x {matrix.shape[1]} cells; "
          f"annotation-only IDs={len(annotations)-matrix.shape[1]}", flush=True)
    return matrix, source_urls


def cpm_normalize(matrix: pd.DataFrame) -> np.ndarray:
    """CPM normalization across each cell (not transcript-length-adjusted TPM)."""
    values = matrix.to_numpy(dtype=np.float32, copy=True)
    totals = values.sum(axis=0, dtype=np.float64)
    nonzero = totals > 0
    values[:, nonzero] *= (1e6 / totals[nonzero]).astype(np.float32)
    values[:, ~nonzero] = 0.0
    return values


def make_figures(
    counts: pd.DataFrame,
    annotations: pd.DataFrame,
    output_dir: Path,
) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    selected = annotations.loc[counts.columns, "group"].astype(str)
    normalized = cpm_normalize(counts)
    marker_indices = [counts.index.get_loc(g) for g in MARKERS if g in counts.index]
    found_markers = [g for g in MARKERS if g in counts.index]
    missing_markers = [g for g in MARKERS if g not in counts.index]
    if len(found_markers) < 10:
        raise ValueError(f"Too few marker genes found: {len(found_markers)}")
    order = np.argsort(selected.to_numpy(), kind="stable")

    fig, ax = plt.subplots(figsize=(18, 5))
    sns.heatmap(
        np.log1p(normalized[marker_indices, :][:, order]), ax=ax,
        yticklabels=found_markers, xticklabels=False, cmap="Reds",
        cbar_kws={"label": "log(1 + CPM)"},
    )
    ax.set_xlabel("Cells ordered by original group annotations")
    ax.set_title("GSE103967: selected thymic epithelial-cell markers")
    fig.tight_layout()
    fig.savefig(output_dir / "reproduced_heatmap.png", dpi=140)
    plt.close(fig)

    # Match the original coursework: log1p after CPM, PCA(50), neighbors(10,40),
    # then UMAP. Use a fixed random seed to make the reanalysis reproducible.
    adata = anndata.AnnData(
        X=np.log1p(normalized.T.copy()).astype(np.float32)
    )
    adata.var_names = pd.Index(counts.index.astype(str))
    adata.obs_names = pd.Index(counts.columns.astype(str))
    adata.obs["cell_type"] = pd.Categorical(selected.loc[adata.obs_names])
    sc.pp.pca(adata, n_comps=50, random_state=SEED)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=40, random_state=SEED)
    sc.tl.umap(adata, random_state=SEED)

    palette = dict(zip(
        sorted(adata.obs["cell_type"].cat.categories),
        sns.color_palette("tab10", n_colors=adata.obs["cell_type"].nunique()),
    ))
    for key, filename, title, axes in (
        ("X_pca", "reproduced_pca.png", "PCA of selected thymic epithelial cells",
         ("PC1", "PC2")),
        ("X_umap", "reproduced_umap.png", "UMAP of selected thymic epithelial cells",
         ("UMAP1", "UMAP2")),
    ):
        coords = adata.obsm[key][:, :2]
        fig, ax = plt.subplots(figsize=(8, 6))
        labels = adata.obs["cell_type"].astype(str).to_numpy()
        for group in sorted(palette):
            mask = labels == group
            ax.scatter(
                coords[mask, 0], coords[mask, 1],
                label=group, color=palette[group], s=6, alpha=0.6,
                linewidths=0, rasterized=True,
            )
        ax.set(xlabel=axes[0], ylabel=axes[1], title=title)
        ax.legend(title="Original annotation", markerscale=2, fontsize=8,
                  frameon=False, loc="best")
        fig.tight_layout()
        fig.savefig(output_dir / filename, dpi=150)
        plt.close(fig)

    return {
        "n_genes": int(len(counts.index)),
        "n_cells": int(len(counts.columns)),
        "cell_group_counts": {
            str(k): int(v) for k, v in selected.value_counts().sort_index().items()
        },
        "markers_found": found_markers,
        "markers_missing": missing_markers,
        "n_zero_count_cells": int((counts.sum(axis=0) == 0).sum()),
        "figures": [
            "reproduced_heatmap.png",
            "reproduced_pca.png",
            "reproduced_umap.png",
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=Path("reproduction-output"))
    args = parser.parse_args()
    annotations = load_annotations()
    counts, urls = load_counts(annotations)
    result = make_figures(counts, annotations, args.output)
    result["source_dataset"] = "GSE103967"
    result["annotation_url"] = METADATA_URL
    result["count_table_urls"] = urls
    result["analysis"] = "Main coursework only: marker heatmap, PCA, UMAP; bonus bulk RNA-seq excluded"
    result["normalization"] = "CPM; no gene-length adjustment"
    result["pca_n_components"] = 50
    result["neighbors_n_neighbors"] = 10
    result["neighbors_n_pcs"] = 40
    result["random_seed"] = SEED
    result["software"] = {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scanpy": sc.__version__,
        "anndata": anndata.__version__,
        "matplotlib": matplotlib.__version__,
        "seaborn": sns.__version__,
    }
    (args.output / "reproduction_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print("Completed full main-coursework reconstruction:", json.dumps({
        "n_genes": result["n_genes"],
        "n_cells": result["n_cells"],
        "groups": result["cell_group_counts"],
        "figures": result["figures"],
        "missing_markers": result["markers_missing"],
    }, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
