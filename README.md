# Single-cell gene expression analysis

*HSE University coursework; original analysis completed in 2023.*

This project explores gene-expression patterns in a subset of CD45− EpCAM+ cells from the public [GEO GSE103967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103967) dataset. The coursework includes selected marker-gene expression, a heatmap, principal component analysis (PCA), and UMAP visualizations of annotated cell populations.

## Notebook and data

- [Source notebook](notebooks/gene_expression_analysis.ipynb) — an edited, output-cleared version of the original Google Colab analysis.
- [Original Google Colab notebook](https://colab.research.google.com/drive/1e8vnfmDZkYGrqzRpCRYXtFg0_co7r_7f) — original coursework notebook.
- [GEO GSE103967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103967) — sequencing/count data downloaded in the notebook.
- Cell annotation metadata are loaded from a linked Google Drive file in the notebook; access to that file may be required to rerun the analysis.

The source notebook retains the coursework workflow but removes installation logs and cached outputs. It uses relative paths for downloaded count tables, reads gene IDs as row indices, and performs CPM-style normalization without mutating a pandas view. **The edited notebook itself has not been executed cell-by-cell end to end.** Instead, a separate reproducible script has successfully rerun its main heatmap, PCA and UMAP analysis from public data; see the reproduction section below.

### Code checks

GitHub Actions checks notebook JSON structure and Python syntax, without downloading data or running the scientific analysis. The same check can be run locally with the Python standard library:

```bash
python scripts/validate_notebook.py
```

The separate automated reanalysis downloads the GEO count tables and the original public cell annotations. The notebook-only syntax check remains limited in scope and **does not imply** that all historical notebook cells or the optional bulk RNA-seq exercise execute successfully. See the reproduced analysis section below.

The optional bulk RNA-seq part also refers to `SRR2038194.gene_name.counts` and `SRR2038195.gene_name.counts`, which are **not included** in this repository.

## Interpretation and limitations

The original report discusses distinct mTEC populations and their patterns in PCA and UMAP. These observations come from coursework; the reanalysis uses the provided reference annotations and does not independently establish cell identities.

One methodological correction: the notebook scales each cell's counts to a total of one million, which is **CPM-style normalization**. This is not conventional TPM because gene lengths are not used, even though the original coursework notes call it TPM.

## Reproduced analysis on public source data (December 2026)

The [automated reproduction run](https://github.com/admukhortikova/hse23_hw5/actions/runs/46899462831) **successfully reran the main heatmap/PCA/UMAP workflow** using the 21 count-table files listed in the original coursework notebook and the original linked cell-annotation table.

- **Data source:** [NCBI GEO GSE103967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103967), 21 selected CD45− EpCAM+ sample files.
- **Annotation source:** the original public cell-label table linked in the notebook.
- **Available annotation rows:** 2,341.
- **Cells found in both the selected GEO batches and annotation file:** **1,486**.
- **Genes:** **34,016**; all **23 original markers** were present.
- **Cell groups:** cTEC (46), mTEC-I (640), mTEC-II (521), mTEC-III (128), mTEC-IV (151).
- **Processing:** count-per-million (CPM) normalization, log1p transformation, PCA (50 components), 10-neighbor graph using 40 PCs, UMAP with random seed 42.

**Important discrepancy:** The original coursework notebook describes analysis of 2,341 cells, but its 21 listed GEO files overlap with only 1,486 of the 2,341 annotations. The reproduced figures therefore use **1,486 verified matching cells**. They are a documented reanalysis of the notebook's stated sources, **not a pixel-for-pixel replication of the original figures**.

### Reproduced figures

These images were generated directly from the publicly accessible inputs in the successful run.

**Marker gene heatmap**

![Recomputed gene-expression heatmap](figures/reproduced_heatmap.png)

**PCA**

![Recomputed PCA of selected epithelial cells](figures/reproduced_pca.png)

**UMAP**

![Recomputed UMAP of selected epithelial cells](figures/reproduced_umap.png)

The [machine-readable reproduction summary](reports/reproduction_summary.json) records source URLs, processing parameters, cell-group counts, missing markers (none), and software versions. The three PNGs are checked into the repository.

### Run the reanalysis

From the repository root, with Python 3.11 and an internet connection:

```bash
python -m pip install -r requirements-reproduction.txt
python scripts/reproduce_expression.py --output reproduction-output
```

The script downloads all 21 GEO count tables and the linked annotation table; it then writes three figures and a JSON provenance summary to `reproduction-output/`. The GitHub Actions [reproduction workflow](.github/workflows/reproduce.yml) reruns the same computation and publishes results only after a successful run.

For the verified run, major package versions were Python 3.11.18, NumPy 2.4.6, pandas 2.3.3, Scanpy 1.11.5, AnnData 0.12.19, matplotlib 3.11.2 and seaborn 0.13.2. The requirements file sets compatible ranges rather than a fully locked transitive environment.

**Scope:** This reproduces the main heatmap, PCA and UMAP analysis. The original **bulk RNA-seq bonus section was not reproduced** because its two local count files are not included in this repository. The original report and figures are retained separately below.

## Figures from the original run

The heatmap, PCA and UMAP images below come from the original notebook submission and have not been regenerated from the cleaned source.

## Original coursework report (Russian)

# hse23_hw5  
https://colab.research.google.com/drive/1e8vnfmDZkYGrqzRpCRYXtFg0_co7r_7f?hl=ru#scrollTo=6bdORa8Wczhb  
**Основная часть**  
Описание ТРМ:  
![image](https://github.com/admukhortikova/hse23_hw5/assets/146677685/0779a606-02dd-4431-9037-606cc84ee376)  
(в нашем случае длину транскрипта принимаем за 1)  
Heatmap:  
![image](https://github.com/admukhortikova/hse23_hw5/assets/146677685/5daf2b1f-88c9-477a-bf74-b47c4f5629fb)  
Исходя из экспрессии генов, можно сделать вывод о кластеризации клеток на 4 типа  
РСА:  
![image](https://github.com/admukhortikova/hse23_hw5/assets/146677685/8cb678b9-0b08-4b59-8a90-8df5c401df36)  
UMAP:  
![image](https://github.com/admukhortikova/hse23_hw5/assets/146677685/f7d5c165-fc96-4536-944a-16a6d0dc77ee)  
На PCA можно выделить два кластера: mTEC-1 и mTEC-2,3,4, cTEC распределен равномерно. На UMAP все группы клеток кроме cTEC образуют свой кластер  






