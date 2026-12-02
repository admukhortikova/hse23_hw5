# Single-cell gene expression analysis

*HSE University coursework; original analysis completed in 2023.*

This project explores gene-expression patterns in a subset of CD45− EpCAM+ cells from the public [GEO GSE103967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103967) dataset. The coursework includes selected marker-gene expression, a heatmap, principal component analysis (PCA), and UMAP visualizations of annotated cell populations.

## Notebook and data

- [Source notebook](notebooks/gene_expression_analysis.ipynb) — an edited, output-cleared version of the original Google Colab analysis.
- [Original Google Colab notebook](https://colab.research.google.com/drive/1e8vnfmDZkYGrqzRpCRYXtFg0_co7r_7f) — original coursework notebook.
- [GEO GSE103967](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103967) — sequencing/count data downloaded in the notebook.
- Cell annotation metadata are loaded from a linked Google Drive file in the notebook; access to that file may be required to rerun the analysis.

The source notebook retains the coursework workflow but removes installation logs, cached table outputs, and other session-specific output. A few deprecated commands were adjusted for newer Python libraries. **The edited notebook has not been re-executed end to end**, so the original figures below should not be interpreted as results of the edited version.

The optional bulk RNA-seq part also refers to `SRR2038194.gene_name.counts` and `SRR2038195.gene_name.counts`, which are **not included** in this repository.

## Interpretation and limitations

The original report discusses distinct mTEC populations and their patterns in PCA and UMAP. These are observations from coursework, not an independently verified cell-type classification.

One methodological correction: the notebook scales each cell's counts to a total of one million, which is **CPM-style normalization**. This is not conventional TPM because gene lengths are not used, even though the original coursework notes call it TPM.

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






