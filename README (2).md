# Gene expression in lung cancer of non-smoking women (GSE19804)

## Biological question
Which genes differ in expression between lung tumour tissue and paired adjacent normal tissue in non-smoking female patients in Taiwan?

## Data
GEO accession GSE19804 (Lu et al., 2010). Affymetrix HG-U133 Plus 2.0 (GPL570), 60 tumour and 60 paired normal samples.

## Methods
- Checked expression distributions and sample clustering (PCA).
- Paired t-test per probe on log2 expression.
- Benjamini-Hochberg correction for multiple testing across all probes.
- Significant: FDR < 0.05 and absolute log2 fold change of at least 1.
- One probe per gene (highest mean expression) for the gene list.

## How to run
`pip install GEOparse pandas numpy scipy statsmodels scikit-learn matplotlib`
`python capstone_analysis.py`

## Results
- Paired patients: 60
- Upregulated genes: 377
- Downregulated genes: 799
- Top up (log2FC): SPP1 (4.50), COL10A1 (3.80), HS6ST2 (3.43), SPINK1 (3.34), COL11A1 (3.32)
- Top down (log2FC): AGER (-4.40), GPM6A (-4.20), WIF1 (-3.77), FABP4 (-3.75), SLC6A4 (-3.59)

PCA showed largely separate tumour and normal groups, with some overlap (PC1 20.0%, PC2 16.4%). A few samples of both types lay far to the left on PC1. These possible outliers may reflect sample quality or batch effects and were kept in the analysis.

![PCA](pca.png)

The volcano plot shows more genes decreased than increased in tumour tissue.

![Volcano](volcano.png)

## Interpretation
Tumours showed higher expression of genes linked to the extracellular matrix and its remodelling (COL10A1, COL11A1, MMP1, MMP12) and of SPP1, which has been associated with tumour progression. AGER, which is highly expressed in normal lung alveolar cells, was strongly reduced, possibly reflecting loss of normal lung tissue. Lower WIF1, an inhibitor of Wnt signalling, may be associated with increased Wnt activity. These are associations in bulk tissue and do not show that these genes cause cancer.

## Limitations and confounders
- Bulk tissue: differences may reflect a change in cell types (immune, stromal, epithelial), not regulation within a cell.
- "Normal" tissue is next to the tumour and may not be truly healthy.
- Pairing controls for patient-level factors such as age and genetics, but not for differences between the two tissue samples.
- Batch effects and sample handling were not examined or corrected.
- Tumour stage and subtype may add variation that this analysis does not model.
- Only non-smoking women from Taiwan, so results may not apply to other groups.
- Non-smoking does not rule out second-hand smoke or air pollution.
- mRNA level does not equal protein level, and there is no independent validation.
