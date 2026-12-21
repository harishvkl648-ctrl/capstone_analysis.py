# Capstone: GSE19804, lung tumour vs paired normal tissue (non-smoking women)
# In Colab, run first:  !pip install GEOparse statsmodels
import re
import GEOparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA

# 1. Download data
gse = GEOparse.get_GEO("GSE19804", destdir=".", silent=True)
expr = gse.pivot_samples("VALUE").astype(float).dropna()

# 2. Sample information and patient pairing
rows = []
for name, gsm in gse.gsms.items():
    title = gsm.metadata["title"][0]
    m = re.search(r"(\d+)\s*([TN])\s*$", title)
    if not m:
        raise ValueError(f"Unexpected sample title: {title}")
    rows.append((name, int(m.group(1)), m.group(2)))
meta = pd.DataFrame(rows, columns=["sample", "patient", "group"]).set_index("sample")
print(meta.group.value_counts())

# 3. Quality control
if expr.max().max() > 100:          # not yet log-transformed
    expr = np.log2(expr + 1)
expr = expr[meta.index]

expr.sample(12, axis=1, random_state=1).boxplot(rot=90, figsize=(10, 4))
plt.title("Expression distribution (12 random samples)")
plt.tight_layout(); plt.savefig("boxplot.png", dpi=150); plt.show()

pca = PCA(n_components=2)
pcs = pca.fit_transform(expr.T)
for g, label in [("T", "Tumour"), ("N", "Normal")]:
    mask = (meta.group == g).values
    plt.scatter(pcs[mask, 0], pcs[mask, 1], label=label)
plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
plt.legend(); plt.title("PCA"); plt.savefig("pca.png", dpi=150); plt.show()

# 4. Paired t-test with Benjamini-Hochberg FDR control
wide = meta.reset_index().pivot(index="patient", columns="group", values="sample").dropna()
T = expr[wide["T"]].values
N = expr[wide["N"]].values
print("Paired patients:", len(wide))

res = pd.DataFrame(index=expr.index)
res["log2FC"] = (T - N).mean(axis=1)
res["p_value"] = stats.ttest_rel(T, N, axis=1).pvalue
res = res.dropna()
res["FDR"] = multipletests(res.p_value, method="fdr_bh")[1]

# 5. Add gene symbols (one probe per gene: the highest average expression)
platform = list(gse.gpls.values())[0].table.set_index("ID")
res["gene"] = platform["Gene Symbol"].reindex(res.index)
res["mean_expr"] = expr.mean(axis=1).reindex(res.index)
res = res.sort_values("FDR")
res.to_csv("all_probes.csv")

genes = res.dropna(subset=["gene"])
genes = genes[~genes.gene.str.contains("///")]
genes = genes.sort_values("mean_expr", ascending=False).drop_duplicates("gene")

sig = genes[(genes.FDR < 0.05) & (genes.log2FC.abs() >= 1)].sort_values("log2FC")
sig.to_csv("significant_genes.csv")
up, down = sig[sig.log2FC > 0], sig[sig.log2FC < 0]
print(f"Up: {len(up)}   Down: {len(down)}")
print("\nTop up:\n", up.tail(10)[["gene", "log2FC", "FDR"]])
print("\nTop down:\n", down.head(10)[["gene", "log2FC", "FDR"]])

# 6. Volcano plot (the FDR was calculated on all probes above)
hit = (genes.FDR < 0.05) & (genes.log2FC.abs() >= 1)
y = -np.log10(genes.FDR.clip(lower=1e-300))
plt.scatter(genes.log2FC[~hit], y[~hit], s=4, c="grey")
plt.scatter(genes.log2FC[hit], y[hit], s=4, c="red")
plt.xlabel("log2 fold change (tumour - normal)"); plt.ylabel("-log10 FDR")
plt.title("Volcano plot"); plt.savefig("volcano.png", dpi=150); plt.show()
