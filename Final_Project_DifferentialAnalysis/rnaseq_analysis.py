"""
rnaseq_analysis.py
Differential expression analysis of RNA-seq counts from nf-core/rnaseq.

Steps:
    1. Load the counts and metadata
    2. Differential expression with PyDESeq2
    3. PCA
    4. Volcano plot
    5. Heatmap of the top DEGs
    6. GSEA

All settings are in config.yaml.
Run:  python rnaseq_analysis.py            (uses config.yaml)
      python rnaseq_analysis.py other.yaml (uses another config file)

Fernando Andres Martin - BINF 5240 Final Project
"""

import os
import sys

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import yaml
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from sklearn.decomposition import PCA


def load_data(config):
    """Read the counts and metadata. Returns counts (genes x samples), metadata and gene names."""
    counts = pd.read_csv(config["counts_file"], sep=None, engine="python", index_col=config["gene_id_column"])
    metadata = pd.read_csv(config["metadata_file"], index_col=config["sample_column"])

    # keep gene symbols to use in the plots, then remove that column
    gene_names = counts[config["gene_name_column"]]
    counts = counts.drop(columns=config["gene_name_column"])

    # same sample order in both tables
    counts = counts[metadata.index]

    # Salmon gives decimal counts, DESeq2 needs whole numbers
    counts = counts.round().astype(int)

    # remove genes with very few reads
    counts = counts[counts.sum(axis=1) >= config["min_counts"]]
    print("Samples:", list(counts.columns))
    print("Genes after filtering:", len(counts))
    return counts, metadata, gene_names


def run_deseq2(counts, metadata, gene_names, config):
    """Compare test_group vs control_group. Returns the results table and the DESeq2 object."""
    group = config["group_column"]
    dds = DeseqDataSet(counts=counts.T, metadata=metadata, design="~" + group)
    dds.deseq2()

    stats = DeseqStats(dds, contrast=[group, config["test_group"], config["control_group"]])
    stats.summary()

    results = stats.results_df
    results["gene_name"] = gene_names[results.index]
    return results.sort_values("padj"), dds


def get_degs(results, config):
    """Genes that pass the padj and log2 fold change cutoffs."""
    significant = results["padj"] < config["padj_cutoff"]
    up = results[significant & (results["log2FoldChange"] > config["log2fc_cutoff"])]
    down = results[significant & (results["log2FoldChange"] < -config["log2fc_cutoff"])]
    print(f"\nUp in {config['test_group']}: {len(up)}")
    print(f"Down in {config['test_group']}: {len(down)}")
    return up, down


def plot_pca(log_expr, metadata, config, out):
    """PCA of the most variable genes, one dot per sample."""
    top_genes = log_expr.var(axis=1).sort_values(ascending=False).index[:config["pca_top_genes"]]
    pca = PCA(n_components=2)
    pcs = pca.fit_transform(log_expr.loc[top_genes].T)
    variance = pca.explained_variance_ratio_ * 100

    colors = {config["control_group"]: "steelblue", config["test_group"]: "firebrick"}
    groups = metadata[config["group_column"]]

    plt.figure(figsize=(6, 5))
    for i, sample in enumerate(log_expr.columns):
        plt.scatter(pcs[i, 0], pcs[i, 1], color=colors[groups[sample]], s=100, edgecolor="black")
        plt.text(pcs[i, 0], pcs[i, 1], "  " + sample, fontsize=8)
    for name, color in colors.items():                  # legend
        plt.scatter([], [], color=color, label=name)
    plt.legend()
    plt.xlabel(f"PC1 ({variance[0]:.1f}%)")
    plt.ylabel(f"PC2 ({variance[1]:.1f}%)")
    plt.title(f"PCA - top {len(top_genes)} most variable genes")
    plt.tight_layout()
    plt.savefig(out + "/pca.png", dpi=300)
    plt.close()


def plot_volcano(results, up, down, config, out):
    """log2 fold change vs significance; up = red, down = blue."""
    data = results.dropna(subset=["padj"])

    plt.figure(figsize=(7, 6))
    plt.scatter(data["log2FoldChange"], -np.log10(data["padj"]), s=4, color="lightgrey")
    plt.scatter(up["log2FoldChange"], -np.log10(up["padj"]), s=6, color="firebrick",
                label=f"Up in {config['test_group']} ({len(up)})")
    plt.scatter(down["log2FoldChange"], -np.log10(down["padj"]), s=6, color="steelblue",
                label=f"Down in {config['test_group']} ({len(down)})")

    for gene in config["genes_to_label"]:
        row = data[data["gene_name"] == gene]
        if len(row) > 0:
            plt.text(row["log2FoldChange"].iloc[0], -np.log10(row["padj"].iloc[0]),
                     " " + gene, fontsize=8, fontweight="bold")

    plt.axhline(-np.log10(config["padj_cutoff"]), linestyle="--", color="black", linewidth=0.8)
    plt.axvline(config["log2fc_cutoff"], linestyle="--", color="black", linewidth=0.8)
    plt.axvline(-config["log2fc_cutoff"], linestyle="--", color="black", linewidth=0.8)
    plt.xlabel(f"log2 fold change ({config['test_group']} vs {config['control_group']})")
    plt.ylabel("-log10 adjusted p-value")
    plt.title("Volcano plot")
    plt.legend()
    plt.tight_layout()
    plt.savefig(out + "/volcano.png", dpi=300)
    plt.close()


def plot_heatmap(log_expr, up, down, metadata, config, out):
    """Heatmap of the top DEGs, z-scored per gene."""
    degs = pd.concat([up, down]).sort_values("padj")
    top = degs.index[:config["heatmap_top_genes"]]

    data = log_expr.loc[top]
    data = data.sub(data.mean(axis=1), axis=0).div(data.std(axis=1), axis=0)   # z-score
    data.index = degs.loc[top, "gene_name"]

    colors = {config["control_group"]: "steelblue", config["test_group"]: "firebrick"}
    sample_colors = metadata[config["group_column"]].map(colors)

    sns.clustermap(data, cmap="RdBu_r", center=0, col_colors=sample_colors,
                   yticklabels=True, figsize=(7, 12))
    plt.savefig(out + "/heatmap_top_degs.png", dpi=300)
    plt.close()


def run_gsea(results, config, out):
    """GSEA preranked: all genes ranked by the DESeq2 Wald statistic (no cutoff needed)."""
    ranking = results.dropna(subset=["stat", "gene_name"]).drop_duplicates("gene_name")
    ranking = ranking.set_index("gene_name")["stat"].sort_values(ascending=False)

    gsea = gp.prerank(rnk=ranking, gene_sets=config["gsea_gene_sets"],
                      permutation_num=config["gsea_permutations"], seed=42, outdir=None)

    table = gsea.res2d
    table["NES"] = table["NES"].astype(float)
    table["FDR q-val"] = table["FDR q-val"].astype(float)
    table = table.sort_values("NES", ascending=False)
    table.to_csv(out + "/gsea_results.csv", index=False)

    # bar plot of the significant pathways (top 10 up and top 10 down)
    significant = table[table["FDR q-val"] < config["gsea_fdr_cutoff"]]
    top = pd.concat([significant.head(10), significant.tail(10)]).drop_duplicates("Term")
    top = top.sort_values("NES")

    plt.figure(figsize=(8, 7))
    plt.barh(top["Term"], top["NES"],
             color=["firebrick" if nes > 0 else "steelblue" for nes in top["NES"]])
    plt.axvline(0, color="black", linewidth=0.8)
    plt.xlabel(f"Normalized enrichment score (positive = up in {config['test_group']})")
    plt.title(f"GSEA (FDR < {config['gsea_fdr_cutoff']})")
    plt.tight_layout()
    plt.savefig(out + "/gsea_top_pathways.png", dpi=300)
    plt.close()
    print(f"\nGSEA: {len(significant)} pathways with FDR < {config['gsea_fdr_cutoff']}")


def main():
    # 1. settings and data
    config_file = sys.argv[1] if len(sys.argv) > 1 else "config.yaml"
    with open(config_file) as f:
        config = yaml.safe_load(f)
    out = config["output_folder"]
    os.makedirs(out, exist_ok=True)

    counts, metadata, gene_names = load_data(config)

    # 2. differential expression
    results, dds = run_deseq2(counts, metadata, gene_names, config)
    up, down = get_degs(results, config)
    results.to_csv(out + "/deseq2_all_genes.csv")
    pd.concat([up, down]).to_csv(out + "/deseq2_significant_genes.csv")

    # normalized expression for the plots: log2(normalized counts + 1)
    normalized = pd.DataFrame(dds.layers["normed_counts"],
                              index=dds.obs_names, columns=dds.var_names).T
    log_expr = np.log2(normalized + 1)

    # 3-6. figures and pathways
    plot_pca(log_expr, metadata, config, out)
    plot_volcano(results, up, down, config, out)
    plot_heatmap(log_expr, up, down, metadata, config, out)
    run_gsea(results, config, out)

    print("\nDone! Results are in:", out)


if __name__ == "__main__":
    main()
