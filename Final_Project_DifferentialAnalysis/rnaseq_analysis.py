import os
import sys

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import yaml
from adjustText import adjust_text
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from sklearn.decomposition import PCA


def load_data(config):
    #Read the counts and metadata. Returns counts (genes x samples), metadata and gene names
    counts = pd.read_csv(config["counts_file"], sep=None, engine="python", index_col=config["gene_id_column"])
    metadata = pd.read_csv(config["metadata_file"], index_col=config["sample_column"])

    #keep gene names to use in the plots, then remove that column
    gene_names = counts[config["gene_name_column"]]
    counts = counts.drop(columns=config["gene_name_column"])

    #same sample order in both tables
    counts = counts[metadata.index]

    #salmon gives decimal counts and DESeq2 needs whole numbers
    counts = counts.round().astype(int)
    print("Samples:", list(counts.columns))
    print("Groups:", metadata[config["group_column"]].value_counts().to_dict())
    return counts, metadata, gene_names


def select_samples(counts, metadata, config):
    #Keep only the samples of the two groups being compared, then remove genes with very few reads
    groups = [config["control_group"], config["test_group"]]
    for g in groups:
        if g not in metadata[config["group_column"]].values:
            sys.exit(f"ERROR: group '{g}' is not in the '{config['group_column']}' column of the metadata")

    metadata = metadata[metadata[config["group_column"]].isin(groups)]
    counts = counts[metadata.index]
    counts = counts[counts.sum(axis=1) >= config["min_counts"]]
    print(f"Samples: {list(counts.columns)}")
    print(f"Genes after filtering: {len(counts)}")
    return counts, metadata


def run_deseq2(counts, metadata, gene_names, config):
    #Compare test  vs control. Returns the results table and the DESeq2 object
    group = config["group_column"]
    dds = DeseqDataSet(counts=counts.T, metadata=metadata, design="~" + group)
    dds.deseq2()

    stats = DeseqStats(dds, contrast=[group, config["test_group"], config["control_group"]])
    stats.summary()

    results = stats.results_df
    results["gene_name"] = gene_names[results.index]
    return results.sort_values("padj"), dds


def get_degs(results, config):
    #Genes that pass the padj and log2 fold change cutoffs
    significant = results["padj"] < config["padj_cutoff"]
    up = results[significant & (results["log2FoldChange"] > config["log2fc_cutoff"])]
    down = results[significant & (results["log2FoldChange"] < -config["log2fc_cutoff"])]
    print(f"\nUp in {config['test_group']}: {len(up)}")
    print(f"Down in {config['test_group']}: {len(down)}")
    return up, down


def plot_pca(log_expr, metadata, config, out):
    #PCA on all genes (after low count filtering), one dot per sample
    pca = PCA(n_components=2)
    pcs = pca.fit_transform(log_expr.T)          # samples as rows, all genes as columns
    variance = pca.explained_variance_ratio_ * 100

    colors = {config["control_group"]: "steelblue", config["test_group"]: "firebrick"}
    groups = metadata[config["group_column"]]

    plt.figure(figsize=(6, 5))
    for i, sample in enumerate(log_expr.columns):
        plt.scatter(pcs[i, 0], pcs[i, 1], color=colors[groups[sample]], s=100, edgecolor="black")
        plt.text(pcs[i, 0], pcs[i, 1], "  " + sample.replace("_", " "), fontsize=8)
    for name, color in colors.items():                  # legend
        plt.scatter([], [], color=color, label=name)
    plt.legend()
    plt.xlabel(f"PC1 ({variance[0]:.1f}%)")
    plt.ylabel(f"PC2 ({variance[1]:.1f}%)")
    plt.title(f"PCA - all {len(log_expr)} genes")
    plt.tight_layout()
    plt.savefig(out + "/pca.png", dpi=300)
    plt.close()


def plot_volcano(results, up, down, config, out):
    """log2 fold change vs significance; up = red, down = blue.
    Labels: top N up and top N down DEGs in bold (circles), genes of interest in italic (squares).
    """
    data = results.dropna(subset=["padj"]).copy()
    data["y"] = -np.log10(data["padj"])

    plt.figure(figsize=(10, 7))
    plt.scatter(data["log2FoldChange"], data["y"], s=4, color="lightgrey")
    plt.scatter(up["log2FoldChange"], -np.log10(up["padj"]), s=6, color="firebrick",
                label=f"Up in {config['test_group']} ({len(up)})")
    plt.scatter(down["log2FoldChange"], -np.log10(down["padj"]), s=6, color="steelblue",
                label=f"Down in {config['test_group']} ({len(down)})")

    # top N up and top N down DEGs (skipping genes without a gene symbol)
    n = config["volcano_top_n"]
    top_up = up[up["gene_name"] != up.index].sort_values("padj")["gene_name"].head(n)
    top_down = down[down["gene_name"] != down.index].sort_values("padj")["gene_name"].head(n)
    top_genes = list(top_up) + list(top_down)
    genes_of_interest = config["genes_of_interest"]

    # one label per gene: bold for top DEGs, italic for genes of interest
    to_label = top_genes + [gene for gene in genes_of_interest if gene not in top_genes]
    labels = []
    for gene in to_label:
        row = data[data["gene_name"] == gene]
        if len(row) == 0:
            continue
        x, y = row["log2FoldChange"].iloc[0], row["y"].iloc[0]
        marker = "o" if gene in top_genes else "s"
        plt.scatter(x, y, s=40, marker=marker, facecolor="none", edgecolor="black")
        labels.append(plt.text(x, y, gene, fontsize=8,
                               fontweight="bold" if gene in top_genes else "normal",
                               fontstyle="italic" if gene in genes_of_interest else "normal"))

    # move the labels so they don't overlap, with a thin line back to each point
    adjust_text(labels, arrowprops=dict(arrowstyle="-", color="grey", linewidth=0.5))

    # legend entries for the two kinds of labels
    plt.scatter([], [], s=40, marker="o", facecolor="none", edgecolor="black",
                label=f"Top {n} up and top {n} down DEGs (bold)")
    plt.scatter([], [], s=40, marker="s", facecolor="none", edgecolor="black",
                label="Genes of interest (italic)")

    plt.axhline(-np.log10(config["padj_cutoff"]), linestyle="--", color="black", linewidth=0.8)
    plt.axvline(config["log2fc_cutoff"], linestyle="--", color="black", linewidth=0.8)
    plt.axvline(-config["log2fc_cutoff"], linestyle="--", color="black", linewidth=0.8)
    plt.xlabel(f"log2 fold change ({config['test_group']} vs {config['control_group']})")
    plt.ylabel("-log10 adjusted p-value")
    plt.title("Volcano plot")
    legend = plt.legend(fontsize=8, loc="upper center")
    legend.get_texts()[2].set_fontweight("bold")     # "Top N up and down DEGs (bold)"
    legend.get_texts()[3].set_fontstyle("italic")    # "Genes of interest (italic)"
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
    all_counts, all_metadata, gene_names = load_data(config)

    # run the whole analysis once per comparison in the config
    for test, control in config["comparisons"]:
        print(f"\n===== {test} vs {control} =====")

        # copy of the settings with this comparison's groups, so the functions below stay the same
        comparison = dict(config, test_group=test, control_group=control)
        out = os.path.join(config["output_folder"], f"{test}_vs_{control}")
        os.makedirs(out, exist_ok=True)

        counts, metadata = select_samples(all_counts, all_metadata, comparison)

        # 2. differential expression
        results, dds = run_deseq2(counts, metadata, gene_names, comparison)
        up, down = get_degs(results, comparison)
        results.to_csv(out + "/deseq2_all_genes.csv")
        pd.concat([up, down]).to_csv(out + "/deseq2_significant_genes.csv")

        # normalized expression for the plots: log2(normalized counts + 1)
        normalized = pd.DataFrame(dds.layers["normed_counts"],
                                  index=dds.obs_names, columns=dds.var_names).T
        log_expr = np.log2(normalized + 1)

        # 3-6. figures and pathways
        plot_pca(log_expr, metadata, comparison, out)
        plot_volcano(results, up, down, comparison, out)
        plot_heatmap(log_expr, up, down, metadata, comparison, out)
        run_gsea(results, comparison, out)
        print("Results are in:", out)

    print("\nDone!")


if __name__ == "__main__":
    main()
