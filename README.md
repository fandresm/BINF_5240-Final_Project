# RNA-seq analysis: PDAC vs normal pancreas

BINF 5240 Final Project, Georgetown University, Fernando Andrés Martín

This project re-analyzes public RNA-seq data from **GSE171485** (Wu et al., *BMC Genomics* 2021):
3 normal pancreas vs 3 pancreatic ductal adenocarcinoma (PDAC) samples. 

## Workflow

```
SRR IDs → nf-core/fetchngs → FASTQ files
        → nf-core/rnaseq (STAR + Salmon, GRCh38) → gene counts
        → rnaseq_analysis.py → DEGs, PCA, volcano plot, heatmap, GSEA
```

1. **Download.** nf-core/fetchngs 1.13.0 downloads the FASTQ files on SDSC Expanse.
2. **Align and count.** nf-core/rnaseq 3.27.0 trims the reads (Trim Galore), aligns them
   (STAR), counts them (Salmon) and runs QC (MultiQC).
3. **Analyze.** `Final_Project_DifferentialAnalysis/rnaseq_analysis.py` runs differential expression and makes the figures.

## How to run the analysis

```bash
pip install -r requirements.txt
python rnaseq_analysis.py              # uses config.yaml
python rnaseq_analysis.py other.yaml   # or another config file
```

All settings are in `Final_Project_DifferentialAnalysis/config.yaml`: input files, column names, comparisons, cutoffs and GSEA options.
To analyze a different dataset, edit `Final_Project_DifferentialAnalysis/config.yaml`; you don't need to change the code.

### Comparisons (two or more conditions)

Each comparison is one line in `config.yaml`: `[test group, control group]`. The script runs the full
analysis once per line, using only the samples of those two groups.

```yaml
group_column: "condition"
comparisons:
  - ["PDAC", "Normal"]
  - ["Pancreatitis", "Normal"]     # add more lines for more conditions
```

### Input

1. **Counts.** `salmon.merged.gene_counts.tsv` from nf-core/rnaseq. Genes are rows, samples
   are columns, and there are columns for gene IDs and gene names.
2. **Metadata.** A CSV with one row per sample:

   ```csv
   sample,condition
   Normal_1,Normal
   PDAC_1,PDAC
   ```

### Steps in the script

| Step | Function | What it does |
|---|---|---|
| 1 | `load_data`, `select_samples` | Reads counts and metadata and rounds Salmon counts; for each comparison keeps the two groups' samples and removes genes with fewer than `min_counts` reads |
| 2 | `run_deseq2`, `get_degs` | PyDESeq2 (Python version of DESeq2): test vs control, Wald test, Benjamini–Hochberg padj |
| 3 | `plot_pca` | PCA on all genes that pass filtering (log2 normalized counts) |
| 4 | `plot_volcano` | log2 fold change vs −log10 padj; DEGs in red/blue; top `volcano_top_n` DEGs labeled in bold, `genes_of_interest` in italic |
| 5 | `plot_heatmap` | z-scored expression of the top `heatmap_top_genes` DEGs, clustered |
| 6 | `run_gsea` | Preranked GSEA (gseapy): all genes ranked by the DESeq2 statistic, tested against `gsea_gene_sets` |

### Output (one folder per comparison, e.g. `Final_Project_DifferentialAnalysis/results/PDAC_vs_Normal`)

| File | Content |
|---|---|
| `deseq2_all_genes.csv` | Results for every gene |
| `deseq2_significant_genes.csv` | Genes passing `padj_cutoff` and `log2fc_cutoff` |
| `pca.png` | PCA plot |
| `volcano.png` | Volcano plot |
| `heatmap_top_degs.png` | Heatmap of the top DEGs |
| `gsea_results.csv`, `gsea_top_pathways.png` | GSEA table and the top pathways (positive NES = up in the test group) |

## Running the pipelines on SDSC Expanse

The scripts are in the `hpc/` folder. Three things Expanse needs:

1. **`--ntasks=1`.** Every job needs it, including the jobs Nextflow submits, so it is set in
   `clusterOptions` in `expanse.config`.
2. **fetchngs 1.13.0 or later.** Nextflow 26.04 and later rejects older pipeline configs.
3. **`-resume`.** If a job times out, resubmitting with `-resume` continues from where it stopped.

## AI use

The scripts were developed with help from Claude (Anthropic) and reviewed, run and interpreted
by the author.
