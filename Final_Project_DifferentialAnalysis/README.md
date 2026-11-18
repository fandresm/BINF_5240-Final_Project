# RNA-seq analysis: PDAC vs normal pancreas

BINF 5240 Final Project, Fernando Andrés Martín

This project re-analyzes public RNA-seq data from **GSE171485** (Wu et al., *BMC Genomics* 2021):
3 normal pancreas vs 3 pancreatic ductal adenocarcinoma (PDAC) samples. The results are compared
with the original paper.

## Workflow

```
SRR IDs → nf-core/fetchngs → FASTQ files
        → nf-core/rnaseq (STAR + Salmon, GRCh38) → gene counts
        → rnaseq_analysis.py → DEGs, PCA, volcano plot, heatmap, GSEA
```

1. **Download.** nf-core/fetchngs 1.13.0 downloads the FASTQ files on SDSC Expanse.
2. **Align and count.** nf-core/rnaseq 3.27.0 trims the reads (Trim Galore), aligns them
   (STAR), counts them (Salmon) and runs QC (MultiQC).
3. **Analyze.** `rnaseq_analysis.py` runs differential expression and makes the figures.

### Why nf-core/rnaseq?

The data are poly-A selected, stranded, single-end 50 bp Illumina reads. nf-core/rnaseq:

1. detects strandedness automatically,
2. uses a splice-aware aligner (STAR),
3. produces accurate gene counts (Salmon),
4. runs extensive QC.

It uses containers and a fixed version, so it is reproducible. It replaces the deprecated
TopHat/FPKM workflow used in the paper.

## How to run the analysis

```bash
pip install -r requirements.txt
python rnaseq_analysis.py              # uses config.yaml
python rnaseq_analysis.py other.yaml   # or another config file
```

All settings are in `config.yaml`: input files, column names, groups, cutoffs and GSEA options.
To analyze a different dataset, edit `config.yaml`; you don't need to change the code.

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
| 1 | `load_data` | Reads counts and metadata, rounds Salmon counts, removes genes with fewer than `min_counts` reads |
| 2 | `run_deseq2`, `get_degs` | PyDESeq2 (Python version of DESeq2): test vs control, Wald test, Benjamini–Hochberg padj |
| 3 | `plot_pca` | PCA on the `pca_top_genes` most variable genes (log2 normalized counts) |
| 4 | `plot_volcano` | log2 fold change vs −log10 padj; DEGs in red/blue; labels `genes_to_label` |
| 5 | `plot_heatmap` | z-scored expression of the top `heatmap_top_genes` DEGs, clustered |
| 6 | `run_gsea` | Preranked GSEA (gseapy): all genes ranked by the DESeq2 statistic, tested against `gsea_gene_sets` |

### Output (in `results/`)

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

## Comparison with the original study

| | Wu et al. 2021 | This project |
|---|---|---|
| Samples | 6 PDAC vs 6 controls | 3 PDAC vs 3 normal |
| Genome | GRCh37 | GRCh38 (Ensembl 116) |
| Alignment and counts | TopHat2, FPKM | STAR + Salmon |
| DE genes | p < 0.05 (not adjusted), \|log2FC\| > 0.5 | PyDESeq2, padj < 0.05, \|log2FC\| > 1 |
| Pathways | DAVID (KEGG) | GSEA (KEGG) |

## AI use

The scripts were developed with help from Claude (Anthropic) and reviewed, run and interpreted
by the author.

## References

1. Wu H, et al. *BMC Genomics* 22, 833 (2021).
2. Ewels PA, et al. The nf-core framework. *Nat Biotechnol* 38, 276–278 (2020).
3. Muzellec B, et al. PyDESeq2. *Bioinformatics* 39, btad547 (2023).
4. Fang Z, et al. GSEApy. *Bioinformatics* 39, btac757 (2023).
5. Subramanian A, et al. Gene set enrichment analysis. *PNAS* 102, 15545–15550 (2005).
