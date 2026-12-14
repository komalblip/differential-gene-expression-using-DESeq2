# Bulk RNA-Seq Differential Expression & PPI Network Analysis (CHCHD10 Knockdown in Lung Cancer)

## Overview
This project performs differential gene expression analysis on bulk RNA-seq data using DESeq2 in R, based on GEO dataset *GSE312828* (siRNA-mediated knockdown of CHCHD10 in lung cancer cells). It is motivated by the role of the mitochondrial integrated stress response (ISR) in cancer evolution and cellular adaptation under stress.

---

## Biological Question
Does CHCHD10 knockdown modulate stress-response and lineage plasticity programs in lung cancer cells?

---

## Dataset
- *Source:* Gene Expression Omnibus (GEO) — Accession: [GSE312828](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312828)
- *Context:* Lung cancer cell line perturbation experiment across aa and ss subgroups
- *Conditions & Subgroups:*
  - Knockdown / control: siCTRL (non-targeting control) vs. siCHCHD10 (CHCHD10 knockdown)
  - Subgroups: aa and ss

---

## Workflow & Methods
1. *Data Import & Curation:* Loaded raw count matrix from GEO and matched sample metadata to expression data.
2. *Normalization & DESeq2 Testing:* Applied median-of-ratios size factor normalization and negative binomial modeling with Wald testing (padj < 0.05).
3. *Exploratory & DGE Visualization:* Assessed sample clustering via Principal Component Analysis (PCA) and visualized differentially expressed genes using a Volcano plot.
4. *PPI Network & Hub-Gene Analysis (STRING & Cytoscape):* Mapped significant DEGs onto STRING, saved interaction/network outputs in results/, and analyzed network centrality/hub genes in Cytoscape.

---

## Key Results

### 1. Sample Clustering (PCA) & Differential Expression (Volcano Plot)
![PCA Plot](plots/PCA_plot.png)
![Volcano Plot](plots/volcano_plot.png)
* *Takeaway:* Samples separated across CHCHD10 knockdown vs. control, with significantly up- and downregulated genes (padj < 0.05).

### 2. Hub-Gene Interaction Network
![Cytoscape Hub Network](plots/string_evidence_network.png)
* *Takeaway:* STRING and Cytoscape network analysis highlighted key hub genes in the interaction network.

---

## Repository Structure

```text
differential-gene-expression-using-DESeq2/
├── data/                 # Count matrix and sample metadata
├── scripts/
│   └── DESeqTutorial.R   # Main R analysis script
├── results/              # DEG tables, STRING interactions (.tsv), and Cytoscape exports
├── plots/                # PCA, Volcano plot, and Cytoscape network images
└── README.md
