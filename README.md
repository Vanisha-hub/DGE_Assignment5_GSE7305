# Differential Gene Expression Analysis (Assignment #5)

**Dataset:** GSE7305  
**Annotation Package:** hgu133plus2.db  

## Overview
This repository contains the workflow for differential gene expression (DGE) analysis of the GSE7305 microarray dataset, comparing **disease (endometriosis) vs normal endometrium**.

## Workflow
1. Load normalized data (`normalized_data.RData`).
2. Map probe IDs to gene symbols using `AnnotationDbi` (`hgu133plus2.db`).
3. Handle duplicate probes by averaging expression values.
4. Perform differential expression analysis using `Limma`.
5. Generate visualizations:
   - Volcano plot (`Volcano_DEGs.png`)  
   - Heatmap of top 25 DEGs (`Top25_DEGs_Heatmap.png`)
6. Export DEG results as CSV files:
   - `DEG_all.csv` – all significant genes  
   - `DEG_upregulated.csv` – upregulated genes  
   - `DEG_downregulated.csv` – downregulated genes  

## Files in the Repository
- `DEG Analysis.R` – Complete R script implementing the workflow  
- `DEG_all.csv` – All DEGs  
- `DEG_upregulated.csv` – Upregulated DEGs  
- `DEG_downregulated.csv` – Downregulated DEGs  
- `normalized_data.RData` – RData file with normalized expression matrix  
- `Top25_DEGs_Heatmap.png` – Heatmap of top 25 DEGs  
- `Volcano_DEGs.png` – Volcano plot of DEGs  

## Summary of Results
- **Upregulated genes:** 5335  
- **Downregulated genes:** 3931  
- Multiple probes mapping to the same gene were averaged.  
- Contrast performed: disease vs normal.

## Contact
**Author:** Vanisha Sharma  
**Email:** vanisha0209@gmail.com
