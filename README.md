# calcium-IDF

R implementation of the inverse detection frequency (IDF)-weighted module-scoring procedure used to quantify calcium-associated inflammatory programmes in psoriasis transcriptomic datasets.

The implementation includes IDF weighting, module definitions, module-score calculation, calcium-handling and inflammatory-output scores, derived calcium readouts, and the thresholds used for niche classification.

GSE202011 is provided as the reference implementation. The spatial scoring procedure also applies to GSE206391 at the Visium-spot level, and the script includes the count-based scoring procedure used for GSE194315 at the single-cell level following dataset-specific preparation of the RNA expression matrices.

## Requirements

The reference implementation uses R with the Seurat, Matrix, dplyr, tibble and tidyr packages.

## Script

`calcium_IDF.R` contains the IDF-weighted module-scoring procedure and downstream niche classification.

## Data availability

The datasets analysed in the study are publicly available through GEO under accession numbers GSE206391, GSE202011 and GSE194315.
