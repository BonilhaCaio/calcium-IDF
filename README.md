# calcium-IDF

R implementation of the calcium-associated module scoring and operational
niche classification used in **Psoriatic calcium-defined niche states define
an epidermal axis of clinical disease burden**, by Caio Santos Bonilha.

## Script

`calcium_IDF.R` contains the complete gene lists, inverse detection
frequency weighting, winsorisation, module scoring, calcium-derived
readouts, 75th-percentile reference thresholds and four-state classification.
It includes sample-level niche-burden summaries with zero burden for absent
states and functions for the count-based PBMC procedure.

GSE202011 provides the executable spatial reference workflow. The reusable
spatial scoring functions also accept the prepared expression matrix from
GSE206391. PBMC functions preserve the distinct weighting and aggregation
procedures used for GSE194315.

## Use

Requirements are R, Seurat v5, Matrix, dplyr, tibble and tidyr.

Load the prepared GSE202011 Seurat object as `obj`, with log-normalised
expression in the Spatial assay data layer. Required metadata fields are
`orig.ident` for tissue-section identifiers, `status_use` for HC, PsO NL,
PsO L, PsA NL or PsA L, and `Region2` for dermis or epidermis.

```r
source("calcium_IDF.R")
```

Principal outputs are `module_scores`, `module_coverage`, `idf_spot_results`,
`idf_thresholds` and `idf_sample_layer_summary`. Scores and niche labels are
added to `obj` metadata. Calcium handling uses the 70-gene union directly,
and inflammatory output uses its 21-gene list.

For alternative spatial thresholds, reuse the prepared input with
`run_calcium_spatial_reference(obj, calcium_quantile = 0.70,
inflammatory_quantile = 0.70)`.

The PBMC scorer accepts a prepared gene-by-cell RNA count matrix across the
CD45-positive RNA cell universe, retaining NA for genes unavailable in a source
layer. The PBMC classifier accepts `cell`, `donor_id`, `disease_norm`, `lineage`,
`calcium_score` and `inflam_score` fields and calculates lineage-specific
thresholds and donor-level state frequencies. Input preparation supplies the
original identifiers, clinical annotations and tissue or protein-gated lineage
labels.

## Public datasets

- [GSE206391](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206391)
- [GSE202011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202011)
- [GSE194315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE194315)
