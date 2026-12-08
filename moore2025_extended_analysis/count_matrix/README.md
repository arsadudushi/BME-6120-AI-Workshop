# Unsupervised cfRNA patient subtyping

Run from this directory:

```bash
python analyze_subtypes.py
```

The script uses the paper's provided cf-normalized, TMM-scaled matrix at
`../2024_ngolab_cfRNA/Analysis_Scripts/normalized_pdac_genecount.csv.gz` when
available. If that file is absent, it uses the downloaded raw count matrix and
applies CPM normalization. It log-transforms expression, selects the most
variable genes, performs PCA, and selects the cluster count with the highest
silhouette score among `k=2..6` using k-means. Clinical labels are not used to
fit PCA or choose clusters; they are used afterward to interpret the clusters.

Outputs are written to `subtyping_results/`:

- `patient_subtyping_pca.png` and `.pdf`: PCA colored by inferred cluster,
  diagnosis, and cohort.
- `pca_coordinates_and_clusters.csv`: patient-level PCA coordinates, cluster,
  and available metadata.
- `silhouette_scores.csv`: score for each candidate cluster count.
- `cluster_metadata_associations.csv`: permutation tests for categorical
  metadata and a Kruskal-Wallis test for CA19-9, with Benjamini-Hochberg
  q-values.

Treat the clusters as exploratory, not as validated patient subtypes. In
particular, check whether they track CEDAR/BCC cohort membership before
interpreting them biologically; a cohort association may reflect technical
differences. Clinical categories can also be small, and public metadata does
not include patient sex and reports age in bins.

## Mapping cfRNA markers to tumor cell types

Run:

```bash
python map_markers_to_cells.py
```

The script reproduces the original CEDAR training-set PDAC-versus-control
Wilcoxon/FDR feature selection, then downloads the two processed single-cell
expression matrices for PDAC-A and PDAC-B from [GEO GSE111672](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111672).
The matrices include author-provided cell-type labels. It reports mean
log-normalized expression and the percentage of cells expressing each
significant Moore marker in each annotated cell type. Cell types with fewer
than 10 cells are omitted by default; change this with `--min-cells`.
The Moore-provided normalized matrix is used when present; otherwise, the
script uses CPM-normalized raw counts, which may produce a different marker
list.

The script also downloads six spatial sections from PDAC-A and PDAC-B. It maps
selected markers (SERPINA1, CRP, and CD37 when available) to the spot-coordinate
grids and normalizes counts per spot. Outputs are written to
`cell_source_results/`:

- `moore_markers_by_cell_type.png`: dot plot; color shows mean expression and
  dot size shows the percentage of cells with detected expression.
- `moore_markers_spatial_maps.png`: spot-level expression maps across six
  spatial sections, with one panel per marker and section.
- `marker_expression_by_cell_type.csv`: plotted values, cell counts, and
  Moore marker statistics.
- `spatial_marker_expression.csv`: normalized marker expression and spatial
  coordinates for each spot.
- `moore_training_markers.csv`: CEDAR training-set differential-expression
  results used for the mapping.

The downloaded GEO files are held in a temporary directory and removed after
the run. Expression in tumor tissue suggests a possible cellular or spatial
source but does not prove that the cell type releases the same RNA into plasma.
