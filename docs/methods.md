# Methods and configuration

## Cell table

The input is one slide per CSV with one row per detected PanNuke nucleus. Include every class. For an analyzed region, supply only the selected cells and preserve the source row order.

| Column | Definition |
| --- | --- |
| slide_id | Unique filename-safe slide identifier |
| Cell_ID | Unique cell identifier. The reader also accepts pannuke_annotation_id or annotation_id and otherwise generates IDs in row order. |
| x, y | Finite centroid coordinates in source-image pixels |
| slide_mpp_um_per_px | Micrometers per source pixel. The reader also accepts slide_mpp_used or slide_mpp. |
| pannuke_raw_type | Original PanNuke class |
| pannuke_probability | PanNuke prediction probability on a 0–1 scale |
| final_cell_group | tumor, caf_like_stroma, lymphocyte, other_immune, epithelial_other or dead |

Use the parent slide calibration for unscaled crops. Supply the correct updated calibration for resampled images. In the study profile, coincident centroids contribute one cell. The first occurrence is retained for geometry and cell counting. The output records `n_input_cells`, `duplicate_centroids_removed` and the retained count `n_cells`.

## Matching

The default uses automatic tissue masking and 256 × 256 patches. KongNet_PanNuke_1 uses 0.25 µm/pixel and a 240-pixel stride. KongNet_CoNIC_1 uses 0.50 µm/pixel and a 248-pixel stride. Model coordinates map back to the source image. The PanNuke neoplastic and connective classes supply tumor and stromal cells. The stromal category is a morphology-based proxy.

For each PanNuke inflammatory nucleus, `lymphoid_positive` searches only CoNIC lymphocytes and plasma cells. The nearest eligible centroid within 5 µm, inclusive, supplies the subtype. Reciprocal matching is unnecessary for this query. An informational overlay against all CoNIC cells is also recorded. Inflammatory cells without an eligible match receive the operational label `other_immune`. Plasma cells and lymphocytes are pooled for spatial analysis.

A separate rescan procedure used reciprocal nearest neighbors across all detections within 16 source pixels. To run the equivalent distance rule at 0.244991 µm/pixel, use the following command with a compatible image. The historical implementation used FNN in R. This implementation uses SciPy and may resolve exact ties differently.

```bash
python scripts/run_kongnet_dual.py --input input/rescan.svs \
  --slide-mpp 0.244991 --output-root out/rescan \
  --pannuke-weights weights/KongNet_PanNuke_1.pth \
  --conic-weights weights/KongNet_CoNIC_1.pth \
  --inflammatory-refine-mode overall_mutual --match-radius-um 3.919856
```

Record the selected rule per slide. The repository includes no patient-to-scan mapping. The two procedures can produce different counts. Avoid treating alternative scans as independent samples.

## Spatial features

The default configuration is [study_he.csv](../configs/study_he.csv). The same configuration should be supplied to both R scripts with `--thresholds`.

### Lymphoid network score

The study pipeline constructs the Delaunay triangulation on **all retained centroids** in each overlapping tile. The tile length parameter is 500 µm, the step is 450 µm and each side has a 25 µm margin. Only edges with two lymphocyte endpoints and Euclidean length strictly below 10 µm are retained. Undirected edges are deduplicated across tiles. A network is a connected component containing at least 10 lymphocytes, including plasma cells.

Let N be the number of retained cells of every class in the analyzed region, L the number of retained lymphocytes and C the number of lymphocytes in qualifying networks.

| Feature | Formula | Use |
| --- | --- | --- |
| `LSS_10` | C / N | First decision |
| `LRI_10` | C / L | Descriptive, undefined for L = 0 |
| `LymAbund` | L / N | Descriptive |

When no networks qualify, C and LSS are zero for a nonempty region. In this release `lymphoid_network_score_10` equals `LSS_10`. Older exports could map that alias to `LRI_10`. Use the explicit `LSS_10` column and its corresponding retained cell count. In historical exports with a pre-deduplication count, N equals `cell_n - geometry_duplicate_dropped_for_deldir`.

### Leading-edge stromal enrichment

Synora uses a binary tumor indicator, radius 20 µm, nest specificity 0.25, boundary specificity 0.05, minimum nest size 5 and denoising. Signed distances use the five nearest boundary cells. Boundary distances are zero, nest distances positive and outside distances negative. The leading edge includes non-noise cells in layers −1, 0 and 1, corresponding to signed distances from −20 µm inclusive to +20 µm exclusive.

In the study profile, `LE_CAF_Raw` divides all leading-edge stromal cells by all leading-edge cells. `LE_CAF_Enrichment` uses that fraction and sets it to zero when leading-edge coverage falls below 1% of input cells. This release flags unavailable distances, fewer than five boundary cells and empty leading edges as missing for quality review. Assignment stops on missing required values by default. Review `distance_status` and `LE_metric_status`.

### Scanner comparison

Use [scanner_comparison.csv](../configs/scanner_comparison.csv) in both steps to reproduce the scanner workflow. It retains all rows, offsets coincident centroids by 0.0001 µm per rank for geometry and triangulates lymphocytes alone. It pools inner and outer boundaries. The second decision uses `LE_CAF_conf_0p5`, the fraction of all leading-edge cells that are stromal with PanNuke probability ≥0.5. In this profile the auxiliary enrichment field applies the coverage rule to that confidence-filtered fraction. Keep the two profiles separate.

## Thresholds and calibration

Apply the following rules in order to unrounded, finite study scores. Both cutoffs are inclusive.

1. Assign SP1 (lymphoid) if `LSS_10 ≥ 0.325`. This branch takes precedence when both scores are high.
2. Otherwise assign SP3 (stromal) if `LE_CAF_Enrichment ≥ 0.181`.
3. Assign SP2 (myeloid) to the remaining evaluable slides.

The configuration records the fixed H&E values in the historical field `he_transferred_cutoff`. The two rows specify the branch, feature column, cutoff and spatial profile. The study run needs no calibration fit. External feature tables must use the same definitions.

The optional calibration script fits a linear model of each H&E feature on the corresponding IMC feature using paired discovery samples. It evaluates the fit at a supplied IMC cutoff and records the coefficients and sample count. Use a calibration cohort separate from evaluation. Set the two shell variables below to the chosen IMC cutoffs. The input CSV needs slide_id and the four named features. At least 20 finite pairs per feature are required by default.

```bash
Rscript scripts/derive_he_thresholds.R --input input/paired.csv --out out/thresholds.csv \
  --mif-lymphoid-col mif_lymphoid_score --he-lymphoid-col LSS_10 \
  --mif-lymphoid-cutoff "$IMC_LYMPHOID_CUTOFF" \
  --mif-lecaf-col mif_le_caf_score --he-lecaf-col LE_CAF_Enrichment \
  --mif-lecaf-cutoff "$IMC_STROMAL_CUTOFF"
```
