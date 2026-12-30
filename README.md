# SpaPhenotyper

SpaPhenotyper maps nuclei in hematoxylin and eosin (H&E) whole-slide images, measures lymphocyte networks and stromal composition at the tumor leading edge, and assigns a spatial phenotype to each slide. This repository provides research code for nasopharyngeal carcinoma studies.

[Run a synthetic example](#quick-start) · [Analyze slides](#whole-slide-images) · [Feature definitions](docs/methods.md) · [Synora source](synora/) · [References](REFERENCES.md)

## Quick start

Run these commands from the repository root with R installed. The demonstration generates three artificial cell maps. It requires neither a GPU nor access to study data. The installer adds missing packages from CRAN to your R library.

```bash
Rscript scripts/install_dependencies.R
Rscript examples/demo.R out/demo
Rscript tests/test_rules.R
```

Open `out/demo/phenotypes.csv` to inspect the results. Choose a new output directory on each run.

| Synthetic slide | Expected output | Feature responsible |
| --- | --- | --- |
| network | SP1_lymphoid | A connected lymphocyte population |
| stromal | SP3_stromal | High stromal fraction at the leading edge |
| myeloid | SP2_myeloid | Both scores below their cutoffs |

The demo verifies code execution and branch logic. SP2 is the residual decision-tree category. The pipeline does not directly measure myeloid lineage.

## Workflow

1. **Detection.** KongNet predicts nuclei with the PanNuke and CoNIC checkpoints independently. Each PanNuke detection contributes one row. CoNIC refines the inflammatory labels.
2. **Spatial analysis.** The included Synora 1.3.0 functions identify tumor boundaries and signed distances. The study workflow triangulates all retained cells and keeps short edges between lymphocytes. Plasma cells contribute to the lymphocyte category.
3. **Assignment.** Two ordered comparisons assign a phenotype. Each output row includes the feature names, thresholds and rule.

The [study configuration](configs/study_he.csv) assigns **SP1 lymphoid** when `LSS_10 ≥ 0.325`. For lower scores, `LE_CAF_Enrichment ≥ 0.181` gives **SP3 stromal**. All other evaluable slides receive **SP2 myeloid**. Use full precision. `LSS_10` divides network lymphocytes by all retained nuclei across cell classes, after keeping the first row at each distinct centroid. `LRI_10` divides by retained lymphocytes and is reported for description only.

Use the same configuration for feature computation and assignment. The separate [scanner comparison](configs/scanner_comparison.csv) uses the same numeric cutoffs with different graph construction and stromal scoring. See [methods](docs/methods.md) for the differences. Regenerate features in a new directory when switching profiles.

## Start with a cell table

Provide one CSV per slide. For a selected region, use its cropped cell table in place of the parent table. If the table lacks a physical calibration column, supply the verified micrometers per pixel with `--default-mpp-um` for that slide. The [input contract](docs/methods.md#cell-table) describes the required columns. The following commands analyze one table and apply the study rule.

```bash
Rscript scripts/compute_he2ct_spatial_metrics.R \
  --input-file input/example.csv --thresholds configs/study_he.csv --out-dir out/spatial
Rscript scripts/assign_final_spatial_phenotypes.R \
  --input out/spatial/he2ct_slide_metrics.csv \
  --thresholds configs/study_he.csv --out out/phenotypes.csv
```

For multiple slides, replace `--input-file input/example.csv` with `--input-dir input/cells`. Files in this directory must end in `_kongnet_anchored_single_cells.csv`, `_pannuke_anchored_refined_cells.csv` or `_selected_subset.csv` and have unique slide IDs. The script writes per-slide boundary, distance, lymphocyte node and edge tables under `out/spatial/slides/`.

## Whole-slide images

Use a Linux or WSL2 environment with an NVIDIA GPU and a compatible driver. Install the R dependencies as above. Python is required for slide analysis. Run the matching tests without any images or weights.

```bash
conda env create -f environment.yml
conda activate spaphenotyper
python tests/test_matching.py
```

Obtain the two files from the [TIACentre KongNet weights repository](https://huggingface.co/TIACentre/KongNet_pretrained_weights/tree/main) under its applicable terms. Save them in `weights/` as `KongNet_PanNuke_1.pth` and `KongNet_CoNIC_1.pth`. Verify both files against the included SHA-256 digests.

```bash
(cd weights && sha256sum -c SHA256SUMS.txt)
python scripts/inspect_slide_metadata.py --input-dir input/slides --output-csv out/mpp.csv
```

Review `out/mpp.csv` before running inference. Each filename stem must have a unique `slide_id` and a positive `mpp_um_per_px`. Check both axes and the underlying image metadata. The reader uses the image metadata for patch sampling. Correcting the CSV alone only affects downstream distances. Use images with isotropic pixels. Start with one slide in the input directory and inspect the results.

```bash
bash scripts/run_pipeline.sh input/slides out/mpp.csv weights configs/study_he.csv out/run01
```

The pipeline verifies weights, records software versions, runs both models, exports the anchored tables, computes features and assigns phenotypes. The primary output is `out/run01/phenotypes.csv`. The default uses the 5 µm inflammatory matching rule. For the separate reciprocal matching procedure, see [methods](docs/methods.md#matching).

## Reproducibility and access

The R demonstration was tested with R 4.5.3, data.table 1.18.2.1, deldir 2.0.4, dbscan 1.2.4, dplyr 1.2.0, tidyr 1.3.2, purrr 1.2.1 and magrittr 2.0.4. The Python environment specifies TIAToolbox 2.0.1. The tests cover synthetic inputs and do not establish clinical performance.

The repository contains the [two Synora modules used here](synora/README.md). The complete R package is maintained in [Synora](https://github.com/GabrielJuntengLi/Synora). See [references and licensing](REFERENCES.md) for attribution.

Patient images, clinical records, slide-level results and model weights are excluded. Keep real data, generated tables, logs and manifests private. They can contain original filenames or identifying paths. Use the repository for research only.
