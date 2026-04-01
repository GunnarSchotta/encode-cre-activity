# ENCODE cCRE Activity Pipeline

A two-script pipeline for characterising ENCODE cis-Regulatory Element (cCRE)
activity across user-defined genomic regions of interest (ROIs).  Supports mouse (mm10) and human (hg38) assemblies.  Activity data are
retrieved from the [SCREEN](https://screen.encodeproject.org/) GraphQL API and
summarised into biosample-grouped heatmaps with per-ROI activity calls.

---

## Overview

```
User BED (mm10 ROIs)
        │
        ▼
┌──────────────────────────────────┐
│  encode_mouse_cre_activity.py    │  Step 1 — overlap & API query
│                                  │
│  • Intersects ROIs with mm10     │
│    cCRE registry (ENCODE V4)     │
│  • Queries SCREEN GraphQL API    │
│    for per-biosample Z-scores    │
│  • Classifies activity state     │
│    (strict and relaxed)          │
└──────────────┬───────────────────┘
               │  roi_activity_long.tsv
               ▼
┌──────────────────────────────────┐
│  roi_activity_cluster_analysis.py│  Step 2 — aggregation & visualisation
│                                  │
│  • Filters biosamples by type    │
│    and life stage                │
│  • Groups into annotation        │
│    categories                    │
│  • Calls ROI activity status     │
│  • Generates clustered heatmaps  │
└──────────────────────────────────┘
```

---

## Requirements

| Package      | Tested version |
|-------------|---------------|
| Python       | ≥ 3.9         |
| pandas       | ≥ 1.5         |
| numpy        | ≥ 1.23        |
| requests     | ≥ 2.28        |
| matplotlib   | ≥ 3.6         |
| seaborn      | ≥ 0.12 *(optional — used for `clustermap`; a basic fallback is used if absent)* |

Install dependencies:

```bash
pip install pandas numpy requests matplotlib seaborn
```

---

## Quick start

### Step 1 — Overlap ROIs with cCREs and fetch activity

```bash
python encode_mouse_cre_activity.py \
    --regions  my_regions.bed \
    --outdir   results/step1
```

This downloads the cCRE registry BED for the chosen assembly on first run
(cached in `results/step1/cache/`), intersects it with `my_regions.bed`, and
queries the SCREEN API for biosample-specific DNase, ATAC, H3K4me3, H3K27ac,
and CTCF Z-scores for every overlapping cCRE.  Results are cached per-accession
so that re-runs only fetch missing data.

Use `--assembly` to switch genome build (default: `mm10`):

```bash
python encode_mouse_cre_activity.py \
    --regions  my_regions.bed \
    --assembly hg38 \
    --outdir   results/step1
```

Key output: `results/step1/roi_activity_long.tsv`

### Step 2 — Aggregate and visualise

```bash
python roi_activity_cluster_analysis.py \
    --roi-activity-long  results/step1/roi_activity_long.tsv \
    --all-rois-bed       my_regions.bed \
    --outdir             results/step2
```

Key outputs:
- `results/step2/roi_activity_calls.tsv` — per-ROI activity status (strict and relaxed)
- `results/step2/plots/strict/roi_group_activity_heatmap.png`
- `results/step2/plots/strict/fine_biosample_heatmap.png`
- `results/step2/plots/relaxed/` — same plots under the relaxed activity definition

---

## Script reference

### `encode_mouse_cre_activity.py`

| Argument | Default | Description |
|----------|---------|-------------|
| `--regions` | *required* | Input BED file of ROIs |
| `--outdir` | *required* | Output directory |
| `--assembly` | `mm10` | Genome assembly: `mm10` (mouse) or `hg38` (human) |
| `--ccre-bed` | *(auto-download)* | Path to a local cCRE BED file (skips auto-download) |
| `--min-overlap-bp` | `1` | Minimum overlap in bp |
| `--min-query-frac` | `0.0` | Minimum fraction of query interval that must overlap |
| `--min-ccre-frac` | `0.0` | Minimum fraction of cCRE that must overlap |
| `--activity-threshold` | `1.64` | Z-score threshold for calling high signal |
| `--workers` | `4` | Concurrent API threads |
| `--max-ccres` | *(none)* | Debug cap on the number of cCREs queried |
| `--write-intermediates` | off | Write supplementary TSVs (`roi_vs_ccre.tsv`, `ccre_activity_long.tsv`, `roi_biosample_summary.tsv`, `roi_biosample_top.tsv`) |

#### Output files (always written)

| File | Description |
|------|-------------|
| `overlapping_ccres.tsv` | Unique cCREs overlapping the input ROIs |
| `biosample_metadata.tsv` | Biosample registry metadata from SCREEN |
| `roi_activity_long.tsv` | Long-format table: one row per ROI × cCRE × biosample with all Z-scores and activity classifications |

---

### `roi_activity_cluster_analysis.py`

| Argument | Default | Description |
|----------|---------|-------------|
| `--roi-activity-long` | *required* | Path to `roi_activity_long.tsv` from Step 1 |
| `--outdir` | *required* | Output directory |
| `--all-rois-bed` | *(none)* | Original ROI BED; if provided, ROIs with no cCRE overlap are included in `roi_activity_calls.tsv` with status `no_overlap` |
| `--allowed-sample-types` | `tissue` | Comma-separated `biosample_sampleType` values to keep; use `all` to disable |
| `--allowed-life-stages` | `adult,embryonic` | Comma-separated `biosample_lifeStage` values to keep; use `all` to disable |
| `--group-by` | `biosample_ontology,biosample_lifeStage,biosample_sampleType` | Columns used to define annotation groups |
| `--roi-active-threshold` | `0.10` | Minimum fraction of overlapping cCREs that must be active in at least one biosample for the ROI to be called active |
| `--heatmap-value` | `max_ca_z` | Value displayed in the grouped heatmap (`max_ca_z`, `max_h3k27ac_z`, etc.) |
| `--fine-heatmap-value` | `max_ca_z` | Value displayed in the fine-biosample heatmap |
| `--top-n-fine-biosamples` | `20` | Top N biosamples to report per active ROI in the summary table |
| `--top-n-fine-heatmap-biosamples` | `80` | Number of globally top-ranked biosamples shown in the fine heatmap |
| `--fine-heatmap-top-fraction` | `0.10` | Top fraction of ROI values per biosample used for global ranking |
| `--list-filter-options` | off | Print available biosample filter values and exit |
| `--write-intermediates` | off | Write additional TSVs: full biosample pivot matrix and pre-clustering heatmap matrix per mode |

#### Output files (always written)

| File | Description |
|------|-------------|
| `roi_basic_summary.tsv` | Per-ROI overlap counts and max Z-scores |
| `roi_annotation_group_activity.tsv` | Per-ROI × annotation-group activity aggregates |
| `roi_annotation_group_heatmap_matrix.tsv` | Grouped heatmap matrix, all ROIs (pre-clustering) |
| `roi_activity_calls.tsv` | Per-ROI activity status: `active`, `overlap_inactive`, or `no_overlap` (strict and relaxed) |
| `analysis_overview.tsv` | High-level counts and run parameters |
| `{strict,relaxed}/roi_annotation_group_heatmap_matrix_clustered.tsv` | Grouped matrix restricted to active ROIs, row/col ordered by clustering |
| `{strict,relaxed}/active_roi_fine_biosample_summary.tsv` | Per-ROI × biosample activity summary for active ROIs |
| `{strict,relaxed}/active_roi_fine_biosample_top.tsv` | Top N biosamples per active ROI |
| `{strict,relaxed}/active_roi_fine_biosample_heatmap_biosample_ranking.tsv` | Global biosample ranking scores |
| `{strict,relaxed}/active_roi_fine_biosample_heatmap_matrix_clustered.tsv` | Fine-grained heatmap matrix (top-N biosamples), row/col ordered by clustering |
| `plots/{strict,relaxed}/roi_group_activity_heatmap.png` | Clustered grouped heatmap |
| `plots/{strict,relaxed}/fine_biosample_heatmap.png` | Clustered fine-biosample heatmap |

---

## Activity definitions

Two parallel classifications are produced for every cCRE × biosample pair.  
Each state is labelled with whether it is counted as **active** (`is_active_cre = True`) for the purpose of ROI-level activity calls.

**Strict** — a cCRE is active only when chromatin accessibility is high (DNase or ATAC Z-score > threshold) **and** at least one histone mark is above threshold. CTCF binding alone — even with high accessibility — is **not** sufficient:

| State | Criteria | Active? |
|-------|----------|---------|
| `promoter_like` | high CA + high H3K4me3 | **yes** |
| `enhancer_like` | high CA + high H3K27ac | **yes** |
| `promoter_and_enhancer_marks` | high CA + high H3K4me3 + high H3K27ac | **yes** |
| `ctcf_bound` | high CA + high CTCF (no histone mark) | no |
| `accessible_only` | high CA only | no |
| `low_CA_ctcf` | low CA + high CTCF | no |
| `low_CA` | all scores below threshold | no |

**Relaxed** — extends the strict definition by also calling histone-only regions (no accessibility signal required) as active.

Default Z-score threshold: **1.64** (≈ 95th percentile of a standard normal distribution).

---

## Caching

Step 1 writes API responses to `<outdir>/cache/activity/<accession>.json`.
Subsequent runs reuse cached files, making it safe to interrupt and restart
without re-querying already-retrieved cCREs.  To force a full re-fetch, delete
the cache directory.

---

## Notes

- Input BED files must use the **mm10** assembly.
- The BED name field (column 4) is used as `query_id`; regions without names
  are assigned sequential IDs (`region_000001`, `region_000002`, …).
- Step 2 can be re-run with different filtering or visualisation parameters
  (`--allowed-sample-types`, `--heatmap-value`, etc.) without re-running Step 1.
- Use `--list-filter-options` to inspect available biosample values before
  choosing filter arguments.
