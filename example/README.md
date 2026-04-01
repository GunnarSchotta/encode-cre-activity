# Example run

This directory contains a worked example using `test.bed`, a set of 1,000 mm10
genomic regions (200 bp each, all on chr1).

---

## Commands

Run from inside the `example/` directory.

**Step 1 — overlap ROIs with cCREs and fetch activity data**

```bash
python ../encode_mouse_cre_activity.py \
    --regions test.bed \
    --outdir  results/step1
```

**Step 2 — aggregate and visualise**

```bash
python ../roi_activity_cluster_analysis.py \
    --roi-activity-long results/step1/roi_activity_long.tsv \
    --all-rois-bed      test.bed \
    --outdir            results/step2 \
    --allowed-sample-types  tissue \
    --allowed-life-stages   adult,embryonic
```

---

## Results summary

### Step 1

| Metric | Value |
|--------|-------|
| Input ROIs | 1,000 |
| Unique ROIs (after deduplication) | 860 |
| Overlapping cCREs found | 731 |
| Activity rows (ROI × cCRE × biosample) | 311,661 |

Key outputs in `results/step1/`:

| File | Description |
|------|-------------|
| `overlapping_ccres.tsv` | 731 cCREs that overlap at least one ROI |
| `biosample_metadata.tsv` | Biosample registry metadata |
| `roi_activity_long.tsv` | Long-format activity table (311,661 rows) |

### Step 2

Biosamples filtered to **tissue** samples at **adult** or **embryonic** life stage.

| Metric | Strict | Relaxed |
|--------|--------|---------|
| ROIs with cCRE overlap | 712 | 712 |
| ROIs with no cCRE overlap | 148 | 148 |
| **Active ROIs** | **153 (17.8 %)** | **340 (39.5 %)** |
| Overlap but inactive | 559 | 372 |

Key outputs in `results/step2/`:

| File | Description |
|------|-------------|
| `roi_activity_calls.tsv` | Per-ROI activity status (strict and relaxed) |
| `roi_basic_summary.tsv` | Per-ROI overlap counts and max Z-scores |
| `roi_annotation_group_activity.tsv` | Per-ROI × annotation-group aggregates |
| `strict/roi_annotation_group_heatmap_matrix_clustered.tsv` | Clustered grouped heatmap matrix (strict) |
| `strict/active_roi_fine_biosample_top.tsv` | Top biosamples per active ROI (strict) |
| `relaxed/` | Same outputs under the relaxed activity definition |
| `plots/strict/roi_group_activity_heatmap.png` | Clustered grouped heatmap (strict) |
| `plots/strict/fine_biosample_heatmap.png` | Fine-biosample heatmap (strict) |
| `plots/relaxed/` | Same plots under the relaxed definition |
