#!/usr/bin/env python3
"""
Aggregate ENCODE cCRE activity from roi_activity_long.tsv into biosample groups,
call per-ROI activity status (strict and relaxed), and generate clustered heatmaps.
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

try:
    import seaborn as sns
except Exception:
    sns = None


SCORE_COLUMNS = ["dnase_z", "atac_z", "ca_z", "h3k4me3_z", "h3k27ac_z", "ctcf_z"]


class WorkflowError(RuntimeError):
    pass


# -----------------------------------------------------------------------------
# Utilities
# -----------------------------------------------------------------------------

def log(message: str) -> None:
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {message}", file=sys.stderr, flush=True)


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, sep="\t", index=False, na_rep="NA")


def _coerce_bool(value: object) -> bool:
    if isinstance(value, bool):
        return value
    if pd.isna(value):
        return False
    return str(value).strip().lower() in {"1", "true", "t", "yes", "y"}


def _parse_csv_arg(value: str) -> Optional[List[str]]:
    if str(value).strip().lower() == "all":
        return None
    items = [x.strip() for x in str(value).split(",") if x.strip()]
    return items or None


def _safe_ratio(numerator: pd.Series, denominator: pd.Series) -> pd.Series:
    return np.where(denominator > 0, numerator / denominator, 0.0)


# -----------------------------------------------------------------------------
# Arguments
# -----------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Cluster ROI activity profiles from roi_activity_long.tsv")
    p.add_argument("--roi-activity-long", required=True, help="Path to roi_activity_long.tsv")
    p.add_argument(
        "--all-rois-bed",
        default=None,
        help="Optional original ROI BED file. If provided, no-overlap ROIs are restored for final counts.",
    )
    p.add_argument("--outdir", required=True, help="Output directory")

    p.add_argument(
        "--allowed-sample-types",
        default="tissue",
        help=(
            "Comma-separated biosample_sampleType values to keep. Use 'all' to disable filtering. "
            "Default: tissue"
        ),
    )
    p.add_argument(
        "--allowed-life-stages",
        default="adult,embryonic",
        help=(
            "Comma-separated biosample_lifeStage values to keep. Use 'all' to disable filtering. "
            "Default: adult,embryonic"
        ),
    )
    p.add_argument(
        "--group-by",
        default="biosample_ontology,biosample_lifeStage,biosample_sampleType",
        help="Comma-separated annotation columns used to define high-level biosample groups",
    )
    p.add_argument(
        "--list-filter-options",
        action="store_true",
        help=(
            "Print available values and counts for biosample_sampleType, biosample_lifeStage, and "
            "biosample_ontology from roi_activity_long.tsv, then exit."
        ),
    )

    p.add_argument(
        "--roi-active-threshold",
        type=float,
        default=0.10,
        help=(
            "Minimum fraction of overlapping cCREs that must be active anywhere for the ROI to be called active. "
            "Example: 0.10 means at least 10%% of overlapping cCREs show active support somewhere."
        ),
    )
    p.add_argument(
        "--heatmap-value",
        choices=[
            "mean_ca_z",
            "max_ca_z",
            "mean_h3k27ac_z",
            "max_h3k27ac_z",
            "mean_h3k4me3_z",
            "max_h3k4me3_z",
        ],
        default="max_ca_z",
        help=(
            "Intensity value to display in the grouped heatmap. Default: max_ca_z. "
            "The grouped heatmap is clustered directly on this displayed intensity matrix."
        ),
    )

    p.add_argument(
        "--top-n-fine-biosamples",
        type=int,
        default=20,
        help="For each active ROI, report the top N fine-grained biosamples by intensity summary",
    )
    p.add_argument(
        "--top-n-fine-heatmap-biosamples",
        type=int,
        default=80,
        help=(
            "Number of globally top-ranked biosamples to include in the fine-grained heatmap. "
            "Ranking is based on the selected fine heatmap value across active ROIs."
        ),
    )
    p.add_argument(
        "--fine-heatmap-value",
        choices=["max_ca_z", "max_h3k27ac_z", "max_h3k4me3_z", "max_ctcf_z"],
        default="max_ca_z",
        help="Intensity value to display in the fine-grained biosample heatmap",
    )
    p.add_argument(
        "--fine-heatmap-top-fraction",
        type=float,
        default=0.10,
        help="Top fraction of ROI values per biosample used for ranking (e.g. 0.10 = top 10 percent)",
    )
    p.add_argument(
        "--write-intermediates",
        action="store_true",
        help=(
            "Write additional intermediate output files not required for plots: "
            "active_roi_fine_biosample_matrix.tsv (full pivot, all biosamples) and "
            "active_roi_fine_biosample_heatmap_matrix.tsv (pre-clustering top-N matrix) per mode."
        ),
    )
    return p.parse_args()


# -----------------------------------------------------------------------------
# Reading / filtering
# -----------------------------------------------------------------------------

def read_roi_activity_long(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", na_values=["NA", "", "nan", "NaN", "None", "null"])
    required = [
        "query_id",
        "query_name",
        "query_chrom",
        "query_start",
        "query_end",
        "ccre_accession",
        "biosample_name",
        "biosample_ontology",
        "biosample_lifeStage",
        "biosample_sampleType",
        "activity_state",
        "is_accessible",
        "is_active_cre",
    ]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise WorkflowError(f"Missing required columns in roi_activity_long.tsv: {missing}")

    for col in SCORE_COLUMNS:
        if col not in df.columns:
            df[col] = np.nan
        df[col] = pd.to_numeric(df[col], errors="coerce")

    if "is_active_cre_relaxed" not in df.columns:
        df["is_active_cre_relaxed"] = False

    for col in ["is_accessible", "is_active_cre", "is_active_cre_relaxed"]:
        df[col] = df[col].map(_coerce_bool)

    for col in [
        "biosample_name",
        "biosample_ontology",
        "biosample_lifeStage",
        "biosample_sampleType",
        "activity_state",
        "query_id",
        "query_name",
        "ccre_accession",
    ]:
        df[col] = df[col].fillna("unknown").astype(str)

    return df


def read_all_rois_bed(path: Path) -> pd.DataFrame:
    rows: List[Dict[str, object]] = []
    with path.open("r", encoding="utf-8") as handle:
        for idx, line in enumerate(handle, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                continue
            chrom = fields[0]
            try:
                start = int(fields[1])
                end = int(fields[2])
            except ValueError:
                continue
            if end <= start:
                continue
            name = fields[3] if len(fields) >= 4 and fields[3] else f"region_{idx:06d}"
            rows.append(
                {
                    "query_id": str(name),
                    "query_name": str(name),
                    "query_chrom": chrom,
                    "query_start": start,
                    "query_end": end,
                    "query_width": end - start,
                }
            )
    if not rows:
        raise WorkflowError(f"No valid ROI intervals found in BED file: {path}")
    return pd.DataFrame(rows).drop_duplicates(subset=["query_id"]).reset_index(drop=True)


def filter_biosamples(
    df: pd.DataFrame,
    allowed_sample_types: Optional[Sequence[str]] = None,
    allowed_life_stages: Optional[Sequence[str]] = None,
) -> pd.DataFrame:
    out = df.copy()
    if allowed_sample_types is not None:
        allowed = {str(x).strip().lower() for x in allowed_sample_types if str(x).strip()}
        out = out[out["biosample_sampleType"].astype(str).str.strip().str.lower().isin(allowed)]
    if allowed_life_stages is not None:
        allowed = {str(x).strip().lower() for x in allowed_life_stages if str(x).strip()}
        out = out[out["biosample_lifeStage"].astype(str).str.strip().str.lower().isin(allowed)]
    return out


def list_filter_options(df: pd.DataFrame) -> None:
    cols = ["biosample_sampleType", "biosample_lifeStage", "biosample_ontology"]
    for col in cols:
        vals = (
            df[col]
            .dropna()
            .astype(str)
            .str.strip()
            .replace("", np.nan)
            .dropna()
            .value_counts()
            .sort_index()
        )
        print(f"\n{col} ({len(vals)} values):")
        for label, count in vals.items():
            print(f"  {label}\t{count}")


def add_group_labels(df: pd.DataFrame, group_cols: Sequence[str]) -> pd.DataFrame:
    out = df.copy()
    for col in group_cols:
        if col not in out.columns:
            raise WorkflowError(f"Grouping column not found: {col}")
        out[col] = out[col].fillna("unknown").astype(str)
    out["annotation_group"] = out[group_cols].agg(" | ".join, axis=1)
    return out


# -----------------------------------------------------------------------------
# Aggregation
# -----------------------------------------------------------------------------

def summarize_query_basics(df: pd.DataFrame) -> pd.DataFrame:
    grouped = (
        df.groupby(["query_id", "query_name", "query_chrom", "query_start", "query_end"], dropna=False)
        .agg(
            overlapping_ccres=("ccre_accession", "nunique"),
            biosamples_total=("biosample_name", "nunique"),
            annotation_groups_total=("annotation_group", "nunique"),
            accessible_rows=("is_accessible", "sum"),
            active_rows=("is_active_cre", "sum"),
            active_rows_relaxed=("is_active_cre_relaxed", "sum"),
            max_ca_z=("ca_z", "max"),
            max_h3k27ac_z=("h3k27ac_z", "max"),
            max_h3k4me3_z=("h3k4me3_z", "max"),
            max_ctcf_z=("ctcf_z", "max"),
        )
        .reset_index()
    )
    grouped["any_accessible"] = grouped["accessible_rows"] > 0
    grouped["any_active_cre"] = grouped["active_rows"] > 0
    grouped["any_active_cre_relaxed"] = grouped["active_rows_relaxed"] > 0
    return grouped


def aggregate_roi_group_activity(df: pd.DataFrame) -> pd.DataFrame:
    def frac_true(series: pd.Series) -> float:
        s = series.fillna(False).astype(bool)
        return float(s.mean()) if len(s) else 0.0

    grouped = (
        df.groupby(
            [
                "query_id",
                "query_name",
                "query_chrom",
                "query_start",
                "query_end",
                "annotation_group",
                "biosample_ontology",
                "biosample_lifeStage",
                "biosample_sampleType",
            ],
            dropna=False,
        )
        .agg(
            rows_total=("ccre_accession", "size"),
            biosamples_in_group=("biosample_name", "nunique"),
            overlapping_ccres_in_group=("ccre_accession", "nunique"),
            frac_accessible=("is_accessible", frac_true),
            frac_active_cre=("is_active_cre", frac_true),
            frac_active_cre_relaxed=("is_active_cre_relaxed", frac_true),
            max_ca_z=("ca_z", "max"),
            mean_ca_z=("ca_z", "mean"),
            max_h3k27ac_z=("h3k27ac_z", "max"),
            mean_h3k27ac_z=("h3k27ac_z", "mean"),
            max_h3k4me3_z=("h3k4me3_z", "max"),
            mean_h3k4me3_z=("h3k4me3_z", "mean"),
            max_ctcf_z=("ctcf_z", "max"),
            mean_ctcf_z=("ctcf_z", "mean"),
        )
        .reset_index()
    )

    active_ccre_group = (
        df.groupby(["query_id", "annotation_group", "ccre_accession"], dropna=False)["is_active_cre"]
        .max()
        .reset_index(name="ccre_active_anywhere_in_group")
    )
    ccre_group_cov = (
        active_ccre_group.groupby(["query_id", "annotation_group"], dropna=False)
        .agg(
            n_ccres_active_anywhere_in_group=("ccre_active_anywhere_in_group", "sum"),
            overlapping_ccres_total=("ccre_accession", "nunique"),
        )
        .reset_index()
    )
    ccre_group_cov["frac_ccres_active_anywhere_in_group"] = _safe_ratio(
        ccre_group_cov["n_ccres_active_anywhere_in_group"],
        ccre_group_cov["overlapping_ccres_total"],
    )

    active_ccre_global = (
        df.groupby(["query_id", "ccre_accession"], dropna=False)["is_active_cre"]
        .max()
        .reset_index(name="ccre_active_anywhere")
    )
    global_cov = (
        active_ccre_global.groupby("query_id", dropna=False)
        .agg(
            n_overlapping_ccres=("ccre_accession", "nunique"),
            n_ccres_active_anywhere_global=("ccre_active_anywhere", "sum"),
        )
        .reset_index()
    )
    global_cov["frac_ccres_active_anywhere_global"] = _safe_ratio(
        global_cov["n_ccres_active_anywhere_global"],
        global_cov["n_overlapping_ccres"],
    )

    active_ccre_global_relaxed = (
        df.groupby(["query_id", "ccre_accession"], dropna=False)["is_active_cre_relaxed"]
        .max()
        .reset_index(name="ccre_active_anywhere_relaxed")
    )
    global_cov_relaxed = (
        active_ccre_global_relaxed.groupby("query_id", dropna=False)
        .agg(
            n_overlapping_ccres_relaxed=("ccre_accession", "nunique"),
            n_ccres_active_anywhere_global_relaxed=("ccre_active_anywhere_relaxed", "sum"),
        )
        .reset_index()
    )
    global_cov_relaxed["frac_ccres_active_anywhere_global_relaxed"] = _safe_ratio(
        global_cov_relaxed["n_ccres_active_anywhere_global_relaxed"],
        global_cov_relaxed["n_overlapping_ccres_relaxed"],
    )

    grouped = grouped.merge(
        ccre_group_cov[
            [
                "query_id",
                "annotation_group",
                "n_ccres_active_anywhere_in_group",
                "overlapping_ccres_total",
                "frac_ccres_active_anywhere_in_group",
            ]
        ],
        on=["query_id", "annotation_group"],
        how="left",
    )
    grouped = grouped.merge(global_cov, on="query_id", how="left")
    grouped = grouped.merge(global_cov_relaxed, on="query_id", how="left")

    fill_zero_cols = [
        "n_ccres_active_anywhere_in_group",
        "overlapping_ccres_total",
        "frac_ccres_active_anywhere_in_group",
        "n_overlapping_ccres",
        "n_ccres_active_anywhere_global",
        "frac_ccres_active_anywhere_global",
        "n_overlapping_ccres_relaxed",
        "n_ccres_active_anywhere_global_relaxed",
        "frac_ccres_active_anywhere_global_relaxed",
    ]
    grouped[fill_zero_cols] = grouped[fill_zero_cols].fillna(0)

    grouped["group_activity_density_score"] = grouped["frac_active_cre"]
    return grouped


def build_roi_feature_matrix(group_df: pd.DataFrame, feature_col: str, fill_missing: bool = True) -> pd.DataFrame:
    if feature_col not in group_df.columns:
        raise WorkflowError(f"Requested feature column not found for matrix building: {feature_col}")
    matrix = (
        group_df.pivot_table(
            index="query_id",
            columns="annotation_group",
            values=feature_col,
            aggfunc="max",
        )
        .sort_index(axis=0)
        .sort_index(axis=1)
    )
    if fill_missing:
        matrix = matrix.fillna(0)
    return matrix


def filter_sparse_rois(matrix: pd.DataFrame, min_nonzero_features: int) -> pd.DataFrame:
    keep = (matrix > 0).sum(axis=1) >= min_nonzero_features
    return matrix.loc[keep].copy()


def call_roi_active(group_df: pd.DataFrame, roi_active_threshold: float) -> pd.DataFrame:
    out = (
        group_df.groupby("query_id", dropna=False)
        .agg(
            total_groups=("annotation_group", "nunique"),
            frac_ccres_active_anywhere_global=("frac_ccres_active_anywhere_global", "max"),
            frac_ccres_active_anywhere_global_relaxed=("frac_ccres_active_anywhere_global_relaxed", "max"),
            frac_active_rows_global=("frac_active_cre", "mean"),
            frac_active_rows_global_relaxed=("frac_active_cre_relaxed", "mean"),
        )
        .reset_index()
    )
    out["roi_has_any_active_ccre"] = out["frac_ccres_active_anywhere_global"] > 0
    out["roi_is_active"] = out["frac_ccres_active_anywhere_global"] >= roi_active_threshold
    out["roi_has_any_active_ccre_relaxed"] = out["frac_ccres_active_anywhere_global_relaxed"] > 0
    out["roi_is_active_relaxed"] = out["frac_ccres_active_anywhere_global_relaxed"] >= roi_active_threshold
    return out


# -----------------------------------------------------------------------------
# Fine-grained biosample follow-up
# -----------------------------------------------------------------------------

def summarize_active_roi_biosamples(
    df: pd.DataFrame,
    active_rois: Sequence[str],
    top_n: int,
    value_col: str,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sub = df[df["query_id"].isin(set(active_rois))].copy()
    if sub.empty:
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()

    summary = (
        sub.groupby(
            [
                "query_id",
                "query_name",
                "query_chrom",
                "query_start",
                "query_end",
                "biosample_name",
                "biosample_ontology",
                "biosample_lifeStage",
                "biosample_sampleType",
            ],
            dropna=False,
        )
        .agg(
            overlapping_ccres=("ccre_accession", "nunique"),
            frac_accessible=("is_accessible", lambda s: float(pd.Series(s).fillna(False).astype(bool).mean())),
            frac_active_cre=("is_active_cre", lambda s: float(pd.Series(s).fillna(False).astype(bool).mean())),
            frac_active_cre_relaxed=("is_active_cre_relaxed", lambda s: float(pd.Series(s).fillna(False).astype(bool).mean())),
            max_ca_z=("ca_z", "max"),
            max_h3k27ac_z=("h3k27ac_z", "max"),
            max_h3k4me3_z=("h3k4me3_z", "max"),
            max_ctcf_z=("ctcf_z", "max"),
        )
        .reset_index()
    )

    sort_cols = ["query_id", value_col, "biosample_name"]
    ascending = [True, False, True]
    summary = summary.sort_values(sort_cols, ascending=ascending).reset_index(drop=True)

    top_parts = [subdf.head(top_n) for _, subdf in summary.groupby("query_id", sort=False)]
    top_df = pd.concat(top_parts, ignore_index=True) if top_parts else pd.DataFrame()

    fine_matrix = (
        summary.pivot_table(
            index="query_id",
            columns="biosample_name",
            values=value_col,
            aggfunc="max",
        )
        .sort_index(axis=0)
        .sort_index(axis=1)
    )
    return summary, top_df, fine_matrix


# -----------------------------------------------------------------------------
# Heatmap color scaling
# -----------------------------------------------------------------------------

ENCODE_ACTIVITY_Z_THRESHOLD = 1.64


def get_heatmap_threshold(value_label: str) -> Optional[float]:
    assay_thresholds = {
        "mean_ca_z": ENCODE_ACTIVITY_Z_THRESHOLD,
        "max_ca_z": ENCODE_ACTIVITY_Z_THRESHOLD,
        "mean_h3k27ac_z": ENCODE_ACTIVITY_Z_THRESHOLD,
        "max_h3k27ac_z": ENCODE_ACTIVITY_Z_THRESHOLD,
        "mean_h3k4me3_z": ENCODE_ACTIVITY_Z_THRESHOLD,
        "max_h3k4me3_z": ENCODE_ACTIVITY_Z_THRESHOLD,
        "max_ctcf_z": ENCODE_ACTIVITY_Z_THRESHOLD,
        "mean_ctcf_z": ENCODE_ACTIVITY_Z_THRESHOLD,
    }
    return assay_thresholds.get(value_label)


def get_heatmap_norm(matrix: pd.DataFrame, value_label: str) -> Optional[TwoSlopeNorm]:
    threshold = get_heatmap_threshold(value_label)
    if threshold is None or matrix.empty:
        return None
    values = pd.to_numeric(matrix.to_numpy().ravel(), errors="coerce")
    values = values[np.isfinite(values)]
    if values.size == 0:
        return None
    vmin = float(values.min())
    vmax = float(values.max())
    if threshold <= vmin:
        vmin = threshold - max(1e-6, 0.05 * max(1.0, abs(vmax - threshold)))
    if threshold >= vmax:
        vmax = threshold + max(1e-6, 0.05 * max(1.0, abs(threshold - vmin)))
    return TwoSlopeNorm(vmin=vmin, vcenter=threshold, vmax=vmax)


def get_heatmap_cbar_label(value_label: str) -> str:
    threshold = get_heatmap_threshold(value_label)
    if threshold is None:
        return value_label
    return f"{value_label} (neutral at {threshold:.2f})"


# -----------------------------------------------------------------------------
# Plotting — clustering and figure generation in a single pass
# -----------------------------------------------------------------------------

def save_cluster_heatmap(matrix: pd.DataFrame, outpath: Path, value_label: str) -> pd.DataFrame:
    """Cluster, plot, and save a grouped-biosample heatmap in one sns.clustermap call.

    Returns the row/col-ordered DataFrame for TSV export.  Returns an empty
    DataFrame (without writing a file) if the matrix is empty after filtering.
    """
    if matrix.empty:
        return matrix

    row_has_signal = matrix.notna().any(axis=1)
    col_has_signal = matrix.notna().any(axis=0)
    matrix = matrix.loc[row_has_signal, col_has_signal].copy()
    if matrix.empty:
        return matrix

    n_rows, n_cols = matrix.shape
    fig_w = max(12, min(40, 0.45 * n_cols))
    fig_h = max(10, min(36, 0.025 * n_rows + 4))
    norm = get_heatmap_norm(matrix, value_label)
    cbar_label = get_heatmap_cbar_label(value_label)
    can_cluster = n_rows >= 2 and n_cols >= 2

    if sns is not None:
        g = sns.clustermap(
            matrix.fillna(0),
            row_cluster=can_cluster,
            col_cluster=can_cluster,
            cmap="RdBu_r",
            norm=norm,
            xticklabels=True,
            yticklabels=False,
            figsize=(fig_w, fig_h),
            dendrogram_ratio=(0.08, 0.10),
            cbar_pos=(0.02, 0.80, 0.02, 0.15),
        )

        if can_cluster:
            row_order = matrix.index[g.dendrogram_row.reordered_ind]
            col_order = matrix.columns[g.dendrogram_col.reordered_ind]
            ordered = matrix.loc[row_order, col_order]
        else:
            ordered = matrix

        g.ax_row_dendrogram.set_visible(False)
        g.ax_col_dendrogram.set_visible(False)
        g.ax_heatmap.set_xlabel("annotation groups")
        if matrix.isna().any().any():
            g.ax_heatmap.text(
                0.01, 1.02,
                "Missing assay summaries are exported as NA and treated as 0 only for clustering order.",
                transform=g.ax_heatmap.transAxes,
                ha="left", va="bottom", fontsize=8,
            )
        g.ax_heatmap.set_ylabel("ROIs")
        g.ax_heatmap.set_title(
            f"ROI grouped activity matrix (active ROIs only; value={value_label})", pad=20,
        )
        fontsize = max(6, min(10, int(220 / max(1, n_cols))))
        g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), rotation=90, fontsize=fontsize)
        g.ax_heatmap.tick_params(axis="x", length=0)
        if hasattr(g, "cax") and g.cax is not None:
            g.cax.set_ylabel(cbar_label)
        g.savefig(outpath, dpi=200)
        plt.close(g.fig)
        return ordered

    # Fallback — no seaborn
    row_scores = matrix.fillna(0).mean(axis=1)
    col_scores = matrix.fillna(0).mean(axis=0)
    ordered = matrix.loc[
        row_scores.sort_values(ascending=False).index,
        col_scores.sort_values(ascending=False).index,
    ]
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(ordered.to_numpy(), aspect="auto", interpolation="nearest", cmap="RdBu_r", norm=norm)
    ax.set_xlabel("annotation groups")
    ax.set_ylabel("ROIs")
    ax.set_title(f"ROI grouped activity matrix (active ROIs only; value={value_label})")
    ax.set_xticks(np.arange(ordered.shape[1]))
    ax.set_xticklabels(ordered.columns, rotation=90, fontsize=6)
    ax.set_yticks([])
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(cbar_label)
    fig.tight_layout()
    fig.savefig(outpath, dpi=200)
    plt.close(fig)
    return ordered


def save_fine_heatmap(matrix: pd.DataFrame, outpath: Path, value_label: str) -> pd.DataFrame:
    """Cluster, plot, and save a fine-grained biosample heatmap in one sns.clustermap call.

    Returns the row/col-ordered DataFrame for TSV export.  Returns an empty
    DataFrame (without writing a file) if the matrix is empty after filtering.
    """
    if matrix.empty:
        return matrix

    row_has_signal = matrix.notna().any(axis=1)
    col_has_signal = matrix.notna().any(axis=0)
    matrix = matrix.loc[row_has_signal, col_has_signal].copy()
    if matrix.empty:
        return matrix

    n_rows, n_cols = matrix.shape
    fig_w = max(16, min(60, 0.22 * n_cols))
    fig_h = max(10, min(40, 0.02 * n_rows + 4))
    norm = get_heatmap_norm(matrix, value_label)
    cbar_label = get_heatmap_cbar_label(value_label)
    can_cluster = n_rows >= 2 and n_cols >= 2

    if sns is not None:
        g = sns.clustermap(
            matrix.fillna(0),
            row_cluster=can_cluster,
            col_cluster=can_cluster,
            cmap="RdBu_r",
            norm=norm,
            xticklabels=True,
            yticklabels=False,
            figsize=(fig_w, fig_h),
            dendrogram_ratio=(0.08, 0.10),
            cbar_pos=(0.02, 0.80, 0.02, 0.15),
        )

        if can_cluster:
            row_order = matrix.index[g.dendrogram_row.reordered_ind]
            col_order = matrix.columns[g.dendrogram_col.reordered_ind]
            ordered = matrix.loc[row_order, col_order]
        else:
            ordered = matrix

        g.ax_row_dendrogram.set_visible(False)
        g.ax_col_dendrogram.set_visible(False)
        g.ax_heatmap.set_xlabel("biosamples")
        if matrix.isna().any().any():
            g.ax_heatmap.text(
                0.01, 1.02,
                "Missing assay summaries are exported as NA and treated as 0 only for clustering order.",
                transform=g.ax_heatmap.transAxes,
                ha="left", va="bottom", fontsize=8,
            )
        g.ax_heatmap.set_ylabel("ROIs")
        g.ax_heatmap.set_title(
            f"Fine-grained biosample intensity (active ROIs only; value={value_label})", pad=20,
        )
        fontsize = max(4, min(8, int(500 / max(1, n_cols))))
        g.ax_heatmap.set_xticklabels(g.ax_heatmap.get_xticklabels(), rotation=90, fontsize=fontsize)
        g.ax_heatmap.tick_params(axis="x", length=0)
        if hasattr(g, "cax") and g.cax is not None:
            g.cax.set_ylabel(cbar_label)
        g.savefig(outpath, dpi=200)
        plt.close(g.fig)
        return ordered

    # Fallback — no seaborn
    row_scores = matrix.fillna(0).mean(axis=1)
    col_scores = matrix.fillna(0).mean(axis=0)
    ordered = matrix.loc[
        row_scores.sort_values(ascending=False).index,
        col_scores.sort_values(ascending=False).index,
    ]
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(ordered.to_numpy(), aspect="auto", interpolation="nearest", cmap="RdBu_r", norm=norm)
    ax.set_xlabel("biosamples")
    ax.set_ylabel("ROIs")
    ax.set_title(f"Fine-grained biosample intensity (active ROIs only; value={value_label})")
    ax.set_xticks(np.arange(ordered.shape[1]))
    ax.set_xticklabels(ordered.columns, rotation=90, fontsize=4)
    ax.set_yticks([])
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(cbar_label)
    fig.tight_layout()
    fig.savefig(outpath, dpi=200)
    plt.close(fig)
    return ordered


# -----------------------------------------------------------------------------
# Per-definition exports and plotting
# -----------------------------------------------------------------------------

def export_activity_mode_outputs(
    *,
    mode_name: str,
    active_flag_col: str,
    df: pd.DataFrame,
    grouped_heatmap_matrix: pd.DataFrame,
    roi_activity_calls: pd.DataFrame,
    outdir: Path,
    plots_dir: Path,
    heatmap_value: str,
    fine_heatmap_value: str,
    top_n_fine_biosamples: int,
    top_n_fine_heatmap_biosamples: int,
    fine_heatmap_top_fraction: float,
    write_intermediates: bool,
) -> None:
    active_roi_ids = (
        roi_activity_calls.loc[roi_activity_calls[active_flag_col].fillna(False), "query_id"]
        .astype(str)
        .tolist()
    )
    if not active_roi_ids:
        log(f"No {mode_name} active ROIs remained for heatmap plotting; writing empty placeholders")

    mode_outdir = outdir / mode_name
    mode_plots_dir = plots_dir / mode_name
    ensure_dir(mode_outdir)
    ensure_dir(mode_plots_dir)

    # Grouped heatmap — cluster and plot in one call; returned matrix is row/col-ordered
    active_grouped_heatmap_matrix = grouped_heatmap_matrix.loc[
        grouped_heatmap_matrix.index.intersection(active_roi_ids)
    ].copy()

    ordered_grouped_heatmap_matrix = save_cluster_heatmap(
        active_grouped_heatmap_matrix,
        mode_plots_dir / "roi_group_activity_heatmap.png",
        heatmap_value,
    )
    ordered_grouped_heatmap_matrix.to_csv(
        mode_outdir / "roi_annotation_group_heatmap_matrix_clustered.tsv",
        sep="\t",
        index=True,
        na_rep="NA",
    )

    # Fine biosample follow-up
    fine_all, fine_top, fine_matrix = summarize_active_roi_biosamples(
        df,
        active_roi_ids,
        top_n_fine_biosamples,
        fine_heatmap_value,
    )
    write_tsv(fine_all, mode_outdir / "active_roi_fine_biosample_summary.tsv")
    write_tsv(fine_top, mode_outdir / "active_roi_fine_biosample_top.tsv")

    if write_intermediates:
        fine_matrix.to_csv(mode_outdir / "active_roi_fine_biosample_matrix.tsv", sep="\t", index=True, na_rep="NA")

    if fine_all.empty:
        if write_intermediates:
            pd.DataFrame().to_csv(
                mode_outdir / "active_roi_fine_biosample_heatmap_matrix.tsv",
                sep="\t", index=True, na_rep="NA",
            )
        pd.DataFrame(columns=["biosample_name", "ranking_value"]).to_csv(
            mode_outdir / "active_roi_fine_biosample_heatmap_biosample_ranking.tsv",
            sep="\t", index=False, na_rep="NA",
        )
        pd.DataFrame().to_csv(
            mode_outdir / "active_roi_fine_biosample_heatmap_matrix_clustered.tsv",
            sep="\t", index=True, na_rep="NA",
        )
        return

    def rank_top_fraction(series, frac):
        v = pd.to_numeric(series, errors="coerce").fillna(0).sort_values(ascending=False)
        if len(v) == 0:
            return 0.0
        n_keep = max(1, int(np.ceil(len(v) * frac)))
        return float(v.iloc[:n_keep].median())

    fine_heatmap_matrix = fine_matrix.copy()
    biosample_ranking = (
        fine_all.groupby("biosample_name", dropna=False)[fine_heatmap_value]
        .apply(lambda s: rank_top_fraction(s, fine_heatmap_top_fraction))
        .sort_values(ascending=False)
    )
    top_biosamples = biosample_ranking.head(top_n_fine_heatmap_biosamples).index.tolist()
    fine_heatmap_matrix = fine_heatmap_matrix.loc[:, fine_heatmap_matrix.columns.intersection(top_biosamples)].copy()
    fine_heatmap_matrix = fine_heatmap_matrix.reindex(columns=top_biosamples)

    if write_intermediates:
        fine_heatmap_matrix.to_csv(
            mode_outdir / "active_roi_fine_biosample_heatmap_matrix.tsv",
            sep="\t", index=True, na_rep="NA",
        )
    write_tsv(
        biosample_ranking.reset_index().rename(
            columns={"index": "biosample_name", fine_heatmap_value: "ranking_value"}
        ),
        mode_outdir / "active_roi_fine_biosample_heatmap_biosample_ranking.tsv",
    )

    # Fine heatmap — filter to active ROIs, then cluster and plot in one call
    fine_heatmap_matrix = fine_heatmap_matrix.loc[
        fine_heatmap_matrix.index.intersection(active_roi_ids)
    ].copy()

    ordered_fine_heatmap_matrix = save_fine_heatmap(
        fine_heatmap_matrix,
        mode_plots_dir / "fine_biosample_heatmap.png",
        fine_heatmap_value,
    )
    ordered_fine_heatmap_matrix.to_csv(
        mode_outdir / "active_roi_fine_biosample_heatmap_matrix_clustered.tsv",
        sep="\t", index=True, na_rep="NA",
    )


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

def main() -> int:
    args = parse_args()
    outdir = Path(args.outdir)
    ensure_dir(outdir)
    plots_dir = outdir / "plots"
    ensure_dir(plots_dir)

    allowed_sample_types = _parse_csv_arg(args.allowed_sample_types)
    allowed_life_stages = _parse_csv_arg(args.allowed_life_stages)
    group_cols = [c.strip() for c in args.group_by.split(",") if c.strip()]
    if not group_cols:
        raise WorkflowError("--group-by did not contain any columns")

    log("Reading roi_activity_long.tsv")
    df = read_roi_activity_long(Path(args.roi_activity_long))

    if args.list_filter_options:
        list_filter_options(df)
        return 0

    if allowed_sample_types is not None or allowed_life_stages is not None:
        log(
            "Filtering biosamples: "
            f"sample_types={allowed_sample_types if allowed_sample_types is not None else 'all'}, "
            f"life_stages={allowed_life_stages if allowed_life_stages is not None else 'all'}"
        )
        df = filter_biosamples(df, allowed_sample_types=allowed_sample_types, allowed_life_stages=allowed_life_stages)
        if df.empty:
            raise WorkflowError("No rows remained after biosample filtering")

    df = add_group_labels(df, group_cols)

    all_rois_df: Optional[pd.DataFrame] = None
    if args.all_rois_bed:
        log("Reading original ROI BED to restore no-overlap ROIs")
        all_rois_df = read_all_rois_bed(Path(args.all_rois_bed))

    log("Summarizing basic ROI overlap/activity statistics")
    roi_basic = summarize_query_basics(df)
    write_tsv(roi_basic, outdir / "roi_basic_summary.tsv")

    log("Aggregating ROI activity into high-level biosample annotation groups")
    roi_group = aggregate_roi_group_activity(df)
    write_tsv(roi_group, outdir / "roi_annotation_group_activity.tsv")

    log(f"Building grouped heatmap matrix using {args.heatmap_value}")
    grouped_heatmap_matrix = build_roi_feature_matrix(
        roi_group,
        feature_col=args.heatmap_value,
        fill_missing=False,
    )
    grouped_heatmap_matrix.to_csv(outdir / "roi_annotation_group_heatmap_matrix.tsv", sep="\t", index=True, na_rep="NA")

    log("Calling ROI activity status")
    roi_active_summary = call_roi_active(
        roi_group,
        roi_active_threshold=args.roi_active_threshold,
    )
    roi_active_summary = roi_basic.merge(roi_active_summary, on="query_id", how="left")

    if all_rois_df is not None:
        roi_activity_calls = all_rois_df.merge(
            roi_active_summary,
            on=["query_id", "query_name", "query_chrom", "query_start", "query_end"],
            how="left",
        )
        roi_activity_calls["has_ccre_overlap"] = roi_activity_calls["overlapping_ccres"].fillna(0) > 0
        roi_activity_calls["roi_has_any_active_ccre"] = roi_activity_calls["roi_has_any_active_ccre"].fillna(False)
        roi_activity_calls["roi_is_active"] = roi_activity_calls["roi_is_active"].fillna(False)
        roi_activity_calls["roi_has_any_active_ccre_relaxed"] = roi_activity_calls["roi_has_any_active_ccre_relaxed"].fillna(False)
        roi_activity_calls["roi_is_active_relaxed"] = roi_activity_calls["roi_is_active_relaxed"].fillna(False)
        roi_activity_calls["roi_status"] = "no_overlap"
        roi_activity_calls["roi_status_relaxed"] = "no_overlap"
        roi_activity_calls.loc[roi_activity_calls["has_ccre_overlap"], "roi_status"] = "overlap_inactive"
        roi_activity_calls.loc[roi_activity_calls["has_ccre_overlap"], "roi_status_relaxed"] = "overlap_inactive"
        roi_activity_calls.loc[roi_activity_calls["roi_is_active"], "roi_status"] = "active"
        roi_activity_calls.loc[roi_activity_calls["roi_is_active_relaxed"], "roi_status_relaxed"] = "active"
    else:
        roi_activity_calls = roi_active_summary.copy()
        roi_activity_calls["has_ccre_overlap"] = roi_activity_calls["overlapping_ccres"].fillna(0) > 0
        roi_activity_calls["roi_has_any_active_ccre_relaxed"] = roi_activity_calls["roi_has_any_active_ccre_relaxed"].fillna(False)
        roi_activity_calls["roi_is_active_relaxed"] = roi_activity_calls["roi_is_active_relaxed"].fillna(False)
        roi_activity_calls["roi_status"] = "overlap_inactive"
        roi_activity_calls["roi_status_relaxed"] = "overlap_inactive"
        roi_activity_calls.loc[roi_activity_calls["roi_is_active"].fillna(False), "roi_status"] = "active"
        roi_activity_calls.loc[roi_activity_calls["roi_is_active_relaxed"].fillna(False), "roi_status_relaxed"] = "active"

    write_tsv(roi_activity_calls, outdir / "roi_activity_calls.tsv")

    if all_rois_df is not None:
        n_total = int(all_rois_df["query_id"].nunique())
    else:
        n_total = int(roi_activity_calls["query_id"].nunique())
    n_overlap = int(roi_activity_calls["has_ccre_overlap"].fillna(False).sum())
    n_active = int(roi_activity_calls["roi_is_active"].fillna(False).sum())
    n_active_relaxed = int(roi_activity_calls["roi_is_active_relaxed"].fillna(False).sum())
    n_no_overlap = int((roi_activity_calls["roi_status"] == "no_overlap").sum())
    n_overlap_inactive = int((roi_activity_calls["roi_status"] == "overlap_inactive").sum())
    n_overlap_inactive_relaxed = int((roi_activity_calls["roi_status_relaxed"] == "overlap_inactive").sum())

    overview_rows = [
        {"metric": "n_total_rois", "value": n_total},
        {"metric": "biosample_filter_sample_types", "value": ",".join(allowed_sample_types) if allowed_sample_types is not None else "all"},
        {"metric": "biosample_filter_life_stages", "value": ",".join(allowed_life_stages) if allowed_life_stages is not None else "all"},
        {"metric": "grouped_heatmap_value", "value": args.heatmap_value},
        {"metric": "grouped_heatmap_row_clustering", "value": "displayed_matrix_values"},
        {"metric": "grouped_heatmap_col_clustering", "value": "displayed_matrix_values"},
        {"metric": "fine_heatmap_value", "value": args.fine_heatmap_value},
        {"metric": "fine_heatmap_row_clustering", "value": "displayed_matrix_values"},
        {"metric": "fine_heatmap_col_clustering", "value": "displayed_matrix_values"},
        {"metric": "top_n_fine_heatmap_biosamples", "value": args.top_n_fine_heatmap_biosamples},
        {"metric": "n_rois_with_ccre_overlap", "value": n_overlap},
        {"metric": "n_active_rois", "value": n_active},
        {"metric": "frac_active_rois_of_total", "value": (n_active / n_total) if n_total else np.nan},
        {"metric": "n_active_rois_relaxed", "value": n_active_relaxed},
        {"metric": "frac_active_rois_of_total_relaxed", "value": (n_active_relaxed / n_total) if n_total else np.nan},
        {"metric": "n_no_overlap_rois", "value": n_no_overlap},
        {"metric": "n_overlap_but_inactive_rois", "value": n_overlap_inactive},
        {"metric": "n_overlap_but_inactive_rois_relaxed", "value": n_overlap_inactive_relaxed},
    ]
    write_tsv(pd.DataFrame(overview_rows), outdir / "analysis_overview.tsv")

    log("Generating strict grouped and fine-grained heatmaps")
    export_activity_mode_outputs(
        mode_name="strict",
        active_flag_col="roi_is_active",
        df=df,
        grouped_heatmap_matrix=grouped_heatmap_matrix,
        roi_activity_calls=roi_activity_calls,
        outdir=outdir,
        plots_dir=plots_dir,
        heatmap_value=args.heatmap_value,
        fine_heatmap_value=args.fine_heatmap_value,
        top_n_fine_biosamples=args.top_n_fine_biosamples,
        top_n_fine_heatmap_biosamples=args.top_n_fine_heatmap_biosamples,
        fine_heatmap_top_fraction=args.fine_heatmap_top_fraction,
        write_intermediates=args.write_intermediates,
    )

    log("Generating relaxed grouped and fine-grained heatmaps")
    export_activity_mode_outputs(
        mode_name="relaxed",
        active_flag_col="roi_is_active_relaxed",
        df=df,
        grouped_heatmap_matrix=grouped_heatmap_matrix,
        roi_activity_calls=roi_activity_calls,
        outdir=outdir,
        plots_dir=plots_dir,
        heatmap_value=args.heatmap_value,
        fine_heatmap_value=args.fine_heatmap_value,
        top_n_fine_biosamples=args.top_n_fine_biosamples,
        top_n_fine_heatmap_biosamples=args.top_n_fine_heatmap_biosamples,
        fine_heatmap_top_fraction=args.fine_heatmap_top_fraction,
        write_intermediates=args.write_intermediates,
    )

    log("Done")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        log("Interrupted")
        raise SystemExit(130)
    except WorkflowError as exc:
        log(f"ERROR: {exc}")
        raise SystemExit(1)
