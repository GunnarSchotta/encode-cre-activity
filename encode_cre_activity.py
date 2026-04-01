#!/usr/bin/env python3
"""
Intersect BED regions with ENCODE/SCREEN cCREs and derive biosample activity
profiles for overlapping cCREs.
"""

from __future__ import annotations

import argparse
import gzip
import io
import json
import math
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests

# on_bad_lines was introduced in pandas 1.3.0; older versions use error_bad_lines
_PD_READ_CSV_BAD_LINES: dict = (
    {"on_bad_lines": "skip"}
    if tuple(int(x) for x in pd.__version__.split(".")[:2]) >= (1, 3)
    else {"error_bad_lines": False, "warn_bad_lines": False}
)

CCRE_BED_URLS = {
    "mm10": "https://downloads.wenglab.org/Registry-V4/mm10-cCREs.bed",
    "hg38": "https://downloads.wenglab.org/Registry-V4/GRCh38-cCREs.bed",
}
# Assembly identifiers as expected by the SCREEN GraphQL API.
ASSEMBLY_API_NAME = {
    "mm10": "mm10",
    "hg38": "grch38",
}
DEFAULT_GRAPHQL_URL = "https://screen.api.wenglab.org/graphql"
ACCESSION_RE = re.compile(r"^[A-Z]{2}\d{2}E\d+$")
KNOWN_GROUPS = {
    "PLS",
    "pELS",
    "dELS",
    "ELS",
    "CA-H3K4me3",
    "CA-CTCF",
    "CA-TF",
    "CA",
    "TF",
    "CTCF-bound",
    "CTCF",
}
ASSAY_ORDER = ["DNase", "ATAC", "H3K4me3", "H3K27ac", "CTCF"]
# Lowercase keys only — lookup uses str.lower() before the get().
ASSAY_ALIASES: Dict[str, str] = {
    "dnase": "DNase",
    "atac": "ATAC",
    "h3k4me3": "H3K4me3",
    "h3k27ac": "H3K27ac",
    "ctcf": "CTCF",
}
SCORE_COLUMNS = ["dnase_z", "atac_z", "ca_z", "h3k4me3_z", "h3k27ac_z", "ctcf_z"]


@dataclass(frozen=True)
class Interval:
    chrom: str
    start: int
    end: int
    payload: Dict[str, object]


class WorkflowError(RuntimeError):
    pass


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Intersect BED regions with ENCODE cCREs and derive biosample activity profiles."
    )
    parser.add_argument("--regions", required=True, help="Input BED file of regions of interest.")
    parser.add_argument("--outdir", required=True, help="Output directory.")
    parser.add_argument("--assembly", default="mm10", choices=list(CCRE_BED_URLS), help="Genome assembly.")
    parser.add_argument("--ccre-bed", default=None, help="Path to a local cCRE BED file (skips auto-download).")
    parser.add_argument("--ccre-bed-url", default=None, help="Override the default registry BED URL for the chosen assembly.")
    parser.add_argument("--graphql-url", default=DEFAULT_GRAPHQL_URL, help="SCREEN GraphQL endpoint.")
    parser.add_argument("--min-overlap-bp", type=int, default=1, help="Minimum overlap in bp.")
    parser.add_argument("--min-query-frac", type=float, default=0.0, help="Minimum query overlap fraction.")
    parser.add_argument("--min-ccre-frac", type=float, default=0.0, help="Minimum cCRE overlap fraction.")
    parser.add_argument("--activity-threshold", type=float, default=1.64, help="High-signal Z-score threshold.")
    parser.add_argument("--workers", type=int, default=4, help="Concurrent API workers.")
    parser.add_argument("--request-timeout", type=int, default=60, help="Request timeout in seconds.")
    parser.add_argument("--max-retries", type=int, default=4, help="Maximum API retries.")
    parser.add_argument("--sleep-seconds", type=float, default=0.25, help="Sleep after requests/retries.")
    parser.add_argument("--max-ccres", type=int, default=None, help="Optional debug cap on overlapping cCREs.")
    parser.add_argument(
        "--allow-empty-activity",
        action="store_true",
        help="Write outputs even if no biosample assay scores were recovered. Not recommended.",
    )
    parser.add_argument(
        "--write-intermediates",
        action="store_true",
        help=(
            "Write intermediate/supplementary output files not required by the downstream "
            "visualization script: roi_vs_ccre.tsv, ccre_activity_long.tsv, "
            "roi_biosample_summary.tsv, roi_biosample_top.tsv."
        ),
    )
    return parser.parse_args()


def log(message: str) -> None:
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {message}", file=sys.stderr, flush=True)


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def open_textmaybe_gzip(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def write_json(path: Path, obj: object) -> None:
    with open(path, "w") as handle:
        json.dump(obj, handle)


def read_json(path: Path) -> object:
    with open(path, "r") as handle:
        return json.load(handle)


def safe_float(value: object) -> Optional[float]:
    if value is None:
        return None
    if isinstance(value, float):
        if math.isnan(value):
            return None
        return value
    if isinstance(value, int):
        return float(value)
    text = str(value).strip()
    if text in {"", "NA", "NaN", "nan", "None", "null", "-11"}:
        return None
    try:
        fval = float(text)
    except ValueError:
        return None
    if math.isnan(fval):
        return None
    return fval


def interval_len(start: int, end: int) -> int:
    return max(0, end - start)


def find_accession(fields: Sequence[str]) -> Optional[str]:
    for field in fields:
        tok = field.strip()
        if ACCESSION_RE.match(tok):
            return tok
        for piece in re.split(r"[|;, ]+", tok):
            if ACCESSION_RE.match(piece):
                return piece
    return None


def find_group(fields: Sequence[str]) -> Optional[str]:
    for field in fields:
        tok = field.strip()
        if tok in KNOWN_GROUPS:
            return tok
        for piece in re.split(r"[|;, ]+", tok):
            if piece in KNOWN_GROUPS:
                return piece
    return None


# ---------------------------------------------------------------------------
# Fast vectorized accession/group extraction for large BED files
# ---------------------------------------------------------------------------

def _vec_find_accession(raw: pd.DataFrame) -> pd.Series:
    """Vectorized accession search across extra columns (cols 3+)."""
    acc = pd.Series([None] * len(raw), dtype=object, index=raw.index)
    extra_cols = sorted(c for c in raw.columns if isinstance(c, int) and c >= 3)
    delim_pat = r"(?:^|[|;, ])([A-Z]{2}\d{2}E\d+)(?=$|[|;, ])"
    full_pat = r"[A-Z]{2}\d{2}E\d+"
    for col in extra_cols:
        s = raw[col].astype(str).str.strip()
        needs = acc.isna()
        if not needs.any():
            break
        direct = s.str.fullmatch(full_pat)
        acc = acc.where(~(needs & direct), s)
        needs = acc.isna()
        if needs.any():
            extracted = s.str.extract(delim_pat, expand=False)
            acc = acc.where(~(needs & extracted.notna()), extracted)
    return acc


def _vec_find_group(raw: pd.DataFrame) -> pd.Series:
    """Vectorized group label search across extra columns (cols 3+)."""
    grp = pd.Series([""] * len(raw), dtype=object, index=raw.index)
    extra_cols = sorted(c for c in raw.columns if isinstance(c, int) and c >= 3)
    groups_re = "|".join(re.escape(g) for g in sorted(KNOWN_GROUPS, key=len, reverse=True))
    delim_pat = r"(?:^|[|;, ])(" + groups_re + r")(?=$|[|;, ])"
    for col in extra_cols:
        s = raw[col].astype(str).str.strip()
        needs = grp == ""
        if not needs.any():
            break
        direct = s.isin(KNOWN_GROUPS)
        grp = grp.where(~(needs & direct), s)
        needs = grp == ""
        if needs.any():
            extracted = s.str.extract(delim_pat, expand=False)
            grp = grp.where(~(needs & extracted.notna()), extracted.fillna(""))
    return grp


# ---------------------------------------------------------------------------
# BED I/O
# ---------------------------------------------------------------------------

def _read_bed_buffer(path: Path) -> io.StringIO:
    """Read a (possibly gzipped) BED file into a StringIO, stripping header lines."""
    buf = io.StringIO()
    with open_textmaybe_gzip(path) as handle:
        for line in handle:
            s = line.lstrip()
            if s and not (s.startswith("#") or s.startswith("track") or s.startswith("browser")):
                buf.write(line)
    buf.seek(0)
    return buf


def read_query_bed(path: Path) -> pd.DataFrame:
    buf = _read_bed_buffer(path)
    try:
        raw = pd.read_csv(buf, sep="\t", header=None, engine="c", dtype={0: str}, **_PD_READ_CSV_BAD_LINES)
    except Exception as exc:
        raise WorkflowError(f"Failed to parse input BED: {exc}") from exc
    if raw.empty or len(raw.columns) < 3:
        raise WorkflowError("No valid intervals were read from the input BED.")

    start = pd.to_numeric(raw[1], errors="coerce")
    end = pd.to_numeric(raw[2], errors="coerce")
    valid = start.notna() & end.notna() & (end > start)
    if not valid.any():
        raise WorkflowError("No valid intervals were read from the input BED.")

    raw = raw.loc[valid].reset_index(drop=True)
    start_v = start[valid].astype(int).reset_index(drop=True)
    end_v = end[valid].astype(int).reset_index(drop=True)

    if 3 in raw.columns:
        name_raw = raw[3].astype(str).str.strip()
    else:
        name_raw = pd.Series([""] * len(raw), index=raw.index)

    n = len(raw)
    seq_ids = [f"region_{i:06d}" for i in range(1, n + 1)]
    query_id = name_raw.where(name_raw != "", pd.Series(seq_ids, index=raw.index))

    return (
        pd.DataFrame(
            {
                "query_id": query_id.values,
                "query_chrom": raw[0].astype(str).values,
                "query_start": start_v.values,
                "query_end": end_v.values,
                "query_width": (end_v - start_v).values,
                "query_name": name_raw.values,
            }
        )
        .sort_values(["query_chrom", "query_start", "query_end", "query_id"])
        .reset_index(drop=True)
    )


def read_ccre_bed(path: Path) -> pd.DataFrame:
    buf = _read_bed_buffer(path)
    try:
        raw = pd.read_csv(buf, sep="\t", header=None, engine="c", dtype={0: str}, **_PD_READ_CSV_BAD_LINES)
    except Exception as exc:
        raise WorkflowError(f"Failed to parse cCRE BED: {exc}") from exc
    if raw.empty or len(raw.columns) < 3:
        raise WorkflowError("No valid intervals were read from the cCRE BED.")

    start = pd.to_numeric(raw[1], errors="coerce")
    end = pd.to_numeric(raw[2], errors="coerce")
    valid = start.notna() & end.notna() & (end > start)
    if not valid.any():
        raise WorkflowError("No valid intervals were read from the cCRE BED.")

    raw = raw.loc[valid].reset_index(drop=True)
    start_v = start[valid].astype(int).reset_index(drop=True)
    end_v = end[valid].astype(int).reset_index(drop=True)

    name_field = raw[3].astype(str).str.strip() if 3 in raw.columns else pd.Series([""] * len(raw), index=raw.index)

    accessions = _vec_find_accession(raw)
    # Also accept a bare accession in col 3 when the vectorized scan missed it
    name_is_acc = name_field.str.fullmatch(r"[A-Z]{2}\d{2}E\d+")
    accessions = accessions.where(accessions.notna(), name_field.where(name_is_acc))
    coord_fallback = raw[0].astype(str) + ":" + start_v.astype(str) + "-" + end_v.astype(str)
    accessions = accessions.fillna(coord_fallback)

    groups = _vec_find_group(raw)

    return (
        pd.DataFrame(
            {
                "ccre_chrom": raw[0].astype(str).values,
                "ccre_start": start_v.values,
                "ccre_end": end_v.values,
                "ccre_width": (end_v - start_v).values,
                "ccre_accession": accessions.values,
                "ccre_group": groups.values,
                "ccre_name_field": name_field.values,
            }
        )
        .sort_values(["ccre_chrom", "ccre_start", "ccre_end", "ccre_accession"])
        .reset_index(drop=True)
    )


def download_file(url: str, dest: Path, timeout: int = 120) -> None:
    log(f"Downloading cCRE BED from {url}")
    with requests.get(url, stream=True, timeout=timeout) as resp:
        resp.raise_for_status()
        with open(dest, "wb") as out:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    out.write(chunk)


def prepare_ccre_bed(args: argparse.Namespace, outdir: Path) -> Path:
    if args.ccre_bed:
        path = Path(args.ccre_bed)
        if not path.exists():
            raise WorkflowError(f"--ccre-bed does not exist: {path}")
        return path
    url = args.ccre_bed_url or CCRE_BED_URLS[args.assembly]
    cache_dir = outdir / "cache"
    ensure_dir(cache_dir)
    bed_path = cache_dir / Path(url).name
    if not bed_path.exists():
        download_file(url, bed_path)
    else:
        log(f"Using cached cCRE BED: {bed_path}")
    return bed_path


def intervals_by_chrom(df: pd.DataFrame, prefix: str) -> Dict[str, List[Interval]]:
    out: Dict[str, List[Interval]] = {}
    for record in df.to_dict(orient="records"):
        chrom = str(record[f"{prefix}_chrom"])
        iv = Interval(chrom=chrom, start=int(record[f"{prefix}_start"]), end=int(record[f"{prefix}_end"]), payload=record)
        out.setdefault(chrom, []).append(iv)
    for chrom in out:
        out[chrom].sort(key=lambda x: (x.start, x.end))
    return out


def overlap_rows(
    query_df: pd.DataFrame,
    ccre_df: pd.DataFrame,
    min_overlap_bp: int,
    min_query_frac: float,
    min_ccre_frac: float,
) -> pd.DataFrame:
    q_by_chr = intervals_by_chrom(query_df, "query")
    t_by_chr = intervals_by_chrom(ccre_df, "ccre")

    rows: List[Dict[str, object]] = []

    for chrom, queries in q_by_chr.items():
        targets = t_by_chr.get(chrom)
        if not targets:
            continue
        j = 0
        n_targets = len(targets)
        for q in queries:
            while j < n_targets and targets[j].end <= q.start:
                j += 1
            k = j
            while k < n_targets and targets[k].start < q.end:
                t = targets[k]
                ov_start = max(q.start, t.start)
                ov_end = min(q.end, t.end)
                ov_bp = ov_end - ov_start
                if ov_bp > 0:
                    q_width = interval_len(q.start, q.end)
                    t_width = interval_len(t.start, t.end)
                    q_frac = ov_bp / q_width if q_width else 0.0
                    t_frac = ov_bp / t_width if t_width else 0.0
                    if ov_bp >= min_overlap_bp and q_frac >= min_query_frac and t_frac >= min_ccre_frac:
                        row = {}
                        row.update(q.payload)
                        row.update(t.payload)
                        row.update(
                            {
                                "overlap_start": ov_start,
                                "overlap_end": ov_end,
                                "overlap_bp": ov_bp,
                                "query_overlap_frac": q_frac,
                                "ccre_overlap_frac": t_frac,
                            }
                        )
                        rows.append(row)
                k += 1

    if not rows:
        return pd.DataFrame(
            columns=[
                "query_id",
                "query_chrom",
                "query_start",
                "query_end",
                "query_width",
                "query_name",
                "ccre_accession",
                "ccre_group",
                "ccre_chrom",
                "ccre_start",
                "ccre_end",
                "ccre_width",
                "overlap_start",
                "overlap_end",
                "overlap_bp",
                "query_overlap_frac",
                "ccre_overlap_frac",
            ]
        )
    out = pd.DataFrame(rows)
    sort_cols = ["query_chrom", "query_start", "query_end", "ccre_chrom", "ccre_start", "ccre_end", "ccre_accession"]
    return out.sort_values(sort_cols).reset_index(drop=True)


class GraphQLClient:
    def __init__(self, url: str, timeout: int, max_retries: int, sleep_seconds: float):
        self.url = url
        self.timeout = timeout
        self.max_retries = max_retries
        self.sleep_seconds = sleep_seconds
        self.session = requests.Session()
        self.session.headers.update({"Content-Type": "application/json", "Accept": "application/json"})

    def query(self, query: str, variables: Optional[Dict[str, object]] = None) -> Dict[str, object]:
        payload: Dict[str, object] = {"query": query}
        if variables:
            payload["variables"] = variables
        last_exc: Optional[Exception] = None
        for attempt in range(1, self.max_retries + 1):
            try:
                resp = self.session.post(self.url, json=payload, timeout=self.timeout)
                body_text = resp.text
                data: Optional[Dict[str, object]]
                try:
                    data = resp.json()
                except Exception:
                    data = None

                if resp.status_code >= 400:
                    if isinstance(data, dict) and data.get("errors"):
                        raise WorkflowError(f"GraphQL HTTP {resp.status_code}: {data['errors']}")
                    snippet = body_text[:1000].strip().replace("\n", " ")
                    raise WorkflowError(f"GraphQL HTTP {resp.status_code}: {snippet}")

                if isinstance(data, dict) and data.get("errors"):
                    raise WorkflowError(f"GraphQL returned errors: {data['errors']}")
                if not isinstance(data, dict) or "data" not in data:
                    raise WorkflowError(f"GraphQL response has no data key: {body_text[:1000]}")
                time.sleep(self.sleep_seconds)
                return data["data"]
            except WorkflowError as exc:
                last_exc = exc
                if "HTTP 400" in str(exc) or attempt == self.max_retries:
                    break
                sleep_for = self.sleep_seconds * attempt
                log(f"GraphQL request failed (attempt {attempt}/{self.max_retries}): {exc}; retrying in {sleep_for:.2f}s")
                time.sleep(sleep_for)
            except Exception as exc:
                last_exc = exc
                if attempt == self.max_retries:
                    break
                sleep_for = self.sleep_seconds * attempt
                log(f"GraphQL request failed (attempt {attempt}/{self.max_retries}): {exc}; retrying in {sleep_for:.2f}s")
                time.sleep(sleep_for)
        raise WorkflowError(f"GraphQL request failed after {self.max_retries} attempts: {last_exc}")


def biosample_metadata_query() -> str:
    return """
    query Biosamples($assembly: String!) {
      ccREBiosampleQuery(assembly: $assembly) {
        biosamples {
          name
          ontology
          lifeStage
          sampleType
        }
      }
    }
    """


def ccre_activity_query_listvar() -> str:
    return """
    query cCREActivity($assembly: String!, $accession: [String!]) {
      ccREBiosampleQuery(assembly: $assembly) {
        biosamples {
          name
          cCREZScores(accession: $accession) {
            score
            assay
            experiment_accession
          }
        }
      }
    }
    """


def ccre_activity_query_scalarvar() -> str:
    return """
    query cCREActivity($assembly: String!, $accession: String!) {
      ccREBiosampleQuery(assembly: $assembly) {
        biosamples {
          name
          cCREZScores(accession: $accession) {
            score
            assay
            experiment_accession
          }
        }
      }
    }
    """


def ccre_activity_query_literal(accession: str) -> str:
    if not ACCESSION_RE.match(accession):
        raise WorkflowError(f"Unexpected cCRE accession format for literal GraphQL query: {accession}")
    return f"""
    query cCREActivity($assembly: String!) {{
      ccREBiosampleQuery(assembly: $assembly) {{
        biosamples {{
          name
          cCREZScores(accession: "{accession}") {{
            score
            assay
            experiment_accession
          }}
        }}
      }}
    }}
    """


def fetch_biosample_metadata(client: GraphQLClient, assembly: str, cache_dir: Path) -> pd.DataFrame:
    ensure_dir(cache_dir)
    cache_file = cache_dir / f"biosamples_{assembly}.json"
    if cache_file.exists():
        data = read_json(cache_file)
    else:
        data = client.query(biosample_metadata_query(), {"assembly": assembly})
        write_json(cache_file, data)
    biosamples = data["ccREBiosampleQuery"]["biosamples"]
    df = pd.DataFrame(biosamples)
    if df.empty:
        raise WorkflowError("No biosamples were returned by the SCREEN GraphQL API.")
    for col in ["name", "ontology", "lifeStage", "sampleType"]:
        if col not in df.columns:
            df[col] = ""
    return (
        df.rename(
            columns={
                "name": "biosample_name",
                "ontology": "biosample_ontology",
                "lifeStage": "biosample_lifeStage",
                "sampleType": "biosample_sampleType",
            }
        )
        .sort_values(["biosample_ontology", "biosample_name"])
        .reset_index(drop=True)
    )


def ca_zscore(dnase_z: Optional[float], atac_z: Optional[float]) -> Optional[float]:
    vals = [v for v in [dnase_z, atac_z] if v is not None]
    if not vals:
        return None
    return max(vals)


def classify_activity(
    ca_z: Optional[float],
    h3k4me3_z: Optional[float],
    h3k27ac_z: Optional[float],
    ctcf_z: Optional[float],
    threshold: float,
) -> Tuple[str, bool, bool]:
    """Classify activity state from pre-computed ca_z and histone/CTCF scores."""
    ca_high = ca_z is not None and ca_z > threshold
    k4_high = h3k4me3_z is not None and h3k4me3_z > threshold
    k27_high = h3k27ac_z is not None and h3k27ac_z > threshold
    ctcf_high = ctcf_z is not None and ctcf_z > threshold

    if not ca_high:
        if ctcf_high:
            return ("low_CA_ctcf", False, False)
        return ("low_CA", False, False)
    if k4_high and k27_high:
        return ("promoter_and_enhancer_marks", True, True)
    if k4_high:
        return ("promoter_like", True, True)
    if k27_high:
        return ("enhancer_like", True, True)
    if ctcf_high:
        return ("ctcf_bound", True, False)
    return ("accessible_only", True, False)


def classify_relaxed_activity(
    dnase_z: Optional[float],
    atac_z: Optional[float],
    h3k4me3_z: Optional[float],
    h3k27ac_z: Optional[float],
    threshold: float,
) -> Tuple[str, bool]:
    """Classify relaxed activity state from raw assay scores.
    
    Relaxed classification includes accessible-only regions and histone-only regions,
    in addition to all strict active states.
    """
    ca = ca_zscore(dnase_z, atac_z)
    ca_high = ca is not None and ca > threshold
    k4_high = h3k4me3_z is not None and h3k4me3_z > threshold
    k27_high = h3k27ac_z is not None and h3k27ac_z > threshold

    if ca_high and k4_high and k27_high:
        return ("strict_active_promoter_and_enhancer_marks", True)
    if ca_high and k4_high:
        return ("strict_active_promoter_like", True)
    if ca_high and k27_high:
        return ("strict_active_enhancer_like", True)
    if ca_high:
        return ("accessible_only_relaxed_active", True)
    if k4_high and k27_high:
        return ("histone_only_promoter_and_enhancer_marks", True)
    if k4_high:
        return ("histone_only_promoter_like", True)
    if k27_high:
        return ("histone_only_enhancer_like", True)
    return ("inactive", False)


def flatten_activity_response(accession: str, payload: Dict[str, object], biosample_meta: pd.DataFrame, threshold: float) -> pd.DataFrame:
    biosamples = payload["ccREBiosampleQuery"]["biosamples"]
    meta_by_name = biosample_meta.set_index("biosample_name").to_dict(orient="index")
    rows: List[Dict[str, object]] = []

    for bio in biosamples:
        bio_name = bio.get("name", "")
        score_items = bio.get("cCREZScores", []) or []
        assay_to_score: Dict[str, Optional[float]] = {assay: None for assay in ASSAY_ORDER}
        assay_to_exp: Dict[str, str] = {assay: "" for assay in ASSAY_ORDER}
        for item in score_items:
            raw_assay = item.get("assay")
            # Single lowercase lookup
            assay = ASSAY_ALIASES.get(str(raw_assay).lower())
            if assay in assay_to_score:
                score = safe_float(item.get("score"))
                if score is not None and score <= -9.999:
                    score = None
                assay_to_score[assay] = score
                assay_to_exp[assay] = str(item.get("experiment_accession") or "")

        dnase_z = assay_to_score["DNase"]
        atac_z = assay_to_score["ATAC"]
        h3k4me3_z = assay_to_score["H3K4me3"]
        h3k27ac_z = assay_to_score["H3K27ac"]
        ctcf_z = assay_to_score["CTCF"]

        # Compute ca_z once and reuse in both the row dict and classify_activity
        caz = ca_zscore(dnase_z, atac_z)
        state, is_accessible, is_active_cre = classify_activity(
            ca_z=caz,
            h3k4me3_z=h3k4me3_z,
            h3k27ac_z=h3k27ac_z,
            ctcf_z=ctcf_z,
            threshold=threshold,
        )
        relaxed_state, is_active_cre_relaxed = classify_relaxed_activity(
            dnase_z=dnase_z,
            atac_z=atac_z,
            h3k4me3_z=h3k4me3_z,
            h3k27ac_z=h3k27ac_z,
            threshold=threshold,
        )
        meta = meta_by_name.get(bio_name, {})
        rows.append(
            {
                "ccre_accession": accession,
                "biosample_name": bio_name,
                "biosample_ontology": meta.get("biosample_ontology", ""),
                "biosample_lifeStage": meta.get("biosample_lifeStage", ""),
                "biosample_sampleType": meta.get("biosample_sampleType", ""),
                "dnase_z": dnase_z,
                "atac_z": atac_z,
                "ca_z": caz,
                "h3k4me3_z": h3k4me3_z,
                "h3k27ac_z": h3k27ac_z,
                "ctcf_z": ctcf_z,
                "dnase_experiment": assay_to_exp["DNase"],
                "atac_experiment": assay_to_exp["ATAC"],
                "h3k4me3_experiment": assay_to_exp["H3K4me3"],
                "h3k27ac_experiment": assay_to_exp["H3K27ac"],
                "ctcf_experiment": assay_to_exp["CTCF"],
                "activity_state": state,
                "activity_state_relaxed": relaxed_state,
                "is_accessible": bool(is_accessible),
                "is_active_cre": bool(is_active_cre),
                "is_active_cre_relaxed": bool(is_active_cre_relaxed),
            }
        )

    if not rows:
        return pd.DataFrame(
            columns=[
                "ccre_accession",
                "biosample_name",
                "biosample_ontology",
                "biosample_lifeStage",
                "biosample_sampleType",
                "dnase_z",
                "atac_z",
                "ca_z",
                "h3k4me3_z",
                "h3k27ac_z",
                "ctcf_z",
                "dnase_experiment",
                "atac_experiment",
                "h3k4me3_experiment",
                "h3k27ac_experiment",
                "ctcf_experiment",
                "activity_state",
                "activity_state_relaxed",
                "is_accessible",
                "is_active_cre",
                "is_active_cre_relaxed",
            ]
        )
    return pd.DataFrame(rows).sort_values(["biosample_ontology", "biosample_name"]).reset_index(drop=True)


class _QueryShapeState:
    """Thread-safe record of which GraphQL query shape succeeded first.

    Once the winning shape index (0, 1, or 2) is known it is tried first for
    every subsequent non-cached accession.  If it unexpectedly fails the full
    three-shape fallback scan runs automatically.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._index: Optional[int] = None

    def get(self) -> Optional[int]:
        with self._lock:
            return self._index

    def set_if_empty(self, index: int) -> None:
        with self._lock:
            if self._index is None:
                self._index = index


def fetch_activity_for_accession(
    accession: str,
    assembly: str,
    client: GraphQLClient,
    biosample_meta: pd.DataFrame,
    cache_dir: Path,
    threshold: float,
    shape_state: Optional[_QueryShapeState] = None,
) -> pd.DataFrame:
    ensure_dir(cache_dir)
    cache_file = cache_dir / f"{accession}.json"
    if cache_file.exists():
        payload = read_json(cache_file)
    else:
        def _all_attempts() -> List[Tuple[str, str, Dict[str, object]]]:
            return [
                ("list-variable",     ccre_activity_query_listvar(),            {"assembly": assembly, "accession": [accession]}),
                ("scalar-variable",   ccre_activity_query_scalarvar(),          {"assembly": assembly, "accession": accession}),
                ("literal-accession", ccre_activity_query_literal(accession),   {"assembly": assembly}),
            ]

        errors: List[str] = []
        payload = None

        # Try the previously learned shape first (skips 1–2 wasted round-trips).
        learned = shape_state.get() if shape_state is not None else None
        if learned is not None:
            label, query_text, variables = _all_attempts()[learned]
            try:
                payload = client.query(query_text, variables)
            except Exception as exc:
                errors.append(f"{label} (learned, retrying full scan): {exc}")

        # Full fallback scan — also used on the very first non-cached accession.
        if payload is None:
            for i, (label, query_text, variables) in enumerate(_all_attempts()):
                try:
                    payload = client.query(query_text, variables)
                    if shape_state is not None:
                        shape_state.set_if_empty(i)
                    break
                except Exception as exc:
                    errors.append(f"{label}: {exc}")

        if payload is None:
            joined = " | ".join(errors)
            raise WorkflowError(
                f"All GraphQL activity query variants failed for {accession}. "
                f"This usually indicates a schema mismatch or temporary API problem. Details: {joined}"
            )
        write_json(cache_file, payload)
    return flatten_activity_response(accession, payload, biosample_meta, threshold)


def fetch_all_activities(
    accessions: Sequence[str],
    assembly: str,
    client: GraphQLClient,
    biosample_meta: pd.DataFrame,
    cache_dir: Path,
    threshold: float,
    workers: int,
) -> pd.DataFrame:
    if not accessions:
        return pd.DataFrame()

    results: List[pd.DataFrame] = []
    shape_state = _QueryShapeState()
    with ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        fut_to_acc = {
            ex.submit(
                fetch_activity_for_accession,
                accession=acc,
                assembly=assembly,
                client=client,
                biosample_meta=biosample_meta,
                cache_dir=cache_dir,
                threshold=threshold,
                shape_state=shape_state,
            ): acc
            for acc in accessions
        }
        for idx, fut in enumerate(as_completed(fut_to_acc), start=1):
            acc = fut_to_acc[fut]
            try:
                df = fut.result()
            except Exception as exc:
                raise WorkflowError(f"Failed to retrieve activity for {acc}: {exc}") from exc
            results.append(df)
            if idx % 10 == 0 or idx == len(accessions):
                log(f"Retrieved activity for {idx}/{len(accessions)} cCREs")

    out = pd.concat(results, ignore_index=True) if results else pd.DataFrame()
    if out.empty:
        return out
    return out.sort_values(["ccre_accession", "biosample_ontology", "biosample_name"]).reset_index(drop=True)


def summarize_ccre_activity(activity_df: pd.DataFrame) -> pd.DataFrame:
    if activity_df.empty:
        return pd.DataFrame()
    return (
        activity_df.groupby("ccre_accession", dropna=False)
        .agg(
            biosamples_total=("biosample_name", "nunique"),
            accessible_biosamples=("is_accessible", "sum"),
            active_cre_biosamples=("is_active_cre", "sum"),
            enhancer_like_biosamples=("activity_state", lambda s: int((s == "enhancer_like").sum())),
            promoter_like_biosamples=("activity_state", lambda s: int((s == "promoter_like").sum())),
            mixed_mark_biosamples=("activity_state", lambda s: int((s == "promoter_and_enhancer_marks").sum())),
            max_ca_z=("ca_z", "max"),
            max_h3k27ac_z=("h3k27ac_z", "max"),
            max_h3k4me3_z=("h3k4me3_z", "max"),
            max_ctcf_z=("ctcf_z", "max"),
        )
        .reset_index()
        .sort_values(["active_cre_biosamples", "accessible_biosamples", "max_h3k27ac_z", "max_h3k4me3_z"], ascending=[False, False, False, False])
        .reset_index(drop=True)
    )


def summarize_roi_biosamples(roi_activity_df: pd.DataFrame) -> pd.DataFrame:
    if roi_activity_df.empty:
        return pd.DataFrame()
    return (
        roi_activity_df.groupby(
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
            accessible_ccres=("is_accessible", "sum"),
            active_cre_ccres=("is_active_cre", "sum"),
            enhancer_like_ccres=("activity_state", lambda s: int((s == "enhancer_like").sum())),
            promoter_like_ccres=("activity_state", lambda s: int((s == "promoter_like").sum())),
            mixed_mark_ccres=("activity_state", lambda s: int((s == "promoter_and_enhancer_marks").sum())),
            max_ca_z=("ca_z", "max"),
            max_h3k27ac_z=("h3k27ac_z", "max"),
            max_h3k4me3_z=("h3k4me3_z", "max"),
            max_ctcf_z=("ctcf_z", "max"),
        )
        .reset_index()
        .sort_values(
            ["query_id", "active_cre_ccres", "accessible_ccres", "max_h3k27ac_z", "max_h3k4me3_z", "biosample_name"],
            ascending=[True, False, False, False, False, True],
        )
        .reset_index(drop=True)
    )


def top_n_per_query(summary_df: pd.DataFrame, n: int = 25) -> pd.DataFrame:
    if summary_df.empty:
        return pd.DataFrame()
    parts = [sub.head(n) for _, sub in summary_df.groupby("query_id", sort=False)]
    return pd.concat(parts, ignore_index=True)


def validate_activity_df(activity_df: pd.DataFrame, allow_empty: bool) -> None:
    if activity_df.empty:
        if allow_empty:
            return
        raise WorkflowError(
            "No cCRE activity rows were returned. This usually means the API endpoint did not return biosample-specific data."
        )
    if all(col in activity_df.columns for col in SCORE_COLUMNS):
        informative_scores = int(activity_df[SCORE_COLUMNS].notna().sum().sum())
    else:
        informative_scores = 0
    informative_experiments = 0
    for col in ["dnase_experiment", "atac_experiment", "h3k4me3_experiment", "h3k27ac_experiment", "ctcf_experiment"]:
        if col in activity_df.columns:
            informative_experiments += int((activity_df[col].fillna("") != "").sum())
    if informative_scores == 0 and informative_experiments == 0 and not allow_empty:
        raise WorkflowError(
            "The run recovered overlaps, but no assay Z-scores or experiment accessions for any overlapping cCRE. "
            "Do not interpret the activity summary tables from this run. Retry with the documented endpoint "
            "https://factorbook.api.wenglab.org/graphql, or rerun later if the SCREEN API is temporarily unavailable."
        )


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, sep="\t", index=False, na_rep="NA")


def main() -> int:
    args = parse_args()
    outdir = Path(args.outdir)
    ensure_dir(outdir)
    cache_dir = outdir / "cache"
    activity_cache = cache_dir / "activity"
    ensure_dir(cache_dir)
    ensure_dir(activity_cache)

    log("Reading input BED")
    query_df = read_query_bed(Path(args.regions))
    log(f"Loaded {len(query_df):,} query intervals")

    ccre_bed = prepare_ccre_bed(args, outdir)
    log("Reading cCRE BED")
    ccre_df = read_ccre_bed(ccre_bed)
    log(f"Loaded {len(ccre_df):,} cCRE intervals")

    log("Computing overlaps")
    overlaps_df = overlap_rows(
        query_df=query_df,
        ccre_df=ccre_df,
        min_overlap_bp=args.min_overlap_bp,
        min_query_frac=args.min_query_frac,
        min_ccre_frac=args.min_ccre_frac,
    )

    if args.write_intermediates:
        write_tsv(overlaps_df, outdir / "roi_vs_ccre.tsv")

    if overlaps_df.empty:
        log("No overlaps found; exiting")
        return 0

    overlapping_ccres = (
        overlaps_df[["ccre_accession", "ccre_group", "ccre_chrom", "ccre_start", "ccre_end", "ccre_width"]]
        .drop_duplicates()
        .sort_values(["ccre_chrom", "ccre_start", "ccre_end", "ccre_accession"])
        .reset_index(drop=True)
    )
    if args.max_ccres is not None:
        overlapping_ccres = overlapping_ccres.head(args.max_ccres).copy()
        overlaps_df = overlaps_df[overlaps_df["ccre_accession"].isin(set(overlapping_ccres["ccre_accession"]))].copy()

    write_tsv(overlapping_ccres, outdir / "overlapping_ccres.tsv")
    log(f"Found {len(overlapping_ccres):,} unique overlapping cCREs")

    client = GraphQLClient(
        url=args.graphql_url,
        timeout=args.request_timeout,
        max_retries=args.max_retries,
        sleep_seconds=args.sleep_seconds,
    )

    api_assembly = ASSEMBLY_API_NAME[args.assembly]

    log("Fetching biosample metadata")
    biosample_meta = fetch_biosample_metadata(client, api_assembly, cache_dir)
    write_tsv(biosample_meta, outdir / "biosample_metadata.tsv")
    log(f"Retrieved metadata for {len(biosample_meta):,} biosamples")

    log("Fetching biosample-specific cCRE activity")
    activity_df = fetch_all_activities(
        accessions=list(overlapping_ccres["ccre_accession"].astype(str)),
        assembly=api_assembly,
        client=client,
        biosample_meta=biosample_meta,
        cache_dir=activity_cache,
        threshold=args.activity_threshold,
        workers=args.workers,
    )
    validate_activity_df(activity_df, allow_empty=args.allow_empty_activity)

    if args.write_intermediates:
        ccre_summary_df = summarize_ccre_activity(activity_df)
        ccre_summary_df = overlapping_ccres.merge(ccre_summary_df, on="ccre_accession", how="left")
        write_tsv(ccre_summary_df, outdir / "ccre_activity_long.tsv")

    roi_activity_df = overlaps_df.merge(activity_df, on="ccre_accession", how="left")
    write_tsv(roi_activity_df, outdir / "roi_activity_long.tsv")

    if args.write_intermediates:
        roi_bio_summary_df = summarize_roi_biosamples(roi_activity_df)
        write_tsv(roi_bio_summary_df, outdir / "roi_biosample_summary.tsv")
        roi_bio_top_df = top_n_per_query(roi_bio_summary_df, n=25)
        write_tsv(roi_bio_top_df, outdir / "roi_biosample_top.tsv")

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
