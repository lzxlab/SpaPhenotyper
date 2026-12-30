#!/usr/bin/env python3
"""Run KongNet PanNuke plus CoNIC and export a PanNuke-anchored cell table."""

from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from scipy.spatial import cKDTree


PANNuke_FINAL = {
    "Neoplastic": "tumor",
    "Connective": "caf_like_stroma",
    "Dead": "dead",
    "Epithelial": "epithelial_other",
}
LYMPHOID_TYPES = {"Lymphocyte", "Plasma"}


def load_config(path: Path | None) -> dict[str, Any]:
    if path is None:
        return {}
    with path.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def cfg(config: dict[str, Any], section: str, key: str, fallback: Any) -> Any:
    return config.get(section, {}).get(key, fallback)


def resolve_read_path(slide_path: Path, alias_dir: Path, mode: str) -> tuple[Path, str]:
    """Use an .svs alias when an image format is not opened reliably as TIFF."""
    if mode == "never":
        return slide_path, "original"
    if mode not in {"auto", "always"}:
        raise ValueError("use_openslide_alias must be auto, always, or never")
    if mode == "auto" and slide_path.suffix.lower() in {".svs", ".ndpi", ".mrxs"}:
        return slide_path, "original"
    alias_dir.mkdir(parents=True, exist_ok=True)
    alias_path = alias_dir / f"{slide_path.stem}.svs"
    if alias_path.exists() or alias_path.is_symlink():
        try:
            if alias_path.resolve() == slide_path.resolve():
                return alias_path, "alias_existing"
        except OSError:
            pass
        alias_path.unlink()
    try:
        alias_path.symlink_to(slide_path.resolve())
        return alias_path, "alias_symlink"
    except OSError:
        shutil.copy2(slide_path, alias_path)
        return alias_path, "alias_copy"


def annotation_rows(db_path: Path, slide_id: str, model_name: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    from tiatoolbox.annotation.storage import SQLiteStore
    store = SQLiteStore(db_path)
    for annotation_id, annotation in store.items():
        properties = dict(annotation.properties)
        geometry = annotation.geometry
        raw_type = str(properties.get("type", "UNKNOWN"))
        probability = properties.get("probability", np.nan)
        row: dict[str, Any] = {
            "slide_id": slide_id,
            "source_model": model_name,
            "annotation_id": str(annotation_id),
            "x": float(geometry.x),
            "y": float(geometry.y),
            "raw_type": raw_type,
            "probability": probability,
        }
        for key, value in properties.items():
            if key in {"type", "probability"}:
                continue
            if isinstance(value, (str, int, float, bool)) or value is None:
                row[f"model_property_{key}"] = value
        rows.append(row)
    return rows


def find_annotation_db(run_dir: Path, slide_stem: str) -> Path:
    preferred = run_dir / f"{slide_stem}.db"
    if preferred.exists():
        return preferred
    candidates = list(run_dir.rglob("*.db"))
    if len(candidates) != 1:
        raise FileNotFoundError(f"Could not identify annotation-store DB in {run_dir}")
    return candidates[0]


def run_model(
    model_name: str,
    weights: Path,
    read_path: Path,
    output_dir: Path,
    batch_size: int,
    num_workers: int,
    device: str,
    auto_get_mask: bool,
    overwrite: bool,
) -> tuple[Path, float]:
    run_dir = output_dir / "tiatoolbox_run"
    if not overwrite:
        try:
            existing = find_annotation_db(run_dir, read_path.stem)
            raise FileExistsError(f"Use a new output directory or --overwrite for {existing}")
        except FileNotFoundError:
            pass
    run_dir.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    from tiatoolbox.models.engine.nucleus_detector import NucleusDetector
    detector = NucleusDetector(
        model=model_name,
        weights=str(weights),
        batch_size=batch_size,
        num_workers=num_workers,
        device=device,
        verbose=True,
    )
    detector.run(
        images=[str(read_path)],
        patch_mode=False,
        save_dir=run_dir,
        output_type="annotationstore",
        auto_get_mask=auto_get_mask,
        overwrite=True,
    )
    return find_annotation_db(run_dir, read_path.stem), time.monotonic() - started


def nearest_matches(
    anchors: pd.DataFrame,
    candidates: pd.DataFrame,
    mpp: float,
    radius_um: float,
    mutual: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n = len(anchors)
    indices = np.full(n, -1, dtype=int)
    distances = np.full(n, np.nan, dtype=float)
    matched = np.zeros(n, dtype=bool)
    if n == 0 or candidates.empty:
        return indices, distances, matched
    anchor_xy = anchors[["x", "y"]].to_numpy(dtype=float) * mpp
    candidate_xy = candidates[["x", "y"]].to_numpy(dtype=float) * mpp
    candidate_tree = cKDTree(candidate_xy)
    distance, nearest = candidate_tree.query(anchor_xy, k=1)
    valid = np.isfinite(distance) & (distance <= radius_um) & (nearest < len(candidates))
    indices[valid] = nearest[valid]
    distances[valid] = distance[valid]
    matched[valid] = True
    if mutual and valid.any():
        anchor_tree = cKDTree(anchor_xy)
        _, candidate_nearest_anchor = anchor_tree.query(candidate_xy, k=1)
        valid_positions = np.flatnonzero(valid)
        matched[valid_positions] &= candidate_nearest_anchor[indices[valid_positions]] == valid_positions
    return indices, distances, matched


def build_anchored_table(
    pannuke: pd.DataFrame,
    conic: pd.DataFrame,
    mpp: float,
    match_radius_um: float,
    lymphoid_radius_um: float,
    mutual: bool,
    refine_mode: str,
) -> pd.DataFrame:
    if not np.isfinite(mpp) or mpp <= 0:
        raise ValueError("Provide a positive slide-specific pixel size.")
    if pannuke.empty:
        raise ValueError("No PanNuke detections.")
    if conic.empty:
        raise ValueError("No CoNIC detections. Check the slide and model run.")
    anchors = pannuke.copy().reset_index(drop=True)
    overall_idx, overall_dist, overall_match = nearest_matches(
        anchors, conic, mpp, match_radius_um, mutual
    )
    lymphoid = conic[conic["raw_type"].isin(LYMPHOID_TYPES)].copy().reset_index(drop=True)
    lymph_idx, lymph_dist, lymph_match = nearest_matches(
        anchors, lymphoid, mpp, lymphoid_radius_um, False
    )
    anchors = anchors.rename(
        columns={
            "annotation_id": "pannuke_annotation_id",
            "raw_type": "pannuke_raw_type",
            "probability": "pannuke_probability",
        }
    )
    anchors["overlay_distance_um"] = overall_dist
    anchors["overlay_status"] = np.where(overall_match, "matched_conic_overlay", "no_conic_overlay")
    anchors["lymphoid_positive_distance_um"] = lymph_dist
    anchors["lymphoid_positive_match"] = lymph_match
    anchors["conic_annotation_id"] = pd.NA
    anchors["conic_raw_type"] = pd.NA
    anchors["conic_probability"] = np.nan
    anchors["lymphoid_conic_annotation_id"] = pd.NA
    anchors["lymphoid_conic_raw_type"] = pd.NA
    anchors["lymphoid_conic_probability"] = np.nan
    if overall_match.any():
        source = conic.iloc[overall_idx[overall_match]]
        target = anchors.index[overall_match]
        anchors.loc[target, "conic_annotation_id"] = source["annotation_id"].to_numpy()
        anchors.loc[target, "conic_raw_type"] = source["raw_type"].to_numpy()
        anchors.loc[target, "conic_probability"] = source["probability"].to_numpy()
    if lymph_match.any():
        source = lymphoid.iloc[lymph_idx[lymph_match]]
        target = anchors.index[lymph_match]
        anchors.loc[target, "lymphoid_conic_annotation_id"] = source["annotation_id"].to_numpy()
        anchors.loc[target, "lymphoid_conic_raw_type"] = source["raw_type"].to_numpy()
        anchors.loc[target, "lymphoid_conic_probability"] = source["probability"].to_numpy()
    if refine_mode == "overall_mutual":
        lymphoid_call = anchors["overlay_status"].eq("matched_conic_overlay") & anchors["conic_raw_type"].isin(LYMPHOID_TYPES)
        subtype_source = anchors["conic_raw_type"]
    elif refine_mode == "lymphoid_positive":
        lymphoid_call = anchors["lymphoid_positive_match"]
        subtype_source = anchors["lymphoid_conic_raw_type"]
    else:
        raise ValueError("inflammatory_refine_mode must be overall_mutual or lymphoid_positive")
    anchors["inflammatory_refined_subtype"] = pd.NA
    inflammatory = anchors["pannuke_raw_type"].eq("Inflammatory")
    anchors.loc[inflammatory, "inflammatory_refined_subtype"] = "other_immune"
    anchors.loc[inflammatory & lymphoid_call, "inflammatory_refined_subtype"] = subtype_source[inflammatory & lymphoid_call]
    anchors["final_cell_group"] = anchors["pannuke_raw_type"].map(PANNuke_FINAL).fillna("other_immune")
    anchors.loc[inflammatory & anchors["inflammatory_refined_subtype"].isin(LYMPHOID_TYPES), "final_cell_group"] = "lymphocyte"
    anchors["analysis_cell_group"] = anchors["final_cell_group"].where(
        anchors["final_cell_group"].isin(["tumor", "caf_like_stroma", "lymphocyte"])
    )
    anchors["include_for_primary_analysis"] = anchors["analysis_cell_group"].notna().astype(int)
    anchors["slide_mpp_um_per_px"] = mpp
    anchors["inflammatory_refine_mode"] = refine_mode
    return anchors


def write_outputs(
    output_root: Path,
    slide_id: str,
    conic: pd.DataFrame,
    pannuke: pd.DataFrame,
    anchored: pd.DataFrame,
    metadata: dict[str, Any],
) -> None:
    raw_dir = output_root / "raw_detections" / slide_id
    merged_dir = output_root / "merged" / slide_id
    cell_dir = output_root / "single_cell" / slide_id
    for directory in (raw_dir, merged_dir, cell_dir):
        directory.mkdir(parents=True, exist_ok=True)
    conic.to_csv(raw_dir / f"{slide_id}_conic_detections.csv", index=False)
    pannuke.to_csv(raw_dir / f"{slide_id}_pannuke_detections.csv", index=False)
    pd.concat([conic, pannuke], ignore_index=True, sort=False).to_csv(
        merged_dir / f"{slide_id}_kongnet_full_merged.csv", index=False
    )
    cell_csv = cell_dir / f"{slide_id}_kongnet_anchored_single_cells.csv"
    anchored.to_csv(cell_csv, index=False)
    anchored.to_csv(cell_csv.with_suffix(".tsv"), index=False, sep="\t")
    counts = anchored["final_cell_group"].value_counts(dropna=False).to_dict()
    summary = {**metadata, "slide_id": slide_id, "anchor_cell_count": len(anchored), **{f"n_{key}": value for key, value in counts.items()}}
    with (cell_dir / f"{slide_id}_summary.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, default=str)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--pannuke-weights", type=Path)
    parser.add_argument("--conic-weights", type=Path)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--slide-mpp", type=float)
    parser.add_argument("--batch-size", type=int)
    parser.add_argument("--num-workers", type=int)
    parser.add_argument("--device")
    parser.add_argument("--match-radius-um", type=float)
    parser.add_argument("--lymphoid-radius-um", type=float)
    parser.add_argument("--inflammatory-refine-mode", choices=["overall_mutual", "lymphoid_positive"])
    parser.add_argument("--no-mutual-nearest", action="store_true")
    parser.add_argument("--reader-alias", choices=["auto", "always", "never"])
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    config = load_config(args.config)
    pannuke_weights = args.pannuke_weights or Path(cfg(config, "models", "pannuke_weights", ""))
    conic_weights = args.conic_weights or Path(cfg(config, "models", "conic_weights", ""))
    if not args.input.is_file():
        raise FileNotFoundError(f"Input slide not found: {args.input}")
    if not pannuke_weights.is_file() or not conic_weights.is_file():
        raise FileNotFoundError("Provide existing --pannuke-weights and --conic-weights files.")
    inference = config.get("inference", {})
    phenotype = config.get("phenotyping", {})
    mpp = args.slide_mpp
    if mpp is None or not np.isfinite(mpp) or mpp <= 0:
        parser.error("Supply an audited positive --slide-mpp in micrometers per pixel.")
    batch_size = args.batch_size if args.batch_size is not None else int(inference.get("batch_size", 4))
    num_workers = args.num_workers if args.num_workers is not None else int(inference.get("num_workers", 2))
    device = args.device or inference.get("device", "cuda")
    alias_mode = args.reader_alias or inference.get("use_openslide_alias", "auto")
    match_radius_um = args.match_radius_um if args.match_radius_um is not None else float(phenotype.get("match_radius_um", 5.0))
    lymphoid_radius_um = args.lymphoid_radius_um if args.lymphoid_radius_um is not None else float(phenotype.get("lymphoid_radius_um", match_radius_um))
    refine_mode = args.inflammatory_refine_mode or phenotype.get("inflammatory_refine_mode", "lymphoid_positive")
    mutual = False if args.no_mutual_nearest else bool(phenotype.get("require_mutual_nearest", True))
    if refine_mode == "overall_mutual" and not mutual:
        parser.error("overall_mutual requires reciprocal matching.")
    if not all(np.isfinite(x) and x > 0 for x in (match_radius_um, lymphoid_radius_um)):
        parser.error("Matching radii must be positive and finite.")
    # The auxiliary overlay may be reciprocal even when the lymphoid query is one-way.
    slide_id = args.input.stem
    if slide_id in {"", ".", ".."}:
        parser.error("Invalid slide ID.")
    aliases = args.output_root / "runs" / "reader_aliases"
    read_path, read_mode = resolve_read_path(args.input, aliases, alias_mode)
    started = time.monotonic()
    conic_db, conic_seconds = run_model("KongNet_CoNIC_1", conic_weights, read_path, args.output_root / "model_runs" / "conic" / slide_id, batch_size, num_workers, device, bool(inference.get("auto_get_mask", True)), args.overwrite)
    pannuke_db, pannuke_seconds = run_model("KongNet_PanNuke_1", pannuke_weights, read_path, args.output_root / "model_runs" / "pannuke" / slide_id, batch_size, num_workers, device, bool(inference.get("auto_get_mask", True)), args.overwrite)
    conic = pd.DataFrame(annotation_rows(conic_db, slide_id, "KongNet_CoNIC_1"))
    pannuke = pd.DataFrame(annotation_rows(pannuke_db, slide_id, "KongNet_PanNuke_1"))
    anchored = build_anchored_table(pannuke, conic, mpp, match_radius_um, lymphoid_radius_um, mutual, refine_mode)
    write_outputs(args.output_root, slide_id, conic, pannuke, anchored, {
        "source_slide": str(args.input.resolve()), "read_path": str(read_path), "read_mode": read_mode,
        "slide_mpp_um_per_px": mpp, "match_radius_um": match_radius_um,
        "lymphoid_radius_um": lymphoid_radius_um, "require_mutual_nearest": mutual,
        "primary_matching_is_reciprocal": refine_mode == "overall_mutual",
        "primary_radius_um": match_radius_um if refine_mode == "overall_mutual" else lymphoid_radius_um,
        "inflammatory_refine_mode": refine_mode, "conic_runtime_seconds": conic_seconds,
        "pannuke_runtime_seconds": pannuke_seconds, "total_runtime_seconds": time.monotonic() - started,
    })
    print(f"Completed {slide_id}: {args.output_root / 'single_cell' / slide_id}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
