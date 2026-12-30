#!/usr/bin/env python3
"""Run the portable KongNet workflow on a directory of whole-slide images."""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


SUPPORTED_SUFFIXES = {".svs", ".tif", ".tiff", ".qptiff", ".ndpi", ".mrxs"}


def discover_slides(input_dir: Path, recursive: bool) -> list[Path]:
    iterator = input_dir.rglob("*") if recursive else input_dir.glob("*")
    return sorted(
        (path for path in iterator if path.is_file() and path.suffix.lower() in SUPPORTED_SUFFIXES),
        key=lambda path: (path.stat().st_size, path.name),
    )


def read_mpp_table(path: Path | None, column: str) -> dict[str, float]:
    if path is None:
        return {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle)
        if not rows.fieldnames or "slide_id" not in rows.fieldnames or column not in rows.fieldnames:
            raise ValueError(f"MPP table must contain slide_id and {column}: {path}")
        result = {}
        for row in rows:
            key = row["slide_id"].strip()
            if key in result or not key:
                raise ValueError("Missing or repeated slide_id in MPP table")
            result[key] = float(row[column])
        return result


def run_one(slide: Path, args: argparse.Namespace, mpp_by_id: dict[str, float]) -> dict[str, str]:
    slide_id = slide.stem
    cell_csv = args.output_root / "single_cell" / slide_id / f"{slide_id}_kongnet_anchored_single_cells.csv"
    if args.skip_existing and cell_csv.exists():
        return {"slide_id": slide_id, "slide_path": str(slide), "status": "skipped_existing", "elapsed_seconds": ""}
    mpp = mpp_by_id.get(slide_id, args.default_mpp)
    command = [
        sys.executable,
        str(Path(__file__).with_name("run_kongnet_dual.py")),
        "--input", str(slide),
        "--output-root", str(args.output_root),
        "--pannuke-weights", str(args.pannuke_weights),
        "--conic-weights", str(args.conic_weights),
        "--slide-mpp", str(mpp),
        "--batch-size", str(args.batch_size),
        "--num-workers", str(args.num_workers),
        "--match-radius-um", str(args.match_radius_um),
        "--lymphoid-radius-um", str(args.lymphoid_radius_um),
        "--inflammatory-refine-mode", args.inflammatory_refine_mode,
        "--reader-alias", args.reader_alias,
    ]
    if args.config:
        command.extend(["--config", str(args.config)])
    if args.no_mutual_nearest:
        command.append("--no-mutual-nearest")
    if args.overwrite:
        command.append("--overwrite")
    log_path = args.output_root / "logs" / f"{slide_id}.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    with log_path.open("a", encoding="utf-8") as handle:
        handle.write("$ " + " ".join(command) + "\n")
        handle.flush()
        completed = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
    elapsed = time.monotonic() - started
    return {
        "slide_id": slide_id,
        "slide_path": str(slide),
        "status": "completed" if completed.returncode == 0 else f"failed_exit_{completed.returncode}",
        "elapsed_seconds": f"{elapsed:.3f}",
        "log_path": str(log_path),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--pannuke-weights", type=Path, required=True)
    parser.add_argument("--conic-weights", type=Path, required=True)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--mpp-csv", type=Path, help="CSV from inspect_slide_metadata.py or a slide_id/MPP table.")
    parser.add_argument("--mpp-column", default="mpp_um_per_px")
    parser.add_argument("--default-mpp", type=float, default=None)
    parser.add_argument("--match-radius-um", type=float, default=5.0)
    parser.add_argument("--lymphoid-radius-um", type=float, default=5.0)
    parser.add_argument("--inflammatory-refine-mode", choices=["overall_mutual", "lymphoid_positive"], default="lymphoid_positive")
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--num-workers", type=int, default=2)
    parser.add_argument("--max-parallel-slides", type=int, default=1)
    parser.add_argument("--reader-alias", choices=["auto", "always", "never"], default="auto")
    parser.add_argument("--recursive", action="store_true")
    parser.add_argument("--skip-existing", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--no-mutual-nearest", action="store_true")
    args = parser.parse_args()
    if args.max_parallel_slides < 1:
        raise ValueError("--max-parallel-slides must be at least 1")
    slides = discover_slides(args.input_dir, args.recursive)
    if not slides:
        raise FileNotFoundError(f"No supported slides found under {args.input_dir}")
    mpp_by_id = read_mpp_table(args.mpp_csv, args.mpp_column)
    if len(set(s.stem for s in slides)) != len(slides):
        raise ValueError("Each slide must have a unique filename stem.")
    for slide in slides:
        mpp = mpp_by_id.get(slide.stem, args.default_mpp)
        if mpp is None or not math.isfinite(mpp) or mpp <= 0:
            raise ValueError(f"Missing or invalid MPP for {slide.stem}")
    args.output_root.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, str]] = []
    status_path = args.output_root / "batch_status.tsv"
    print(f"Slides: {len(slides)}; parallel slides: {args.max_parallel_slides}", flush=True)
    with ThreadPoolExecutor(max_workers=args.max_parallel_slides) as pool:
        futures = {pool.submit(run_one, slide, args, mpp_by_id): slide.stem for slide in slides}
        for index, future in enumerate(as_completed(futures), start=1):
            slide_id = futures[future]
            try:
                row = future.result()
            except Exception as exc:
                row = {"slide_id": slide_id, "slide_path": "", "status": f"failed_exception: {exc}", "elapsed_seconds": ""}
            rows.append(row)
            with status_path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=sorted({key for item in rows for key in item}), delimiter="\t")
                writer.writeheader()
                writer.writerows(rows)
            print(f"[{index}/{len(slides)}] {slide_id}: {row['status']}", flush=True)
    failures = [row for row in rows if not row["status"].startswith(("completed", "skipped"))]
    print(f"Batch status: {status_path}")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
