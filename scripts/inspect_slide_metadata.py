#!/usr/bin/env python3
"""Audit image dimensions and microns-per-pixel metadata before inference."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUPPORTED_SUFFIXES = {".svs", ".tif", ".tiff", ".qptiff", ".ndpi", ".mrxs"}


def discover(input_dir: Path, recursive: bool) -> list[Path]:
    iterator = input_dir.rglob("*") if recursive else input_dir.glob("*")
    return sorted(path for path in iterator if path.is_file() and path.suffix.lower() in SUPPORTED_SUFFIXES)


def read_metadata(path: Path) -> dict[str, object]:
    row: dict[str, object] = {
        "slide_id": path.stem,
        "slide_path": str(path.resolve()),
        "suffix": path.suffix.lower(),
        "width_px": "",
        "height_px": "",
        "mpp_x_um_per_px": "",
        "mpp_y_um_per_px": "",
        "mpp_um_per_px": "",
        "objective_power": "",
        "metadata_source": "unavailable",
        "error": "",
    }
    try:
        import openslide

        slide = openslide.OpenSlide(str(path))
        props = dict(slide.properties)
        mpp_x = props.get("openslide.mpp-x") or props.get("aperio.MPP") or ""
        mpp_y = props.get("openslide.mpp-y") or props.get("aperio.MPP") or mpp_x
        row.update(
            {
                "width_px": slide.dimensions[0],
                "height_px": slide.dimensions[1],
                "mpp_x_um_per_px": mpp_x,
                "mpp_y_um_per_px": mpp_y,
                "mpp_um_per_px": mpp_x,
                "objective_power": props.get("openslide.objective-power") or props.get("aperio.AppMag") or "",
                "metadata_source": "openslide",
            }
        )
        slide.close()
    except Exception as exc:
        row["error"] = f"{type(exc).__name__}: {exc}"
    return row


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-csv", type=Path, required=True)
    parser.add_argument("--recursive", action="store_true")
    args = parser.parse_args()

    slides = discover(args.input_dir, args.recursive)
    if not slides:
        raise FileNotFoundError(f"No supported slide files found under {args.input_dir}")
    rows = [read_metadata(path) for path in slides]
    args.output_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Audited {len(rows)} slides: {args.output_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
