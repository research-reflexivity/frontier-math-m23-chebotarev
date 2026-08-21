#!/usr/bin/env python3
"""Generate the normalization-free finite-field audit for the Elkies cover."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
from statistics import fmean

from common import M23_SHAPES, parse_degrees, run_gp, shape_text


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--norm-bound", type=int, default=500)
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=ROOT / "results-elkies-audit",
    )
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty table {path}")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    if args.norm_bound != 500:
        raise SystemExit("the published audit uses --norm-bound 500")

    results_dir = args.results_dir.resolve()
    results_dir.mkdir(parents=True, exist_ok=True)
    raw_path = results_dir / "elkies_cycle_shapes.tsv"
    diagnostics = results_dir / "sampler.stderr.log"
    env = os.environ.copy()
    env.update(
        {
            "M23_ZETA_CYCLE_BOUND": str(args.norm_bound),
            "M23_ZETA_ELKIES_COVER": str(
                ROOT / "families/elkies-2013/elkies_cover.gp"
            ),
        }
    )
    run_gp(HERE / "sample_elkies_cycle_shapes.gp", raw_path, diagnostics, env)

    rows: list[dict[str, object]] = []
    with raw_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(
            (line for line in handle if not line.startswith("#")),
            delimiter="\t",
        )
        expected = [
            "prime",
            "factor_index",
            "residue_degree",
            "norm",
            "t_index",
            "good",
            "a_p",
            "fixed_points",
            "factor_degrees",
        ]
        if reader.fieldnames != expected:
            raise ValueError(f"unexpected Elkies sampler schema: {reader.fieldnames}")
        for source in reader:
            good = source["good"] == "1"
            shape: tuple[int, ...] | None = None
            class_name = "NA"
            chi253: int | str = "NA"
            compatible: bool | str = "NA"
            trace: int | str = "NA"
            fixed: int | str = "NA"
            natural_shape = "NA"
            if good:
                shape = parse_degrees(source["factor_degrees"])
                profile = M23_SHAPES.get(shape)
                compatible = profile is not None
                if profile is None:
                    raise ArithmeticError(
                        "factorization pattern outside the natural M23 action at "
                        f"p={source['prime']}, ideal={source['factor_index']}, "
                        f"t={source['t_index']}: {shape}"
                    )
                class_name, chi253, _mass = profile
                trace = int(source["a_p"])
                fixed = int(source["fixed_points"])
                if fixed != shape.count(1) or trace != fixed - 1:
                    raise ArithmeticError("fixed-point/factorization mismatch")
                natural_shape = shape_text(shape)
            elif source["a_p"] != "NA" or source["factor_degrees"] != "NA":
                raise ArithmeticError("bad fiber carries numerical Frobenius data")

            norm = int(source["norm"])
            rows.append(
                {
                    "family": "elkies",
                    "family_label": "Elkies M23",
                    "group": "M23",
                    "prime": int(source["prime"]),
                    "factor_index": int(source["factor_index"]),
                    "residue_degree": int(source["residue_degree"]),
                    "norm": norm,
                    "parameter_index": int(source["t_index"]),
                    "parameter_residue": int(source["t_index"]),
                    "certification_prime": False,
                    "good": good,
                    "trace": trace,
                    "fixed_points": fixed,
                    "factor_degrees": (
                        ",".join(map(str, shape)) if shape is not None else "NA"
                    ),
                    "natural_shape": natural_shape,
                    "m23_compatible": compatible,
                    "m23_class": class_name,
                    "chi253": chi253,
                    "band": "2-500",
                }
            )

    by_place: dict[tuple[int, int, int, int], list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        key = (
            int(row["prime"]),
            int(row["factor_index"]),
            int(row["residue_degree"]),
            int(row["norm"]),
        )
        by_place[key].append(row)

    place_rows: list[dict[str, object]] = []
    for key, local in sorted(by_place.items()):
        norm = key[3]
        if len(local) != norm or {
            int(row["parameter_index"]) for row in local
        } != set(range(norm)):
            raise ArithmeticError(f"incomplete Elkies scan at place {key}")
        good = [row for row in local if bool(row["good"])]
        chi_values = [int(row["chi253"]) for row in good]
        place_rows.append(
            {
                "prime": key[0],
                "factor_index": key[1],
                "residue_degree": key[2],
                "norm": norm,
                "row_count": len(local),
                "good_count": len(good),
                "bad_count": len(local) - len(good),
                "chi253_mean": fmean(chi_values) if chi_values else math.nan,
                "chi253_second_moment": (
                    fmean(value * value for value in chi_values)
                    if chi_values
                    else math.nan
                ),
            }
        )

    good_rows = [row for row in rows if bool(row["good"])]
    chi_values = [int(row["chi253"]) for row in good_rows]
    summary = {
        "schema": "m23-chebotarev.elkies-finite-audit.v1",
        "norm_bound": args.norm_bound,
        "place_count": len(place_rows),
        "fiber_count": len(rows),
        "good_count": len(good_rows),
        "bad_count": len(rows) - len(good_rows),
        "forbidden_m23_shapes": 0,
        "chi253_mean": fmean(chi_values),
        "chi253_second_moment": fmean(value * value for value in chi_values),
    }
    if summary["place_count"] != 90 or summary["good_count"] != 24_466:
        raise ArithmeticError(f"published Elkies audit totals changed: {summary}")

    coded_path = results_dir / "class_coded_fibers.tsv"
    places_path = results_dir / "place_summary.tsv"
    summary_path = results_dir / "summary.json"
    write_tsv(coded_path, rows)
    write_tsv(places_path, place_rows)
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    checksum_path = results_dir / "SHA256SUMS"
    hashed = [raw_path, diagnostics, coded_path, places_path, summary_path]
    checksum_path.write_text(
        "".join(f"{sha256(path)}  {path.name}\n" for path in hashed),
        encoding="utf-8",
    )
    print(
        "Elkies audit: "
        f"places={summary['place_count']} good_fibers={summary['good_count']} "
        f"mean={summary['chi253_mean']:+.6f} "
        f"second_moment={summary['chi253_second_moment']:.6f}"
    )


if __name__ == "__main__":
    main()
