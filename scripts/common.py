#!/usr/bin/env python3
"""Shared exact-arithmetic helpers for the public Chebotarev certificates."""

from __future__ import annotations

from collections import Counter
from pathlib import Path
import shutil
import subprocess


ROOT = Path(__file__).resolve().parent.parent


def run_gp(script: Path, output: Path, diagnostics: Path, env: dict[str, str]) -> None:
    """Run a PARI/GP certificate and atomically install its standard output."""
    gp = shutil.which("gp")
    if gp is None:
        raise SystemExit("PARI/GP executable 'gp' was not found on PATH")
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(f".{output.name}.tmp")
    with temporary.open("w", encoding="utf-8") as stdout, diagnostics.open(
        "w", encoding="utf-8"
    ) as stderr:
        completed = subprocess.run(
            [gp, "-q", "-f", "-s", "512M", str(script)],
            cwd=ROOT,
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=stdout,
            stderr=stderr,
            check=False,
        )
    if completed.returncode:
        raise SystemExit(
            f"PARI certificate {script.name} failed with status "
            f"{completed.returncode}; see {diagnostics}"
        )
    if "***" in diagnostics.read_text(encoding="utf-8"):
        raise SystemExit(f"PARI reported an error; see {diagnostics}")
    temporary.replace(output)


# Rational power orbits have the same natural degree-23 permutation shape and
# the same value of the rational degree-253 character.
M23_SHAPES: dict[tuple[int, ...], tuple[str, int, int]] = {
    (1,) * 23: ("1A", 253, 1),
    (1,) * 7 + (2,) * 8: ("2A", 13, 3_795),
    (1,) * 5 + (3,) * 6: ("3A", 1, 56_672),
    (1,) * 3 + (2,) * 2 + (4,) * 4: ("4A", 1, 318_780),
    (1,) * 3 + (5,) * 4: ("5A", -2, 680_064),
    (1,) + (2,) * 2 + (3,) * 2 + (6,) * 2: ("6A", 1, 850_080),
    (1,) * 2 + (7,) * 3: ("7AB", 1, 1_457_280),
    (1, 2, 4) + (8,) * 2: ("8A", -1, 1_275_120),
    (1,) + (11,) * 2: ("11AB", 0, 1_854_720),
    (2, 7, 14): ("14AB", -1, 1_457_280),
    (3, 5, 15): ("15AB", 1, 1_360_128),
    (23,): ("23AB", 0, 887_040),
}


def parse_degrees(text: str) -> tuple[int, ...]:
    degrees = tuple(sorted(int(value) for value in text.split(",")))
    if not degrees or any(value <= 0 for value in degrees) or sum(degrees) != 23:
        raise ValueError(f"invalid factor-degree pattern {text!r}")
    return degrees


def shape_text(shape: tuple[int, ...]) -> str:
    counts = Counter(shape)
    return " ".join(
        str(length) if count == 1 else f"{length}^{count}"
        for length, count in sorted(counts.items())
    )
