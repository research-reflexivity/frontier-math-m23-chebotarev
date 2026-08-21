#!/usr/bin/env python3
"""Certify the characteristic-2 bad-reduction picture for both M23 covers."""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path

from common import run_gp


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(
            csv.DictReader(
                (line for line in handle if not line.startswith("#")),
                delimiter="\t",
            )
        )
    if not rows:
        raise ArithmeticError(f"empty table: {path}")
    return rows


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_exact(path: Path) -> tuple[dict[str, int], list[dict[str, int]]]:
    rows = read_tsv(path)
    observed = {
        (
            row["cover"],
            row["locus"],
            row["degree_or_contribution"],
            row["status"],
        )
        for row in rows
    }
    required = {
        (
            "hjlppz",
            "branch_divisor",
            "0,(1_double)",
            "naive_target_collision",
        ),
        (
            "hjlppz",
            "stable_target_branches",
            "0,1,infinity",
            "sqrt_minus_23_in_Q2",
        ),
        (
            "hjlppz",
            "published_newton_blocks",
            "3,4,16",
            "slopes_-2,-1,0",
        ),
        (
            "hjlppz",
            "optimal_newton_blocks",
            "3,16,4",
            "slopes_-7/3,-9/4,-2",
        ),
        (
            "hjlppz",
            "gauss_extensions",
            ">=3",
            "bad_reduction_stable_target_obstruction",
        ),
        (
            "elkies",
            "all_prime_ideals",
            "3",
            "bad_reduction_leading_obstruction",
        ),
    }
    if not required <= observed:
        raise ArithmeticError(f"incomplete p=2 exact certificate: {required-observed}")

    elkies_rows: list[dict[str, int]] = []
    for row in rows:
        if row["cover"] != "elkies" or not row["locus"].startswith("prime_ideal_"):
            continue
        locus = row["locus"].split("_")
        index = int(locus[2])
        e = int(locus[3][1:])
        f = int(locus[4][1:])
        tau, leading, normalized = map(int, row["degree_or_contribution"].split(","))
        residue = int(row["status"].rsplit("_", 1)[1])
        elkies_rows.append(
            {
                "prime_index": index,
                "ramification_index": e,
                "residue_degree": f,
                "norm": 2**f,
                "tau_valuation": tau,
                "P_leading_valuation": leading,
                "normalized_leading_valuation": normalized,
                "normalized_leading_residue_mod_23": residue,
            }
        )
    elkies_rows.sort(key=lambda row: row["prime_index"])
    expected = [
        (1, 1, 1, 2, 39, 27, -12, 11),
        (2, 1, 1, 2, 42, 27, -15, 8),
        (3, 1, 2, 4, 49, 27, -22, 1),
    ]
    actual = [
        (
            row["prime_index"],
            row["ramification_index"],
            row["residue_degree"],
            row["norm"],
            row["tau_valuation"],
            row["P_leading_valuation"],
            row["normalized_leading_valuation"],
            row["normalized_leading_residue_mod_23"],
        )
        for row in elkies_rows
    ]
    if actual != expected:
        raise ArithmeticError(f"wrong Elkies p=2 valuation table: {actual}")
    return {"row_count": len(rows), "elkies_prime_ideal_count": len(elkies_rows)}, elkies_rows


def main() -> None:
    results_dir = ROOT / "results-wild-reduction-2"
    results_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(
        {
            "M23_ZETA_HJLPPZ_POLY": str(
                ROOT / "families/hjlppz-2026/polynomial_F.gp"
            ),
            "M23_ZETA_OPTIMAL_POLY": str(
                ROOT / "families/optimal-model/optimal_23_4_Z.gp"
            ),
            "M23_ZETA_ELKIES_COVER": str(
                ROOT / "families/elkies-2013/elkies_cover.gp"
            ),
        }
    )

    exact_path = results_dir / "exact_reduction_certificate.tsv"
    stderr_path = results_dir / "exact_reduction.stderr.log"
    run_gp(HERE / "certify_wild_reduction_2.gp", exact_path, stderr_path, env)
    exact, elkies_places = validate_exact(exact_path)

    generators = [
        "(g^3+g^2+9g-8)/2",
        "(g^3-g^2+11g-14)/6",
        "(g^3+2g^2+8g-5)/3",
    ]
    for place, generator in zip(elkies_places, generators, strict=True):
        place["ideal_generator"] = generator
        place["reduction"] = "certified_bad"
        place["minimum_potential_good_ramification_divisor"] = 23

    summary = {
        "schema": "m23-zeta.wild-reduction-2.v1",
        "status": "bad_reduction_certified_for_hjlppz_and_all_elkies_places",
        "rational_characteristic": 2,
        "hjlppz": {
            "place": "(2)",
            "reduction": "certified_bad",
            "naive_branch_reductions": [0, 1, 1],
            "stable_target_coordinate": "z=2*T/(T+sqrt(-23))",
            "stable_target_branch_reductions": ["0", "1", "infinity"],
            "sqrt_minus_23_in_Q2": True,
            "published_coordinate_newton_vertices": [[0, 10], [3, 4], [7, 0], [23, 0]],
            "published_coordinate_newton_slopes": ["-2", "-1", "0"],
            "published_coordinate_hensel_block_degrees": [3, 4, 16],
            "optimal_coordinate_newton_vertices": [[0, 51], [3, 44], [19, 8], [23, 0]],
            "optimal_coordinate_newton_slopes": ["-7/3", "-9/4", "-2"],
            "optimal_coordinate_hensel_block_degrees": [3, 16, 4],
            "minimum_gauss_extension_count": 3,
            "obstruction": "multiple_extensions_of_stable_target_gauss_valuation",
            "coordinate_independent": True,
            "persists_after_unramified_extension": True,
        },
        "elkies": {
            "coefficient_field_prime_profile": [[1, 1], [1, 1], [1, 2]],
            "prime_ideal_count": 3,
            "all_prime_ideals_bad": True,
            "obstruction": "normalized_leading_valuation_nonzero_mod_23",
            "persists_after_unramified_extension": True,
            "places": elkies_places,
        },
        "refined_exceptional_sets": {
            "hjlppz_exceptional_rational_support": [2, 3, 23],
            "hjlppz_certified_bad_rational_support": [2, 3],
            "hjlppz_unresolved_rational_support": [23],
            "elkies_exceptional_rational_support": [2, 3, 5, 23],
            "elkies_certified_bad_prime_ideal_count": 7,
            "elkies_unresolved_prime_ideal_count": 1,
            "elkies_total_exceptional_prime_ideal_count": 8,
        },
        "exact_certificate": exact,
    }
    summary["sha256"] = {
        exact_path.name: sha256(exact_path),
        stderr_path.name: sha256(stderr_path),
    }
    summary_path = results_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    elkies_table = "\n".join(
        "| {prime_index} | {ramification_index} | {residue_degree} | "
        "{norm} | `{ideal_generator}` | {tau_valuation} | "
        "{P_leading_valuation} | {normalized_leading_valuation} | "
        "{normalized_leading_residue_mod_23} |".format(**place)
        for place in elkies_places
    )
    report = f"""# Reduction at characteristic 2

## Result

Characteristic 2 is genuinely bad for both covers.

- The HJLPPZ place `(2)` has bad reduction, certified after replacing the
  colliding published target by its stable three-point coordinate.
- All three Elkies prime ideals above `2` have bad reduction, certified by
  exact maximal-order valuations.

## HJLPPZ: resolve the target collision first

In the published target coordinate,

```text
T*(T^2+23) = T*(T+1)^2  modulo 2,
```

so the two order-23 branch points collide.  The resulting naïve factorization

```text
(T+1)^8 * V^7 * (V^2+V+1)^8
```

cannot by itself decide good reduction.

The element `sqrt(-23)` lies in `Q_2`; exact maximal-order decomposition of
`Q(sqrt(-23))` gives two degree-one places above 2.  With `s^2=-23`, use

```text
z = 2*T/(T+s).
```

It sends the three branch points `T=0,s,-s` to `z=0,1,infinity`, so this is
the stable marked target.

For the published source coordinate, exact coefficient valuations give the
Newton vertices

```text
(0,10), (3,4), (7,0), (23,0),
```

with slopes `-2,-1,0` and horizontal lengths `3,4,16`.  The independent
optimal source coordinate gives

```text
(0,51), (3,44), (19,8), (23,0),
```

with slopes `-7/3,-9/4,-2` and lengths `3,16,4`.  Both embeddings of
`sqrt(-23)` into `Q_2` give the same valuation tables.

The Newton-polygon factorization theorem therefore splits the henselian
stable-target Gauss algebra into at least three factors of degrees
`{{3,4,16}}`.  A good connected special cover would give one Gauss extension
and a degree-23 residual function field.  Hence HJLPPZ is intrinsically bad
at 2.  The agreement of two birational source coordinates shows that this is
not a plane-model artifact.

## Elkies: all three local places

Write `B=P/tau`.  The order-23 source and target points are uniquely marked
at infinity.  A source change `x=a*y+b` changes the normalized leading
valuation only by `23*v(a)`.

| ideal index | e | f | norm | ideal generator | v(tau) | v(lead P) | v(lead B) | v(lead B) mod 23 |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
{elkies_table}

The normalized values `-12,-15,-22` are respectively `11,8,1` modulo 23.
Thus no local affine coordinate makes the leading coefficient a unit, and
all three places are bad.  The obstruction survives unramified extension;
any ramified extension on which it could disappear must have ramification
index divisible by 23.

## Exceptional-set consequence

Again the exceptional sets do not shrink, but only characteristic 23 remains
unresolved:

```text
HJLPPZ: exceptional 2,3,23; bad 2,3; unresolved 23.
Elkies:  8 exceptional ideals; 7 bad; only the ideal above 23 unresolved.
```

## Reproduce

```sh
make reduction-2
```
"""
    report_path = results_dir / "REPORT.md"
    report_path.write_text(report, encoding="utf-8")
    print("PASS: p=2 bad reduction certified for HJLPPZ and all Elkies places")
    print(f"Report: {report_path}")


if __name__ == "__main__":
    main()
