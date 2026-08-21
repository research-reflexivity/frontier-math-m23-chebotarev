#!/usr/bin/env python3
"""Certify the characteristic-23 bad-reduction picture for both M23 covers."""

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


def validate_exact(path: Path) -> dict[str, int]:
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
            "0_triple",
            "naive_target_collision",
        ),
        (
            "hjlppz",
            "stable_target_branches",
            "0,1,infinity",
            "ramified_quadratic_target_split",
        ),
        ("hjlppz", "published_newton_block", "23", "slope_0"),
        (
            "hjlppz",
            "residual_constant_pole_order",
            "4",
            "not_a_23rd_power",
        ),
        (
            "hjlppz",
            "residue_extension",
            "23",
            "purely_inseparable",
        ),
        (
            "hjlppz",
            "optimal_residual",
            "(W+20)^23",
            "inseparable_coordinate_collapse",
        ),
        (
            "hjlppz",
            "reduction",
            "bad",
            "stable_target_inseparability_obstruction",
        ),
        (
            "elkies",
            "prime_ideal_1_e4_f1",
            "-12,11,23",
            "leading_congruence_solvable",
        ),
        ("elkies", "forced_source_scaling", "pi^-1", "pi=g+6"),
        (
            "elkies",
            "residual_equation",
            "18*y^23-t",
            "purely_inseparable_degree_23",
        ),
        (
            "elkies",
            "reduction",
            "bad",
            "stable_target_inseparability_obstruction",
        ),
    }
    if not required <= observed:
        raise ArithmeticError(f"incomplete p=23 exact certificate: {required-observed}")
    return {"row_count": len(rows), "hjlppz_row_count": 7, "elkies_row_count": 4}


def main() -> None:
    results_dir = ROOT / "results-wild-reduction-23"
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
    run_gp(HERE / "certify_wild_reduction_23.gp", exact_path, stderr_path, env)
    exact = validate_exact(exact_path)

    endpoint = (
        "8*z^9+7*z^8+11*z^7+16*z^6+3*z^5+19*z^4+"
        "21*z^3+21*z^2+17*z+15"
    )
    summary = {
        "schema": "m23-zeta.wild-reduction-23.v1",
        "status": "all_refined_exceptional_places_classified_bad",
        "rational_characteristic": 23,
        "hjlppz": {
            "place": "(23)",
            "reduction": "certified_bad",
            "naive_branch_reduction": "0_triple",
            "stable_quadratic_field": "Q_23(s), s^2=-23",
            "stable_field_prime_profile": [[2, 1]],
            "stable_target_coordinate": "z=2*T/(T+s)",
            "stable_target_branch_reductions": ["0", "1", "infinity"],
            "published_coordinate_newton_block_degrees": [23],
            "published_coordinate_newton_slopes": ["0"],
            "residual_equation": f"V^23+({endpoint})/(z-1)^5",
            "residual_constant_pole_order_at_z_1": 4,
            "residual_constant_is_23rd_power": False,
            "residue_extension_degree": 23,
            "residue_extension_separability": "purely_inseparable",
            "optimal_coordinate_residual": "(W+20)^23",
            "obstruction": "inseparable_map_on_stable_target_component",
        },
        "elkies": {
            "coefficient_field_prime_profile": [[4, 1]],
            "prime_ideal_count": 1,
            "place": {
                "prime_index": 1,
                "ramification_index": 4,
                "residue_degree": 1,
                "norm": 23,
                "ideal_generator": "g+6",
                "tau_valuation": -12,
                "P_leading_valuation": 11,
                "normalized_leading_valuation": 23,
                "forced_source_scaling": "x=(g+6)^-1*y",
                "scaled_leading_residue": 18,
                "residual_equation": "18*y^23-t",
                "residue_extension_degree": 23,
                "residue_extension_separability": "purely_inseparable",
                "reduction": "certified_bad",
            },
            "obstruction": "inseparable_map_on_stable_target_component",
        },
        "refined_exceptional_sets": {
            "hjlppz_exceptional_rational_support": [2, 3, 23],
            "hjlppz_certified_bad_rational_support": [2, 3, 23],
            "hjlppz_unresolved_rational_support": [],
            "elkies_exceptional_rational_support": [2, 3, 5, 23],
            "elkies_certified_bad_prime_ideal_count": 8,
            "elkies_unresolved_prime_ideal_count": 0,
            "elkies_total_exceptional_prime_ideal_count": 8,
            "classification_complete": True,
        },
        "exact_certificate": exact,
    }
    summary["sha256"] = {
        exact_path.name: sha256(exact_path),
        stderr_path.name: sha256(stderr_path),
    }
    summary_path = results_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    report = f"""# Reduction at characteristic 23

## Result

Characteristic 23 is genuinely bad for both covers.  This completes the
classification of every place in the refined exceptional sets.

- HJLPPZ has a degree-23 purely inseparable residue extension on the stable
  three-point target.
- The unique Elkies prime ideal above 23 has the residual equation
  `18*y^23=t`, again purely inseparable of degree 23.

## HJLPPZ: stabilize the target

The published branch divisor reduces to `T^3` modulo 23, so all three marked
branch points collide.  Pass to `Q_23(s)`, where `s^2=-23`; its unique prime
has `(e,f)=(2,1)`.  The coordinate

```text
z = 2*T/(T+s)
```

sends `T=0,s,-s` to `z=0,1,infinity`.  On this stable target, the exact
coefficient valuations of the published degree-23 equation are

```text
0, infinity, 4, 2, 2, ..., 2, 0.
```

Thus its Newton polygon is one horizontal edge of length 23.  After integral
normalization the residual equation is

```text
V^23 + E(z)/(z-1)^5 = 0,
E(z) = {endpoint}.
```

The polynomial `E` has a simple zero at `z=1`, so the residual constant has
a pole of order 4.  Since 23 does not divide 4, that constant is not a
23rd power in `F_23(z)`.  The residual function-field extension therefore
has pure inseparable degree 23.  A separable good cover cannot have this
stable component, proving bad reduction.

As an independent check, the optimal `(23,4)` source coordinate has the same
single Newton block and residual polynomial

```text
(W+20)^23.
```

All 23 branches therefore collide in that coordinate, consistent with the
intrinsic inseparable residue extension rather than a removable plane-model
singularity.

## Elkies: the unique prime ideal above 23

The quartic coefficient field has one prime above 23, with `(e,f)=(4,1)`,
norm 23, and uniformizer `pi=g+6`.  For `B=P/tau`, exact valuations give

```text
v(tau)=-12,  v(lead(P))=11,  v(lead(B))=23.
```

Unlike the earlier leading obstructions, the last value is divisible by 23.
The forced scaling `x=pi^-1*y` makes the leading coefficient a unit.  Every
lower coefficient then has positive valuation, while the leading residue is
18.  Hence the residual equation is exactly

```text
18*y^23 - t = 0.
```

The parameter `t` has pole order 1 and is not a 23rd power in `F_23(t)`.
Thus this too is a purely inseparable extension of degree 23 and the cover
has bad reduction.

## Completed exceptional-place classification

```text
HJLPPZ: bad exactly at 2,3,23 among the refined exceptional places.
Elkies:  all 8 refined exceptional prime ideals are certified bad.
Unresolved places: none.
```

The separability criterion used here is the stable-reduction criterion in
Stefan Wewers, *Stable reduction of three point covers*, J. Theorie des
Nombres de Bordeaux 17 (2005), 405--421, DOI `10.5802/jtnb.498`.

## Reproduce

```sh
make reduction-23
```
"""
    report_path = results_dir / "REPORT.md"
    report_path.write_text(report, encoding="utf-8")
    print("PASS: p=23 bad reduction certified for HJLPPZ and Elkies")
    print(f"Report: {report_path}")


if __name__ == "__main__":
    main()
