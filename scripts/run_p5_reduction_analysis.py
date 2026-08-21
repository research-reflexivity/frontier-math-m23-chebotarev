#!/usr/bin/env python3
"""Certify the mixed good/bad reduction picture above 5."""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path

from common import M23_SHAPES, parse_degrees, run_gp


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
        ("hjlppz", "branch_passport", "8,22,22", "genus_4_tame"),
        ("hjlppz", "node_parameter_degree", "78", "all_ordinary_etale"),
        (
            "hjlppz",
            "delta_total",
            "78+2*3+2*33=150",
            "simultaneous_normalization",
        ),
        (
            "hjlppz",
            "special_monodromy",
            "10200960",
            "M23_dedekind_atlas_gate",
        ),
        ("elkies", "prime_ideal_2_f2", "14,8,22", "genus_0_tame"),
        (
            "elkies",
            "special_monodromy",
            "10200960",
            "M23_dedekind_atlas_gate",
        ),
        (
            "elkies",
            "prime_ideal_tau_valuation_5_f2",
            "-5_mod_23",
            "bad_reduction_leading_obstruction",
        ),
    }
    if not required <= observed:
        raise ArithmeticError(f"incomplete p=5 exact certificate: {required-observed}")
    node_degrees = [
        int(row["degree_or_contribution"])
        for row in rows
        if row["cover"] == "hjlppz" and row["locus"] == "node_factor"
    ]
    if sum(node_degrees) != 78:
        raise ArithmeticError(f"HJ p=5 node degrees do not sum to 78: {node_degrees}")
    triple_points = [
        row
        for row in rows
        if row["cover"] == "hjlppz" and row["locus"] == "infinity_triple_point"
    ]
    if len(triple_points) != 2 or any(
        row["status"] != "ordinary_etale_branches" for row in triple_points
    ):
        raise ArithmeticError("wrong HJ infinity triple-point certificate")
    return {
        "row_count": len(rows),
        "node_factor_count": len(node_degrees),
        "infinity_triple_point_count": len(triple_points),
    }


def validate_hj(path: Path) -> dict[str, int]:
    rows = read_tsv(path)
    if len(rows) != 5 or {int(row["t_residue"]) for row in rows} != set(range(5)):
        raise ArithmeticError("incomplete HJ F_5 scan")
    bad = [row for row in rows if row["good"] == "0"]
    if len(bad) != 1 or bad[0]["t_residue"] != "0":
        raise ArithmeticError("wrong rational HJ branch locus at p=5")
    forbidden = sum(
        row["good"] == "1" and parse_degrees(row["factor_degrees"]) not in M23_SHAPES
        for row in rows
    )
    if forbidden:
        raise ArithmeticError("forbidden HJ M23 shape at p=5")
    return {
        "fiber_count": len(rows),
        "good_fiber_count": len(rows) - len(bad),
        "branch_fiber_count": len(bad),
        "forbidden_m23_shapes": forbidden,
    }


def validate_elkies(path: Path) -> dict[str, int]:
    rows = read_tsv(path)
    if len(rows) != 25:
        raise ArithmeticError("unit Elkies p=5 place does not have 25 fibers")
    keys = {
        (
            int(row["prime"]),
            int(row["factor_index"]),
            int(row["residue_degree"]),
            int(row["norm"]),
        )
        for row in rows
    }
    if keys != {(5, 2, 2, 25)}:
        raise ArithmeticError(f"wrong good Elkies p=5 place: {keys}")
    if {int(row["t_index"]) for row in rows} != set(range(25)):
        raise ArithmeticError("incomplete Elkies F_25 scan")
    bad = {int(row["t_index"]) for row in rows if row["good"] == "0"}
    if bad != {0, 1}:
        raise ArithmeticError(f"wrong Elkies branch values at p=5: {bad}")
    forbidden = sum(
        row["good"] == "1" and parse_degrees(row["factor_degrees"]) not in M23_SHAPES
        for row in rows
    )
    if forbidden:
        raise ArithmeticError("forbidden Elkies M23 shape at good p=5 place")
    return {
        "scanned_prime_ideal_count": 1,
        "fiber_count": len(rows),
        "good_fiber_count": len(rows) - len(bad),
        "branch_fiber_count": len(bad),
        "forbidden_m23_shapes": forbidden,
    }


def main() -> None:
    results_dir = ROOT / "results-wild-reduction-5"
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
            "M23_ZETA_ONLY_PRIMES": "5",
            "M23_ZETA_WILD_PRIMES": "5",
        }
    )

    exact_path = results_dir / "exact_reduction_certificate.tsv"
    run_gp(
        HERE / "certify_wild_reduction_7_11.gp",
        exact_path,
        results_dir / "exact_reduction.stderr.log",
        env,
    )
    exact = validate_exact(exact_path)

    hj_path = results_dir / "hjlppz_cycle_shapes.tsv"
    env["M23_ZETA_CYCLE_BOUND"] = "5"
    run_gp(
        HERE / "sample_hjlppz_normalized_cycle_shapes.gp",
        hj_path,
        results_dir / "hjlppz_sampler.stderr.log",
        env,
    )
    hj = validate_hj(hj_path)

    elkies_path = results_dir / "elkies_good_place_cycle_shapes.tsv"
    env["M23_ZETA_CYCLE_BOUND"] = "25"
    run_gp(
        HERE / "sample_elkies_cycle_shapes.gp",
        elkies_path,
        results_dir / "elkies_sampler.stderr.log",
        env,
    )
    elkies = validate_elkies(elkies_path)

    summary = {
        "schema": "m23-zeta.wild-reduction-5.v1",
        "status": "mixed_M23_good_and_bad_reduction_certified",
        "rational_characteristic": 5,
        "hjlppz": {
            "place": "(5)",
            "reduction": "passport_good_tame",
            "special_geometric_monodromy": "M23",
            "passport_contributions": [8, 22, 22],
            "special_fiber_genus": 4,
            "ordinary_node_count": 78,
            "ordinary_triple_point_count_at_base_infinity": 2,
            "newton_pairs": [[23, 4], [23, 4]],
            "delta_total": 150,
            **hj,
        },
        "elkies": {
            "good_prime_ideal": "(5,g^2+4*g+2)",
            "good_prime_ideal_norm": 25,
            "good_reduction": "passport_good_tame",
            "good_special_geometric_monodromy": "M23",
            "bad_prime_ideal": "(5,g^2+2*g+4)",
            "bad_prime_ideal_norm": 25,
            "bad_reduction": "certified",
            "bad_place_tau_valuation": 5,
            "bad_place_P_leading_valuation": 0,
            "leading_coefficient_obstruction": "-5+23*m != 0 for every m in Z",
            **elkies,
        },
        "refined_exceptional_sets": {
            "hjlppz_rational_support": [2, 3, 23],
            "elkies_rational_support": [2, 3, 5, 23],
            "elkies_unresolved_or_bad_prime_ideal_count": 8,
        },
        "exact_certificate": exact,
    }
    summary["sha256"] = {
        path.name: sha256(path) for path in (exact_path, hj_path, elkies_path)
    }
    (results_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    report = f"""# Reduction at characteristic 5

## Result

Characteristic 5 separates the two covers, and even separates the two
Elkies prime ideals.

- The HJLPPZ place `(5)` is passport-good and has special geometric
  monodromy `M23`.
- The Elkies ideal `(5,g^2+4*g+2)` is passport-good with special monodromy
  `M23`.
- The other Elkies ideal `(5,g^2+2*g+4)` has genuinely bad reduction.

## HJLPPZ

Modulo 5 the finite discriminant has the form

```text
T^8 * (T^2+23)^88 * H_78(T)^2,
```

where `H_78` is squarefree and all 78 geometric collision points are
ordinary nodes with etale normalized branches.  At base infinity, six of
the generic nodes coalesce into two ordinary triple points.  Their cubic
tangent cones are squarefree and nonvertical, so all three branches at each
point remain etale over the base.

The delta calculation is

```text
78 nodes + 2*(ordinary triple delta 3) + 2*(Newton delta 33) = 150.
```

Thus simultaneous normalization still has genus `154-150=4`; the true
passport remains `(8,22,22)`.  All {hj['good_fiber_count']} unbranched
rational fibers over `F_5` have `M23` cycle shapes.

## Elkies: the good ideal

At `(5,g^2+4*g+2)`, `tau` is a unit.  The branch factorizations and exact
critical-divisor identity survive, giving contributions `(14,8,22)` and
genus zero.  All {elkies['fiber_count']} fibers over `F_25` were factored;
the {elkies['good_fiber_count']} unbranched fibers all have `M23` shapes.
The Dedekind/ATLAS subgroup gate proves special monodromy `M23`.

## Elkies: the bad ideal

At `(5,g^2+2*g+4)`, exact number-field valuations give

```text
v(tau)=5,       v(leading(P))=0,
v(leading(B))=-5.
```

The order-23 ramification point and its branch point are uniquely marked by
the passport and are both infinity.  After putting them at infinity, every
source-coordinate change is `x=a*y+b`; translation leaves the leading term
unchanged and its valuation becomes

```text
-5 + 23*v(a).
```

Because the local value group is `Z`, this can never be zero.  A degree-23
polynomial morphism with good reduction would require a unit leading
coefficient.  Hence good reduction is impossible at this ideal (and remains
impossible after unramified extension).

## Refined exceptional sets

The characteristic-5 step leaves HJLPPZ support `2,3,23`.  For Elkies it
leaves all ideals above `2,3,23` together with the certified-bad ideal
`(5,g^2+2*g+4)`: eight ideals in total.  The separate characteristic-3 and
characteristic-2 certificates subsequently prove that HJLPPZ and all Elkies
ideals at 2 and 3 are bad, leaving only the places over 23 unresolved.

This is a sharp example of cover-dependent and even prime-ideal-dependent
finite-place geometry, rather than a law determined by the abstract group
alone.

## Reproduce

```sh
make reduction-5
```
"""
    (results_dir / "REPORT.md").write_text(report, encoding="utf-8")
    print("PASS: p=5 reduction classified for HJLPPZ and both Elkies ideals")
    print(f"Report: {results_dir / 'REPORT.md'}")


if __name__ == "__main__":
    main()
