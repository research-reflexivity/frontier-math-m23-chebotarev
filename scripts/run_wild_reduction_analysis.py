#!/usr/bin/env python3
"""Certify tame good reduction at the group characteristics 7 and 11."""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path

from common import M23_SHAPES, parse_degrees, run_gp


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PRIMES = (7, 11)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(
            csv.DictReader(
                (line for line in handle if not line.startswith("#")),
                delimiter="\t",
            )
        )
    if not rows:
        raise ArithmeticError(f"empty certificate table: {path}")
    return rows


def validate_exact_certificate(path: Path) -> dict[str, object]:
    rows = read_tsv(path)
    if list(rows[0]) != [
        "cover",
        "prime",
        "locus",
        "degree_or_contribution",
        "status",
    ]:
        raise ValueError("unexpected exact-certificate schema")
    for prime in PRIMES:
        local = [row for row in rows if int(row["prime"]) == prime]
        for cover in ("hjlppz", "elkies"):
            if not any(row["cover"] == cover for row in local):
                raise ArithmeticError(f"missing {cover} certificate at p={prime}")
        hj = [row for row in local if row["cover"] == "hjlppz"]
        required = {
            ("branch_passport", "8,22,22", "genus_4_tame"),
            ("node_parameter_degree", "84", "all_ordinary_etale"),
            ("delta_total", "84+2*33=150", "simultaneous_normalization"),
            ("special_monodromy", "10200960", "M23_dedekind_atlas_gate"),
        }
        observed = {
            (row["locus"], row["degree_or_contribution"], row["status"])
            for row in hj
        }
        if not required <= observed:
            raise ArithmeticError(f"incomplete HJ certificate at p={prime}")
    elkies_places = [
        row
        for row in rows
        if row["cover"] == "elkies" and row["locus"].startswith("prime_ideal_")
    ]
    profile = sorted(
        (int(row["prime"]), row["locus"], row["degree_or_contribution"], row["status"])
        for row in elkies_places
    )
    expected = [
        (7, "prime_ideal_1_f4", "14,8,22", "genus_0_tame"),
        (11, "prime_ideal_1_f2", "14,8,22", "genus_0_tame"),
        (11, "prime_ideal_2_f2", "14,8,22", "genus_0_tame"),
    ]
    if profile != expected:
        raise ArithmeticError(f"wrong Elkies prime-ideal profile: {profile}")
    elkies_monodromy = [
        row
        for row in rows
        if row["cover"] == "elkies" and row["locus"] == "special_monodromy"
    ]
    if len(elkies_monodromy) != 3 or any(
        row["degree_or_contribution"] != "10200960"
        or row["status"] != "M23_dedekind_atlas_gate"
        for row in elkies_monodromy
    ):
        raise ArithmeticError("incomplete Elkies special-monodromy certificate")
    return {
        "row_count": len(rows),
        "hjlppz_node_factor_count": sum(
            row["cover"] == "hjlppz" and row["locus"] == "node_factor"
            for row in rows
        ),
        "elkies_prime_ideal_count": len(elkies_places),
    }


def validate_hj_fibers(path: Path) -> dict[str, object]:
    rows = read_tsv(path)
    by_prime = {prime: [] for prime in PRIMES}
    for row in rows:
        prime = int(row["prime"])
        if prime not in by_prime:
            raise ArithmeticError(f"unexpected HJ prime {prime}")
        by_prime[prime].append(row)
    forbidden = 0
    for prime, local in by_prime.items():
        if len(local) != prime or {int(row["t_residue"]) for row in local} != set(
            range(prime)
        ):
            raise ArithmeticError(f"incomplete HJ F_{prime} scan")
        bad = [row for row in local if row["good"] == "0"]
        if len(bad) != 1 or int(bad[0]["t_residue"]) != 0:
            raise ArithmeticError(f"wrong rational HJ branch locus at p={prime}")
        for row in local:
            if row["good"] == "1" and parse_degrees(row["factor_degrees"]) not in M23_SHAPES:
                forbidden += 1
    if forbidden:
        raise ArithmeticError("forbidden M23 shape in HJ group-characteristic scan")
    return {
        "fiber_count": len(rows),
        "good_fiber_count": sum(row["good"] == "1" for row in rows),
        "branch_fiber_count": sum(row["good"] == "0" for row in rows),
        "forbidden_m23_shapes": forbidden,
    }


def validate_elkies_fibers(path: Path) -> dict[str, object]:
    rows = read_tsv(path)
    places: dict[tuple[int, int, int, int], list[dict[str, str]]] = {}
    forbidden = 0
    for row in rows:
        key = tuple(map(int, (row["prime"], row["factor_index"], row["residue_degree"], row["norm"])))
        places.setdefault(key, []).append(row)
        if row["good"] == "1" and parse_degrees(row["factor_degrees"]) not in M23_SHAPES:
            forbidden += 1
    expected_keys = {(7, 1, 4, 2401), (11, 1, 2, 121), (11, 2, 2, 121)}
    if set(places) != expected_keys:
        raise ArithmeticError(f"wrong Elkies place set: {set(places)}")
    for key, local in places.items():
        norm = key[3]
        if len(local) != norm or {int(row["t_index"]) for row in local} != set(range(norm)):
            raise ArithmeticError(f"incomplete Elkies residue-field scan at {key}")
        if {int(row["t_index"]) for row in local if row["good"] == "0"} != {0, 1}:
            raise ArithmeticError(f"wrong Elkies branch locus at {key}")
    if forbidden:
        raise ArithmeticError("forbidden M23 shape in Elkies group-characteristic scan")
    return {
        "prime_ideal_count": len(places),
        "fiber_count": len(rows),
        "good_fiber_count": sum(row["good"] == "1" for row in rows),
        "branch_fiber_count": sum(row["good"] == "0" for row in rows),
        "forbidden_m23_shapes": forbidden,
    }


def main() -> None:
    results_dir = ROOT / "results-wild-reduction-7-11"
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
            "M23_ZETA_ONLY_PRIMES": "7,11",
        }
    )

    exact_path = results_dir / "exact_reduction_certificate.tsv"
    run_gp(
        HERE / "certify_wild_reduction_7_11.gp",
        exact_path,
        results_dir / "exact_reduction.stderr.log",
        env,
    )
    exact = validate_exact_certificate(exact_path)

    hj_path = results_dir / "hjlppz_cycle_shapes.tsv"
    env["M23_ZETA_CYCLE_BOUND"] = "11"
    run_gp(
        HERE / "sample_hjlppz_normalized_cycle_shapes.gp",
        hj_path,
        results_dir / "hjlppz_sampler.stderr.log",
        env,
    )
    hj = validate_hj_fibers(hj_path)

    elkies_path = results_dir / "elkies_cycle_shapes.tsv"
    env["M23_ZETA_CYCLE_BOUND"] = "2401"
    run_gp(
        HERE / "sample_elkies_cycle_shapes.gp",
        elkies_path,
        results_dir / "elkies_sampler.stderr.log",
        env,
    )
    elkies = validate_elkies_fibers(elkies_path)

    summary = {
        "schema": "m23-zeta.wild-reduction-7-11.v1",
        "status": "M23_passport_good_tame_reduction_certified",
        "group_characteristics": list(PRIMES),
        "refined_unresolved_rational_support": [2, 3, 5, 23],
        "hjlppz": {
            "base_field": "Q",
            "certified_good_places": ["(7)", "(11)"],
            "passport_contributions": [8, 22, 22],
            "special_fiber_genus": 4,
            "special_geometric_monodromy": "M23",
            "primitive_coordinate_nodes": 84,
            "newton_pairs": [[23, 4], [23, 4]],
            "delta_total": 150,
            **hj,
        },
        "elkies": {
            "base_field": "Q[g]/(g^4+g^3+9g^2-10g+8)",
            "certified_good_places": ["P_7,f=4", "P_11,1,f=2", "P_11,2,f=2"],
            "passport_contributions": [14, 8, 22],
            "special_fiber_genus": 0,
            "special_geometric_monodromy": "M23",
            **elkies,
        },
        "exact_certificate": exact,
    }
    summary["sha256"] = {
        path.name: sha256(path) for path in (exact_path, hj_path, elkies_path)
    }
    (results_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    report = f"""# Group-characteristic reduction at 7 and 11

## Result

Both independent degree-23 `M23` covers have **passport-good tame
reduction at every place above 7 and 11**.  These characteristics divide
`|M23|`, so the prime-to-group-order theorem did not decide them; the result
comes from the explicit reduced covers.

The special geometric monodromy is also certified to remain `M23`.  At the
Gauss valuation, separable reduction identifies the special splitting-field
group with a subgroup of the characteristic-zero `M23` by the usual
decomposition-group/inertia exact sequence.  The retained passport contains
both order-23 and even inertia.  Of the seven ATLAS maximal subgroups of
`M23`, the only one whose order is divisible by 23 is `23:11`, which has odd
order.  Therefore the special subgroup cannot be proper.

Consequently the unresolved rational support in the previous uniform
exceptional set shrinks from

```text
2, 3, 5, 7, 11, 23
```

to

```text
2, 3, 5, 23.
```

## HJLPPZ cover

At each of `p=7,11`, the integral `(23,8)` equation stays irreducible and
has a smooth rational point.  Its finite discriminant decomposes into:

- the true `2A` branch at `T=0`, contributing `8`;
- the two geometric roots of `T^2+23`, each with primitive Newton pair
  `(23,4)` and contribution `22`;
- a squarefree degree-84 parameter whose geometric roots give 84 ordinary
  plane nodes, with both normalized branches etale over the `T`-line.

The fiber at base infinity is squarefree.  The compactified plane curve has
arithmetic genus `154`; the 84 nodes and two Newton singularities contribute

```text
84 + 2 * ((23-1)*(4-1)/2) = 84 + 66 = 150,
```

so simultaneous normalization has genus `154-150=4`, equal to the generic
source genus.  Riemann--Hurwitz independently gives
`-46 + 8 + 22 + 22 = 6 = 2*4-2`.

The exact rational-fiber audit covered all {hj['fiber_count']} fibers over
`F_7` and `F_11`; all {hj['good_fiber_count']} unbranched fibers had an
`M23` cycle shape.

## Elkies cover

There is one residue-degree-4 place over 7 and two residue-degree-2 places
over 11.  At each place, `tau` is a unit, the degree remains 23, and the
two finite branch fibers retain the exact factorizations

```text
P = P2^2 P3 P4^4,       contributions 2 + 12 = 14,
P - tau = P7 P8^2,      contribution 8.
```

The verifier also proves the exact critical-divisor identity

```text
P'(x) = unit * P2(x) * P4(x)^3 * P8(x),
```

so there are no other finite critical values.  Infinity contributes `22`,
and Riemann--Hurwitz gives genus zero.  The exhaustive residue-field audit
covered all {elkies['fiber_count']} fibers at the three prime ideals; all
{elkies['good_fiber_count']} unbranched fibers had an `M23` cycle shape.

## Interpretation

The bad-looking behavior of the optimal `(23,4)` HJLPPZ coordinate at 7 is
**chart-dependent**, not bad reduction of the normalized cover.  Modulo 7
that plane equation collapses, while the published coordinate plus its
Newton chart gives a smooth normalized cover with the original passport.
This is direct evidence that the local geometry is cover/model dependent,
whereas the normalized tame passport survives.

## Reproduce

```sh
make reduction-7-11
```

The machine-readable summary is `summary.json`; the three TSV files contain
the exact algebraic certificate and every finite-field fiber.

References for the two structural steps are the Stacks Project,
`https://stacks.math.columbia.edu/tag/0BSD`, for decomposition and inertia
groups, and the ATLAS `M23` page,
`https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M23/`, for the maximal-subgroup
list.
"""
    (results_dir / "REPORT.md").write_text(report, encoding="utf-8")
    print(f"PASS: certified good tame reduction at 7 and 11 for both covers")
    print(f"Report: {results_dir / 'REPORT.md'}")


if __name__ == "__main__":
    main()
