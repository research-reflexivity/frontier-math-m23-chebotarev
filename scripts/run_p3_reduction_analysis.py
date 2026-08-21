#!/usr/bin/env python3
"""Certify the characteristic-3 bad-reduction picture for both M23 covers."""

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
        ("hjlppz", "branch_divisor", "0,1,2", "reduced_tame_marking"),
        (
            "hjlppz",
            "published_gauss_blocks",
            "11,12",
            "coprime_hensel_split",
        ),
        (
            "hjlppz",
            "optimal_gauss_blocks",
            "9,2,12",
            "coprime_hensel_split",
        ),
        (
            "hjlppz",
            "gauss_extensions",
            ">=3",
            "bad_reduction_connectedness_obstruction",
        ),
        (
            "elkies",
            "all_prime_ideals",
            "3",
            "bad_reduction_leading_obstruction",
        ),
    }
    if not required <= observed:
        raise ArithmeticError(f"incomplete p=3 exact certificate: {required-observed}")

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
                "norm": 3**f,
                "tau_valuation": tau,
                "P_leading_valuation": leading,
                "normalized_leading_valuation": normalized,
                "normalized_leading_residue_mod_23": residue,
            }
        )
    elkies_rows.sort(key=lambda row: row["prime_index"])
    expected = [
        (1, 1, 1, 18, 2, -16, 7),
        (2, 2, 1, 36, 4, -32, 14),
        (3, 1, 1, 37, 2, -35, 11),
    ]
    actual = [
        (
            row["prime_index"],
            row["ramification_index"],
            row["residue_degree"],
            row["tau_valuation"],
            row["P_leading_valuation"],
            row["normalized_leading_valuation"],
            row["normalized_leading_residue_mod_23"],
        )
        for row in elkies_rows
    ]
    if actual != expected:
        raise ArithmeticError(f"wrong Elkies p=3 valuation table: {actual}")
    return {"row_count": len(rows), "elkies_prime_ideal_count": len(elkies_rows)}, elkies_rows


def main() -> None:
    results_dir = ROOT / "results-wild-reduction-3"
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
    run_gp(HERE / "certify_wild_reduction_3.gp", exact_path, stderr_path, env)
    exact, elkies_places = validate_exact(exact_path)

    generators = [
        "g-2",
        "(g^3-g^2-g-20)/6",
        "(-g^3+g^2-11g+20)/6",
    ]
    for place, generator in zip(elkies_places, generators, strict=True):
        place["ideal_generator"] = generator
        place["reduction"] = "certified_bad"
        place["minimum_potential_good_ramification_divisor"] = 23

    summary = {
        "schema": "m23-zeta.wild-reduction-3.v1",
        "status": "bad_reduction_certified_for_hjlppz_and_all_elkies_places",
        "rational_characteristic": 3,
        "hjlppz": {
            "place": "(3)",
            "reduction": "certified_bad",
            "obstruction": "multiple_extensions_of_the_gauss_valuation",
            "branch_reductions": [0, 1, 2],
            "branch_divisor_reduced": True,
            "published_coordinate_hensel_block_degrees": [11, 12],
            "optimal_coordinate_hensel_block_degrees": [9, 2, 12],
            "minimum_gauss_extension_count": 3,
            "coordinate_independent": True,
            "persists_after_unramified_extension": True,
        },
        "elkies": {
            "coefficient_field_prime_profile": [[1, 1], [2, 1], [1, 1]],
            "prime_ideal_count": 3,
            "all_prime_ideals_bad": True,
            "obstruction": "normalized_leading_valuation_nonzero_mod_23",
            "persists_after_unramified_extension": True,
            "places": elkies_places,
        },
        "refined_exceptional_sets": {
            "hjlppz_exceptional_rational_support": [2, 3, 23],
            "hjlppz_certified_bad_rational_support": [3],
            "hjlppz_unresolved_rational_support": [2, 23],
            "elkies_exceptional_rational_support": [2, 3, 5, 23],
            "elkies_certified_bad_prime_ideal_count": 4,
            "elkies_unresolved_prime_ideal_count": 4,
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
    report = f"""# Reduction at characteristic 3

## Result

Characteristic 3 is genuinely bad for both covers.

- The HJLPPZ place `(3)` has bad reduction, certified by a
  coordinate-independent Gauss-valuation splitting obstruction.
- All three Elkies prime ideals above `3` have bad reduction, certified by
  exact maximal-order valuations.

The three marked HJLPPZ branch points remain distinct modulo 3: they reduce
to `0,1,2`.  Thus branch collision is not the cause.

## HJLPPZ: intrinsic Gauss splitting

Let `R` be the valuation ring of the henselized 3-adic Gauss field.  The
published degree-23 equation is monic over `R`; its denominator
`(T^2+23)^4` is a Gauss unit.  Over `F_3(T)`, its residual polynomial has two
coprime blocks of degrees

```text
11 + 12.
```

Hensel's lemma therefore splits the degree-23 Gauss algebra.  The independent
optimal `(23,4)` coordinate gives the finer pairwise-coprime decomposition

```text
9 + 2 + 12.
```

Consequently the Gauss valuation has at least three extensions to the source
function field.  If the cover had good reduction with connected special
source, the generic point of that source would give one extension and a
degree-23 residual function field.  This contradiction proves bad reduction.
It also explains why the published and optimal plane equations both collapsed:
they were detecting the same intrinsic decomposition, not coincidentally poor
coordinates.  The decomposition persists after unramified extension.

## Elkies: all three local places

Write `B=P/tau`.  The order-23 source point and its branch point are uniquely
marked at infinity.  Hence a source change preserving the marking has the form
`x=a*y+b`, and the normalized leading valuation changes by `23*v(a)`.

| ideal index | e | f | norm | ideal generator | v(tau) | v(lead P) | v(lead B) | v(lead B) mod 23 |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
{elkies_table}

None of `-16,-32,-35` is zero modulo 23.  Since each local value group is
`Z`, no marked affine coordinate can make the leading coefficient a unit.
Thus all three places are bad, including the coefficient-field place already
ramified with `e=2` over 3.  The obstruction survives every unramified
extension.  Any ramified extension on which good reduction might become
possible must have ramification index divisible by 23; this is necessary,
not sufficient.

## Exceptional-set consequence

The sets used by the Chebotarev theorem do not shrink—bad places must still
be excluded—but their status sharpens:

```text
HJLPPZ: exceptional 2,3,23; bad 3; unresolved 2,23.
Elkies:  8 exceptional ideals; 4 bad (three over 3 and one over 5);
          4 unresolved (three over 2 and one over 23).
```

The subsequent characteristic-2 certificate proves the remaining places over
2 bad as well, so only characteristic 23 remains unresolved.

## Reproduce

```sh
make reduction-3
```
"""
    report_path = results_dir / "REPORT.md"
    report_path.write_text(report, encoding="utf-8")
    print("PASS: p=3 bad reduction certified for HJLPPZ and all Elkies places")
    print(f"Report: {report_path}")


if __name__ == "__main__":
    main()
