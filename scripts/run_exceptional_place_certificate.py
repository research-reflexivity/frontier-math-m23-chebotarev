#!/usr/bin/env python3
"""Build and validate the explicit exceptional-place certificate."""

from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path

from common import run_gp


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EXCLUDED_PRIMES = (2, 3, 5, 7, 11, 23)
EXPECTED_ELKIES_PROFILES = {
    2: ((1, 1), (1, 1), (1, 2)),
    3: ((1, 1), (2, 1), (1, 1)),
    5: ((1, 2), (1, 2)),
    7: ((1, 4),),
    11: ((1, 2), (1, 2)),
    23: ((4, 1),),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    results_dir = ROOT / "results-exceptional-places"
    results_dir.mkdir(parents=True, exist_ok=True)
    places_path = results_dir / "exceptional_places.tsv"
    diagnostics_path = results_dir / "verifier.stderr.log"
    run_gp(
        HERE / "verify_exceptional_places.gp",
        places_path,
        diagnostics_path,
        os.environ.copy(),
    )

    with places_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    expected_fields = [
        "cover",
        "base_field",
        "rational_prime",
        "prime_index",
        "ramification_index",
        "residue_degree",
        "norm",
        "ideal_generator_integral_basis",
        "ideal_generator_algebraic",
    ]
    if not rows or list(rows[0]) != expected_fields:
        raise ValueError("unexpected exceptional-place table schema")

    hjlppz = [row for row in rows if row["cover"] == "hjlppz"]
    elkies = [row for row in rows if row["cover"] == "elkies"]
    if len(hjlppz) != 6 or len(elkies) != 12:
        raise ArithmeticError("wrong exceptional-place cardinality")
    if tuple(int(row["rational_prime"]) for row in hjlppz) != EXCLUDED_PRIMES:
        raise ArithmeticError("wrong HJLPPZ exceptional set")

    elkies_by_prime: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in elkies:
        elkies_by_prime[int(row["rational_prime"])].append(row)
    if tuple(sorted(elkies_by_prime)) != EXCLUDED_PRIMES:
        raise ArithmeticError("wrong rational support for Elkies exceptional set")
    for prime, expected_profile in EXPECTED_ELKIES_PROFILES.items():
        local = elkies_by_prime[prime]
        profile = tuple(
            (int(row["ramification_index"]), int(row["residue_degree"]))
            for row in local
        )
        if profile != expected_profile:
            raise ArithmeticError(f"wrong Elkies profile above {prime}")
        if sum(e * f for e, f in profile) != 4:
            raise ArithmeticError(f"Elkies local degrees do not sum to four at {prime}")
        for row in local:
            expected_norm = prime ** int(row["residue_degree"])
            if int(row["norm"]) != expected_norm:
                raise ArithmeticError(f"wrong displayed norm above {prime}")

    summary = {
        "schema": "m23-zeta.exceptional-places.v1",
        "M23_order": 10_200_960,
        "M23_order_factorization": "2^7*3^2*5*7*11*23",
        "rational_support": list(EXCLUDED_PRIMES),
        "hjlppz": {
            "base_field": "Q",
            "uniform_exceptional_place_count": len(hjlppz),
            "uniform_exceptional_places": [f"({p})" for p in EXCLUDED_PRIMES],
            "finite_branch_polynomial": "T*(T^2+23)",
            "finite_branch_discriminant_factorization": "-2^2*23^3",
        },
        "elkies": {
            "base_field": "Q[g]/(g^4+g^3+9g^2-10g+8)",
            "maximal_order_integral_basis": [
                "1",
                "g",
                "(g^3+2g^2+11g-2)/3",
                "(g^3-g^2+5g-14)/6",
            ],
            "power_basis_index": 6,
            "field_discriminant": 36_501,
            "field_discriminant_factorization": "3*23^3",
            "uniform_exceptional_place_count": len(elkies),
            "decomposition_profiles": {
                str(prime): [list(pair) for pair in profile]
                for prime, profile in EXPECTED_ELKIES_PROFILES.items()
            },
        },
        "scope_note": (
            "These are the coarse prime-to-group-order exceptional sets: every "
            "place outside them is proved passport-good by the uniform theorem. "
            "Separate exact certificates resolve every listed place: HJLPPZ is "
            "bad at 2,3,23 and good at 5,7,11; all Elkies ideals over 2,3,23 "
            "and one over 5 are bad, while the other ideals over 5,7,11 are good."
        ),
        "refinement_by_wild_reduction_7_11": {
            "certified_good_rational_characteristics": [7, 11],
            "refined_unresolved_rational_support": [2, 3, 5, 23],
            "hjlppz_unresolved_place_count": 4,
            "elkies_unresolved_prime_ideal_count": 9,
        },
        "refinement_at_5": {
            "hjlppz_certified_good_place": "(5)",
            "elkies_certified_good_prime_ideal": "(5,g^2+4*g+2)",
            "elkies_certified_bad_prime_ideal": "(5,g^2+2*g+4)",
            "hjlppz_refined_unresolved_rational_support": [2, 3, 23],
            "elkies_refined_rational_support": [2, 3, 5, 23],
            "elkies_exceptional_or_unresolved_prime_ideal_count": 8,
        },
        "refinement_at_3": {
            "hjlppz_certified_bad_place": "(3)",
            "hjlppz_unresolved_rational_support": [2, 23],
            "elkies_certified_bad_prime_ideal_count_above_3": 3,
            "elkies_total_certified_bad_prime_ideal_count": 4,
            "elkies_unresolved_prime_ideal_count": 4,
            "elkies_total_exceptional_prime_ideal_count": 8,
        },
        "refinement_at_2": {
            "hjlppz_certified_bad_place": "(2)",
            "hjlppz_unresolved_rational_support": [23],
            "elkies_certified_bad_prime_ideal_count_above_2": 3,
            "elkies_total_certified_bad_prime_ideal_count": 7,
            "elkies_unresolved_prime_ideal_count": 1,
            "elkies_total_exceptional_prime_ideal_count": 8,
        },
        "refinement_at_23": {
            "hjlppz_certified_bad_place": "(23)",
            "hjlppz_unresolved_rational_support": [],
            "elkies_certified_bad_prime_ideal_count_above_23": 1,
            "elkies_total_certified_bad_prime_ideal_count": 8,
            "elkies_unresolved_prime_ideal_count": 0,
            "elkies_total_exceptional_prime_ideal_count": 8,
            "classification_complete": True,
        },
    }
    summary_path = results_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    profile_rows = []
    for prime in EXCLUDED_PRIMES:
        profile = EXPECTED_ELKIES_PROFILES[prime]
        profile_text = " ".join(f"({e},{f})" for e, f in profile)
        norms = ", ".join(str(prime**f) for _e, f in profile)
        profile_rows.append(
            f"| {prime} | {len(profile)} | `{profile_text}` | `{norms}` |"
        )
    profile_table = "\n".join(profile_rows)

    report = f"""# Explicit exceptional-place certificate

## Result

For both three-point covers, take the rational support

```text
2, 3, 5, 7, 11, 23
```

of `|M23| = 2^7 * 3^2 * 5 * 7 * 11 * 23`.  The resulting coarse
prime-to-group-order exceptional sets are

```text
S_HJLPPZ = {{(2),(3),(5),(7),(11),(23)}} in Spec Z,
S_Elkies  = {{prime ideals of O_K above 2,3,5,7,11,23}}.
```

Thus every place outside these displayed coarse sets is passport-good by the
uniform prime-to-group-order theorem.

This is a certified **coarse uniform exceptional set**, not a claim that every
listed place has bad reduction.  The separate exact target
`make reduction-7-11` now proves that every place above 7 and 11 is
passport-good with special monodromy `M23`.  The characteristic-5 audit
further proves that HJLPPZ and one Elkies ideal above 5 are passport-good,
while the other Elkies ideal is genuinely bad.  Consequently the refined
sets used in `CHEBOTAREV_THEOREM.md` are

```text
HJLPPZ: 2, 3, 23
Elkies:  all ideals over 2,3,23 plus (5,g^2+2*g+4).
```

The characteristic-3 certificate further proves that `(3)` is bad for
HJLPPZ and that all three Elkies ideals over 3 are bad.  This does not shrink
the exceptional sets, but leaves only `(2),(23)` unresolved for HJLPPZ and
only the three ideals over 2 plus the one ideal over 23 unresolved for Elkies.

The characteristic-2 certificate proves that `(2)` is bad for HJLPPZ and
that all three Elkies ideals over 2 are bad.  Finally, the characteristic-23
certificate proves the remaining HJLPPZ place and the unique totally
ramified Elkies prime ideal bad by exact purely inseparable degree-23 residue
extensions.  The refined classification now has no unresolved places.

## Why the complement is good

After splitting the branch divisor, each cover is a three-point cover with
branch sections `0,1,infinity`.  At residue characteristic not dividing the
monodromy-group order, Grothendieck's tame-specialization theorem gives a
unique good model; equivalently, this is the prime-to-group-order good
reduction theorem for three-point covers.  The specialization preserves the
connected geometric monodromy and the tame inertia passport.

For HJLPPZ, the finite branch divisor is `T*(T^2+23)`, whose discriminant is
`-2^2*23^3`; its only collision characteristics are already in the displayed
set.  For Elkies the branch sections are intrinsically `0,1,infinity`.

## Elkies prime ideals

Let

```text
K = Q[g]/(g^4+g^3+9g^2-10g+8).
```

The maximal order has discriminant `36501 = 3*23^3`; the displayed power
basis has index `6`.  PARI's exact maximal-order decomposition gives:

| p | ideals above p | (e,f) profile | ideal norms |
|---:|---:|---|---|
{profile_table}

There are exactly **12** Elkies prime ideals in the coarse set.
`exceptional_places.tsv` gives each one as `(p,alpha)` in the pinned maximal
integral basis.  The verifier checks the generator, norm, ramification and
residue degrees, and the identity

```text
(p) = product P_i^e_i
```

for every one of the six rational primes.

After removing the one certified-good ideal over 7, both certified-good
ideals over 11, and the good ideal `(5,g^2+4*g+2)`, **8** Elkies prime ideals
remain in the refined exceptional set.  The retained ideal
`(5,g^2+2*g+4)` and all three ideals above 3 have certified bad reduction.
All three ideals over 2 and the unique ideal over 23 are also certified bad.
Thus all **8** retained Elkies ideals have certified bad reduction and none
remain unresolved.

## Reduction theorem used

The prime-to-group-order implication is Theorem 1.2 of Stefan Wewers,
*Stable reduction of three point covers*, Journal de Theorie des Nombres de
Bordeaux **17** (2005), 405--421, DOI `10.5802/jtnb.498`.  It derives the
good model from Grothendieck's specialization theory for the tame fundamental
group.

## Reproduce

```sh
make exceptional-places
```
"""
    report_path = results_dir / "REPORT.md"
    report_path.write_text(report, encoding="utf-8")

    hashed = [places_path, diagnostics_path, summary_path, report_path]
    (results_dir / "SHA256SUMS").write_text(
        "".join(f"{sha256(path)}  {path.name}\n" for path in hashed),
        encoding="utf-8",
    )
    print(report)


if __name__ == "__main__":
    main()
