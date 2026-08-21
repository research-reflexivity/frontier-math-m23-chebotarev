#!/usr/bin/env python3
"""Verify the conductor constants and audit the stored chi_253 trace sums."""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

RANK_V = 253
RANK_W = RANK_V * RANK_V - 1

POWER_TRACES = {
    "2A": (253, 13),
    "4A": (253, 1, 13, 1),
    "23AB": (253,) + (0,) * 22,
}

PASSPORTS = {
    "hjlppz": ("2A", "23AB", "23AB"),
    "elkies": ("4A", "2A", "23AB"),
}

EXPECTED = {
    "hjlppz": {
        "h1_v": 98,
        "boundary_v_projective": 155,
        "boundary_v_affine": 408,
        "h1_w": 26_356,
        "boundary_w_projective": 37_652,
        "boundary_w_affine": 101_660,
    },
    "elkies": {
        "h1_v": 42,
        "boundary_v_projective": 211,
        "boundary_v_affine": 211,
        "h1_w": 13_094,
        "boundary_w_projective": 50_914,
        "boundary_w_affine": 50_914,
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--fibers",
        type=Path,
        default=ROOT / "results-elkies-audit/class_coded_fibers.tsv",
    )
    parser.add_argument(
        "--constants-only",
        action="store_true",
        help="verify the representation-theoretic constants without reading data",
    )
    parser.add_argument(
        "--normalized-hjlppz",
        type=Path,
        default=ROOT / "results-hjlppz-normalized/normalized_class_coded_fibers.tsv",
    )
    parser.add_argument(
        "--wild-reduction-summary",
        type=Path,
        default=ROOT / "results-wild-reduction-7-11/summary.json",
    )
    parser.add_argument(
        "--p5-reduction-summary",
        type=Path,
        default=ROOT / "results-wild-reduction-5/summary.json",
    )
    parser.add_argument(
        "--p3-reduction-summary",
        type=Path,
        default=ROOT / "results-wild-reduction-3/summary.json",
    )
    parser.add_argument(
        "--p2-reduction-summary",
        type=Path,
        default=ROOT / "results-wild-reduction-2/summary.json",
    )
    parser.add_argument(
        "--p23-reduction-summary",
        type=Path,
        default=ROOT / "results-wild-reduction-23/summary.json",
    )
    return parser.parse_args()


def cyclic_invariants(traces: tuple[int, ...], tensor_square_minus_one: bool) -> int:
    if tensor_square_minus_one:
        numerator = sum(value * value for value in traces)
        assert numerator % len(traces) == 0
        return numerator // len(traces) - 1
    numerator = sum(traces)
    assert numerator % len(traces) == 0
    return numerator // len(traces)


def verify_constants() -> dict[str, dict[str, int]]:
    inertia_v = {
        name: cyclic_invariants(traces, False)
        for name, traces in POWER_TRACES.items()
    }
    inertia_w = {
        name: cyclic_invariants(traces, True)
        for name, traces in POWER_TRACES.items()
    }
    assert inertia_v == {"2A": 133, "4A": 67, "23AB": 11}
    assert inertia_w == {"2A": 32_088, "4A": 16_044, "23AB": 2_782}

    actual: dict[str, dict[str, int]] = {}
    for family, passport in PASSPORTS.items():
        h1_v = sum(RANK_V - inertia_v[name] for name in passport) - 2 * RANK_V
        h1_w = sum(RANK_W - inertia_w[name] for name in passport) - 2 * RANK_W
        boundary_v_projective = sum(inertia_v[name] for name in passport)
        boundary_w_projective = sum(inertia_w[name] for name in passport)
        if family == "hjlppz":
            # Only 0 is always rational; the two 23-points may both split.
            boundary_v_projective = inertia_v["2A"] + 2 * inertia_v["23AB"]
            boundary_w_projective = inertia_w["2A"] + 2 * inertia_w["23AB"]
            boundary_v_affine = boundary_v_projective + RANK_V
            boundary_w_affine = boundary_w_projective + RANK_W
        else:
            boundary_v_affine = boundary_v_projective
            boundary_w_affine = boundary_w_projective
        actual[family] = {
            "h1_v": h1_v,
            "boundary_v_projective": boundary_v_projective,
            "boundary_v_affine": boundary_v_affine,
            "h1_w": h1_w,
            "boundary_w_projective": boundary_w_projective,
            "boundary_w_affine": boundary_w_affine,
        }
    assert actual == EXPECTED
    return actual


def rational_hjlppz_branch_count(prime: int) -> int:
    return 1 + sum(1 for value in range(prime) if (value * value + 23) % prime == 0)


def verify_wild_reduction_refinement(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["status"] == "M23_passport_good_tame_reduction_certified"
    assert data["group_characteristics"] == [7, 11]
    assert data["refined_unresolved_rational_support"] == [2, 3, 5, 23]
    assert data["hjlppz"]["special_geometric_monodromy"] == "M23"
    assert data["elkies"]["special_geometric_monodromy"] == "M23"
    assert data["hjlppz"]["forbidden_m23_shapes"] == 0
    assert data["elkies"]["forbidden_m23_shapes"] == 0
    print("wild-reduction refinement: p=7,11 passport-good with monodromy M23")


def verify_p5_reduction_refinement(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["status"] == "mixed_M23_good_and_bad_reduction_certified"
    assert data["hjlppz"]["reduction"] == "passport_good_tame"
    assert data["hjlppz"]["special_geometric_monodromy"] == "M23"
    assert data["elkies"]["good_reduction"] == "passport_good_tame"
    assert data["elkies"]["good_special_geometric_monodromy"] == "M23"
    assert data["elkies"]["bad_reduction"] == "certified"
    assert data["refined_exceptional_sets"]["hjlppz_rational_support"] == [2, 3, 23]
    assert data["refined_exceptional_sets"]["elkies_unresolved_or_bad_prime_ideal_count"] == 8
    print("p=5 refinement: HJ and one Elkies ideal good; other Elkies ideal bad")


def verify_p3_reduction_refinement(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    assert (
        data["status"]
        == "bad_reduction_certified_for_hjlppz_and_all_elkies_places"
    )
    assert data["hjlppz"]["reduction"] == "certified_bad"
    assert data["hjlppz"]["published_coordinate_hensel_block_degrees"] == [11, 12]
    assert data["hjlppz"]["optimal_coordinate_hensel_block_degrees"] == [9, 2, 12]
    assert data["hjlppz"]["minimum_gauss_extension_count"] == 3
    assert data["elkies"]["all_prime_ideals_bad"] is True
    assert data["elkies"]["prime_ideal_count"] == 3
    assert [
        place["normalized_leading_valuation"]
        for place in data["elkies"]["places"]
    ] == [-16, -32, -35]
    refined = data["refined_exceptional_sets"]
    assert refined["hjlppz_unresolved_rational_support"] == [2, 23]
    assert refined["elkies_certified_bad_prime_ideal_count"] == 4
    assert refined["elkies_unresolved_prime_ideal_count"] == 4
    print("p=3 refinement: HJ and all three Elkies prime ideals certified bad")


def verify_p2_reduction_refinement(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    assert (
        data["status"]
        == "bad_reduction_certified_for_hjlppz_and_all_elkies_places"
    )
    assert data["hjlppz"]["reduction"] == "certified_bad"
    assert data["hjlppz"]["stable_target_branch_reductions"] == [
        "0",
        "1",
        "infinity",
    ]
    assert data["hjlppz"]["published_coordinate_hensel_block_degrees"] == [
        3,
        4,
        16,
    ]
    assert data["hjlppz"]["optimal_coordinate_hensel_block_degrees"] == [
        3,
        16,
        4,
    ]
    assert data["elkies"]["all_prime_ideals_bad"] is True
    assert [
        place["normalized_leading_valuation"]
        for place in data["elkies"]["places"]
    ] == [-12, -15, -22]
    refined = data["refined_exceptional_sets"]
    assert refined["hjlppz_unresolved_rational_support"] == [23]
    assert refined["elkies_certified_bad_prime_ideal_count"] == 7
    assert refined["elkies_unresolved_prime_ideal_count"] == 1
    print("p=2 refinement: HJ and all three Elkies prime ideals certified bad")


def verify_p23_reduction_refinement(path: Path) -> None:
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["status"] == "all_refined_exceptional_places_classified_bad"
    assert data["hjlppz"]["reduction"] == "certified_bad"
    assert data["hjlppz"]["stable_target_branch_reductions"] == [
        "0",
        "1",
        "infinity",
    ]
    assert data["hjlppz"]["published_coordinate_newton_block_degrees"] == [23]
    assert data["hjlppz"]["residual_constant_pole_order_at_z_1"] == 4
    assert data["hjlppz"]["residue_extension_degree"] == 23
    assert data["hjlppz"]["residue_extension_separability"] == "purely_inseparable"
    assert data["elkies"]["coefficient_field_prime_profile"] == [[4, 1]]
    place = data["elkies"]["place"]
    assert [
        place["tau_valuation"],
        place["P_leading_valuation"],
        place["normalized_leading_valuation"],
    ] == [-12, 11, 23]
    assert place["residual_equation"] == "18*y^23-t"
    assert place["residue_extension_separability"] == "purely_inseparable"
    refined = data["refined_exceptional_sets"]
    assert refined["hjlppz_unresolved_rational_support"] == []
    assert refined["elkies_certified_bad_prime_ideal_count"] == 8
    assert refined["elkies_unresolved_prime_ideal_count"] == 0
    assert refined["classification_complete"] is True
    print("p=23 refinement: both remaining places bad; classification complete")


def audit_fibers(path: Path, constants: dict[str, dict[str, int]]) -> None:
    groups: dict[tuple[object, ...], list[dict[str, str]]] = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            family = row["family"]
            if family not in PASSPORTS or row["certification_prime"] == "True":
                continue
            if family == "elkies":
                key = (
                    family,
                    int(row["prime"]),
                    int(row["factor_index"]),
                    int(row["residue_degree"]),
                    int(row["norm"]),
                )
            else:
                key = (family, int(row["prime"]), 1, 1, int(row["norm"]))
            groups[key].append(row)

    checked = defaultdict(int)
    maximum_ratio = defaultdict(float)
    excluded_characteristics = {2, 3, 5, 7, 11, 23}
    for key, rows in sorted(groups.items()):
        family, prime, _factor_index, _degree, q = key
        if prime in excluded_characteristics:
            continue
        assert len(rows) == q
        good = [row for row in rows if row["good"] == "True"]
        bad_count = len(rows) - len(good)
        assert all(row["m23_compatible"] == "True" for row in good)
        chi_values = [int(row["chi253"]) for row in good]
        first_sum = sum(chi_values)
        second_sum = sum(value * value - 1 for value in chi_values)

        extra_omissions = 0
        if family == "elkies":
            assert bad_count == 2
        else:
            true_affine_branch_count = rational_hjlppz_branch_count(prime)
            assert bad_count >= true_affine_branch_count
            extra_omissions = bad_count - true_affine_branch_count
            assert extra_omissions <= 84

        first_bound = (
            constants[family]["h1_v"] * math.sqrt(q)
            + constants[family]["boundary_v_affine"]
            + RANK_V * extra_omissions
        )
        second_bound = (
            constants[family]["h1_w"] * math.sqrt(q)
            + constants[family]["boundary_w_affine"]
            + RANK_W * extra_omissions
        )
        assert abs(first_sum) <= first_bound
        assert abs(second_sum) <= second_bound
        checked[family] += 1
        maximum_ratio[(family, "first")] = max(
            maximum_ratio[(family, "first")], abs(first_sum) / first_bound
        )
        maximum_ratio[(family, "second")] = max(
            maximum_ratio[(family, "second")], abs(second_sum) / second_bound
        )

    for family in ("elkies",):
        print(
            f"{family}: audited_places={checked[family]} "
            f"max_first_bound_ratio={maximum_ratio[(family, 'first')]:.6f} "
            f"max_second_bound_ratio={maximum_ratio[(family, 'second')]:.6f}"
        )


def audit_normalized_hjlppz(
    path: Path, constants: dict[str, dict[str, int]]
) -> None:
    by_prime: dict[int, list[dict[str, str]]] = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            by_prime[int(row["prime"])].append(row)

    max_first_ratio = 0.0
    max_second_ratio = 0.0
    for prime, rows in sorted(by_prime.items()):
        assert len(rows) == prime
        good = [row for row in rows if row["good"] == "True"]
        assert len(rows) - len(good) == rational_hjlppz_branch_count(prime)
        chi_values = [int(row["chi253"]) for row in good]
        first_sum = sum(chi_values)
        second_sum = sum(value * value - 1 for value in chi_values)
        first_bound = (
            constants["hjlppz"]["h1_v"] * math.sqrt(prime)
            + constants["hjlppz"]["boundary_v_affine"]
        )
        second_bound = (
            constants["hjlppz"]["h1_w"] * math.sqrt(prime)
            + constants["hjlppz"]["boundary_w_affine"]
        )
        assert abs(first_sum) <= first_bound
        assert abs(second_sum) <= second_bound
        max_first_ratio = max(max_first_ratio, abs(first_sum) / first_bound)
        max_second_ratio = max(max_second_ratio, abs(second_sum) / second_bound)

    print(
        f"hjlppz-normalized: audited_places={len(by_prime)} "
        f"max_first_bound_ratio={max_first_ratio:.6f} "
        f"max_second_bound_ratio={max_second_ratio:.6f}"
    )


def main() -> None:
    args = parse_args()
    constants = verify_constants()
    for family, values in constants.items():
        print(
            f"{family}: h1_chi253={values['h1_v']} "
            f"projective_boundary={values['boundary_v_projective']} "
            f"h1_chi253_squared_minus_one={values['h1_w']} "
            f"projective_second_boundary={values['boundary_w_projective']}"
        )
    if not args.constants_only:
        verify_wild_reduction_refinement(args.wild_reduction_summary)
        verify_p5_reduction_refinement(args.p5_reduction_summary)
        verify_p3_reduction_refinement(args.p3_reduction_summary)
        verify_p2_reduction_refinement(args.p2_reduction_summary)
        verify_p23_reduction_refinement(args.p23_reduction_summary)
        audit_fibers(args.fibers, constants)
        audit_normalized_hjlppz(args.normalized_hjlppz, constants)
    print("effective Chebotarev constants verified")


if __name__ == "__main__":
    main()
