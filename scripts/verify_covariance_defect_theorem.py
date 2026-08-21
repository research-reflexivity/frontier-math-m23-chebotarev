#!/usr/bin/env python3
"""Verify the exact finite-group constants in the covariance-defect theorem."""

from __future__ import annotations

import math
from collections import Counter
from fractions import Fraction


M23_ORDER = 10_200_960
M23_TRACE_MASSES = Counter(
    {
        -1: 1_457_280 + 1_360_128 + 887_040,
        0: 850_080 + 1_275_120 + 1_854_720,
        1: 1_457_280,
        2: 318_780 + 680_064,
        4: 56_672,
        6: 3_795,
        22: 1,
    }
)


def derangement(n: int) -> int:
    if n == 0:
        return 1
    previous, current = 1, 0
    for value in range(2, n + 1):
        previous, current = current, (value - 1) * (current + previous)
    return current


def moment(masses: Counter[int], order: int, exponent: int) -> Fraction:
    return sum(
        (Fraction(mass, order) * trace**exponent for trace, mass in masses.items()),
        start=Fraction(0),
    )


def fixed_point_masses_symmetric(n: int) -> Counter[int]:
    return Counter(
        {
            fixed - 1: math.comb(n, fixed) * derangement(n - fixed)
            for fixed in range(n + 1)
        }
    )


def signed_derangement_sum(n: int) -> int:
    if n == 0:
        return 1
    if n == 1:
        return 0
    return (-1) ** (n - 1) * (n - 1)


def parity_coset_masses(n: int) -> tuple[Counter[int], Counter[int]]:
    even: Counter[int] = Counter()
    odd: Counter[int] = Counter()
    for fixed in range(n + 1):
        remaining = n - fixed
        total = math.comb(n, fixed) * derangement(remaining)
        signed = math.comb(n, fixed) * signed_derangement_sum(remaining)
        assert (total + signed) % 2 == 0
        even[fixed - 1] = (total + signed) // 2
        odd[fixed - 1] = (total - signed) // 2
    return even, odd


def covariance_constants(
    masses: Counter[int], order: int
) -> tuple[Fraction, Fraction, Fraction, Fraction, Fraction]:
    second = moment(masses, order, 2)
    fourth = moment(masses, order, 4)
    sixth = moment(masses, order, 6)
    variance = fourth - second * second
    third_cumulant = sixth - 3 * second * fourth + 2 * second**3
    return second, fourth, sixth, variance, third_cumulant


def main() -> int:
    assert sum(M23_TRACE_MASSES.values()) == M23_ORDER
    m23 = covariance_constants(M23_TRACE_MASSES, M23_ORDER)
    assert m23 == (Fraction(1), Fraction(4), Fraction(58), Fraction(3), Fraction(48))

    s23_order = math.factorial(23)
    s23_masses = fixed_point_masses_symmetric(23)
    assert sum(s23_masses.values()) == s23_order
    s23 = covariance_constants(s23_masses, s23_order)
    assert s23 == (Fraction(1), Fraction(4), Fraction(41), Fraction(3), Fraction(31))

    even, odd = parity_coset_masses(23)
    assert sum(even.values()) == s23_order // 2
    assert sum(odd.values()) == s23_order // 2
    for exponent in range(7):
        symmetric_moment = moment(s23_masses, s23_order, exponent)
        assert moment(even, s23_order // 2, exponent) == symmetric_moment
        assert moment(odd, s23_order // 2, exponent) == symmetric_moment

    m23_a6_probability = Fraction(M23_TRACE_MASSES[6], M23_ORDER)
    assert m23_a6_probability == Fraction(1, 2688)
    marked_contribution = m23_a6_probability * (6**2 - 1) ** 3
    assert marked_contribution == Fraction(6125, 384)

    s23_a6_probability = Fraction(s23_masses[6], s23_order)

    print("PASS covariance-defect exact constants")
    print("M23: E[a^2]=1, E[a^4]=4, E[a^6]=58, Var(a^2)=3, kappa3(a^2)=48")
    print("S23: E[a^2]=1, E[a^4]=4, E[a^6]=41, Var(a^2)=3, kappa3(a^2)=31")
    print("Both A23 parity cosets have the same moments through degree 6 as S23")
    print(
        f"M23 P(a=6)={m23_a6_probability}; "
        f"marked kappa3 contribution={marked_contribution}"
    )
    print(f"S23 P(a=6)={s23_a6_probability}")
    print("Tail skew coefficients: M23=8/sqrt(3), S23=31/(6*sqrt(3))")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
