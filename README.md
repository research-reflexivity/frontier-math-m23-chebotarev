# Effective Chebotarev and covariance-defect laws for two explicit M23-covers

Companion paper and exact certificates for
[Effective Chebotarev and Covariance-Defect Laws for Two Explicit M23-Covers](paper/LeLay_M23_Chebotarev_Covariance_Defect_Draft_2026-08-21.pdf)
by François Le Lay (Reflexivity).

This repository is
<https://github.com/research-reflexivity/frontier-math-m23-chebotarev>.

The paper proves effective geometric Chebotarev estimates and a resulting
prime-sum limit law for the rational HJLPPZ cover and the independent
polynomial cover of Elkies. For the rational irreducible degree-253
character of `M23`, the first-moment bounds are

```text
HJLPPZ: 98 sqrt(q) + 155
Elkies:   42 sqrt(q) + 211.
```

For the natural augmentation trace, it proves convergence of the centered
covariance defect, a Gaussian high-prime tail, and

```text
skew(D_Q) ~ (8/sqrt(3)) sqrt(log(Q)/Q).
```

The exact local third cumulant is `48` for `M23`, compared with `31` for
the symmetric group and either parity coset.

The repository contains only the material needed to reproduce the paper:
the paper source and PDF, the three exact cover coordinates used by the
certificates, the finite-place reduction programs, the normalization-aware
finite-field samplers, and both exact constant verifiers. It deliberately
excludes the exploratory zeta, cumulant, random-matrix, and control-family
experiments from which the project began.

## Reproduce

You need:

- Python 3.11 or later, using only the standard library;
- [PARI/GP](https://pari.math.u-bordeaux.fr/) on `PATH` as `gp`.

An optional, independently implemented Magma suite is also included. The six
self-contained inputs were validated with Magma V2.29-9 in the University of
Sydney public calculator; no Magma installation is needed to inspect them or
check their recorded hashes and transcripts.

The certificates were developed against PARI/GP 2.17.4. Run the complete
proof and finite-field audit with:

```sh
make verify
```

This command:

1. determines the coarse exceptional places;
2. proves good reduction at every place over 7 and 11;
3. resolves the mixed behavior at 5;
4. proves the stated bad-reduction results at 3, 2, and 23;
5. scans the Elkies fibers through norm 500;
6. recovers the normalized HJLPPZ fibers through 500 using two primitive
   coordinates and tangent cones at ordinary nodes; and
7. recomputes the four cohomological dimensions, the branch-point constants,
   and every finite-scan inequality;
8. verifies the `M23`, `S23`, parity-coset, skew, and rare-event constants
   used by the covariance-defect theorem.

For the representation-theoretic constants alone, without PARI/GP, run:

```sh
make constants
```

To check that the generated Magma inputs and the recorded public-calculator
run still match byte-for-byte, run:

```sh
make verify-magma-record
```

If a licensed `magma` executable is available locally, run all six streams
with:

```sh
make verify-magma
```

Each individual `.m` file in `verification/magma/` is below the public
calculator's 50,000-byte and 60-second limits. Five streams recompute the
cover geometry, local reductions, number-field arithmetic, and exact group
constants directly in Magma. The sixth checks the self-contained per-place
trace histograms and exact Chebotarev inequalities generated from the
committed normalization audit; the original PARI/GP target remains the
independent raw-fiber rescan.

To rebuild and check the article, with a TeX installation providing
`latexmk` and `pdfinfo`, run:

```sh
make paper
```

## Layout

- `paper/` - article source and publication PDF;
- `families/hjlppz-2026/` - the published degree-(23,8) equation;
- `families/elkies-2013/` - an exact transcription of the Elkies cover;
- `families/optimal-model/` - the independent degree-(23,4) coordinate used
  to recover and cross-check normalized HJLPPZ fibers;
- `scripts/` - exact PARI/GP certificates and standard-library Python
  validators;
- `verification/magma/` - generated self-contained Magma cross-verifications;
- `verification/chebotarev_magma_verification_summary.json` - public Magma version,
  hashes, seeds, timings, memory use, and PASS transcripts.

Generated `results-*` directories are ignored by Git. Every run records the
exact tabular output, diagnostics, summaries, and SHA-256 digests locally.

## Scope

The Chebotarev theorem is geometric and finite-field in nature. The
covariance-defect theorem uses the product of the uniform local parameter
spaces; its finite-dimensional independence is exactly the Chinese
remainder theorem. The paper does not claim independence between primes for
one fixed specialization, identify its characteristic-function product with
an Artin or Hasse-Weil `L`-function, or assert a connection with zeta zeros
or Gaussian multiplicative chaos.

## Licensing

Copyright 2026 Reflexivity, Inc.

- Software and certificate scripts: [Apache License 2.0](LICENSE)
- README, notices, paper source, and paper PDF:
  [CC BY-NC-SA 4.0](LICENSE-CC-BY-NC-SA-4.0)
- Original generated or transcribed data in `families/`:
  [CC0 1.0](LICENSE-CC0-1.0), only to the extent Reflexivity holds the
  relevant rights

These licenses do not relicense third-party models or publications. See
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
