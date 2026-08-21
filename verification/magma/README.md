# Magma verification suite

These six self-contained certificates reimplement the exact computational
layers used by the Chebotarev paper in Magma:

- `certify_chebotarev_constants.m`: inertia invariants, cohomology dimensions,
  boundary terms, finite-group moments, parity cosets, and skew constants.
- `certify_exceptional_places.m`: number-field discriminants and prime ideals,
  plus every Elkies local leading-coefficient valuation.
- `certify_hjlppz_good_reduction.m`: direct passport, normalization, Newton,
  and genus checks in characteristics 5, 7, and 11.
- `certify_elkies_good_reduction.m`: direct critical-divisor and passport
  checks at the four good Elkies places above 5, 7, and 11.
- `certify_hjlppz_bad_reduction.m`: independent-coordinate Gauss/Newton and
  inseparability obstructions in characteristics 2, 3, and 23.
- `certify_finite_audit.m`: exact trace histograms and both Chebotarev bounds
  at all 179 audited finite places through norm 500.

Run all files with `make verify-magma`, or paste an individual file into the
[University of Sydney public Magma calculator](https://magma.maths.usyd.edu.au/calc/).
Every file is below its 50,000-byte input limit and has a unique final PASS
marker. A failed assertion prints `CERTIFICATE_FAILURE` and terminates first.

The files are deterministically generated from the exact cover equations and
the committed normalized audit tables by
`scripts/emit_chebotarev_magma_suite.py`. Run it with `--check` to verify that
the checked-in streams are current.

This is an independent implementation and runtime check of the computational
identities. It does not replace the paper's cohomological, specialization, or
probabilistic deductions from those identities.
