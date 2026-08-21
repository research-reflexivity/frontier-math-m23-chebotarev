# Effective Chebotarev and covariance-defect laws for two explicit M23-covers

This directory contains the LaTeX source for the combined paper. It proves
explicit first- and second-moment Chebotarev bounds for the 253-dimensional
character of `M23`, then applies the class-set estimate to obtain the
covariance-defect limit law for the HJLPPZ and Elkies covers.

From this directory:

```sh
make verify
make qa
```

The compiled article is copied to:

```text
LeLay_M23_Chebotarev_Covariance_Defect_Draft_2026-08-21.pdf
```

The full arithmetic and reduction audit is run from the project root with:

```sh
make verify
```

The recorded Sydney Magma V2.29-9 cross-verification is checked from the
project root with `make verify-magma-record`; use `make verify-magma` when a
licensed local Magma executable is available.
