#!/usr/bin/env python3
"""Verify the recorded public-calculator Magma inputs and transcripts."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SUMMARY = ROOT / "verification" / "chebotarev_magma_verification_summary.json"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY)
    args = parser.parse_args()
    summary = args.summary if args.summary.is_absolute() else ROOT / args.summary
    data = json.loads(summary.read_text(encoding="utf-8"))
    assert data["schema"] == "m23-chebotarev.magma-public-calculator.v1"
    assert data["magma_version"] == "V2.29-9"
    byte_limit = data["calculator_limits"]["input_bytes"]
    time_limit = data["calculator_limits"]["runtime_seconds"]
    certificates = data["certificates"]
    assert len(certificates) == 6
    seen: set[str] = set()
    for record in certificates:
        path = ROOT / record["path"]
        payload = path.read_bytes()
        digest = hashlib.sha256(payload).hexdigest()
        assert path.name not in seen
        seen.add(path.name)
        assert len(payload) == record["bytes"] < byte_limit
        assert digest == record["sha256"]
        assert record["total_time_seconds"] < time_limit
        assert record["total_memory_mb"] > 0
        marker = record["pass_marker"]
        assert marker.encode() in payload
        assert record["output"][-1] == marker
        assert not any("CERTIFICATE_FAILURE" in line for line in record["output"])
        print(
            f"PASS {path.name}: {len(payload)} bytes, "
            f"{record['total_time_seconds']:.3f}s, sha256={digest}"
        )
    print("public Magma V2.29-9 record verified")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
