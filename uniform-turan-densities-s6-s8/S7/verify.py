#!/usr/bin/env python3
"""Verify the S7 high and low regions and independently audit the low trees."""
import json
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without Python -O; the checkers use assertions.")

cert = Path(__file__).resolve().parent / "certificates"


def run(name):
    result = subprocess.run(
        [sys.executable, "-I", "-S", str(cert / name)],
        cwd=cert, capture_output=True, text=True, check=True,
    )
    return json.loads(result.stdout)


high = run("verify_s7_high.py")
low = run("verify_s7_low.py")
audit = run("audit_s7_low.py")
assert low["verified"]
assert high["visited"] == 477
assert [r["nodes"] for r in low["results"]] == [3521, 3907, 551]
for primary, independent in zip(low["results"], audit, strict=True):
    assert primary["low_coordinate"] == independent["coordinate"]
    assert primary["nodes"] == independent["nodes"]
    assert primary["minimum_exact_lower_bound"] == independent["minimum"]
    assert [primary[key] for key in (
        "infeasible_leaves", "exterior_leaves", "tangent_leaves"
    )] == independent["leaves"]
print("S7: high region, all three low certificate trees, and independent audits verified.")
