#!/usr/bin/env python3
"""Verify the four exact S6 subdivision certificates."""
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without Python -O; the checker uses assertions.")

checker = Path(__file__).resolve().parent / "certificates" / "verify_certificates.py"
subprocess.run([sys.executable, "-I", "-S", str(checker)], check=True)
