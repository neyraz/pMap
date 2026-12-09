#!/usr/bin/env python3
"""Runs every test file in tests/. Build first:  python3 build.py --standalone"""
import subprocess, sys, pathlib
here = pathlib.Path(__file__).resolve().parent
bad = 0
for t in sorted(here.glob("test_*.py")):
    r = subprocess.run([sys.executable, str(t)], cwd=here)
    bad += r.returncode != 0
print("\n%s: %d test file(s) failed" % ("FAILED" if bad else "ALL PASSED", bad))
sys.exit(1 if bad else 0)
