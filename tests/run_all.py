#!/usr/bin/env python3
"""Runs every test file and lists the ones that fail: python tests/run_all.py

Most files are scripts with their own exit status; a file without a __main__ block
has its test_* functions called instead. They run in a temporary directory, where
their output goes. Needs the tools of environment.yml on the PATH.
test_local_consensus.py also needs real data (MITOCURATOR_TEST_GB, _READS, _REF)
and is skipped without it.
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

CALL = ("import runpy, sys\n"
        "for k, v in runpy.run_path(sys.argv[1]).items():\n"
        "    if k.startswith('test_') and callable(v):\n"
        "        v()\n")

tests = Path(__file__).resolve().parent
failed, skipped = [], []
with tempfile.TemporaryDirectory() as work:
    for f in sorted(tests.glob("test_*.py")):
        if f.name == "test_local_consensus.py" and "MITOCURATOR_TEST_GB" not in os.environ:
            skipped.append(f.name)
            continue
        cmd = ([sys.executable, str(f)] if "__main__" in f.read_text() or "sys.exit" in f.read_text()
               else [sys.executable, "-c", CALL, str(f)])
        r = subprocess.run(cmd, cwd=work, capture_output=True, text=True)
        print(f"{'ok  ' if r.returncode == 0 else 'FAIL'} {f.name}", flush=True)
        if r.returncode:
            failed.append(f.name)
            print(*(r.stdout + r.stderr).splitlines()[-15:], sep="\n")

print(f"\n{len(failed)} failed, {len(skipped)} skipped ({', '.join(skipped) or 'none'})")
sys.exit(1 if failed else 0)
