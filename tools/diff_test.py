#!/usr/bin/env python3
"""Replay tests/fixtures/cli_cases.json against any implementation.

Usage:
  tools/diff_test.py 'build/Release/lenstra'
  tools/diff_test.py 'python3 /path/to/lenstra.py'
"""
import json
import shlex
import subprocess
import sys
from pathlib import Path

CASES = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "cli_cases.json"


def mismatches(case, proc):
    errors = []
    if proc.returncode != case["exit_code"]:
        errors.append(f"exit {proc.returncode} != {case['exit_code']}")
    mode = case["stdout_mode"]
    if mode == "exact":
        if proc.stdout != case["stdout"]:
            errors.append(f"stdout {proc.stdout!r} != {case['stdout']!r}")
    elif mode == "json":
        try:
            got = json.loads(proc.stdout)
        except json.JSONDecodeError as exc:
            errors.append(f"invalid JSON: {exc}")
        else:
            if got != case["stdout_json"]:
                errors.append(f"json {got} != {case['stdout_json']}")
    elif mode == "contains":
        for fragment in case["stdout_contains"]:
            if fragment not in proc.stdout:
                errors.append(f"stdout missing {fragment!r}")
    needle = case.get("stderr_contains")
    if needle and needle not in proc.stderr:
        errors.append(f"stderr missing {needle!r}")
    return errors


def main():
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    command = shlex.split(sys.argv[1])
    cases = json.loads(CASES.read_text(encoding="utf-8"))
    passed = failed = skipped = 0
    for case in cases:
        if case.get("known_divergence"):
            skipped += 1
            print(f"SKIP {case['id']}: documented divergence")
            continue
        proc = subprocess.run(command + case["args"], capture_output=True, text=True)
        errors = mismatches(case, proc)
        if errors:
            failed += 1
            print(f"FAIL {case['id']}")
            for error in errors:
                print(f"  {error}")
        else:
            passed += 1
    print(f"{passed} ok, {failed} failed, {skipped} skipped")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
