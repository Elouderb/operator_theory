#!/usr/bin/env python
"""
Run every numerical suite in  tests/  and report one line per suite.

Each  tests/test_*.py  is executed as a separate subprocess with the project
interpreter  .venv/bin/python  and the repository root as working directory
(several are heavy mpmath runs).  One file matching  test_*.py  is not a standalone
suite -- see  DRIVEN  below -- and is listed as  MODULE  rather than run.
A suite is a PASS iff its exit code is 0 -- the suites already print a final
"n/m test groups passed." line and return 1 when any group fails.  That last
non-empty line of stdout is echoed as the suite's summary.

Usage
-----
    .venv/bin/python tests/run_all.py            # every suite (~36 min)
    .venv/bin/python tests/run_all.py --fast     # skip the SLOW suites (~8 min)
    .venv/bin/python tests/run_all.py --only wobble
    .venv/bin/python tests/run_all.py --only test_no_go.py --only third_strip

Exit code is 1 if any suite failed, timed out, or could not be started.
"""

import argparse
import os
import subprocess
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TESTS = os.path.join(REPO, "tests")
VENV_PYTHON = os.path.join(REPO, ".venv", "bin", "python")

# Per-suite wall clock ceiling.  The slowest suite measured on 2026-08-26 was
# test_rank_velocity.py at 610 s (~10 min); 30 min leaves room on a loaded machine
# while still bounding a hang.
TIMEOUT_SECONDS = 30 * 60

# Suites measured at more than 3 minutes of wall time (2026-08-26 run, one suite at a
# time on an otherwise idle machine); --fast skips exactly these.
SLOW = {
    "test_base_monotonicity.py",     # 213 s
    "test_higher_strip_locus.py",    # 301 s
    "test_pentation_concavity.py",   # 1028 s
    "test_complex_rank.py",          # 335 s
    "test_rank_velocity.py",         # 610 s
    "test_reading_c_numerics.py",    # 197 s  (also drives test_reading_c_numerics2.py)
    "test_super_root_path.py",       # 318 s
}

# Files that match test_*.py but are *not* standalone suites: they are helper modules
# imported and driven by another suite, and do nothing when executed directly.
DRIVEN = {
    "test_reading_c_numerics2.py": "test_reading_c_numerics.py",
}


def discover():
    """Every tests/test_*.py, in alphabetical order."""
    names = [n for n in os.listdir(TESTS)
             if n.startswith("test_") and n.endswith(".py")]
    return sorted(names)


def select(names, only):
    """Filter by --only patterns (substring match on the file name)."""
    if not only:
        return names
    chosen, unknown = [], []
    for pat in only:
        key = os.path.basename(pat)
        hits = [n for n in names if n == key or n == key + ".py" or key in n]
        if not hits:
            unknown.append(pat)
        for n in hits:
            if n not in chosen:
                chosen.append(n)
    if unknown:
        sys.stderr.write("no suite matches: %s\n" % ", ".join(unknown))
        sys.stderr.write("available: %s\n" % ", ".join(names))
    return [n for n in names if n in chosen]


def last_line(text):
    for line in reversed((text or "").splitlines()):
        line = line.strip()
        if line:
            return line
    return ""


def run_one(name):
    """Run one suite; return (status, seconds, summary)."""
    started = time.time()
    try:
        proc = subprocess.run(
            [VENV_PYTHON, os.path.join("tests", name)],
            cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            timeout=TIMEOUT_SECONDS,
        )
    except subprocess.TimeoutExpired:
        return "TIMEOUT", time.time() - started, \
            "no result after %d s" % TIMEOUT_SECONDS
    except OSError as exc:
        return "ERROR", time.time() - started, str(exc)
    elapsed = time.time() - started
    out = proc.stdout.decode("utf-8", "replace")
    err = proc.stderr.decode("utf-8", "replace")
    if proc.returncode == 0:
        return "PASS", elapsed, last_line(out)
    summary = last_line(out) or last_line(err) or "exit code %d" % proc.returncode
    return "FAIL", elapsed, summary


def main(argv=None):
    ap = argparse.ArgumentParser(description="run every tests/test_*.py suite")
    ap.add_argument("--only", action="append", metavar="NAME", default=[],
                    help="run only suites matching NAME (repeatable)")
    ap.add_argument("--fast", action="store_true",
                    help="skip the suites known to take more than 3 minutes")
    args = ap.parse_args(argv)

    if not os.path.exists(VENV_PYTHON):
        sys.stderr.write("missing interpreter %s\n" % VENV_PYTHON)
        return 1

    names = select(discover(), args.only)
    skipped = []
    if args.fast:
        skipped = [n for n in names if n in SLOW]
        names = [n for n in names if n not in SLOW]
    if not names:
        sys.stderr.write("nothing to run\n")
        return 1

    width = max(len(n) for n in names)
    print("%-*s  %-7s %8s  %s" % (width, "suite", "result", "seconds", "summary"))
    print("-" * (width + 30))

    failures, driven, total = [], [], 0.0
    for name in names:
        if name in DRIVEN:
            driven.append(name)
            print("%-*s  %-7s %8s  %s" % (width, name, "MODULE", "-",
                                          "driven by " + DRIVEN[name]))
            sys.stdout.flush()
            continue
        status, elapsed, summary = run_one(name)
        total += elapsed
        if status != "PASS":
            failures.append(name)
        print("%-*s  %-7s %8.1f  %s" % (width, name, status, elapsed, summary))
        sys.stdout.flush()

    ran = len(names) - len(driven)
    print("-" * (width + 30))
    print("%d suite(s): %d passed, %d failed, %d skipped, %d driven module(s); "
          "%.1f s total (%.1f min)"
          % (ran, ran - len(failures), len(failures),
             len(skipped), len(driven), total, total / 60.0))
    if skipped:
        print("skipped (--fast): %s" % ", ".join(skipped))
    if failures:
        print("failed: %s" % ", ".join(failures))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
