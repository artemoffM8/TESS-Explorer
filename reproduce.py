"""Run the TESS Explorer publication checks from a local source distribution."""
from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent


def verify_files() -> None:
    entries = (ROOT / "docs/inputs.sha256").read_text(encoding="utf-8").splitlines()
    for entry in entries:
        digest, filename = entry.split("  ", 1)
        file = ROOT / filename
        if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Input missing or changed: {filename}")
    print(f"Verified the SHA-256 digests of {len(entries)} input files.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="validate saved results with the standard library only")
    mode.add_argument("--spectra", action="store_true", help="also fit all Gaia spectra twice using two short ephemerides")
    parser.add_argument("--verbose", action="store_true", help="show the individual program outputs")
    args = parser.parse_args()
    start = time.monotonic()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               PYTHONUTF8="1")
    env.pop("PYTHONOPTIMIZE", None)  # Assertions below and in the child programs must run.

    def run(*cmd, output=None):
        print("+ python -B", *cmd, flush=True)
        result = subprocess.run([sys.executable, "-B", *cmd], cwd=ROOT, env=env,
                                stdout=subprocess.PIPE,
                                stderr=None if args.verbose else subprocess.PIPE)
        if result.returncode:
            if result.stdout:
                sys.stderr.buffer.write(result.stdout)
            if result.stderr:
                sys.stderr.buffer.write(result.stderr)
            raise SystemExit(result.returncode)
        if output:
            (ROOT / output).write_bytes(result.stdout)
        elif args.verbose:
            sys.stdout.buffer.write(result.stdout)
            sys.stdout.flush()

    verify_files()
    run("-m", "tess_explorer", "check")
    run("tools/legacy/review.py")
    if args.check:
        run("study/reproduce.py", "--mode", "check")
    else:
        run("-m", "survey", "--check")
        run("-m", "unittest", "-v", "survey.test_survey")
        run("study/reproduce.py", "--mode", "timing")
        run("analysis/replay.py")
        run("analysis/availability/audit.py")
        run("analysis/availability/one_template.py")
        run("analysis/donors/donor_check.py", output="analysis/donors/summary.csv")
        run("analysis/season/season_check.py", output="analysis/season/seasons.csv")
        run("analysis/event/event_phase.py")
        run("analysis/control/replay.py", *(["--spectra"] if args.spectra else []))
        for name in ("phase_audit", "omit_screen"):
            run(f"analysis/audit/{name}.py", "analysis/control/data", "analysis/audit")
    run("-S", "-m", "unittest", "discover", "-s", "tests", "-v")
    state = "Saved tables verified" if args.check else "Replay completed"
    print(f"{state} in {time.monotonic()-start:.1f} s. See analysis/control/results/timing20.csv.")


if __name__ == "__main__":
    main()
