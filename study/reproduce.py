"""Reproduce the reduced-data case study locally. Full runs need a C99 compiler."""
from pathlib import Path
import argparse
import csv
import os
import subprocess
import sys
import math

ROOT = Path(__file__).resolve().parent


def run(file):
    script = ROOT / file
    print("Running", file, flush=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([sys.executable, "-B", script.name], cwd=script.parent, env=env, check=True)


def table(file):
    with (ROOT / file).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify():
    events = table("input/events.csv")
    require([sum(r["good"]=="1" and r["secondary"]==str(k) for r in events)
             for k in (0,1)] == [80,80], "eclipse counts")
    for item in table("results/profile.csv"):
        require(item["success"] == "True", "failed spectral fit")
        if item["name"] == "free" and item["mode"] == "base":
            require(abs(float(item["period"])-378.003) < 0.02, "long period")
    for item in table("results/rv_windows.csv"):
        require(item["success"] == "True", "failed window fit")
    primary = next(row for row in table("results/independent.csv")
                   if row["series"]=="0" and row["model"]=="blind_RV")
    require(math.isclose(float(primary["withheld_rms"]),27.7284,abs_tol=.05), "timing holdout")
    require(len(table("results/dynamics.csv"))==216, "dynamics grid")
    require(max(float(v["D_peak_sectors_s"]) for v in table("results/controls.csv"))<.017,
            "wide companion sensitivity")
    require(len(table("dcheck/rv.csv"))==39,"D epoch count")
    axis=next(v for v in table("dcheck/image_axis.csv") if v["cut"]=="clean" and v["series"]=="delta_al")
    require(int(axis["n_ccd"])==604 and abs(float(axis["amp"])-3.56)<.02, "paired widths")
    results = table("results/circular.csv")
    require(len(results)==8, "missing circular test rows")
    for item in results:
        if item["series"]=="0":
            ref = {("annual","all"):262.536,("annual","clean"):275.279,
                   ("catalog","all"):47.967,("catalog","clean"):23.597}
            require(abs(float(item["held_s"])-ref[item["model"],item["sample"]])<.15,
                    "matched circular comparison")
    seeds=table("results/seed_test.csv")
    require(len(seeds)==8, "missing seed test rows")
    primary_seeds={(r["sample"],r["model"]):float(r["held_s"]) for r in seeds if r["series"]=="0"}
    for key,score in {("all","annual"):262.53, ("all","catalog"):47.90,
                      ("clean","annual"):280.68, ("clean","catalog"):23.77}.items():
        require(abs(primary_seeds[key]-score)<.15, "seed test")
    tilt=next(r for r in table("review/detector.csv")
              if (r["window"],r["series"],r["model"],r["subset"],r["variable"])==
              ("7x5","D-ABC","smear","clean","cross"))
    require(abs(float(tilt["S"])-129.55)<.1,
            "detector covariance")
    print("Verified counts, timing, orbital fits, dynamics and paired images.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["check","timing","full"], default="check")
    mode = parser.parse_args().mode
    if mode == "full":
        for task in ["dcheck/run.py","rotation.py","refit/spectra/blind.py",
                     "refit/spectra/annual.py","refit/spectra/seed_test.py",
                     "stars.py","refit/test.py","refit/windows.py","refit/widen.py",
                     "sb1.py","binding.py","nbody.py","checks.py",
                     "review/tilt.py","review/review.py","review/sanity.py"]:
            run(task)
    if mode != "check":
        run("refit/timing.py")
        run("refit/circular.py")
    verify()


if __name__ == "__main__":
    main()
