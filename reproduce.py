"""Reproduce numerical results and compare them with the archived data."""
from pathlib import Path
import csv
import math
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "build"
REF = ROOT / "reference"
LAWS = ("Linear", "Quadratic blend", "Cubic blend")


def make_table():
    """Match Table 1. Round times to nearest, storage endpoints outwards."""
    with (OUT / "comparison.csv").open(newline="") as f:
        rows = {(int(r["trial"]), r["bound"]): r for r in csv.DictReader(f)}
    with (OUT / "table1.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["law", "stop_path", "stop_effective", "lower_60",
                         "upper_path_60", "upper_effective_60"])
        for i, name in enumerate(LAWS, 1):
            path, effective = rows[i, "path"], rows[i, "effective"]
            stops = [f"{float(r['first_sample_5percent']):.2f}" for r in (path, effective)]
            lo = math.floor(float(path["L60"]) * 1000) / 1000
            hi = [math.ceil(float(r["U60"]) * 1000) / 1000 for r in (path, effective)]
            writer.writerow([name, *stops, f"{lo:.3f}", *(f"{x:.3f}" for x in hi)])


def compare(name):
    with (REF / name).open(newline="") as f, (OUT / name).open(newline="") as g:
        ref, new = list(csv.reader(f)), list(csv.reader(g))
    if len(ref) != len(new):
        raise ValueError(f"{name}: expected {len(ref)} rows, found {len(new)}")
    for index, (expected, actual) in enumerate(zip(ref, new), 1):
        if expected == actual:
            continue
        if index == 1 or name == "table1.csv" or len(expected) != len(actual):
            raise ValueError(f"{name}, row {index}: {expected} != {actual}")
        for col, (a, b) in enumerate(zip(expected, actual), 1):
            if a == b:
                continue
            x, y = float(a), float(b)
            if (math.isnan(x) and math.isnan(y)) or math.isclose(
                    x, y, abs_tol=1.e-7, rel_tol=1.e-6):
                continue
            raise ValueError(f"{name}, row {index}, column {col}: {a} != {b}")
    print(f"Checked {name} ({len(ref) - 1} rows)")


def main():
    OUT.mkdir(exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MPLBACKEND="Agg")
    env.pop("PYTHONOPTIMIZE", None)
    for script in ("experiment", "plots", "sharpness", "check", "graphical_abstract"):
        subprocess.run([sys.executable, str(ROOT / "src" / (script + ".py"))],
                       cwd=OUT, env=env, check=True)
    make_table()
    for name in ("run1", "run2", "run3", "summary", "comparison", "leaf",
                 "additional_checks", "family", "matched", "table1"):
        compare(name + ".csv")
    print("\nTable 1\n" + (OUT / "table1.csv").read_text())


if __name__ == "__main__":
    main()
