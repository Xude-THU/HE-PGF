"""Reproduce the PGF results in order, using only the included Excel inputs for the calculations."""
import argparse
from pathlib import Path
import os
import subprocess
import sys
import importlib.util

ROOT = Path(__file__).resolve().parent
ML = ROOT / "model" / "machine_learning"
PRED = ROOT / "model" / "prediction"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--no-check", action="store_true", help="Skip published reference checks for modified inputs.")
    args = ap.parse_args()
    deps = ["numpy", "pandas", "openpyxl", "matplotlib"]
    if any(importlib.util.find_spec(d) is None for d in deps):
        sys.exit('Install dependencies first with: python -m pip install -r requirements.txt')
    tasks = [ML / "01_train.py", ML / "02_validate.py", PRED / "03_predict.py", PRED / "04_capacitance.py"]
    if not args.no_check:
        tasks.append(ROOT / "verify.py")
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for i, script in enumerate(tasks, 1):
        print(f"\n[{i}/{len(tasks)}] {script.name}", flush=True)
        status = subprocess.run([sys.executable, "-B", "-X", "utf8", str(script)], cwd=ROOT, env=env)
        if status.returncode:
            sys.exit(f"{script.name} failed. Check the message above.")
    print("\nDone. Results are in model/machine_learning/results and model/prediction/results.")


if __name__ == "__main__":
    main()
