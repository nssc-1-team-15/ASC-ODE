"""Measure observed convergence orders for the oscillator Runge-Kutta demos."""

import argparse
import csv
import math
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
EXPECTED_ORDERS = {
    "GaussLegendre2": 4,
    "GaussLegendre3": 6,
    "GaussRadau2": 3,
    "GaussRadau3": 5,
    "ClassicalRK4": 4,
}
DEFAULT_STEPS = (8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192)
END_TIME = 4.0 * math.pi


def max_error(csv_path):
    data = np.genfromtxt(csv_path, delimiter=",", names=True)
    return float(np.max(data["error_norm"]))


def main():
    executable_name = "test_rk.exe" if os.name == "nt" else "test_rk"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, default=ROOT / "build" / executable_name)
    parser.add_argument("--steps", type=int, nargs="+", default=DEFAULT_STEPS,
                        help="step counts, preferably successive doublings")
    parser.add_argument("--output", type=Path,
                        default=ROOT / "demos" / "rk_results" / "convergence.csv",
                        help="CSV summary output path")
    args = parser.parse_args()
    if any(n <= 0 for n in args.steps) or len(set(args.steps)) != len(args.steps):
        parser.error("step counts must be positive and unique")

    ordered_steps = sorted(args.steps)
    errors = {method: [] for method in EXPECTED_ORDERS}
    with tempfile.TemporaryDirectory(prefix="asc_ode_convergence_") as temporary:
        temporary_path = Path(temporary)
        for n in ordered_steps:
            run_dir = temporary_path / str(n)
            subprocess.run([str(args.executable), str(run_dir), str(n), "0"],
                           check=True, stdout=subprocess.DEVNULL)
            for method in EXPECTED_ORDERS:
                errors[method].append(max_error(run_dir / f"oscillator_{method}.csv"))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for method, expected_order in EXPECTED_ORDERS.items():
        previous_error = None
        previous_n = None
        for n, error in zip(ordered_steps, errors[method]):
            observed_order = ""
            if previous_error is not None and error > 0.0:
                observed_order = math.log(previous_error / error) / math.log(n / previous_n)
            row = {
                "method": method,
                "steps": n,
                "step_size": END_TIME / n,
                "max_error": error,
                "observed_order": observed_order,
                "expected_order": expected_order,
            }
            rows.append(row)
            previous_error, previous_n = error, n

    with args.output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    print(f"Harmonic oscillator on [0, 4π]; max Euclidean state error over all output times")
    print(f"Results written to {args.output}\n")
    print(f"{'Method':<18} {'N':>6} {'max error':>13} {'order':>8} {'expected':>9}")
    print("-" * 59)
    for row in rows:
        order = "—" if row["observed_order"] == "" else f"{row['observed_order']:.3f}"
        print(f"{row['method']:<18} {row['steps']:>6} {row['max_error']:>13.5e} "
              f"{order:>8} {row['expected_order']:>9}")
    print("\nAt very fine steps, roundoff eventually flattens the error and observed order drops.")


if __name__ == "__main__":
    main()
