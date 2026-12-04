"""Run and plot implicit and explicit Runge-Kutta methods using project styling."""

import argparse
import math
import os
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = Path(__file__).resolve().parent / "implicit_rk_results"
import sys
sys.path.insert(0, str(ROOT))
from plot.style import CHARCOAL, SERIES_PALETTE, apply_plot_style

METHOD_GROUPS = (
    ("Gauss-Legendre", ("GaussLegendre2", "GaussLegendre3"), "gauss-legendre"),
    ("Gauss-Radau", ("GaussRadau2", "GaussRadau3"), "gauss-radau"),
    ("Explicit midpoint RK2 vs. classical RK4",
     ("ExplicitMidpointRK2", "ClassicalRK4"), "explicit-rk2-rk4"),
)

apply_plot_style()


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def capacitor_exact(time):
    rate = 1.0
    frequency = 100.0 * math.pi
    return rate / (rate**2 + frequency**2) * (
        rate * np.cos(frequency * time) + frequency * np.sin(frequency * time)
        - rate * np.exp(-rate * time)
    )


def plot_problem(problem, output_dir, group_title, methods, group_filename):
    figure, axes = plt.subplots(2, 1, figsize=(10, 8), sharex=True, layout="constrained")
    reference_time = np.linspace(0.0, 1.0 if problem == "capacitor" else 4.0 * math.pi, 4000)
    first_data = load(output_dir / f"{problem}_{methods[0]}.csv")
    steps = len(first_data) - 1
    if problem == "capacitor":
        axes[0].plot(reference_time, capacitor_exact(reference_time), "--", color=CHARCOAL,
                     linewidth=2, label="Exact solution")
        axes[0].set_ylabel("Voltage [V]")
        axes[1].plot(reference_time, reference_time, "--", color=CHARCOAL,
                     linewidth=2, label="Exact time state")
        axes[1].set_ylabel("Time state [s]")
        title = "RC circuit: capacitor voltage"
    else:
        axes[0].plot(reference_time, np.cos(reference_time), "--", color=CHARCOAL,
                     linewidth=2, label="Exact position")
        axes[1].plot(reference_time, -np.sin(reference_time), "--", color=CHARCOAL,
                     linewidth=2, label="Exact velocity")
        axes[0].set_ylabel("Position")
        axes[1].set_ylabel("Velocity")
        title = "Harmonic oscillator"

    for method, color in zip(methods, SERIES_PALETTE[:2]):
        data = load(output_dir / f"{problem}_{method}.csv")
        axes[0].plot(data["time"], data["value1"], color=color, label=method)
        axes[1].plot(data["time"], data["value2"], color=color, label=method)
    for axis in axes:
        axis.grid(True)
        axis.legend(frameon=False, ncol=2)
    axes[-1].set_xlabel("Time [s]")
    figure.suptitle(f"{title} — {group_title} (N={steps})")
    output = output_dir / f"{problem}_{group_filename}.png"
    figure.savefig(output, dpi=250, bbox_inches="tight")
    plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    executable_name = "test_implicit_rk.exe" if os.name == "nt" else "test_implicit_rk"
    parser.add_argument("--executable", type=Path, default=ROOT / "build" / executable_name,
                        help="path to the compiled test_implicit_rk executable")
    parser.add_argument("--steps", type=int, default=100,
                        help="uniform steps per problem; fewer steps make method differences clearer")
    parser.add_argument("--output", type=Path, default=OUTPUT, help="CSV and plot output directory")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    subprocess.run([str(args.executable), str(args.output), str(args.steps)], check=True)
    for problem in ("capacitor", "oscillator"):
        for group_title, methods, filename in METHOD_GROUPS:
            plot_problem(problem, args.output, group_title, methods, filename)
    print(f"Plots saved in {args.output}")


if __name__ == "__main__":
    main()
