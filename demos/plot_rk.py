"""Run and plot Runge-Kutta methods using the project plotting style."""

import argparse
import csv
import math
import os
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = Path(__file__).resolve().parent / "rk_results"
CONVERGENCE_CSV = ROOT / "docs" / "results" / "ex_19_5" / "data" / "convergence.csv"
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
    first_data = load(output_dir / f"{problem}_{methods[0]}.csv")
    steps = len(first_data) - 1
    if problem == "capacitor":
        figure, axis = plt.subplots(figsize=(11, 5), layout="constrained")
        plot_start, plot_end = 0.9, 1.0
        reference_time = np.linspace(plot_start, plot_end, 1200)
        axis.plot(reference_time, capacitor_exact(reference_time), "--", color=CHARCOAL,
                     linewidth=2, label="Exact solution")
        axis.set_ylabel("Capacitor voltage [V]")
        title = "RC circuit: capacitor voltage (last 0.1 s)"
    else:
        figure, axis = plt.subplots(figsize=(7, 7), layout="constrained")
        phase = np.linspace(0.0, 4.0 * math.pi, 2000)
        axis.plot(np.cos(phase), -np.sin(phase), "--", color=CHARCOAL,
                  linewidth=2, label="Exact phase orbit")
        title = f"Harmonic oscillator — {methods[0]} (N={steps})"

    for method, color in zip(methods, SERIES_PALETTE[:2]):
        data = load(output_dir / f"{problem}_{method}.csv")
        if problem == "capacitor":
            window = (data["time"] >= plot_start) & (data["time"] <= plot_end)
            axis.plot(data["time"][window], data["value1"][window], color=color,
                      label=method)
        else:
            axis.plot(data["value1"], data["value2"], color=color, label=method)
    if problem == "capacitor":
        axis.grid(True)
        axis.set_xlabel("Time [s]")
        axis.set_xlim(plot_start, plot_end)
        handles, labels = axis.get_legend_handles_labels()
        figure.legend(handles, labels, loc="center left", bbox_to_anchor=(1.01, 0.5),
                      frameon=False)
    else:
        axis.scatter(1.0, 0.0, color=CHARCOAL, s=48, zorder=4, label="Initial state")
        axis.set(xlabel="Position", ylabel="Velocity")
        axis.set_aspect("equal", adjustable="box")
        axis.grid(True)
        axis.legend(frameon=False)
    if problem == "capacitor":
        figure.suptitle(f"{title} — {group_title} (N={steps})")
        output = output_dir / f"{problem}_{group_filename}.png"
    else:
        figure.suptitle(title)
        output = output_dir / f"{problem}_phase-{methods[0]}.png"
    figure.savefig(output, dpi=250, bbox_inches="tight")
    plt.close(figure)


def plot_convergence_svg(output_dir):
    """Plot the checked-in convergence results beside the demo plots."""
    if not CONVERGENCE_CSV.exists():
        print(f"No convergence data found at {CONVERGENCE_CSV}; skipping SVG plot.")
        return

    with CONVERGENCE_CSV.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    methods = (
        ("GaussLegendre2", "GL2", SERIES_PALETTE[0], "o"),
        ("GaussLegendre3", "GL3", SERIES_PALETTE[1], "s"),
        ("GaussRadau2", "Radau2", SERIES_PALETTE[2], "^"),
        ("GaussRadau3", "Radau3", SERIES_PALETTE[3], "D"),
        ("ClassicalRK4", "RK4", CHARCOAL, "P"),
    )

    figure, axis = plt.subplots(figsize=(10, 6))
    figure.subplots_adjust(right=0.76, bottom=0.15, top=0.88)
    plotted = 0
    for method, label, color, marker in methods:
        selected = [row for row in rows if row["method"].strip() == method]
        if not selected:
            continue
        selected.sort(key=lambda row: float(row["step_size"]))
        step_sizes = [float(row["step_size"]) for row in selected]
        errors = [float(row["max_error"]) for row in selected]
        axis.loglog(step_sizes, errors, marker + "-", color=color,
                    label=label, markersize=5)
        plotted += 1
    if plotted == 0:
        plt.close(figure)
        found_names = ", ".join(dict.fromkeys(row["method"].strip() for row in rows))
        print(f"No recognized Runge-Kutta methods found in {CONVERGENCE_CSV}. "
              f"CSV method labels: {found_names}")
        return

    axis.set_xlabel(r"Step size $h=4\pi/N$")
    axis.set_ylabel("Maximum Euclidean state error")
    axis.set_title("Runge–Kutta convergence for the harmonic oscillator")
    axis.grid(True, which="both")
    axis.legend(title="Method", loc="center left", bbox_to_anchor=(0.96, 0.5),
                frameon=False)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / "convergence.svg"
    figure.savefig(output_path, format="svg", bbox_inches="tight")
    plt.close(figure)
    print(f"Convergence plot saved to {output_path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    executable_name = "test_rk.exe" if os.name == "nt" else "test_rk"
    parser.add_argument("--executable", type=Path, default=ROOT / "build" / executable_name,
                        help="path to the compiled test_rk executable")
    parser.add_argument("--steps", type=int, default=30,
                        help="step count for the harmonic oscillator")
    parser.add_argument("--capacitor-steps", type=int, default=150,
                        help="step count for the 50 Hz circuit source")
    parser.add_argument("--output", type=Path, default=OUTPUT, help="CSV and plot output directory")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    subprocess.run([str(args.executable), str(args.output), str(args.steps),
                    str(args.capacitor_steps)], check=True)
    problems = ["oscillator"]
    if args.capacitor_steps > 0:
        problems.insert(0, "capacitor")
    for problem in problems:
        if problem == "capacitor":
            for group_title, methods, filename in METHOD_GROUPS:
                for method in methods:
                    plot_problem(problem, args.output, group_title, (method,),
                                 f"{filename}-{method}")
        else:
            for group_title, methods, filename in METHOD_GROUPS:
                for method in methods:
                    plot_problem(problem, args.output, group_title, (method,), filename)
    plot_convergence_svg(args.output)
    print(f"Plots saved in {args.output}")


if __name__ == "__main__":
    main()
