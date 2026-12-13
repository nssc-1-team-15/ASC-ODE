"""Exercise 17.4: Solver orders and stability for the unit mass-spring system."""

import math
import subprocess
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from plot.plot_helper import (
    plot_convergence,
    plot_phase_plot,
    plot_time_history,
    csv_to_np,
)


RESULTS = Path(__file__).parent / "results"

# name: (label, convergence order)
METHODS = {
    "explicit-euler": ("Explicit Euler", 1),
    "improved-euler": ("Improved Euler", 2),
    "implicit-euler": ("Implicit Euler", 1),
    "crank-nicolson": ("Crank-Nicolson", 2),
}

# End time (multiple of pi): power-of-two step counts; first N compares methods
PLOT_N = {
    2: [16, 32, 64, 128],
    4: [32, 64, 128, 256],
    20: [512, 1024, 8192],
}

CONVERGENCE_N = [16, 32, 64, 128, 256, 512, 1024, 2048, 4096]


def solve_ode(method, n, t_end_pi):
    """Run N uniform steps and return time, position, and velocity columns."""
    t_end = t_end_pi * math.pi
    tau = t_end / n
    path = RESULTS / "data" / f"{method}_N{n}_t{t_end_pi:g}pi.csv"
    path.parent.mkdir(parents=True, exist_ok=True)

    command = [
        ROOT / "build" / "test_ode",
        method,
        str(tau),
        str(t_end),
    ]

    with path.open("w") as stream:
        subprocess.run(command, stdout=stream, check=True)

    return csv_to_np(path)


def tau_label(n):
    """Format the step size as tau_N = T/N, with its actual step count."""
    return rf"$\tau_{{{n}}}$"


def exact_solution(time):
    return {
        "time": time,
        "position": np.cos(time),
        "velocity": -np.sin(time),
    }


def max_error(solution):
    """Maximum Euclidean state error over all time steps."""
    reference = exact_solution(solution["time"])

    return np.max(
        np.hypot(
            solution["position"] - reference["position"],
            solution["velocity"] - reference["velocity"],
        )
    )


def plot_solutions(solutions, folder, title):
    """Time history and phase plot of several labeled solutions."""
    t_end = max(s["time"][-1] for s in solutions.values())
    reference = exact_solution(np.linspace(0, t_end, 2000))

    plot_time_history(
        solutions, reference, folder / "time-history.png", title
    )
    plot_phase_plot(
        solutions, reference, folder / "phase.png", title
    )


def convergence(step_counts, t_end_pi):
    """Print the errors and observed orders, and plot error against step size."""
    t_end = t_end_pi * math.pi
    taus = [t_end / n for n in step_counts]
    errors = {}

    for method, (label, _) in METHODS.items():
        values = [
            max_error(solve_ode(method, n, t_end_pi))
            for n in step_counts
        ]

        errors[label] = dict(zip(taus, values))

        orders = np.diff(np.log(values)) / np.diff(np.log(taus))

        print(f"\n{label}, t_end = {t_end_pi}pi")
        print("      N   tau_N   max error   order")

        for n, tau, error, order in zip(
            step_counts, taus, values, [np.nan, *orders]
        ):
            print(f"{n:6d}  {tau:8.5g}  {error:10.3e}  {order:6.2f}")

    plot_convergence(
        errors,
        RESULTS / f"convergence_t{t_end_pi}pi.png",
        "",
        dict(METHODS.values()),
    )


def main():
    for t_end_pi, step_counts in PLOT_N.items():
        folder = RESULTS / f"t{t_end_pi}pi"

        runs = {
            method: {
                n: solve_ode(method, n, t_end_pi)
                for n in step_counts
            }
            for method in METHODS
        }

        # One figure per method: influence of the step count
        for method, (label, _) in METHODS.items():
            plot_solutions(
                {
                    f"{label}, {tau_label(n)}": solution
                    for n, solution in runs[method].items()
                },
                folder / method,
                "",
            )

        # Comparison of all methods at the second largest step size
        first_n = step_counts[1]

        plot_solutions(
            {
                f"{label}, {tau_label(first_n)}": runs[method][first_n]
                for method, (label, _) in METHODS.items()
            },
            folder / "compare",
            "",
        )

    convergence(CONVERGENCE_N, 2)


if __name__ == "__main__":
    main()