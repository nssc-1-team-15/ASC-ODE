"""Exercise 17.2: Explicit vs. Improved Euler for the unit mass-spring system."""

import math
import subprocess
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from plot.plot_helper import (plot_convergence, plot_phase_plot, plot_time_history, csv_to_np)


RESULTS = Path(__file__).parent / "results"
METHODS = {"explicit-euler": ("Explicit Euler", 1),  # name: (label, order)
           "improved-euler": ("Improved Euler", 2)}

# end time (multiple of pi): step sizes; the first one is used to compare the methods
PLOT_STEPS = {2: [0.2, 0.1, 0.05], 4: [0.2, 0.1, 0.05], 20: [0.1, 0.05, 0.01]}
STEPS_CONVERGENCE = [0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]


def solve_ode(method, dt, t_end_pi):
    """Run the C++ solver and return its columns time, position, velocity."""
    path = RESULTS / "data" / f"{method}_dt{dt:g}_t{t_end_pi:g}pi.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    command = [ROOT / "build" / "test_ode", method, str(dt), str(t_end_pi * math.pi)]
    with path.open("w") as stream:
        subprocess.run(command, stdout=stream, check=True)
    return csv_to_np(path)


def exact_solution(time):
    return {"time": time, "position": np.cos(time), "velocity": -np.sin(time)}


def max_error(solution):
    """Maximum Euclidean state error over all time steps."""
    reference = exact_solution(solution["time"])
    return np.max(np.hypot(solution["position"] - reference["position"],
                           solution["velocity"] - reference["velocity"]))


def plot_solutions(solutions, folder, title):
    """Time history and phase plot of several labeled solutions."""
    t_end = max(s["time"][-1] for s in solutions.values())
    reference = exact_solution(np.linspace(0, t_end, 2000))
    plot_time_history(solutions, reference, folder / "time-history.png", title)
    plot_phase_plot(solutions, reference, folder / "phase.png", title)


def convergence(steps, t_end_pi):
    """Print the errors and observed orders, and plot error against step size."""
    errors = {}
    for method, (label, _) in METHODS.items():
        values = [max_error(solve_ode(method, dt, t_end_pi)) for dt in steps]
        errors[label] = dict(zip(steps, values))

        orders = np.diff(np.log(values)) / np.diff(np.log(steps))
        print(f"\n{label}, t_end = {t_end_pi}pi\n      dt   max error   order")
        for dt, error, order in zip(steps, values, [np.nan, *orders]):
            print(f"{dt:8g}  {error:10.3e}  {order:6.2f}")

    plot_convergence(errors, RESULTS / f"convergence_t{t_end_pi}pi.png",
                     f"Convergence (t_end = {t_end_pi}π)", dict(METHODS.values()))


def main():
    for t_end_pi, steps in PLOT_STEPS.items():
        folder = RESULTS / f"t{t_end_pi}pi"
        runs = {m: {dt: solve_ode(m, dt, t_end_pi) for dt in steps} for m in METHODS}

        # one figure per method: influence of the step size
        for method, (label, _) in METHODS.items():
            plot_solutions({f"dt={dt:g}": s for dt, s in runs[method].items()},
                           folder / method, f"{label} (t_end = {t_end_pi}π)")

        # comparison of the methods at the largest step size
        plot_solutions({label: runs[m][steps[0]] for m, (label, _) in METHODS.items()},
                       folder / "compare", f"dt = {steps[0]:g} (t_end = {t_end_pi}π)")

    convergence(STEPS_CONVERGENCE, 4)


if __name__ == "__main__":
    main()
