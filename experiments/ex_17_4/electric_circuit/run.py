"""Exercise: Numerical solution and stability of an RC circuit."""

import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# Add project root to Python's module search path.
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from plot.style import SERIES_PALETTE, apply_plot_style
from plot.plot_helper import plot_time_history, save_figure

apply_plot_style()

EXECUTABLE = ROOT / "build" / "solve_capacitor_voltage"
RESULTS = Path(__file__).parent / "results"

# Method: (display label, theoretical convergence order)
METHODS = {
    "ImprovedEuler": ("Improved Euler", 2),
    "ImplicitEuler": ("Implicit Euler", 1),
    "CrankNicolson": ("Crank-Nicolson", 2),
}

# RC parameter sets
PARAMETERS = {
    "RC_1": (1.0, 1.0),
    "RC_2": (100.0, 1e-6),
}

T_END = 1.0
OMEGA = 100.0 * math.pi

# Time-history plots: step counts
PLOT_N = {
    "RC_1": [400, 800, 1600],
    "RC_2": [400, 800, 1600],
}

# Convergence analysis: step counts
CONVERGENCE_N = {
    "RC_1": [400, 800, 1600, 3200, 6400],
    "RC_2": [1000, 2500, 5000, 10000, 20000, 40000],
}

# Number of finest resolutions used for the fitted convergence order
FIT_LAST = 4

# Time interval shown in time-history plots
TIME_INTERVAL = (0.0, 0.2)


def solve_ode(method, n, R, C):
    """Run N uniform steps and return time and capacitor voltage."""

    path = (
        RESULTS / "data" /
        f"{method}_N{n}_R{R:g}_C{C:g}.txt"
    )
    path.parent.mkdir(parents=True, exist_ok=True)

    command = [
        str(EXECUTABLE),
        method,
        str(n),
        str(R),
        str(C),
    ]

    with path.open("w") as stream:
        subprocess.run(command, stdout=stream, check=True)

    data = np.loadtxt(path)

    return {
        "time": data[:, 0],
        "voltage": data[:, 1],
    }


def exact_solution(time, R, C):
    """Analytical solution of the RC circuit."""

    lam = 1.0 / (R * C)

    prefactor = lam**2 / (lam**2 + OMEGA**2)

    voltage = prefactor * (
        np.cos(OMEGA * time)
        + (OMEGA / lam) * np.sin(OMEGA * time)
        - np.exp(-lam * time)
    )

    return voltage


def max_error(solution, R, C):
    """Maximum absolute voltage error over all time steps."""

    reference = exact_solution(solution["time"], R, C)

    return np.max(np.abs(solution["voltage"] - reference))


def plot_rc_time_history(solutions, R, C, path, title):
    """Plot capacitor voltage for several numerical solutions on [0, 0.2]."""

    t_min, t_max = 0.0, 0.2

    # Restrict numerical solutions to the desired time interval.
    restricted_solutions = {}

    for label, solution in solutions.items():
        mask = (
            (solution["time"] >= t_min)
            & (solution["time"] <= t_max)
        )

        restricted_solutions[label] = {
            "time": solution["time"][mask],
            "voltage": solution["voltage"][mask],
        }

    # Generate the exact reference solution over the same interval.
    time = np.linspace(t_min, t_max, 1000)

    reference = {
        "time": time,
        "voltage": exact_solution(time, R, C),
    }

    plot_time_history(
        restricted_solutions,
        reference,
        path,
        title,
        columns=("voltage",),
    )


def plot_rc_convergence(errors, path, title, step_counts):
    """Plot maximum errors and theoretical convergence-order references."""

    figure, axis = plt.subplots(
        figsize=(9, 6),
        layout="constrained",
    )

    print(f"\n{title}")

    for (label, values), (_, theoretical_order), color in zip(
        errors.items(),
        METHODS.values(),
        SERIES_PALETTE,
    ):
        # Sort by timestep size, from smallest to largest.
        taus = np.array(sorted(values))
        error_values = np.array([values[tau] for tau in taus])

        # Calculate observed orders between consecutive resolutions.
        orders = (
            np.diff(np.log(error_values))
            / np.diff(np.log(taus))
        )

        print(f"\n{label}")
        print("       tau       max error     observed order")

        for i, (tau, error) in enumerate(zip(taus, error_values)):
            order = np.nan if i == 0 else orders[i - 1]

            print(
                f"{tau:12.5e}  {error:12.5e}  {order:8.3f}"
            )

        # Fit only the finest resolutions.
        # Since taus are sorted in ascending order, these are the first points.
        fit_taus = taus[:FIT_LAST]
        fit_errors = error_values[:FIT_LAST]

        slope, _ = np.polyfit(
            np.log(fit_taus),
            np.log(fit_errors),
            1,
        )

        print(f"Fitted convergence order: {slope:.3f}")
        print(f"Theoretical convergence order: {theoretical_order}")

        # Plot numerical errors.
        axis.loglog(
            taus,
            error_values,
            "o-",
            color=color,
            label=label,
        )

        # Plot a theoretical reference slope.
        # Anchor it at the coarsest resolution.
        reference_line = (
            error_values[-1]
            * (taus / taus[-1])**theoretical_order
        )

        axis.loglog(
            taus,
            reference_line,
            "--",
            color=color,
            alpha=0.75,
            label=f"{label}: expected p={theoretical_order}",
        )

    axis.set(
        xlabel=r"Step size $\tau_N=T/N$",
        ylabel=r"Maximum absolute voltage error $E_{\max}$ [V]",
        title=title,
    )

    axis.legend(frameon=False)

    save_figure(figure, path)


def convergence(R, C, step_counts, parameter_name):
    """Calculate errors and observed convergence orders."""

    errors = {}

    for method, (label, _) in METHODS.items():

        values = {}

        for n in step_counts:
            tau = T_END / n
            solution = solve_ode(method, n, R, C)

            values[tau] = max_error(solution, R, C)

        errors[label] = values

    plot_rc_convergence(
        errors,
        RESULTS / parameter_name / "convergence.png",
        f"Convergence: {parameter_name} "
        f"(N={', '.join(map(str, step_counts))})",
        step_counts,
    )


def main():

    for parameter_name, (R, C) in PARAMETERS.items():

        print(f"\n{'=' * 60}")
        print(f"Parameter set: {parameter_name}")
        print(f"R = {R:g}, C = {C:g}")
        print(f"RC = {R * C:g}")
        print(f"{'=' * 60}")

        folder = RESULTS / parameter_name

        # Run simulations for time-history plots.
        runs = {
            method: {
                n: solve_ode(method, n, R, C)
                for n in PLOT_N[parameter_name]
            }
            for method in METHODS
        }

        # Individual plots: influence of timestep size.
        for method, (label, _) in METHODS.items():

            plot_rc_time_history(
                {
                    f"{label}, N={n}": solution
                    for n, solution in runs[method].items()
                },
                R,
                C,
                folder / method / "time-history.png",
                f"{label}: {parameter_name}",
            )

        # Compare all methods using the same timestep.
        comparison_n = PLOT_N[parameter_name][0]

        plot_rc_time_history(
            {
                label: runs[method][comparison_n]
                for method, (label, _) in METHODS.items()
            },
            R,
            C,
            folder / "compare" / "time-history.png",
            f"Method comparison: {parameter_name}, N={comparison_n}",
        )

        # Convergence analysis.
        convergence(
            R,
            C,
            CONVERGENCE_N[parameter_name],
            parameter_name,
        )


if __name__ == "__main__":
    main()