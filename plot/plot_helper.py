"""Reusable chart helpers for named-column numerical data."""

import matplotlib.pyplot as plt
import numpy as np

from plot.style import CHARCOAL, LABEL, SERIES_PALETTE, apply_plot_style

apply_plot_style()

COLUMNS = ("position", "velocity")


def csv_to_np(csv_path):
    """Read a CSV file with a header row; columns are accessed as data["name"]."""
    return np.genfromtxt(csv_path, delimiter=",", names=True)


def save_figure(figure, output_path):
    """Create the output directory, save the figure, and close it."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=250, bbox_inches="tight")
    plt.close(figure)


def _plot_curves(axis, solutions, reference, x, y):
    """Draw column y against column x for all solutions and the exact reference."""
    for (label, data), color in zip(solutions.items(), SERIES_PALETTE):
        axis.plot(data[x], data[y], color=color, label=label)
    axis.plot(reference[x], reference[y], "--", color=CHARCOAL, linewidth=2, label="Exact")


def plot_time_history(solutions, reference, output_path, title, columns=COLUMNS):
    """All columns against time in one panel, numerical solid and exact dashed.

    Color shows the solution, the second column is drawn in a lighter shade.
    """
    figure, axis = plt.subplots(figsize=(10, 5), layout="constrained")

    for (label, data), color in zip(solutions.items(), SERIES_PALETTE):
        for column, alpha in zip(columns, (1.0, 0.45)):
            axis.plot(data["time"], data[column], color=color, alpha=alpha,
                      label=f"{label}: {column}")
    for column, alpha in zip(columns, (1.0, 0.45)):
        axis.plot(reference["time"], reference[column], "--", color=CHARCOAL,
                  alpha=alpha, linewidth=1.5, label=f"Exact: {column}")

    axis.set(xlabel="Time", ylabel="Value", title=title)
    figure.legend(loc="outside lower center", frameon=False, ncol=len(solutions) + 1)
    save_figure(figure, output_path)


def plot_phase_plot(solutions, reference, output_path, title, columns=COLUMNS):
    """Second column against the first, with start and end points marked."""
    x, y = columns
    figure, axis = plt.subplots(figsize=(8, 8), layout="constrained")
    _plot_curves(axis, solutions, reference, x, y)

    for data, color in zip(solutions.values(), SERIES_PALETTE):
        axis.scatter(data[x][-1], data[y][-1], color=color, s=58, zorder=4)
    start = reference[x][0], reference[y][0]
    axis.scatter(*start, color=CHARCOAL, s=50, zorder=4)
    axis.annotate("Start", start, xytext=(8, 8), textcoords="offset points", color=LABEL)

    axis.set(xlabel=x.capitalize(), ylabel=y.capitalize(), title=title)
    axis.legend(frameon=False)
    save_figure(figure, output_path)


def plot_convergence(errors_by_method, output_path, title, expected_orders):
    """Log-log plot of error against step size with fitted and expected orders."""
    figure, axis = plt.subplots(figsize=(9, 6), layout="constrained")
    for (method, errors_by_step), color in zip(errors_by_method.items(), SERIES_PALETTE):
        steps = np.array(sorted(errors_by_step))
        errors = np.array([errors_by_step[step] for step in steps])
        fitted = np.polyfit(np.log(steps), np.log(errors), 1)[0]
        expected = expected_orders[method]

        axis.loglog(steps, errors, "o-", color=color,
                    label=f"{method}: fitted p={fitted:.2f}, expected p={expected}")
        axis.loglog(steps, errors[0] * (steps / steps[0])**expected, "--",
                    color=color, alpha=0.75)

    axis.set(xlabel=r"Step size $\tau_N=T/N$", ylabel=r"Maximum state error $E_{\max}$",
             title=title)
    axis.legend(frameon=False)
    save_figure(figure, output_path)
