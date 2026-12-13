"""Shared Matplotlib style for ASC-ODE plots.

Import and call :func:`apply_plot_style` before creating figures. Keep the
reference plot assets embedded in the documentation under ``docs/pictures``.
"""

import matplotlib.pyplot as plt

BLUE = "#2D7BE0"
ORANGE = "#D17A22"
CHARCOAL = "#555555"
GRID = "#E2E0DB"
LABEL = "#55534F"
SERIES_PALETTE = (BLUE, ORANGE, "#2A9D8F", "#9467BD")


def apply_plot_style() -> None:
    """Apply the project's standard white background, typography, and grid."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "axes.labelsize": 14,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "legend.fontsize": 11,
        "axes.labelcolor": LABEL,
        "xtick.color": LABEL,
        "ytick.color": LABEL,
        "axes.edgecolor": "#C5C2BA",
        "axes.linewidth": 1.0,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "grid.alpha": 1.0,
        "lines.linewidth": 2.5,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })
