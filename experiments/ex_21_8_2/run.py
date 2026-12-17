"""Build the exercise figures from the energy_constraints executable."""

import argparse
from pathlib import Path
import subprocess
import sys

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from plot.style import SERIES_PALETTE, apply_plot_style

RESULTS = Path(__file__).parent / "results"
FIGURES = ROOT / "docs/pictures/ex_21_8_2"


def load(name):
    data = np.loadtxt(RESULTS / f"{name}.csv", delimiter=",", skiprows=1)
    if not np.isfinite(data).all():
        raise ValueError(f"Nonfinite values in {name}")
    return data.T


def save(fig, name):
    fig.savefig(FIGURES / f"{name}.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def energy_plot():
    time, forward, backward, cn, verlet = load("energy")
    np.testing.assert_allclose(time, np.linspace(0, 2000, 100_001))
    initial = forward[0]
    np.testing.assert_allclose([backward[0], cn[0], verlet[0]], initial)
    assert forward[-1] > 10*initial and backward[-1] < 1e-8
    # Maximum relative energy errors at h = 0.02 s.
    assert np.max(abs(cn/initial-1)) < 0.0002
    assert np.max(abs(verlet/initial-1)) < 0.001

    fig, axes = plt.subplots(2, 2, figsize=(10, 6), layout="constrained")
    labels = ["Explicit Euler", "Implicit Euler", "Crank–Nicolson", "Störmer–Verlet"]
    for ax, e, label, color in zip(axes.flat, (forward, backward, cn, verlet),
                                   labels, SERIES_PALETTE):
        ax.set_title(label)
        ax.set_xlabel("Time (s)")
        ax.margins(x=0)
        if ax in axes[0]:
            ax.plot(time, e, color=color, lw=1.6)
            ax.set_ylabel("Energy (J)")
        else:
            # Include both endpoints of each 20-second interval.
            width = round(20 / (time[1] - time[0]))
            error = 1000 * (e - initial)  # mJ
            blocks = np.lib.stride_tricks.sliding_window_view(error, width+1)[::width]
            ax.stairs(blocks.max(1), time[::width], baseline=blocks.min(1),
                      fill=True, color=color, alpha=0.35)
            ax.stairs(blocks.min(1), time[::width], baseline=None, color=color, lw=1)
            ax.set_xlim(0, time[-1])
            ax.set_ylim(-4.5, 0.3)
            ax.set_ylabel("Energy change (mJ)")
    axes[0, 1].set_yscale("log")
    save(fig, "energy")


def constraint_plot():
    fig, axes = plt.subplots(2, 2, figsize=(10, 6), sharex=True, layout="constrained")
    for j, (name, rho) in enumerate([("dae_1", "1"), ("dae_08", "0.8")]):
        t, x, z, c, multiplier = load(name)
        np.testing.assert_allclose(c, x*x+z*z-1, atol=1e-15)
        assert np.max(abs(c)) < 1e-9
        if j == 1:
            # Continuous multiplier from energy conservation for unit m and l.
            np.testing.assert_allclose(multiplier, 9.81*(1.5*z+np.cos(1)), atol=0.05)
        color = SERIES_PALETTE[j]
        axes[0, j].set_title(rf"$\rho^\infty = {rho}$")
        axes[0, j].scatter(t, c*1e12, s=9, color=color)
        axes[0, j].ticklabel_format(axis="y", style="plain")
        axes[1, j].plot(t, multiplier, lw=1.4, color=color)
        axes[1, j].set_xlabel("Time (s)")
        axes[1, j].margins(x=0)
    axes[0, 0].set_ylabel(r"$c(x)$ ($10^{-12}$ m$^2$)")
    axes[1, 0].set_ylabel(r"$\lambda$ (N/m)")
    save(fig, "constraints")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, default=ROOT / "build/energy_constraints")
    args = parser.parse_args()
    RESULTS.mkdir(exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    subprocess.run([args.exe.resolve()], cwd=RESULTS, check=True)
    lower, upper, theory = load("stability")
    _, eigenvalues = load("modes")
    # Independent check of the fixed-end chain spectrum (k/m = 100).
    n = len(eigenvalues)
    off = np.diag(np.ones(n-1), 1)
    matrix = 100*(2*np.eye(n) - off - off.T)
    np.testing.assert_allclose(eigenvalues, np.linalg.eigvalsh(matrix))
    np.testing.assert_allclose(theory, 2/np.sqrt(eigenvalues.max()))
    assert lower <= theory <= upper and upper-lower < 1e-9
    apply_plot_style()
    energy_plot()
    constraint_plot()


if __name__ == "__main__":
    main()
