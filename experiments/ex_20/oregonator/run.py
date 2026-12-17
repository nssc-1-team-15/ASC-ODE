"""Oregonator: explicit Bogacki-Shampine pair vs. implicit Euler / Radau IIA."""

import io
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
RESULTS = Path(__file__).parent / "results"
sys.path.insert(0, str(ROOT))
from plot.plot_helper import save_figure
from plot.style import BLUE, CHARCOAL, ORANGE, PURPLE, RED, TEAL, apply_plot_style
apply_plot_style()

EXE = ROOT / "build/demo_oregonator"
RESULTS.mkdir(exist_ok=True)

SPECIES = {
    "c1": (r"$c_1$: BrO$_3^-$", TEAL),
    "c2": (r"$c_2$: Br$^-$", ORANGE),
    "c3": (r"$c_3$: HBrO$_2$", BLUE),
    "c4": (r"$c_4$: HOBr", PURPLE),
    "c5": (r"$c_5$: Ce(IV)", RED),
}
METHODS = {"bs32": "Bogacki–Shampine (explicit)",
           "ie-radau2": "Implicit Euler / Radau IIA"}
ZOOM = (47, 55)  # first burst
ATOL = 1e-12     # absolute tolerance of the error norm in embeddedTimestepper.hpp
K1, K2, K3, K4, K5 = 1.34, 1.6e9, 8.0e3, 4.0e7, 1.0  # rate constants of the demo

solutions = {}

fig, axes = plt.subplots(2, 2, figsize=(13, 8), sharex="col", sharey=True,
                         width_ratios=(2.5, 1), layout="constrained")

for (full, zoom), (method, title) in zip(axes, METHODS.items()):
    result = subprocess.run([EXE, method], capture_output=True, text=True, check=True)
    steps = int(result.stderr)
    print(f"{method}: {steps} steps")

    data = np.genfromtxt(io.StringIO(result.stdout), delimiter=",", names=True)
    solutions[method] = data
    for ax in (full, zoom):
        for name, (label, color) in SPECIES.items():
            ax.semilogy(data["time"], data[name], color=color, linewidth=1.5,
                        label=label)
    full.axvspan(*ZOOM, color=CHARCOAL, alpha=0.12, linewidth=0)
    full.set_title(f"{title}: {steps:,} steps", loc="left", fontsize=13)
    full.set_ylabel("Concentration")
    zoom.set_title("First burst (shaded)", loc="left", fontsize=13)

axes[0, 0].set(xlim=(0, 300), ylim=(1e-11, 1))
axes[0, 1].set_xlim(ZOOM)
for ax in axes[1]:
    ax.set_xlabel("Time")
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside upper center",
           frameon=False, ncol=5)
save_figure(fig, RESULTS / "concentrations.png")

# Jitter of c3 between the bursts: explicit minus implicit solution (smooth reference),
explicit, implicit = solutions["bs32"], solutions["ie-radau2"]
c3_ref = np.interp(explicit["time"], implicit["time"], implicit["c3"])
quiet = (c3_ref < 1e-10) & (explicit["c3"] < 1e-10)
jitter = explicit["c3"][quiet] - c3_ref[quiet]
rms = np.sqrt(np.mean(jitter**2))
print(f"\nc3 jitter of Bogacki-Shampine between bursts ({quiet.sum()} samples):")
print(f"  RMS amplitude {rms:.2e}  = {rms / ATOL:.1f} x atol  = {rms / c3_ref[quiet].mean():.1%} of c3")
print(f"  maximum       {abs(jitter).max():.2e}  = {abs(jitter).max() / ATOL:.1f} x atol")


def jacobian(c):
    """Jacobian of the Oregonator right-hand side at the concentrations c."""
    return np.array([
        [-K1*c[1] - K3*c[2], -K1*c[0], -K3*c[0] + 2*K4*c[2], 0, 0],
        [-K1*c[1], -K1*c[0] - K2*c[2], -K2*c[1], 0, K5],
        [K1*c[1] + K3*c[2], K1*c[0] - K2*c[2], -K2*c[1] + K3*c[0] - 4*K4*c[2], 0, 0],
        [K1*c[1], K1*c[0] + 2*K2*c[2], 2*K2*c[1] + 2*K4*c[2], 0, 0],
        [K3*c[2], 0, K3*c[0], 0, -K5]])


def eigenvalues(time):
    """Eigenvalues of the Jacobian along the implicit solution at the given time."""
    i = np.argmin(abs(implicit["time"] - time))
    c = [implicit[f"c{j}"][i] for j in range(1, 6)]
    return implicit["time"][i], c[1], np.sort_complex(np.linalg.eigvals(jacobian(c)))


# Compare the c3 diagonal entry with eigenvalues of the full Jacobian.
window = (implicit["time"] > ZOOM[0]) & (implicit["time"] < ZOOM[1])
t_peak = implicit["time"][window][np.argmax(implicit["c2"][window])]
print("\nJacobian diagnostics along the implicit solution:")
for label, time in (("between bursts", 20), ("just before a burst", 45),
                    ("right after the burst", t_peak)):
    t, c2, ev = eigenvalues(time)
    i = np.argmin(abs(implicit["time"] - time))
    c1 = implicit["c1"][i]
    c3 = implicit["c3"][i]
    terms = (-K2 * c2, K3 * c1, -4 * K4 * c3)
    j33 = sum(terms)
    fastest = ev[np.argmax(np.abs(ev))]
    print(f"  {label}, t = {t:.2f}:")
    print(f"    c2 = {c2:.3e}, c3 = {c3:.3e}")
    print(f"    J33 terms: -k2*c2 = {terms[0]:.3e}, +k3*c1 = {terms[1]:.3e}, "
          f"-4*k4*c3 = {terms[2]:.3e}")
    print(f"    J33 = {j33:.3e}; largest-|lambda| eigenvalue = "
          f"{fastest.real:.3e}{fastest.imag:+.3e}j; "
          f"decay time 1/|lambda| = {1 / abs(fastest):.3e}")

all_eigenvalues = np.array([
    np.linalg.eigvals(jacobian([implicit[f"c{j}"][i] for j in range(1, 6)]))
    for i in range(len(implicit["time"]))
])
fastest_magnitudes = np.max(np.abs(all_eigenvalues), axis=1)
i_fastest = np.argmax(fastest_magnitudes)
fastest = all_eigenvalues[i_fastest, np.argmax(np.abs(all_eigenvalues[i_fastest]))]
print(f"\nwhole interval: largest |lambda| = {abs(fastest):.3e} "
      f"at t = {implicit['time'][i_fastest]:.3f} "
      f"(lambda = {fastest.real:.3e}{fastest.imag:+.3e}j, "
      f"decay time = {1 / abs(fastest):.3e})")
