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