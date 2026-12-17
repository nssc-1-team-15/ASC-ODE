"""Verify the fixed-step orders of the Bogacki-Shampine b and b_hat weights."""

import math
import subprocess
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
RESULTS = Path(__file__).parent / "results"
sys.path.insert(0, str(ROOT))
from plot.plot_helper import save_figure
from plot.style import CHARCOAL, apply_plot_style
apply_plot_style()

EXE = ROOT / "build/demo_bogacki_shampine"
RESULTS.mkdir(exist_ok=True)

steps = np.array([10, 20, 40, 80, 160, 320])
taus = 1.0 / steps
fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")

for method, label, order in (("high", "b", 3), ("low", "b_hat", 2)):
    errors = np.array([
        abs(float(subprocess.check_output([EXE, method, str(n)])) - math.e)
        for n in steps])

    print(f"\n{label} (expected order {order})")
    print("N       error          observed order")
    observed = ["-"] + [f"{p:.3f}" for p in np.log2(errors[:-1] / errors[1:])]
    for n, error, p in zip(steps, errors, observed):
        print(f"{n:<7d} {error:<14.6e} {p}")

    ax.loglog(taus, errors, "o-", label=label)
    ax.loglog(taus, errors[0] * (taus / taus[0])**order, "--", color=CHARCOAL,
              linewidth=1.2, label=f"order {order}")

ax.set(xlabel=r"Step size $\tau$", ylabel="Final absolute error",
       title="Bogacki–Shampine order verification")
ax.legend(frameon=False)
save_figure(fig, RESULTS / "orders.png")