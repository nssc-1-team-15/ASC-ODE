"""Arenstorf orbit: adaptive Bogacki-Shampine vs. classical RK4 with constant steps."""

import io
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
from plot.style import BLUE, ORANGE, RED, apply_plot_style
apply_plot_style()

EXE = ROOT / "build/demo_arenstorf"
RESULTS.mkdir(exist_ok=True)
TARGET_KM = 1.0


def run(method, parameter):
    """CSV output (time,x1,x2) and standard error output of the demo."""
    result = subprocess.run([EXE, method, str(parameter)], capture_output=True,
                            text=True, check=True)
    return result.stdout, result.stderr


def end_error_km(csv):
    # the orbit is periodic: x(T) = x(0); length unit = 384000 km
    _, x1, x2 = map(float, csv.splitlines()[-1].split(","))
    return 384000.0 * math.hypot(x1 - 0.994, x2)


def table(csv):
    return np.genfromtxt(io.StringIO(csv), delimiter=",", names=True)


# adaptive: reduce tol until the end point is accurate enough
tol = TARGET_KM / 384000.0
csv, stderr = run("bs32", tol)
while end_error_km(csv) > TARGET_KM:
    tol /= 4
    if tol < 1e-14:
        raise SystemExit("Bogacki-Shampine did not reach the target accuracy")
    csv, stderr = run("bs32", tol)
adaptive = table(csv)
adaptive_steps = int(stderr)

# RK4: double N until accurate, then bisect
hi = 64
while end_error_km(run("rk4", hi)[0]) > TARGET_KM:
    hi *= 2
    if hi > 2**20:
        raise SystemExit("RK4 did not reach the target accuracy")
lo = hi // 2
while hi - lo > 1:
    mid = (lo + hi) // 2
    if end_error_km(run("rk4", mid)[0]) > TARGET_KM:
        lo = mid
    else:
        hi = mid
rk4_steps = hi
rk4 = table(run("rk4", rk4_steps)[0])

# RK4 with as many steps as the adaptive method
rk4_equal = table(run("rk4", adaptive_steps)[0])

runs = (("Bogacki-Shampine, adaptive", adaptive, adaptive_steps),
        ("RK4, same number of steps", rk4_equal, adaptive_steps),
        ("RK4, constant steps", rk4, rk4_steps))
print(f"{'method':<28}{'steps':>8}{'error at T [km]':>17}")
for name, data, steps in runs:
    error = 384000.0 * math.hypot(data["x1"][-1] - 0.994, data["x2"][-1])
    print(f"{name:<28}{steps:>8}{error:>17.3g}")
print(f"tol = {tol:.2g}; both methods use 4 stages per step")

# orbit
fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
ax.plot(adaptive["x1"], adaptive["x2"], color=BLUE, linewidth=1.5,
        label=f"adaptive Bogacki-Shampine, {adaptive_steps} steps")
ax.plot(rk4_equal["x1"], rk4_equal["x2"], color=RED, linewidth=1.5,
        label=f"RK4, {adaptive_steps} steps")
ax.plot(rk4["x1"], rk4["x2"], color=ORANGE, linestyle="dashed", linewidth=1.5,
        label=f"RK4, {rk4_steps} steps")

ax.set(xlabel=r"$x_1$", ylabel=r"$x_2$", title="Arenstorf orbit")
ax.set_aspect("equal", adjustable="datalim")
fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", frameon=False)
save_figure(fig, RESULTS / "orbit.png")

# step size over time
fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
ax.semilogy(adaptive["time"][1:], np.diff(adaptive["time"]), color=BLUE,
            label="Bogacki-Shampine")
ax.axhline(adaptive["time"][-1] / rk4_steps, color=ORANGE,
           label=f"RK4")
ax.set(xlabel="Time", ylabel=r"Step size $\tau$", title="Step sizes")
ax.legend(frameon=False)
save_figure(fig, RESULTS / "step_sizes.png")
