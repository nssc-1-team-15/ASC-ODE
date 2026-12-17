"""Check that the final error is proportional to the adaptive tolerance."""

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

tolerances = np.array([1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6])
errors = []
print("tol        final error    steps")
for tol in tolerances:
    result = subprocess.run([EXE, "bs32", str(tol)], capture_output=True,
                            text=True, check=True)
    errors.append(abs(float(result.stdout) - math.e))
    steps = int(result.stderr)
    print(f"{tol:<10.0e} {errors[-1]:<14.6e} {steps}")

slope = np.polyfit(np.log(tolerances), np.log(errors), 1)[0]
print(f"Fitted log(error)-log(tol) slope: {slope:.3f}")

fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")
ax.loglog(tolerances, errors, "o-", label=f"observed; slope {slope:.2f}")
ax.loglog(tolerances, errors[0] * tolerances / tolerances[0], "--", color=CHARCOAL,
          linewidth=1.2, label="proportional to tol")
ax.set(xlabel="Tolerance", ylabel="Final absolute error",
       title="Adaptive step-size control")
ax.legend(frameon=False)
save_figure(fig, RESULTS / "tolerance.png")