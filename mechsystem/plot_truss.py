import numpy as np
import matplotlib.pyplot as plt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from plot.style import apply_plot_style, BLUE

apply_plot_style()

data = np.loadtxt("output_truss.txt")

t = data[:, 0]
y_tip = data[:, -1]

displacement = y_tip - 0.5

plt.plot(t, displacement, color=BLUE)

plt.xlabel("Time [s]")
plt.ylabel("Vertical displacement [m]")
plt.title("Truss Vibrations")

plt.savefig("truss_vibrations.png",
            dpi=250, bbox_inches="tight")
plt.close()