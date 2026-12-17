import numpy as np
import matplotlib.pyplot as plt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from plot.style import apply_plot_style, SERIES_PALETTE

apply_plot_style()

data = np.loadtxt("output_distance_constraints.txt")

t = data[:, 0]
x1 = data[:, 1]
y1 = data[:, 2]
x2 = data[:, 3]
y2 = data[:, 4]
l1 = data[:, 5]
l2 = data[:, 6]

# Trajectories
plt.plot(x1, y1, color=SERIES_PALETTE[0], label="Mass 1")
plt.plot(x2, y2, color=SERIES_PALETTE[1], label="Mass 2")

plt.xlabel("x [m]")
plt.ylabel("y [m]")
plt.title("Double Pendulum Trajectories")
plt.axis("equal")
plt.legend()

plt.savefig("distance_constraints_trajectory.png",
            dpi=250, bbox_inches="tight")
plt.close()

# Constraint errors
plt.plot(t, np.abs(l1 - 1), color=SERIES_PALETTE[0],
         label="Constraint 1")
plt.plot(t, np.abs(l2 - 1), color=SERIES_PALETTE[1],
         label="Constraint 2")

plt.xlabel("Time [s]")
plt.ylabel("Absolute distance error [m]")
plt.title("Distance Constraint Errors")
plt.legend()

plt.savefig("distance_constraints_error.png",
            dpi=250, bbox_inches="tight")
plt.close()