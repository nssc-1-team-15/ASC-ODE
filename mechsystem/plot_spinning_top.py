import numpy as np
import matplotlib.pyplot as plt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from plot.style import apply_plot_style, SERIES_PALETTE

apply_plot_style()

data = np.loadtxt("output_spinning_top.txt")

t = data[:, 0]
positions = data[:, 1:].reshape(-1, 3, 3)

fig = plt.figure(figsize=(8, 8), constrained_layout=True)
ax = fig.add_subplot(111, projection="3d")

for i in range(3):
    ax.plot(positions[:, i, 0],
            positions[:, i, 1],
            positions[:, i, 2],
            color=SERIES_PALETTE[i],
            label=f"Mass {i+1}")

p = positions[-1]

for i in range(3):
    ax.plot([0, p[i, 0]],
            [0, p[i, 1]],
            [0, p[i, 2]],
            color="black", linestyle="--")

    j = (i+1) % 3

    ax.plot([p[i, 0], p[j, 0]],
            [p[i, 1], p[j, 1]],
            [p[i, 2], p[j, 2]],
            color="black")

    ax.scatter(*p[i], color=SERIES_PALETTE[i])

ax.scatter(0, 0, 0, color="black", label="Fixed point")

ax.set_xlabel("x [m]")
ax.set_ylabel("y [m]")
ax.set_zlabel("z [m]")
ax.set_title("Spinning Top Trajectories")
ax.set_box_aspect((1, 1, 1))
ax.legend()

plt.savefig("spinning_top.png",
            dpi=250, bbox_inches="tight")
plt.close()

l_tip = np.sqrt(0.5**2 + 1.0**2)
l_edge = np.sqrt(3.0) * 0.5

tip_lengths = np.linalg.norm(positions, axis=2)

edge_lengths = np.linalg.norm(
    positions - np.roll(positions, -1, axis=1), axis=2
)

print("Maximum tip distance error:",
      np.max(np.abs(tip_lengths - l_tip)))

print("Maximum edge distance error:",
      np.max(np.abs(edge_lengths - l_edge)))