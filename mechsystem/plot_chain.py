import numpy as np
import matplotlib.pyplot as plt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from plot.style import apply_plot_style, SERIES_PALETTE

apply_plot_style()

data = np.loadtxt("output_chain.txt")

N = (data.shape[1] - 1) // 2

for i in range(N):
    x = data[:, 2*i+1]
    y = data[:, 2*i+2]

    plt.plot(x, y, color=SERIES_PALETTE[i],
             label=f"Mass {i+1}")

plt.scatter(0, 0, color="black", label="Fixed point")

plt.xlabel("x [m]")
plt.ylabel("y [m]")
plt.title("Chain Trajectories")
plt.axis("equal")
plt.legend()

plt.savefig("chain_trajectories.png",
            dpi=250, bbox_inches="tight")
plt.close()