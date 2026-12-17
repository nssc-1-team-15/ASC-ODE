import numpy as np
import matplotlib.pyplot as plt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from plot.style import apply_plot_style

apply_plot_style()

data = np.loadtxt("output_legendre.txt")

x = data[:, 0]
P = data[:, 1:7]
dP = data[:, 7:13]

for k in range(6):
    plt.plot(x, P[:, k], label=f"$P_{k}$")

plt.xlabel("x")
plt.ylabel("P(x)")
plt.title("Legendre Polynomials")
plt.legend()
plt.savefig("legendre_polynomials.png", dpi=250, bbox_inches="tight")
plt.close()

for k in range(6):
    plt.plot(x, dP[:, k], label=f"$P_{k}'$")

plt.xlabel("x")
plt.ylabel("P'(x)")
plt.title("Derivatives of Legendre Polynomials")
plt.legend()
plt.savefig("legendre_derivatives.png", dpi=250, bbox_inches="tight")
plt.close()