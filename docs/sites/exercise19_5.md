# Exercise 19.5: Runge–Kutta methods

Visual report for the six methods implemented in `demos/test_rk.cpp`. The figures and CSV files are included in `docs/results/ex_19_5` so they can be viewed without rebuilding the project. The scripts are `demos/plot_rk.py` and `demos/measure_rk_convergence.py`.

## 1. Compare the implemented methods

We compare two- and three-stage Gauss–Legendre, two- and three-stage Radau IIA. Additionally we showcase the explicit midpoint (RK2), and classical RK4 that will be implemented later on. The mass–spring example has exact state $(y_1,y_2)=(\cos t,-\sin t)$. The RC example solves $U_C'=(\cos(100\pi t)-U_C)/(RC)$ with $R=C=1$ and $U_C(0)=0$; its source has frequency 50 Hz.

The RC run uses $N=150$ over one second. This gives only three steps per source cycle, so coarse-grid phase and amplitude errors are visible. Each method has its own voltage plot; the dashed curve is the exact solution.


### Capacitor voltage

```{figure} ../pictures/ex_19_5/capacitor_gauss-legendre-GaussLegendre2.png
:alt: Gauss–Legendre 2 capacitor voltage
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/capacitor_gauss-legendre-GaussLegendre3.png
:alt: Gauss–Legendre 3 capacitor voltage
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/capacitor_gauss-radau-GaussRadau2.png
:alt: Radau IIA 2 capacitor voltage
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/capacitor_gauss-radau-GaussRadau3.png
:alt: Radau IIA 3 capacitor voltage
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/capacitor_explicit-rk2-rk4-ExplicitMidpointRK2.png
:alt: Explicit midpoint RK2 capacitor voltage
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/capacitor_explicit-rk2-rk4-ClassicalRK4.png
:alt: Classical RK4 capacitor voltage
:width: 85%
:align: center
```

### Harmonic oscillator phase portraits

Each plot shows velocity against position over two periods, using $N=30$ steps on $[0,4\pi]$. The exact orbit is the dashed unit circle. At this coarser resolution, the methods' energy and phase errors are easier to compare; the explicit midpoint path shows a clear outward drift, while higher-order methods stay closer to the exact orbit. Convergence is compared quantitatively below.

```{figure} ../pictures/ex_19_5/oscillator_phase-GaussLegendre2.png
:alt: Gauss–Legendre 2 phase portrait
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/oscillator_phase-GaussLegendre3.png
:alt: Gauss–Legendre 3 phase portrait
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/oscillator_phase-GaussRadau2.png
:alt: Radau IIA 2 phase portrait
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/oscillator_phase-GaussRadau3.png
:alt: Radau IIA 3 phase portrait
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/oscillator_phase-ExplicitMidpointRK2.png
:alt: Explicit midpoint RK2 phase portrait
:width: 85%
:align: center
```

```{figure} ../pictures/ex_19_5/oscillator_phase-ClassicalRK4.png
:alt: Classical RK4 phase portrait
:width: 85%
:align: center
```

| Method | Capacitor CSV | Oscillator CSV |
|---|---|---|
| Gauss–Legendre 2 | [data](../results/ex_19_5/data/capacitor_GaussLegendre2.csv) | [data](../results/ex_19_5/data/oscillator_GaussLegendre2.csv) |
| Gauss–Legendre 3 | [data](../results/ex_19_5/data/capacitor_GaussLegendre3.csv) | [data](../results/ex_19_5/data/oscillator_GaussLegendre3.csv) |
| Radau IIA 2 | [data](../results/ex_19_5/data/capacitor_GaussRadau2.csv) | [data](../results/ex_19_5/data/oscillator_GaussRadau2.csv) |
| Radau IIA 3 | [data](../results/ex_19_5/data/capacitor_GaussRadau3.csv) | [data](../results/ex_19_5/data/oscillator_GaussRadau3.csv) |
| Explicit midpoint RK2 | [data](../results/ex_19_5/data/capacitor_ExplicitMidpointRK2.csv) | [data](../results/ex_19_5/data/oscillator_ExplicitMidpointRK2.csv) |
| Classical RK4 | [data](../results/ex_19_5/data/capacitor_ClassicalRK4.csv) | [data](../results/ex_19_5/data/oscillator_ClassicalRK4.csv) |

The CSV files contain time, numerical state, exact state, and pointwise Euclidean error. 
## 2. Recover the Butcher tableaus from the nodes

`computeABfromC(c)` integrates the Lagrange basis polynomials through the supplied nodes to construct $A$ and $b$. We ran it with the nodes for two- and three-stage Gauss–Legendre and Radau IIA. The resulting coefficients reproduce the corresponding Butcher tableaus. `demos/demo_butcher.cpp` prints the generated coefficients for direct comparison. The Radau nodes include the endpoint $c_s=1$.

| Method | Nodes $c$ on $[0,1]$ | Classical order |
|---|---|---:|
| Gauss–Legendre, 2-stage | $1/2\pm\sqrt{3}/6$ | 4 |
| Gauss–Legendre, 3-stage | $1/2-\sqrt{15}/10,\;1/2,\;1/2+\sqrt{15}/10$ | 6 |
| Radau IIA, 2-stage | $1/3,\;1$ | 3 |
| Radau IIA, 3-stage | $(4-\sqrt6)/10,\;(4+\sqrt6)/10,\;1$ | 5 |

The output is tabulated below. Each row gives one stage, the corresponding row of $A$, and its weights $b_i$ and nodes $c_i$.

### Two-stage Gauss–Legendre

| Stage $i$ | $a_{i1}$ | $a_{i2}$ | $b_i$ | $c_i$ |
|---:|---:|---:|---:|---:|
| 1 | 0.2500000000000001 | -0.0386751345948129 | 0.5000000000000001 | 0.2113248654051871 |
| 2 | 0.538675134594813 | 0.2500000000000001 | 0.5 | 0.7886751345948129 |

### Two-point Radau IIA

| Stage $i$ | $a_{i1}$ | $a_{i2}$ | $b_i$ | $c_i$ |
|---:|---:|---:|---:|---:|
| 1 | 0.4166666666666666 | -0.08333333333333334 | 0.75 | 0.3333333333333334 |
| 2 | 0.75 | 0.25 | 0.25 | 1 |

### Three-stage Gauss–Legendre

| Stage $i$ | $a_{i1}$ | $a_{i2}$ | $a_{i3}$ | $b_i$ | $c_i$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.1388888888888889 | -0.03597666752493889 | 0.00978944401530832 | 0.2777777777777777 | 0.1127016653792583 |
| 2 | 0.3002631949808645 | 0.2222222222222223 | -0.02248541720308686 | 0.4444444444444446 | 0.5 |
| 3 | 0.2679883337624696 | 0.4804211119693833 | 0.1388888888888888 | 0.2777777777777776 | 0.8872983346207417 |

### Three-point Radau IIA

| Stage $i$ | $a_{i1}$ | $a_{i2}$ | $a_{i3}$ | $b_i$ | $c_i$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.1968154772236603 | -0.06553542585019831 | 0.02377097434822013 | 0.3764030627004673 | 0.1550510257216822 |
| 2 | 0.3944243147390873 | 0.292073411665228 | -0.04154875212599773 | 0.5124858261884213 | 0.6449489742783179 |
| 3 | 0.3764030627004673 | 0.5124858261884213 | 0.1111111111111115 | 0.1111111111111115 | 1 |

## 3. Convergence of Gauss and Radau IIA

For the oscillator on $[0,4\pi]$, we use $E_{\max}=\max_n\|y_n-y(t_n)\|_2$. The observed order between successive runs is $\log(E_N/E_{2N})/\log 2$. At $N=32\to64$ the measured orders are:

| Method | Expected order | Measured order |
|---|---:|---:|
| Gauss–Legendre, 2-stage | 4 | 3.990 |
| Gauss–Legendre, 3-stage | 6 | 5.994 |
| Radau IIA, 2-stage | 3 | 2.981 |
| Radau IIA, 3-stage | 5 | 4.992 |

```{figure} ../pictures/ex_19_5/convergence.svg
:alt: Maximum oscillator state error versus step size
:width: 85%
:align: center
```

At very small steps, truncation error approaches floating-point roundoff. The errors stop decreasing smoothly and observed orders become noisy; this is especially visible for the higher-order methods. Full step-by-step measurements are in [`convergence.csv`](../results/ex_19_5/data/convergence.csv).

## 4. ExplicitRungeKutta

`src/explicitRK.hpp` implements the same `(rhs, A, b, c)` constructor interface as `ImplicitRungeKutta`. It computes stage slopes in order, using only earlier slopes; the constructor rejects non-zero entries on or above the diagonal. The explicit midpoint and RK4 tableaus exercise two- and four-stage cases on both ODE examples.

## 5. Verify RK4 order

The convergence sweep gives classical RK4 order 3.998 for $N=32\to64$ and tends to 4 as the steps are refined, before roundoff dominates. RK4 is included in the convergence figure and CSV.
