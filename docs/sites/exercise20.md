
# Solving ODEs with adaptive time stepping

This exercise follows [Section 20 of Introduction to Scientific Computing](https://jschoeberl.github.io/IntroSC/ODEs/adaptive.html). The complete experiment runs are in `experiments/ex_20/`. The shared stepper interface and implementation details are in the [previous section](embeddedTimesteppers.md). We will look at different applications and results concerning adaptive time steppers.

## Bogacki-Shampine

The following butcher tableau shows the Bogacki-Shampine pair:

$$
\newcommand{\arraystretch}{1.5}
\begin{array}{c|cccc}
0 & & & & \\
\frac{1}{2} & \frac{1}{2} & & & \\
\frac{3}{4} & 0 & \frac{3}{4} & & \\
1 & \frac{2}{9} & \frac{1}{3} & \frac{4}{9} & \\
\hline
& \frac{2}{9} & \frac{1}{3} & \frac{4}{9} & 0 \\
& \frac{7}{24} & \frac{1}{4} & \frac{1}{3} & \frac{1}{8}
\end{array}
$$

Bogacki–Shampine is an embedded $3(2)$ pair. The weights $b$ give a third-order method, while $\hat b$ gives a second-order method. With constant time steps $\tau$, their global errors are expected to scale as $O(\tau^3)$ and $O(\tau^2)$. 

We now want to verify the orders for the Bogacki-Shampine pair.

```{figure} ../pictures/ex_20/orders.png
:width: 100%
:algin: center
```

We observe that the measured orders are almost exactly our expected orders when using constant time-steps. Following this validation of our intuition we want to test how absolute error behaves with decreasing tolerance, when using an adaptive method. 

```{figure} ../pictures/ex_20/tolerance.png
:width: 100%
:algin: center
```

And as expected we can see that the error decreases proportionally to the tolerance. Now after this sanity check we can look at two examples: the Arenstorf-Orbit and the Oregonator equations.

## Arenstorf orbit

The Arenstorf orbit is a specific curve of an orbit of a satellite between the earth and the moon. For the full equations of motion of a satellite in the earth-moon system see section 20.5.1 in the [source material](https://jschoeberl.github.io/IntroSC/ODEs/adaptive.html).

We now want to compare the classical RK4 method with the Bogacki-Shampire method introduced above. For that purpose we plot and compute the Arenstorf orbit and the step-sizes $\tau$.
```{figure} ../pictures/ex_20/orbit.png
:width: 100%
:algin: center
```

```{figure} ../pictures/ex_20/step_sizes.png
:width: 100%
:algin: center
```

One clearly sees that the orbit solved with RK4 at 5,112 steps is way off the one from the BS-pair. Once RK4 reaches the desired accuracy of 1km, the curves are indistinguishable in our plot. Looking at the step-sizes the critical regions for the calculations are at the start and end points of the period, since the step sizes decrease rapidly near $T=0$ and $T=17.0652166$ (length of period).

Finally, one can really see the difference by comparing the amount of steps taken and accuracy reached by both methods with `tol = 1e-8` for BS, where RK4 uses 21x more steps to achieve the required accuracy.

| Method |# Steps | Error (km) |
|---|---:|---:|
| Bogacki–Shampine | 5,112 | 0.421 |
| RK4 | 5,112 | 2.46e+05 |
| RK4 | 107,813 | 1 |


## Oregonator equations

The Oregonator is a simplified model of the Belousov-Zhabotinsky reaction. This is a stiff problem. We now want to see how the adaptive Bogacki-Shampine pair compares to an implicit pair of implicit Euler and Radau IIA.

For this we solve the Oregonator equations on the interval $[0, 300]$ using the scaled error norm and plot the concentrations of the appearing ions and molecules in logarithmic scale.

```{figure} ../pictures/ex_20/concentrations.png
:width: 100%
:algin: center
```

Here it can be seen that the explicit BS pair needs about $2 \times 10^{2}$ more steps than the implicit Euler / Radau IIA pair. Since it is a stiff problem, the time-step of the explicit method is determined by stability of the problem and not by accuracy of the solver. In addition, the implicit pair gives a cleaner plot: the concentration $c_3$ of $\text{HBr0}_2$ oscillates in each step by about $4 \times 10^{-12}$, which is inside the error tolerance.


## Reproducing the results

From the repository root, with the demo executables available in `build/`, run the experiment script for each subtask from `experiments/ex_20/`:

```bash
cd experiments/ex_20/
...
```

**Bogacki–Shampine orders** — uses `demo_bogacki_shampine`

```bash
python3 bs_orders/run.py
```

**Adaptive step-size control** — uses `demo_bogacki_shampine`

```bash
python3 step_size_control/run.py
```

**Arenstorf orbit** — uses `demo_arenstorf`

```bash
python3 arenstorf_orbit/run.py
```

**Oregonator equations** — uses `demo_oregonator`

```bash
python3 oregonator/run.py
```

Each script prints the results and saves the plots and data in the task’s `results` directory.
