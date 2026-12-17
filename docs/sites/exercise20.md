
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

Bogacki-Shampine is an embedded $3(2)$ pair. The weights $b$ give a third-order method, while $\hat b$ gives a second-order method. With constant time steps $\tau$, their global errors are expected to scale as $O(\tau^3)$ and $O(\tau^2)$.

We now want to verify the orders for the Bogacki-Shampine pair.

```{figure} ../pictures/ex_20/orders.png
:width: 100%
:align: center
```

We observe that the measured orders are almost exactly our expected orders when using constant time-steps. Following this validation of our intuition we want to test how absolute error behaves with decreasing tolerance, when using an adaptive method.

```{figure} ../pictures/ex_20/tolerance.png
:width: 100%
:align: center
```

And as expected we can see that the error decreases proportionally to the tolerance. Now after this sanity check we can look at two examples: the Arenstorf-Orbit and the Oregonator equations.

## Arenstorf orbit

The Arenstorf orbit is a specific curve of an orbit of a satellite between the earth and the moon. For the full equations of motion of a satellite in the earth-moon system see section 20.5.1 in the [source material](https://jschoeberl.github.io/IntroSC/ODEs/adaptive.html).

We now want to compare the classical RK4 method, which uses a constant time-step, with the Bogacki-Shampine pair introduced above. The desired accuracy is 1 km for $x(T)$ at the end of the period $T = 17.0652166$. Since the orbit is periodic, the error is the distance between $x(T)$ and the starting point $x(0)$, converted to km with the earth-moon distance of $384\,000$ km.

For the BS pair we start with $\text{tol} = 384\,000^{-1}$ and divide it by 4 until the error at $T$ is below 1 km, which is reached for $\text{tol} = 10^{-8}$. RK4 has no step-size control, so instead we increase the number $N$ of constant steps $\tau = T/N$: we double $N$ until the error is below 1 km and then bisect to find the smallest such $N$. For comparison we also run RK4 with the same number of steps as the BS pair. We plot the orbit and the step-sizes $\tau$. The number of steps of each run is given in the legends of the plots.

```{figure} ../pictures/ex_20/orbit.png
:width: 100%
:align: center
```

```{figure} ../pictures/ex_20/step_sizes.png
:width: 100%
:align: center
```

One clearly sees that the orbit solved with RK4 at 5,112 steps, the number of steps the BS pair needs, is way off the one from the BS-pair. RK4 only reaches the desired accuracy of 1 km with 107,813 constant steps $\tau \approx 1.6 \times 10^{-4}$, and then the curves are indistinguishable in our plot. Looking at the step-sizes the critical regions for the calculations are at the start and end points of the period, since the step sizes decrease rapidly near $T=0$ and $T=17.0652166$ (length of period). In between, the adaptive steps are about 50 times larger than the constant RK4 step.

Finally, one can really see the difference by comparing the amount of steps taken and accuracy reached by both methods. The BS pair uses `tol = 1e-8` and the number of steps is its number of accepted steps. Both methods use four stages per step, and RK4 needs 21x more steps to achieve the required accuracy.

| Method | # Steps | Error (km) |
|---|---:|---:|
| Bogacki-Shampine, adaptive (`tol = 1e-8`) | 5,112 | 0.421 |
| RK4, constant $\tau$ | 5,112 | 2.46e+05 |
| RK4, constant $\tau$ | 107,813 | 1 |


## Oregonator equations

The Oregonator is a stiff model of the Belousov-Zhabotinsky reaction. We solve it on $[0,300]$ with automatic step-size control and the scaled error norm, then compare the explicit Bogacki-Shampine pair with the implicit Euler / Radau IIA pair. The figure plots all concentrations on a logarithmic scale; panel titles show the number of steps.

```{figure} ../pictures/ex_20/concentrations.png
:width: 100%
:align: center
```

Both methods produce the same overall oscillation, with sharp bursts roughly every $58$ time units. Between bursts, $c_2$ decays exponentially and $c_3$ remains near $4\times10^{-11}$. During a burst, $c_3$ rises by several orders of magnitude, followed by recovery of $c_2$ and an increase in $c_5$. The wiggle in the explicit $c_3$ curve between bursts is numerical jitter: compared with the implicit solution, its RMS amplitude is $3.82\times10^{-12}$ (about $8.4\%$ of $c_3$), with a maximum difference of $4.78\times10^{-12}$.

To explain the step-count difference, consider the Jacobian $J(c)=\partial f/\partial c$. A first-order Taylor expansion gives $f(c+\delta c)\approx f(c)+J(c)\,\delta c$, so a small perturbation evolves approximately as $\delta c' = J(c)\,\delta c$. For the $c_3$ equation,

$$
c_3' = k_1c_1c_2-k_2c_2c_3+k_3c_1c_3-2k_4c_3^2,
\qquad
J_{33}=\frac{\partial f_3}{\partial c_3}=-k_2c_2+k_3c_1-4k_4c_3.
$$

The table compares these contributions with the eigenvalue of largest magnitude from the full Jacobian at representative times.

| Time | $-k_2c_2$ | $+k_3c_1$ | $-4k_4c_3$ | Eigenvalue of largest magnitude |
|---|---:|---:|---:|---:|
| $19.99$ (between bursts) | $-2.38\times10^4$ | $+3.99\times10^2$ | $-6.8\times10^{-3}$ | $-2.34\times10^4$ |
| $45.02$ (before burst) | $-8.23\times10^2$ | $+3.99\times10^2$ | $-1.3\times10^{-2}$ | $-4.24\times10^2$ |
| $51.64$ (after burst) | $-6.06\times10^5$ | $+3.96\times10^2$ | $-6.6\times10^{-3}$ | $-6.06\times10^5$ |

At these times, $-4k_4c_3$ is negligible; just before a burst, $+k_3c_1$ substantially offsets $-k_2c_2$. The full Jacobian has a mode whose perturbation magnitude falls to $1/e$ in about $4.3\times10^{-5}$ time units between bursts and $1.7\times10^{-6}$ just after a burst. Meanwhile, the visible bursts are about $58$ time units apart. This large separation of decay and oscillation times is what makes the system stiff: the explicit solver must take small steps to handle the short decay time, even when the visible concentrations change slowly.

For a mode $z'=\lambda z$, the exact solution over a step is

$$
z(t+\tau)=e^{\lambda\tau}z(t).
$$

At $t\approx20$, the eigenvalue is $\lambda\approx-2.34\times10^4$, corresponding to a decay time $1/|\lambda|\approx4.3\times10^{-5}$. A step of $10^{-3}$ would reduce this mode by a factor $e^{-23.4}$. This decay time is much shorter than the roughly $58$-unit interval between bursts. The explicit solver uses smaller steps to control this mode, with the implicit pair taking larger steps while producing the same overall solution.

For $T=300$, the mean step sizes and step-count ratio are

$$
\bar\tau_{\rm BS}=\frac{T}{N_{\rm BS}}\approx2.37\times10^{-5},\qquad
\bar\tau_{\rm impl}=\frac{T}{N_{\rm impl}}\approx4.98\times10^{-3},
$$

$$
\frac{N_{\rm BS}}{N_{\rm impl}}=\frac{12{,}640{,}385}{60{,}219}\approx2.10\times10^2.
$$

So the explicit pair takes about $210$ times as many steps. This difference is consistent with the smaller steps the explicit method uses to control the rapidly decaying mode.

## Reproducing the results

From the repository root, with the demo executables available in `build/`, run the experiment script for each subtask from `experiments/ex_20/`:

```bash
cd experiments/ex_20/
...
```

**Bogacki-Shampine orders** — uses `demo_bogacki_shampine`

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