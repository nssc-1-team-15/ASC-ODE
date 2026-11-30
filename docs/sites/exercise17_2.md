# Explicit and Improved Euler for a mass–spring system

This exercise follows [Section 17.2 of Introduction to Scientific Computing](https://jschoeberl.github.io/IntroSC/ODEs/implementation_ee.html). The complete experiment run is in `experiments/ex_17_2/run.py`. The shared stepper interface and implementation details are in [Time steppers](timesteppers.md), and the plotting conventions are in the [Plot style guide](plot_styleguide.md).

Each run chooses a step count $N=2^p$ and sets $\tau_N=T/N$. The selected powers of two keep the new step sizes close to the previous values. The script `run.py` runs the configured methods and end times, then saves data and plots under `results/`. See [Introduction](intro.md) for the Docker build and run instructions.

## The mass–spring system

A mass attached to a spring is described by

$$
m y''(t)=-k y(t),
$$

where $m$ is the mass, $k$ is the spring stiffness, and $y(t)$ is the displacement. Introduce the velocity as a second state component to write a first-order system:

$$
y_1'=y_2, \qquad y_2'=-\frac{k}{m}y_1.
$$

For this experiment, $m=k=1$ and the initial state is $(y_1(0),y_2(0))=(1,0)$. Therefore,

$$
\mathbf y'=A\mathbf y, \qquad
\mathbf y=\begin{pmatrix}y_1\\y_2\end{pmatrix}, \qquad
A=\begin{pmatrix}0&1\\-1&0\end{pmatrix}, \qquad
\mathbf y(t)=\begin{pmatrix}\cos t\\-\sin t\end{pmatrix}.
$$

The exact solution has constant energy $\frac12(y_1^2+y_2^2)$ and traces a unit circle in the $(y_1,y_2)$ phase plane. The system is implemented as a `NonlinearFunction` in `demos/test_ode.cpp`.

## Explicit and improved Euler methods

For an autonomous initial-value problem

$$
\mathbf y'(t)=f(\mathbf y(t)), \qquad t\in[0,T], \qquad \mathbf y(0)=\mathbf y_0,
$$

Explicit Euler uses the slope at the start of each step. With $N=2^p$ uniform steps and $\tau_N=T/N$,

$$
\mathbf y_{n+1}=\mathbf y_n+\tau_N f(\mathbf y_n), \qquad 0\leq n<N.
$$

Improved Euler in this project is the explicit midpoint method. It takes a half step to estimate the midpoint, then uses the slope there for the full step:

$$
\tilde{\mathbf y}=\mathbf y_n+\frac{\tau_N}{2}f(\mathbf y_n), \qquad
\mathbf y_{n+1}=\mathbf y_n+\tau_N f(\tilde{\mathbf y}).
$$

Explicit Euler has first-order global error, $O(\tau_N)$; Improved Euler has second-order global error, $O(\tau_N^2)$. Short derivations and the method implementations are described in [Time steppers](timesteppers.md).

## Compare the results

At $t_{\mathrm{end}}=4\pi$ (two periods), the comparison uses $N=64$, so $\tau_{64}=4\pi/64\approx0.19635$. Explicit Euler spirals outward and reaches an amplitude of about 3.36. Improved Euler stays much closer to the exact unit circle, ending near amplitude 1.012, but accumulates a small phase lead.

```{figure} ../pictures/ex_17_2/phase.png
:width: 70%
:align: center
```

```{figure} ../pictures/ex_17_2/time_history.png
:width: 100%
:align: center
```

In the phase portrait, the dashed circle is the exact constant-energy orbit, while the numerical endpoints mark the states after two periods. Explicit Euler moves steadily outward because every step adds energy. Improved Euler stays close to the circle, though its endpoint shows a small phase lead. The time-history plot shows the same behavior as increasing oscillation amplitude for Explicit Euler and a small timing offset for Improved Euler.

Reducing $\tau_N$ reduces the drift for both methods. In the next two plots, the curves with larger $N$ follow the exact oscillations more closely. The position and velocity components are shown with different shades; the vertical scales differ between the two method plots, so compare the shape and labels rather than the apparent height between panels:

```{figure} ../pictures/ex_17_2/time_history_explicit.png
:width: 100%
:align: center
```

```{figure} ../pictures/ex_17_2/time_history_improved.png
:width: 100%
:align: center
```

Final amplitudes at $t=4\pi$ (the exact value is 1). These power-of-two step counts produce results close to the earlier values:

| $N$ | $\tau_N=4\pi/N$ | Explicit Euler | Improved Euler |
| ---: | ---: | ---: | ---: |
| 64 | 0.19635 | 3.3552 | 1.0120 |
| 128 | 0.098175 | 1.8476 | 1.0015 |
| 256 | 0.049087 | 1.3608 | 1.0002 |

## Error and convergence

We measure the maximum Euclidean error in the state at the computed time points. Here each row reports both the step count $N$ and its step size $\tau_N=4\pi/N$:

$$
E_{\max}=\max_n\|y_n-y(t_n)\|_2.
$$

For two runs with different step counts, the observed order is computed from their corresponding step sizes:

$$
p_{\mathrm{obs}}=\frac{\log(E_{\mathrm{coarse}}/E_{\mathrm{fine}})}{\log(\tau_{\mathrm{coarse}}/\tau_{\mathrm{fine}})}.
$$

As $N$ increases and $\tau_N$ decreases, halving the step size approximately halves the Explicit Euler error and quarters the Improved Euler error. The measured errors at $t_{\mathrm{end}}=4\pi$ show this trend. The largest Explicit Euler steps are outside its clear asymptotic range, so their observed order is lower than one.

| $N=2^p$ | $\tau_N=4\pi/N$ | $E_{\max}$ Explicit | Order | $E_{\max}$ Improved | Order |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 0.196350 | 2.373e+0 | — | 8.114e-2 | — |
| 128 | 0.098175 | 8.494e-1 | 1.48 | 2.020e-2 | 2.01 |
| 256 | 0.049087 | 3.610e-1 | 1.23 | 5.047e-3 | 2.00 |
| 512 | 0.024544 | 1.667e-1 | 1.11 | 1.262e-3 | 2.00 |
| 1024 | 0.012272 | 8.015e-2 | 1.06 | 3.154e-4 | 2.00 |
| 2048 | 0.006136 | 3.931e-2 | 1.03 | 7.885e-5 | 2.00 |
| 4096 | 0.003068 | 1.946e-2 | 1.01 | 1.971e-5 | 2.00 |
| 8192 | 0.001534 | 9.685e-3 | 1.01 | 4.928e-6 | 2.00 |
| 16384 | 0.000767 | 4.831e-3 | 1.00 | 1.232e-6 | 2.00 |

```{figure} ../pictures/ex_17_2/convergence_t4pi.png
:width: 90%
:align: center

Maximum state error against $\tau_N=4\pi/N$ at $t_{\mathrm{end}}=4\pi$. The plot header lists each step count used.
```

Over the full range, the fitted orders are about 1.09 for Explicit Euler and 2.00 for Improved Euler. Fitting Explicit Euler over the smaller-step range ($N\geq512$, or $\tau_N\leq0.024544$) gives an order close to one.


## Recreate a run with `test_ode`

The `test_ode` executable runs one selected solver and prints CSV output. It accepts the solver name, step size, and end time. For example, the comparison uses $N=64$ over $T=4\pi$, so pass $\tau_{64}=4\pi/64$:

```bash
cd build
test_ode improved-euler 0.19634954084936207 12.566370614359172
```

Choose `explicit-euler`, `improved-euler`, `implicit-euler`, or `crank-nicolson` to recreate the same run with a different solver. The batch configuration is in `experiments/ex_17_2/run.py`.
