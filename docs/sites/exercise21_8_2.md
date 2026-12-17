# Exercise 21.8.2 — Energy and constraints

## Pendulum energy over 2,000 seconds

A 1 kg weight on a 1 m rod starts at rest at $\alpha_0=1$ rad. With
$g=9.81\,\mathrm{m/s^2}$, the energy relative to the lowest point is

$$
E=\tfrac12 m l^2\dot\alpha^2 + mgl(1-\cos\alpha).
$$

We use 100,000 equal steps over 2,000 seconds, giving a step size of 0.02 s (50 Hz).
All methods start at 4.50963 J.

![Energy histories for Euler methods and 20-second energy change ranges for Crank–Nicolson and Verlet](../pictures/ex_21_8_2/energy.png)

Explicit Euler adds enough energy for the weight to rotate. Its energy peaks near 1,816 J and ends near 1,809 J.
Implicit Euler damps the motion to rest. 

The shaded bands show the range of energy deviations from the initial value
in each 20-second interval (1,000 steps). The largest absolute deviation is
0.677 mJ for Crank–Nicolson and 4.085 mJ for Störmer–Verlet.

## Stability of a fixed-end chain

Eight equal masses ($m=1$ kg) move longitudinally between two fixed walls,
connected by nine equal springs ($k=100$ N/m). For displacements from equilibrium,
the matrix in $\ddot x=-Ax$ has diagonal $2k/m$ and adjacent entries $-k/m$.
Its eigenvalues are

$$
\omega_j^2 = \frac{4k}{m}\sin^2\left(\frac{j\pi}{2(N+1)}\right),
\qquad j=1,\ldots,N.
$$

Each Verlet mode satisfies $u_{n+1}=(2-h^2\omega_j^2)u_n-u_{n-1}$.
The characteristic roots are distinct and on the unit circle for $0<h\omega_j<2$.
The highest frequency therefore sets the limit. Use a step strictly below it
because the repeated root at the boundary can produce linear growth.

| Estimate | Step size (s) |
| --- | ---: |
| Predicted $2/\omega_{\max}$ | 0.101542661189 |
| Last bounded trial | 0.101542660668 |
| First unbounded trial in the final bracket | 0.101542661488 |

We construct the chain with `MassSpringSystem<1>` and use `MSS_Function<1>`
to evaluate the acceleration for Störmer–Verlet. Each step uses two half
velocity updates around one position update, reusing the last acceleration.

For each tested time-step, we start the chain in its highest-frequency vibration pattern with zero initial velocity. We then simulate 500 steps and check whether the overall displacement increases by more than a relative tolerance of $10^{-8}$. If it does, we consider the time-step unstable. The experimentally determined stability limit agrees with the theoretical prediction.

## Constrained pendulum

With the pivot at the origin and positive $z$ upward, the unit pendulum obeys

$$
\ddot q=(0,-g)+2\lambda q,\qquad c(q)=q\cdot q-1=0.
$$

We start at $q=(\sin\alpha_0,-\cos\alpha_0)$ with zero velocity.
Differentiating the constraint twice gives $\lambda_0=-g\cos(\alpha_0)/2$.
The supplied `SolveODE_Alpha` advances the three entries $(x,z,\lambda)$.
The mass operator `Projector(3, 0, 2)` retains the two physical accelerations
and sets the third row to zero. Newton's method then solves for the motion
and the constraint together using the Jacobian of `PendulumDAE`.

![Position constraint residual and multiplier over 200 steps with and without high-frequency damping](../pictures/ex_21_8_2/constraints.png)


Both simulations satisfy the length constraint with very small errors.
However, for $\rho^\infty = 1$, the Lagrange multiplier shows growing
oscillations. For $\rho^\infty = 0.8$, numerical damping suppresses
these oscillations and produces a smoother, more stable result.
This shows that satisfying the constraint alone does not guarantee
an accurate constraint force.

