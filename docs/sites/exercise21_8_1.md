# Mass-Spring Systems

In this exercise, the existing MassSpring system was extended by
adding distance constraints using Lagrange multipliers.
Also the analytical derivative of the class `MSS_Function`
was implemented. Different mechanical structures are simulated
using springs and distance constraints.

The tasks follow [Section 21.8.1 of Introduction to Scientific Computing](https://jschoeberl.github.io/IntroSC/ODEs/mechanical.html).

The implementations can be found in

- `mechsystem/mass_spring.hpp` for the MassSpring system,
  distance constraints and analytical derivatives.
- `mechsystem/test_distance_constraints.cpp` for the double pendulum.
- `mechsystem/test_chain.cpp` for the pendulum chain.
- `mechsystem/test_spinning_top.cpp` for the spinning top.
- `mechsystem/test_truss.cpp` for the truss structure.

## Analytical derivative

The existing class `MSS_Function` implements the derivative
using numerical differentiation. For this exercise, the exact
derivative was implemented.

For a spring connecting two points $p_1$ and $p_2$, we define

$$
d=p_2-p_1,\qquad r=\|d\|.
$$

The spring force acting on the first mass is given by

$$
F_1=k\left(1-\frac{l}{r}\right)d,
$$

where $k$ is the stiffness and $l$ is the resting length
of the spring.

The derivative with respect to $d$ is given by

$$
K=k\left[
\left(1-\frac{l}{r}\right)I
+\frac{l}{r^3}dd^T
\right].
$$

Since `MSS_Function` evaluates the accelerations of the masses,
the corresponding entries of the Jacobian are divided by the
respective masses.

The existing mass-spring example was executed with both the
numerical and analytical derivative. The results agree up to
floating-point rounding errors.

## Distance constraints

Distance constraints are implemented to keep the distance
between two points constant. The constraint equation is given by

$$
C(p_1,p_2)=
\frac12\left(\|p_2-p_1\|^2-l^2\right)=0.
$$

By introducing Lagrange multipliers $\lambda$, we obtain

$$
M\ddot{x}=F(x)+G(x)^T\lambda,
$$

$$
C(x)=0,
$$

where $G(x)$ is the Jacobian of the constraint equations.

For this, the class `MSS_ConstrainedFunction` was implemented.
The resulting system is solved using the Generalized-Alpha method.

## Double pendulum

In this example, the springs of the double pendulum are replaced
by distance constraints. Both masses have a mass of $1\,\mathrm{kg}$
and both connections have a length of $1\,\mathrm{m}$.

The system is simulated for 5 seconds using 1000 time steps.

To run the example execute:

```bash
cd build
./mechsystem/test_distance_constraints
python3 ../mechsystem/plot_distance_constraints.py
```

```{figure} ../pictures/ex_21_8_1/distance_constraints_trajectory.png
:width: 70%
:align: center

Trajectories of the two masses of the double pendulum.
```

The first mass moves along a circle with a radius of $1\,\mathrm{m}$,
while the second mass follows a more complex trajectory.

```{figure} ../pictures/ex_21_8_1/distance_constraints_error.png
:width: 70%
:align: center

Absolute distance errors of the two constraints.
```

The maximum distance error is $5.30\cdot10^{-12}\,\mathrm{m}$.
Both distances remain constant up to a small numerical error.

## Pendulum chain

The double pendulum is extended to a chain consisting of five
masses connected by distance constraints.

Each mass has a mass of $1\,\mathrm{kg}$ and the length of each
connection is $1\,\mathrm{m}$.

To run the example execute:

```bash
cd build
./mechsystem/test_chain
python3 ../mechsystem/plot_chain.py
```

```{figure} ../pictures/ex_21_8_1/chain_trajectories.png
:width: 70%
:align: center

Trajectories of the five masses of the chain.
```

The maximum distance error for the chain is
$3.36\cdot10^{-12}\,\mathrm{m}$.

## Spinning top

The spinning top is modeled by three masses forming an
equilateral triangle. The masses are connected to each other
and to a fixed point by six distance constraints.

The initial velocities of the masses are given by

$$
v=\omega\times r.
$$

For a rotation around the $z$-axis we obtain

$$
v=
\begin{pmatrix}
-\omega y\\
\omega x\\
0
\end{pmatrix}.
$$

The initial angular velocity is $\omega=8\,\mathrm{rad/s}$.

To run the example execute:

```bash
cd build
./mechsystem/test_spinning_top
python3 ../mechsystem/plot_spinning_top.py
```

```{figure} ../pictures/ex_21_8_1/spinning_top.png
:width: 70%
:align: center

Trajectories and final configuration of the spinning top.
```

The three masses rotate around the vertical axis while
maintaining their relative distances.

The maximum distance errors are given by

| Constraint | Maximum error [m] |
| --- | ---: |
| Fixed point to masses | $9.61\cdot10^{-13}$ |
| Between masses | $3.72\cdot10^{-12}$ |

In this example, the spinning top rotates around its
vertical symmetry axis.

## Truss structure

For the more complex mechanical structure, a two-dimensional
truss was implemented consisting of six moving masses
and two fixed points.

The masses are connected by horizontal, vertical and diagonal
springs with a stiffness of $1000\,\mathrm{N/m}$.
To excite vibrations, an initial vertical velocity was applied
to the upper mass at the free end. Gravity was neglected.

To run the example execute:

```bash
cd build
./mechsystem/test_truss
python3 ../mechsystem/plot_truss.py
```

```{figure} ../pictures/ex_21_8_1/truss_vibrations.png
:width: 70%
:align: center

Vertical displacement at the free end of the truss.
```

The structure oscillates with a period of approximately
$2.8\,\mathrm{s}$ and an amplitude of approximately
$0.09\,\mathrm{m}$.

Higher frequency oscillations are superimposed on this motion
due to the different vibration modes of the system.

Since no physical damping was implemented, the amplitude
remains approximately constant.