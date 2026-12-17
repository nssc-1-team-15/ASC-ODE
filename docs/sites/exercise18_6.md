# AutoDiff for the Pendulum
In this exercise, the AutoDiff class is tested on a nonlinear ODE modelling the pendulum.

The tasks follow [Section 18.6 of Introduction to Scientific Computing](https://jschoeberl.github.io/IntroSC/ODEs/implementation_ad.html)

The implementation can be found in `demos/demo_pendulum.cpp`.

To run the example execute:

```bash
cd build
./demo_pendulum
```
## ODE Pendulum
The pendulum is modeled by the ODE with non-linear right-hand side.
$$
\alpha''=-\frac{g}l\sin{\alpha},\quad\alpha(t_0)=\alpha_0,\alpha'(t_0)=\alpha_{0p}
$$
$\alpha...$ is the angular displacement
$l...$ is the length of the pendulum
$g...$ gravitational acceleration $\eqsim9.81\text{ m/s}^2$

To solve this ODE we reformulate it as an ODE first order in $\mathbb{R}^2$. By introducing the angular velocity $\omega=\alpha'$, we obtain

$$
\frac{d}{dt}
\begin{pmatrix}
\alpha\\
\omega
\end{pmatrix}
=
\begin{pmatrix}
\omega\\
-\frac{g}{l}\sin(\alpha)
\end{pmatrix}.
$$

## Implementation
The right-hand side of the ODE is implemented only once in
the template function `T_evaluate`.

Using `double` as the data type evaluates the right-hand side,
while using `AutoDiff<2>` also computes its partial derivatives.

## Results
The implementation is tested for $l = 1$, $g = 9.81$,
$\alpha = 0.5$ and $\omega = 0$.

The analytical Jacobian is given by

$$
Df(\alpha,\omega)=
\begin{pmatrix}
0 & 1\\
-\frac{g}{l}\cos(\alpha) & 0
\end{pmatrix}.
$$

The program produces the following output:

```text
f = 0, -4.70316
Jacobian =
0 1
-8.60908 0
```

The computed results agree with the analytical values,
demonstrating that the Jacobian of the nonlinear ODE can
be evaluated automatically without implementing its
partial derivatives explicitly.
