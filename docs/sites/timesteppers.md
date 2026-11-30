# Time steppers

A time stepper advances a numerical approximation of an ODE solution by one step. ASC-ODE defines the common interface and implementations in `src/timestepper.hpp`.

Consider the autonomous initial-value problem

$$
y'(t)=f(y(t)), \qquad t\in[0,T], \qquad y(0)=y_0.
$$

For Explicit Euler, choose $N$ steps of size $\tau=T/N$ and update the state by

$$
y_{n+1}=y_n+\tau f(y_n), \qquad 0\le n<N.
$$

Time-stepping methods in ASC-ODE are implemented in `src/timestepper.hpp`. The base class stores the right-hand side and defines the operation every stepper must implement:

```cpp
class TimeStepper
{
protected:
    std::shared_ptr<NonlinearFunction> m_rhs;
public:
    TimeStepper(std::shared_ptr<NonlinearFunction> rhs) : m_rhs(rhs) {}
    virtual ~TimeStepper() = default;
    virtual void doStep(double tau, VectorView<double> y) = 0;
};
```

`m_rhs` provides the function $f$. The pure virtual `doStep` advances the state view `y` by one step of length `tau`; the base class leaves the update rule to each derived class.

## Implementations in `timestepper.hpp`

| Class | What it does |
| --- | --- |
| `ExplicitEuler` | Advances with the slope evaluated at the beginning of the step. |
| `ImprovedEuler` | Estimates the midpoint from the initial slope, then advances with the midpoint slope (explicit midpoint method). |
| `ImplicitEuler` | Finds the new state whose slope at the end of the step produces the update; solved with Newton's method. |
| `CrankNicolson` | Advances using the average of the beginning and end slopes; solved with Newton's method. |

The implementations keep scratch vectors and equation objects as class members so they can be reused between steps. Each concrete class receives the right-hand side in its constructor. Implicit classes form their nonlinear equation once and update the current state and step-size parameters before solving.

## Method steps and convergence

The orders below are global orders over a fixed time interval, assuming a sufficiently smooth right-hand side and that the implicit equations are solved accurately. The local truncation error is one power of $\tau$ higher. The derivations use the Taylor expansion

$$
y(t+\tau)=y(t)+\tau f(y(t))+\frac{\tau^2}{2}f'(y(t))f(y(t))+O(\tau^3).
$$

### Explicit Euler

Evaluate the slope at the beginning of the step and follow it for the full interval:

$$
y_{n+1}=y_n+\tau f(y_n).
$$

This matches the exact expansion through the $\tau f(y_n)$ term, but omits the $\frac{\tau^2}{2}f'(y_n)f(y_n)$ term. Its one-step local error is therefore $O(\tau^2)$, giving first-order global error $O(\tau)$ over a fixed interval.

### Improved Euler

This implementation is the explicit midpoint method: use an initial slope to estimate the midpoint, then evaluate the slope there for the full step:

$$
\tilde y=y_n+\frac{\tau}{2}f(y_n),\qquad y_{n+1}=y_n+\tau f(\tilde y).
$$

Expanding the midpoint slope gives $f(\tilde y)=f(y_n)+\frac{\tau}{2}f'(y_n)f(y_n)+O(\tau^2)$. The update therefore matches the exact solution through terms of order $\tau^2$. The local error is $O(\tau^3)$, so the method has second-order global error $O(\tau^2)$.

### Implicit Euler

Choose the new state so that its slope advances the old state:

$$
y_{n+1}=y_n+\tau f(y_{n+1}),\qquad
y_{n+1}-y_n-\tau f(y_{n+1})=0.
$$

The new-state slope makes the coefficient of $\tau^2 f'(y_n)f(y_n)$ equal to $1$, while the exact coefficient is $1/2$. Thus the one-step local error is $O(\tau^2)$ and the global error is first order, $O(\tau)$. ASC-ODE solves this equation with Newton's method.

### Crank–Nicolson

Average the slopes at the beginning and end of the step:

$$
y_{n+1}=y_n+\frac{\tau}{2}\bigl(f(y_n)+f(y_{n+1})\bigr).
$$

Using $f(y_{n+1})=f(y_n)+\tau f'(y_n)f(y_n)+O(\tau^2)$ shows that this update reproduces the exact Taylor terms through order $\tau^2$. Its local error is $O(\tau^3)$ and its global error is second order, $O(\tau^2)$. ASC-ODE solves the implicit equation with Newton's method.


## Using a stepper

Create a right-hand side, initialize the state, construct the desired stepper, and call `doStep` in a loop:

```cpp
auto rhs = std::make_shared<MyRightHandSide>();
Vector<> y = {1.0, 0.0};
double tau = 0.01;
ImprovedEuler stepper(rhs);

for (int n = 0; n < number_of_steps; ++n)
    stepper.doStep(tau, y);
```

For a demonstration of time steppers and its run commands, see the section on the mass-spring system [Explicit and Improved Euler](exercise17_2.md).
