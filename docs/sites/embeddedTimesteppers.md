# Automatic step-size control using embedded time steppers

Some ODEs have local features that require small step sizes, while larger steps suffice elsewhere. Adapting the step size saves computations. The adaptive algorithm and the `EmbeddedTimeStepper` class are implemented in `src/embeddedTimestepper.hpp`. The theory follows [Section 20 of Introduction to Scientific Computing](https://jschoeberl.github.io/IntroSC/ODEs/adaptive.html).

Consider again the autonomous initial-value problem

$$
y'(t)=f(y(t)), \qquad t\in[0,T], \qquad y(0)=y_0.
$$

An embedded time stepper computes two solutions of different order from the same starting value $y_n$. The more accurate solution $y_2$ advances the ODE, and the difference to the less accurate solution $y_1$ estimates the local error (Section 20.1). The step size is chosen such that this estimate stays close to a given tolerance.

The abstract class `EmbeddedTimeStepper` extends the [`TimeStepper`](timesteppers.md) interface:

```cpp
class EmbeddedTimeStepper : public TimeStepper
{
public:
    using ErrorNorm = std::function<double(
        VectorView<double> high, VectorView<double> low, VectorView<double> old)>;
    using TimeStepper::TimeStepper;
    virtual double doStepWithError(double tau, VectorView<double> y) = 0;
    virtual int order() const = 0;

    void doStep(double tau, VectorView<double> y) override { doStepWithError(tau, y); }
};
```

`doStepWithError` advances `y` by one step of size `tau` with the more accurate method and returns the error estimate. `order()` returns the order $p$ of the lower-order method, which determines how the step size is adapted. `doStep` ignores the estimate, so every embedded stepper can also be used with constant steps. An `ErrorNorm` computes the estimate from both solutions and the old value; without one, the plain norm $\|y_2 - y_1\|$ is used.

## Implementations in `embeddedTimestepper.hpp` and `explicitRK.hpp`

| Class | What it does |
| --- | --- |
| `ExplicitRungeKutta` | Embedded explicit Runge-Kutta pair with weights $b$ and $\hat b$; both solutions follow from the same stages. |
| `EmbeddedPairTimeStepper` | Combines two arbitrary `TimeStepper` objects, a low-order and a high-order one, and runs both. |

### Explicit Runge-Kutta pair

The two methods share the coefficients $a$ and $c$ and differ only in the weights (Section 20.2). The stages $k_i$ are computed once, and both solutions follow from them:

$$
y_2 = y_n + \tau \sum_i b_i k_i, \qquad y_1 = y_n + \tau \sum_i \hat b_i k_i .
$$

The error estimate therefore costs almost nothing extra, and the step continues with $y_2$. For the Bogacki-Shampine pair $b$ has order 3 and $\hat b$ order 2, so `order()` returns 2. Without $\hat b$ the class is an ordinary explicit Runge-Kutta method and `doStepWithError` throws.

```cpp
ExplicitRungeKutta stepper(rhs, BogackiShampineA, BogackiShampineB,
                           BogackiShampineBHat, BogackiShampineC, 2, scaledRmsError);
```

### Embedded pair of time steppers

The class copies `y`, advances one copy with each stepper, and takes the difference as the error estimate. The step continues with the high-order result, and the order of the lower method is given by the user. This is the way to build pairs of implicit methods, e.g. implicit Euler (order 1) with the two-stage Radau IIA method (order 3), see Section 20.3. It costs two full steps, including two Newton solves. If one of them does not converge, `NewtonSolver` throws a `std::domain_error`, which the adaptive solver handles by halving the step.

```cpp
auto low  = std::make_shared<ImplicitEuler>(rhs);
auto high = std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
EmbeddedPairTimeStepper stepper(rhs, low, high, 1, scaledRmsError);
```

## Error estimation

If the components of $y$ differ strongly in size, the Euclidean norm of the error is dominated by the large components. We therefore use a scaled root-mean-square norm with absolute and relative tolerances (Section 20.1.1):

$$
\text{errest} = \Big( \frac{1}{d} \sum_{k=1}^d \Big( \frac{y_{2,k} - y_{1,k}}{\text{atol} + \text{rtol} \, |y_k|} \Big)^2 \Big)^{1/2}.
$$

It is compared with $\text{tol} = 1$. An implementation:

```cpp
inline double scaledRmsError(VectorView<double> high, VectorView<double> low,
                             VectorView<double> old)
{
    constexpr double rtol = 1e-6;
    constexpr double atol = 1e-12;

    double sum = 0.0;
    for (size_t i = 0; i < old.size(); ++i)
    {
        const double ratio = (high(i) - low(i)) / (atol + rtol * std::abs(old(i)));
        sum += ratio * ratio;
    }
    return std::sqrt(sum / old.size());
}
```

## An adaptive ODE solver

The adaptive loop in `SolveODE_Adaptive`:

```cpp
double t = 0.0;
while (t < tend)
{
    tau = std::min(tau, tend - t);

    Vector<> temp(y);
    double errest;

    try
    {
        errest = stepper.doStepWithError(tau, temp);
    }
    catch (const std::domain_error&) // Newton did not converge
    {
        tau *= 0.5;
        continue;
    }

    if (errest < tol)
    {
        y = temp;
        t += tau;
        if (callback) callback(t, y);
    }

    tau *= getFactor(errest, tol, stepper.order());
}
```

A step is accepted if `errest < tol`, otherwise it is repeated with a smaller $\tau$. Since the local error behaves like $\tau^{p+1}$, the new step size is $\tau \, (0.9\,\text{tol}/\text{errest})^{1/(p+1)}$ with a safety factor of $0.9$, where `getFactor` limits the factor to $[0.2, 5]$ (Section 20.1.1).

## Using an adaptive stepper

Construct an embedded stepper and pass it to `SolveODE_Adaptive` with the end time, an initial step size and the tolerance. The callback is called after every accepted step:

```cpp
auto rhs = std::make_shared<MyRightHandSide>();
Vector<> y = {1.0, 0.0};
ExplicitRungeKutta stepper(rhs, BogackiShampineA, BogackiShampineB,
                           BogackiShampineBHat, BogackiShampineC, 2);

SolveODE_Adaptive(stepper, tend, 0.1, 1e-8, y,
                  [&](double t, VectorView<double> state) { /* store or print */ });
```

For a demonstration of adaptive step sizes and its run commands, see the section on [Solving ODEs with adaptive time stepping](exercise20.md).