# Automatic step-size control using embedded time steppers

Some ODEs have local features, which require locally small step sizes. For other regions one can use larger step sizes, and save computations. The implementation of the simple adaptive algorithm presented here and of the `EmbeddedTimeSteppers` class can be found inside `src/embeddedTimestepper.hpp`.

The idea is to compute two solutions of different orders from the same starting value, so that their difference estimates the local error and the step size can be chosen to keep this estimate close to a given tolerance. The class `EmbeddedTimeStepper` provides this in two functions:

* `doStepWithError(tau, y)` advances `y` with the more accurate method and returns the error estimate,
* `order()` returns the order $p$ of the lower-order method.

There are two ways to get such a pair: `ExplicitRungeKutta` with weights $b$ and $\hat b$ computes both solutions from the same stages. `EmbeddedPairTimeStepper` combines any two `TimeStepper` objects, for example implicit Euler and Radau IIA, and runs both.


## Error estimation

We estimate the errors with a scaled root-mean-square error where applicable. One uses absolute and relative tolerances, and the scaled norm

$$
\text{errest} = \Big( \frac{1}{d} \sum_{k=1}^d \Big( \frac{y_{2,k} - y_{1,k}}{\text{atol} + \text{rtol} \, |y_k|} \Big)^2 \Big)^{1/2},
$$

which is compared with $\text{tol} = 1$. An implementation may look like:
```cpp
inline double scaledRmsError(VectorView<double> high, VectorView<double> low,
                                 VectorView<double> old)
    {
        double sum = 0.0;
        for (size_t i = 0; i < old.size(); ++i)
        {
            constexpr double rtol = 1e-6;
            constexpr double atol = 1e-12;
            const double ratio = (high(i) - low(i)) / (atol + rtol * std::abs(old(i)));
            sum += ratio * ratio;
        }
        return std::sqrt(sum / old.size());
    }
```

## An adaptive ODE solver

Here is a simple implementation of the adaptive loop used in `SolveODE_Adaptive`:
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

For a demonstration of adaptive step sizes and its run commands, see the next section on some examples [Solving ODEs with adaptive time stepping](exercise20.md).
