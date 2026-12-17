# Automatic Differentiation
In this exercise, the existing class AutoDiff was extended by adding additional mathematical operators and functions. With these extensions the Legendre polynomials up to order 5 and their derivatives are evaluated.

The tasks follow [Section 18.5 of Introduction to Scientific Computing](https://jschoeberl.github.io/IntroSC/ODEs/implementation_ad.html)

- `src/autodiff.hpp` for the AutoDiff class.
- `src/legendre.hpp` for the Legendre polynomial recurrence.
- `demos/demo_legendre.cpp` for the evaluation of the polynomials
  and their derivatives.
- `demos/plotlegendre.py` for the visualization.

To evaluate and visualize the Legendre polynomials and their
derivatives, run the following commands:

```bash
cd build
./demo_legendre
python3 ../demos/plotlegendre.py
```

## Adding operators to AutoDiff class
The functions we should add are $\cos(x)$, $\exp(x)$ and $\log(x)$ and can be found in the header file for the AutoDiff class. For these the function value and its derivate are evaluated. Also the subtraction and division operators were added.

## Legendre polynomials
The Legendre polynomials are recursively defined as 
$$
\begin{aligned}
P_0(x) &= 1 \\
P_1(x) &= x \\
P_n(x) &= \frac{2n - 1}{n} x P_{n - 1}(x) - \frac{n - 1}{n} P_{n - 2}(x),\quad n\geq2
\end{aligned}
$$
In this excercise, the Legendre polynomials and their derivatives up to order 5 in the interval $-1\leq x\leq1$ should be evaluated and plotted. They are evaluated over 1001 equally spaced points in the interval.

```{figure} ../pictures/ex_18_5/legendre_polynomials.png
:width: 70%
:align: center

Legendre polynomials up to order 5.
```

```{figure} ../pictures/ex_18_5/legendre_derivatives.png
:width: 70%
:align: center

Derivatives of Legendre polynomials computed using AutoDiff.
```

The results show the expected mathematical properties of the
Legendre polynomials. Polynomials of even order are symmetric,
while polynomials of odd order are antisymmetric.
