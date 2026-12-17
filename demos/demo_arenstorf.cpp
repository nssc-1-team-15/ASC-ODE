// Arenstorf orbit over one period, CSV output
//   bs32 <tol>   adaptive Bogacki-Shampine, all accepted steps
//   rk4  <N>     N constant RK4 steps, all steps
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

#include <explicitRK.hpp>

using namespace ASC_ode;

namespace
{
    class ArenstorfOrbit : public NonlinearFunction
    {
        static constexpr double mu = 0.012277471;
        static constexpr double mu_bar = 1.0 - mu;

    public:
        size_t dimX() const override { return 4; }
        size_t dimF() const override { return 4; }

        void evaluate(VectorView<double> y, VectorView<double> f) const override
        {
            const double x1 = y(0), x2 = y(1), v1 = y(2), v2 = y(3);
            const double dx1 = x1 + mu, dx2 = x1 - mu_bar;
            const double r1 = std::pow(dx1*dx1 + x2*x2, 1.5);
            const double r2 = std::pow(dx2*dx2 + x2*x2, 1.5);
            f(0) = v1;
            f(1) = v2;
            f(2) = x1 + 2.0*v2 - mu_bar*dx1/r1 - mu*dx2/r2;
            f(3) = x2 - 2.0*v1 - mu_bar*x2/r1 - mu*x2/r2;
        }

        void evaluateDeriv(VectorView<double>, MatrixView<double>) const override
        {
            throw std::logic_error("Jacobian not implemented: explicit methods only");
        }
    };
}

void row(double t, VectorView<double> y)
{
    std::cout << t << ',' << y(0) << ',' << y(1) << '\n';
}

int main(int argc, char** argv)
{
    if (argc != 3) { std::cerr << "usage: bs32 <tol> | rk4 <N>\n"; return 1; }
    const std::string method = argv[1];
    const double tend = 17.0652166;

    auto rhs = std::make_shared<ArenstorfOrbit>();
    Vector<> y {0.994, 0.0, 0.0, -2.0015851063790825};
    std::cout << "time,x1,x2\n" << std::setprecision(17);

    if (method == "bs32")
    {
        ExplicitRungeKutta stepper(rhs, BogackiShampineA, BogackiShampineB,
                                   BogackiShampineBHat, BogackiShampineC, 2);
        row(0.0, y);
        size_t steps = 0;
        SolveODE_Adaptive(stepper, tend, 0.1, std::stod(argv[2]), y,
                          [&](double t, VectorView<double> state) { ++steps; row(t, state); });
        std::cerr << steps << '\n';
    }
    else
    {
        ExplicitRungeKutta stepper(rhs, RK4A, RK4B, RK4C);
        const int n = std::stoi(argv[2]);
        row(0.0, y);
        for (int i = 0; i < n; ++i)
        {
            stepper.doStep(tend / n, y);
            row((i + 1) * tend / n, y);
        }
    }
}