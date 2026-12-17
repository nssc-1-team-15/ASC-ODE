#include <iomanip>
#include <iostream>
#include <memory>
#include <string>

#include <explicitRK.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;

namespace
{
    class Oregonator : public NonlinearFunction
    {
        static constexpr double k1 = 1.34, k2 = 1.6e9, k3 = 8.0e3, k4 = 4.0e7, k5 = 1.0;

    public:
        size_t dimX() const override { return 5; }
        size_t dimF() const override { return 5; }

        void evaluate(VectorView<double> c, VectorView<double> f) const override
        {
            f(0) = -k1*c(0)*c(1) - k3*c(0)*c(2) + k4*c(2)*c(2);
            f(1) = -k1*c(0)*c(1) - k2*c(1)*c(2) + k5*c(4);
            f(2) =  k1*c(0)*c(1) - k2*c(1)*c(2) + k3*c(0)*c(2) - 2.0*k4*c(2)*c(2);
            f(3) =  k1*c(0)*c(1) + 2.0*k2*c(1)*c(2) + k4*c(2)*c(2);
            f(4) =  k3*c(0)*c(2) - k5*c(4);
        }

        void evaluateDeriv(VectorView<double> c, MatrixView<double> df) const override
        {
            df = 0.0;
            df(0,0) = -k1*c(1) - k3*c(2); df(0,1) = -k1*c(0); df(0,2) = -k3*c(0) + 2.0*k4*c(2);
            df(1,0) = -k1*c(1); df(1,1) = -k1*c(0) - k2*c(2); df(1,2) = -k2*c(1); df(1,4) = k5;
            df(2,0) = k1*c(1) + k3*c(2); df(2,1) = k1*c(0) - k2*c(2); df(2,2) = -k2*c(1) + k3*c(0) - 4.0*k4*c(2);
            df(3,0) = k1*c(1); df(3,1) = k1*c(0) + 2.0*k2*c(2); df(3,2) = 2.0*k2*c(1) + 2.0*k4*c(2);
            df(4,0) = k3*c(2); df(4,2) = k3*c(0); df(4,4) = -k5;
        }
    };
}

void row(double t, VectorView<double> y)
{
    std::cout << t;
    for (size_t i = 0; i < y.size(); ++i) std::cout << ',' << y(i);
    std::cout << '\n';
}

int main(int argc, char** argv)
{
    if (argc != 2) { std::cerr << "usage: bs32 | ie-radau2\n"; return 1; }
    const std::string method = argv[1];
    const double tend = 300.0, outputInterval = 0.05;

    auto rhs = std::make_shared<Oregonator>();

    std::shared_ptr<EmbeddedTimeStepper> stepper;
    if (method == "bs32")
        stepper = std::make_shared<ExplicitRungeKutta>(
            rhs, BogackiShampineA, BogackiShampineB, BogackiShampineBHat,
            BogackiShampineC, 2, scaledRmsError);
    else
    {
        Vector<> c(2), b(2);
        GaussRadau(c, b);
        auto [a, unusedWeights] = computeABfromC(c);
        auto low = std::make_shared<ImplicitEuler>(rhs);
        auto high = std::make_shared<ImplicitRungeKutta>(rhs, a, b, c);
        stepper = std::make_shared<EmbeddedPairTimeStepper>(rhs, low, high, 1, scaledRmsError);
    }

    Vector<> y {0.05, 1e-4, 1e-10, 0.1, 1e-4};
    std::cout << "time,c1,c2,c3,c4,c5\n" << std::setprecision(17);
    row(0.0, y);

    // count all steps, but write at most one row per outputInterval
    double nextOutput = outputInterval;
    size_t steps = 0;
    SolveODE_Adaptive(*stepper, tend, 1e-5, 1.0, y,
        [&](double t, VectorView<double> state)
        {
            ++steps;
            if (t >= nextOutput || t >= tend)
            {
                row(t, state);
                nextOutput = t + outputInterval;
            }
        });
    std::cerr << steps << '\n';
}