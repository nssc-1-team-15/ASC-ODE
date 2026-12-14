#include <iomanip>
#include <iostream>
#include <memory>
#include <string>

#include <explicitRK.hpp>

using namespace ASC_ode;

namespace
{
    class ConstantGrowth : public NonlinearFunction
    {
    public:
        size_t dimX() const override { return 1; }
        size_t dimF() const override { return 1; }
        void evaluate(VectorView<double> y, VectorView<double> f) const override { f(0) = y(0); }
        void evaluateDeriv(VectorView<double>, MatrixView<double> df) const override { df(0,0) = 1.0; }
    };
}

int main(int argc, char** argv)
{
    if (argc != 3) { std::cerr << "usage: bs32 <tol> | high <N> | low <N>\n"; return 1; }
    const std::string method = argv[1];

    auto rhs = std::make_shared<ConstantGrowth>();
    Vector<> y {1.0};

    if (method == "bs32")
    {
        ExplicitRungeKutta stepper(rhs, BogackiShampineA, BogackiShampineB,
                                   BogackiShampineBHat, BogackiShampineC, 2);
        size_t steps = 0;
        SolveODE_Adaptive(stepper, 1.0, 0.1, std::stod(argv[2]), y,
                          [&](double, VectorView<double>) { ++steps; });
        std::cerr << steps << '\n';
    }
    else
    {
        ExplicitRungeKutta stepper(rhs, BogackiShampineA,
                                   method == "high" ? BogackiShampineB : BogackiShampineBHat,
                                   BogackiShampineC);
        const int n = std::stoi(argv[2]);
        for (int i = 0; i < n; ++i)
            stepper.doStep(1.0 / n, y);
    }

    std::cout << std::setprecision(17) << y(0) << '\n';
}