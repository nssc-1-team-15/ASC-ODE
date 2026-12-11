// this file implements the ode for an electrical network
// containing a resistor, a capacitor and a periodical voltage source
// when handed a stepper and a number of steps N (over the command line)
// it integrates the ODE and saves the graphs points in output
// example use:
// ./solve_capacitor_voltage ImplicitEuler 100 1 1

#include <iostream>
#include <fstream>
#include <memory>
#include <cmath>
#include <numbers>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

class CapacitorVoltage : public NonlinearFunction
{
    private:
        double resistance;
        double capacitance;

    public:
        CapacitorVoltage(double R, double C)
            : resistance(R), capacitance(C) {}

        size_t dimX() const override { return 2; }
        size_t dimF() const override { return 2; }

        // we make the ODE autonomous by introducing
        // x_1(t)=U_C(t)    x_1(0)=0
        // x_2(t)=t         x_2(0)=0
        // then we get the right hand side:
        // dx_1/dt= (cos(100*pi*x_2)-x_1) /R*C
        // dx_2/dt= 1

         void evaluate(VectorView<double> x, VectorView<double> f) const override
        {
            f(0) = (std::cos(100.0 * std::numbers::pi * x(1)) - x(0)) / (resistance * capacitance);
            f(1) = 1.0;
        }

        void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
        {
            df = 0.0;
            df(0, 0) = -1.0 / (resistance * capacitance);
            df(0, 1) = -100.0 * std::numbers::pi * std::sin(100.0 * std::numbers::pi * x(1)) / (resistance * capacitance);
        }
    
    

};

// Generic integration routine
void solve(TimeStepper& stepper, int N, std::ofstream& outfile)
{
    const double T = 1.0;
    const double tau = T / N;

    Vector<> y = {0.0, 0.0};

    //std::ofstream outfile("output_test_ode.txt");

    std::cout << 0.0 << "  " << y(0) << " " << y(1) << std::endl;
    outfile << 0.0 << "  " << y(0) << " " << y(1) << std::endl;

    for (int i = 0; i < N; ++i)
    {
        stepper.doStep(tau, y);

        std::cout << (i + 1) * tau << "  " << y(0) << " " << y(1) << std::endl;
        outfile << (i + 1) * tau << "  " << y(0) << " " << y(1) << std::endl;
    }
}


int main(int argc, char* argv[])
{
    if (argc != 5)
    {
        std::cerr << "Usage: " << argv[0]
                  << " <solver> <N> <R> <C>\n";
        return 1;
    }

    const std::string solver_name = argv[1];
    const int N = std::stoi(argv[2]);
    const double R = std::stod(argv[3]);
    const double C = std::stod(argv[4]);

    if (N <= 0)
    {
        std::cerr << "N must be positive.\n";
        return 1;
    }

    //const double R = 1.0;
    //const double C = 1.0;
    //const double C = 1e-6;

    auto rhs = std::make_shared<CapacitorVoltage>(R, C);
    

    std::unique_ptr<TimeStepper> stepper;

    if (solver_name == "ExplicitEuler")
    {
        stepper = std::make_unique<ExplicitEuler>(rhs);
    }
    else if (solver_name == "ImprovedEuler")
    {
        stepper = std::make_unique<ImprovedEuler>(rhs);
    }
    else if (solver_name == "ImplicitEuler")
    {
        stepper = std::make_unique<ImplicitEuler>(rhs);
    }
    else if (solver_name == "CrankNicolson")
    {
        stepper = std::make_unique<CrankNicolson>(rhs);
    }
    else
    {
        std::cerr << "Unknown solver: " << solver_name << "     Try ExplicitEuler, ImprovedEuler, ImplicitEuler or CrankNicolson" << '\n';
        return 1;
    }

    std::string filename = "output_capacitor_voltage_" + solver_name
                     + "_N" + std::to_string(N)
                     + "_R" + std::to_string(R)
                     + "_C" + std::to_string(C) + ".txt";

    std::ofstream outfile(filename);

    solve(*stepper, N, outfile);

    return 0;
}