#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <implicitRK.hpp>
#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <explicitRK.hpp>

using namespace ASC_ode;

namespace {

class HarmonicOscillator final : public NonlinearFunction {
public:
    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> x, VectorView<double> f) const override {
        f(0) = x(1);
        f(1) = -x(0);
    }

    void evaluateDeriv(VectorView<double>, MatrixView<double> df) const override {
        df = 0.0;
        df(0, 1) = 1.0;
        df(1, 0) = -1.0;
    }
};

class CapacitorVoltage final : public NonlinearFunction {
    double m_rate;
    double m_frequency;

public:
    CapacitorVoltage(double resistance, double capacitance)
        : m_rate(1.0 / (resistance * capacitance)),
          m_frequency(100.0 * std::numbers::pi) {}

    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> x, VectorView<double> f) const override {
        f(0) = m_rate * (std::cos(m_frequency * x(1)) - x(0));
        f(1) = 1.0;
    }

    void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override {
        df = 0.0;
        df(0, 0) = -m_rate;
        df(0, 1) = -m_rate * m_frequency * std::sin(m_frequency * x(1));
    }
};

struct Method {
    std::string name;
    Matrix<> a;
    Vector<> b;
    Vector<> c;
    bool implicit;
};

std::pair<double, double> exactState(const std::string& problem, double time) {
    if (problem == "oscillator")
        return {std::cos(time), -std::sin(time)};

    constexpr double rate = 1.0;
    constexpr double frequency = 100.0 * std::numbers::pi;
    const double voltage = rate / (rate * rate + frequency * frequency)
        * (rate * std::cos(frequency * time) + frequency * std::sin(frequency * time)
           - rate * std::exp(-rate * time));
    return {voltage, time};
}

std::vector<Method> makeMethods() {
    auto [gauss3a, gauss3b] = computeABfromC(Gauss3c);

    Vector<> radau2c(2), radau2b(2);
    GaussRadau(radau2c, radau2b);
    auto [radau2a, unusedRadau2Weights] = computeABfromC(radau2c);
    (void)unusedRadau2Weights;

    Vector<> radau3c(3), radau3b(3);
    GaussRadau(radau3c, radau3b);
    auto [radau3a, unusedRadau3Weights] = computeABfromC(radau3c);
    (void)unusedRadau3Weights;

    // Explicit midpoint (RK2) and classical four-stage RK4 tableaus.
    Matrix<> midpointA {{0.0, 0.0}, {0.5, 0.0}};
    Vector<> midpointB {0.0, 1.0};
    Vector<> midpointC {0.0, 0.5};

    Matrix<> rk4A {{0.0, 0.0, 0.0, 0.0},
                   {0.5, 0.0, 0.0, 0.0},
                   {0.0, 0.5, 0.0, 0.0},
                   {0.0, 0.0, 1.0, 0.0}};
    Vector<> rk4B {1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0};
    Vector<> rk4C {0.0, 0.5, 0.5, 1.0};

    return {
        {"GaussLegendre2", Gauss2a, Gauss2b, Gauss2c, true},
        {"GaussLegendre3", std::move(gauss3a), std::move(gauss3b), Gauss3c, true},
        {"GaussRadau2", std::move(radau2a), std::move(radau2b), std::move(radau2c), true},
        {"GaussRadau3", std::move(radau3a), std::move(radau3b), std::move(radau3c), true},
        {"ExplicitMidpointRK2", std::move(midpointA), std::move(midpointB), std::move(midpointC), false},
        {"ClassicalRK4", std::move(rk4A), std::move(rk4B), std::move(rk4C), false},
    };
}

void solve(const std::string& problem, const Method& method,
           std::shared_ptr<NonlinearFunction> rhs, Vector<> state,
           double endTime, int steps, const std::filesystem::path& outputDir) {
    std::unique_ptr<TimeStepper> stepper;
    if (method.implicit)
        stepper = std::make_unique<ImplicitRungeKutta>(std::move(rhs), method.a, method.b, method.c);
    else
        stepper = std::make_unique<ExplicitRungeKutta>(std::move(rhs), method.a, method.b, method.c);
    const double tau = endTime / steps;
    const auto path = outputDir / (problem + "_" + method.name + ".csv");
    std::ofstream output(path);
    if (!output) throw std::runtime_error("Cannot open output file: " + path.string());

    output.precision(17);
    output << "time,value1,value2,exact1,exact2,error_norm\n";
    auto write = [&](double time) {
        const auto [exact1, exact2] = exactState(problem, time);
        const double error = std::hypot(state(0) - exact1, state(1) - exact2);
        output << time << ',' << state(0) << ',' << state(1) << ','
               << exact1 << ',' << exact2 << ',' << error << '\n';
    };
    write(0.0);
    for (int i = 0; i < steps; ++i) {
        stepper->doStep(tau, state);
        write((i + 1) * tau);
    }
    std::cout << "Wrote " << path.string() << '\n';
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        const std::filesystem::path outputDir = argc > 1 ? argv[1] : "rk_results";
        const int oscillatorSteps = argc > 2 ? std::stoi(argv[2]) : 100;
        const int capacitorSteps = argc > 3 ? std::stoi(argv[3]) : 150;
        if (argc > 4 || oscillatorSteps <= 0 || capacitorSteps < 0) {
            std::cerr << "Usage: " << argv[0]
                      << " [output_directory] [oscillator_steps] [capacitor_steps]\n";
            return 1;
        }
        std::filesystem::create_directories(outputDir);

        constexpr double resistance = 1.0;
        constexpr double capacitance = 1.0;
        const double endTime = 1.0;
        const auto methods = makeMethods();
        for (const auto& method : methods) {
            if (capacitorSteps > 0)
                solve("capacitor", method,
                      std::make_shared<CapacitorVoltage>(resistance, capacitance),
                      Vector<>({0.0, 0.0}), endTime, capacitorSteps, outputDir);
            solve("oscillator", method,
                  std::make_shared<HarmonicOscillator>(),
                  Vector<>({1.0, 0.0}), 4.0 * std::numbers::pi, oscillatorSteps, outputDir);
        }
    } catch (const std::exception& error) {
        std::cerr << "Runge-Kutta demo failed: " << error.what() << '\n';
        return 1;
    }
}
