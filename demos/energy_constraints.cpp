#include <cmath>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <mass_spring.hpp>
#include <Newmark.hpp>

#include <pendulum.hpp>
#include <timestepper.hpp>
#include <verlet.hpp>

using namespace ASC_ode;
using std::numbers::pi;

namespace
{
  constexpr double g = 9.81, angle = 1.0; // unit mass and length

  std::ofstream output(const char *name, const char *columns)
  {
    std::ofstream file(name);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << std::setprecision(17) << columns << '\n';
    return file;
  }

  double energy(double q, double w)
  {
    return 0.5*w*w + 2*g*std::pow(std::sin(q/2), 2);
  }

  void pendulum_energy()
  {
    constexpr double duration = 2000.0; // seconds
    constexpr int energy_steps = 100000;
    constexpr double h = duration / energy_steps;
    auto rhs = std::make_shared<PendulumAD>(1, g);
    ExplicitEuler forward(rhs);
    ImplicitEuler backward(rhs);
    CrankNicolson trapezoid(rhs);
    std::array<TimeStepper*, 3> methods{&forward, &backward, &trapezoid};
    Vector<> states[] = {Vector<>(2), Vector<>(2), Vector<>(2)};
    for (auto &y : states)
    {
      y(0) = angle;
      y(1) = 0;
    }

    auto file = output("energy.csv", "time,explicit,implicit,crank_nicolson,verlet");
    Vector<> q(1), w(1);
    q(0) = angle;
    w(0) = 0;
    SolveODE_Verlet(duration, energy_steps, q, w,
      [](VectorView<double> x, VectorView<double> a) { a(0) = -g*std::sin(x(0)); },
      [&](double t, auto x, auto v) {
        file << t;
        for (size_t j = 0; j < methods.size(); ++j)
        {
          if (t > 0) methods[j]->doStep(h, states[j]);
          file << ',' << energy(states[j](0), states[j](1));
        }
        file << ',' << energy(x(0), v(0)) << '\n';
      });
  }

  void chain_stability()
  {
    constexpr int n = 8, steps = 500;
    constexpr double mass = 1, stiffness = 100;
    MassSpringSystem<1> chain;
    auto left = chain.addFix({{0.0}});
    for (int i = 1; i <= n; ++i)
    {
      // Small displacement in the highest mode, zero initial velocity.
      double displacement = 0.01*std::sin(i*n*pi/(n+1));
      auto right = chain.addMass({mass, {i + displacement}});
      chain.addSpring({1, stiffness, {left, right}});
      left = right;
    }
    auto end = chain.addFix({{n+1.0}});
    chain.addSpring({1, stiffness, {left, end}});
    MSS_Function<1> rhs(chain);
    auto modes = output("modes.csv", "mode,omega_squared");
    double omega = 0;
    for (int j = 1; j <= n; ++j)
    {
      omega = 2*std::sqrt(stiffness/mass)*std::sin(j*pi/(2*(n+1)));
      modes << j << ',' << omega*omega << '\n';
    }

    // Start the highest mode at rest. Its displacement amplitude stays
    // bounded by the initial amplitude throughout the stable interval.
    auto stable = [&](double h) {
      Vector<> x(n), v(n), a(n);
      chain.getState(x, v, a);
      auto amplitude = [n](VectorView<double> positions) {
        double sum = 0;
        for (int i = 0; i < n; ++i)
          sum += std::pow(positions(i) - (i+1), 2);
        return std::sqrt(sum);
      };
      const double initial = amplitude(x);
      bool bounded = true;
      SolveODE_Verlet(steps*h, steps, x, v,
        [&](VectorView<double> q, VectorView<double> acc) { rhs.evaluate(q, acc); },
        [&](double, auto q, auto) {
          bounded = bounded && amplitude(q) <= initial*(1+1e-8);
        });
      return bounded;
    };
    double low = 0, high = 0.11;
    if (stable(high)) throw std::runtime_error("Missing unstable upper bound");
    while (high-low > 1e-9)
    {
      const double mid = (low+high)/2;
      if (stable(mid)) low = mid;
      else high = mid;
    }
    auto file = output("stability.csv", "lower,upper,theory");
    file << low << ',' << high << ',' << 2/omega << '\n';
    std::cout << std::setprecision(12) << "Verlet threshold (s): [" << low
              << ", " << high << "], predicted " << 2/omega << '\n';
  }

  // State (x, z, lambda). The last equation enforces the unit rod length.
  class PendulumDAE : public NonlinearFunction
  {
  public:
    size_t dimX() const override { return 3; }
    size_t dimF() const override { return 3; }

    void evaluate(VectorView<double> q, VectorView<double> f) const override
    {
      f(0) = 2*q(2)*q(0);
      f(1) = 2*q(2)*q(1) - g;
      f(2) = q(0)*q(0) + q(1)*q(1) - 1;
    }

    void evaluateDeriv(VectorView<double> q, MatrixView<double> df) const override
    {
      df = 0.0;
      df(0,0) = df(1,1) = 2*q(2);
      df(0,2) = df(2,0) = 2*q(0);
      df(1,2) = df(2,1) = 2*q(1);
    }
  };

  void constrained_pendulum(double rho, const char *name)
  {
    auto rhs = std::make_shared<PendulumDAE>();
    auto mass = std::make_shared<Projector>(3, 0, 2);
    Vector<> x(3), v(3), a(3);
    x(0) = std::sin(angle);
    x(1) = -std::cos(angle);
    x(2) = g*x(1)/2; // at rest, q dot a = 0
    v = 0.0;
    rhs->evaluate(x, a);
    a(2) = 0.0;

    auto file = output(name, "time,x,z,constraint,lambda");
    auto record = [&](double t, VectorView<double> q) {
      double c = q(0)*q(0) + q(1)*q(1) - 1;
      file << t << ',' << q(0) << ',' << q(1) << ',' << c << ',' << q(2) << '\n';
    };
    record(0, x);
    constexpr int steps = 200;
    SolveODE_Alpha(4.28, steps, rho, x, v, a, rhs, mass, record);
  }
}

int main()
{
  pendulum_energy();
  chain_stability();
  constrained_pendulum(1, "dae_1.csv");
  constrained_pendulum(0.8, "dae_08.csv");
}
