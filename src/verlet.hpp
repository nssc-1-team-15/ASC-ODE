#pragma once

#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector.hpp>

namespace ASC_ode
{
  // Acceleration writes a(x) into its second argument. Observe the initial
  // state and every full step, including the synchronized velocity.
  template<class Acceleration>
  void SolveODE_Verlet(double tend, int steps, nanoblas::VectorView<double> x,
                       nanoblas::VectorView<double> v, Acceleration acceleration,
                       std::function<void(double, nanoblas::VectorView<double>,
                                          nanoblas::VectorView<double>)> observe = {})
  {
    if (steps <= 0 || !std::isfinite(tend) || x.size() != v.size())
      throw std::invalid_argument("Invalid Verlet interval or state dimensions");

    const double h = tend / steps;
    nanoblas::Vector<double> storage(x.size());
    nanoblas::VectorView<double> a = storage;
    acceleration(x, a);
    if (observe) observe(0, x, v);
    for (int i = 1; i <= steps; ++i)
    {
      v += (0.5*h) * a;
      x += h * v;
      acceleration(x, a);
      v += (0.5*h) * a;
      if (observe) observe(i*h, x, v);
    }
  }
}
