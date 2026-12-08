#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <stdexcept>

#include "timestepper.hpp"

namespace ASC_ode
{
  using namespace nanoblas;

  // Explicit Runge-Kutta method for a strictly lower-triangular tableau.
  // Each stage k_i approximates f at y_n + tau * sum_{j<i} a_ij k_j.
  class ExplicitRungeKutta : public TimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b;
    size_t m_stages, m_n;
    Vector<> m_k, m_ystage;

  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                       const Matrix<> &a, const Vector<> &b, const Vector<> &c)
      : TimeStepper(rhs), m_a(a), m_b(b),
        m_stages(b.size()), m_n(rhs->dimX()), m_k(m_stages*m_n), m_ystage(m_n)
    {
      if (m_stages == 0 || rhs->dimF() != m_n || a.rows() != m_stages || a.cols() != m_stages ||
          c.size() != m_stages)
        throw std::invalid_argument("inconsistent dimensions in explicit Runge-Kutta tableau");

      for (size_t i = 0; i < m_stages; ++i)
        for (size_t j = i; j < m_stages; ++j)
          if (m_a(i,j) != 0.0)
            throw std::invalid_argument("explicit Runge-Kutta tableau must be strictly lower triangular");
    }

    void doStep(double tau, VectorView<double> y) override
    {
      if (y.size() != m_n)
        throw std::invalid_argument("state dimension does not match explicit Runge-Kutta system");

      for (size_t i = 0; i < m_stages; ++i)
        {
          m_ystage = y;
          for (size_t j = 0; j < i; ++j)
            m_ystage += (tau * m_a(i,j)) * m_k.range(j*m_n, (j+1)*m_n);
          m_rhs->evaluate(m_ystage, m_k.range(i*m_n, (i+1)*m_n));
        }

      for (size_t i = 0; i < m_stages; ++i)
        y += (tau * m_b(i)) * m_k.range(i*m_n, (i+1)*m_n);
    }
  };
}

#endif
