#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <optional>
#include <stdexcept>

#include "embeddedTimestepper.hpp"

namespace ASC_ode
{
  using namespace nanoblas;

  // Explicit Runge-Kutta method for a strictly lower-triangular tableau.
  // Each stage k_i approximates f at y_n + tau * sum_{j<i} a_ij k_j.
  // If b_hat is supplied, the same stages produce an embedded error estimate.
  class ExplicitRungeKutta : public EmbeddedTimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b;
    std::optional<Vector<>> m_b_hat;
    int m_err_order = 0;
    ErrorNorm m_errorNorm;
    size_t m_stages, m_n;
    Vector<> m_k, m_ystage;

  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                       const Matrix<> &a, const Vector<> &b, const Vector<> &c)
      : EmbeddedTimeStepper(rhs), m_a(a), m_b(b),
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

    // Embedded pair: b advances the solution, b_hat estimates the error,
    // errorOrder is the order of the lower-order method.
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                       const Matrix<> &a, const Vector<> &b,
                       const Vector<> &b_hat, const Vector<> &c,
                       int errorOrder, ErrorNorm errorNorm = {})
      : ExplicitRungeKutta(rhs, a, b, c)
    {
      if (b_hat.size() != m_stages)
        throw std::invalid_argument("b_hat does not match the Runge-Kutta tableau");

      m_b_hat.emplace(b_hat);
      m_err_order = errorOrder;
      m_errorNorm = errorNorm;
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

    // doStep with b, then the lower-order solution from the same stages
    double doStepWithError(double tau, VectorView<double> y) override
    {
      Vector<> y_old(y), y_low(y);
      doStep(tau, y);
      for (size_t i = 0; i < m_stages; ++i)
        y_low += (tau * m_b_hat.value()(i)) * m_k.range(i*m_n, (i+1)*m_n); // throws without b_hat

      return m_errorNorm ? m_errorNorm(y, y_low, y_old) : norm(y - y_low);
    }

    int order() const override { return m_err_order; }
  };

  // Bogacki-Shampine 3(2)
  inline const Matrix<> BogackiShampineA {
    {0.0, 0.0, 0.0, 0.0},
    {0.5, 0.0, 0.0, 0.0},
    {0.0, 0.75, 0.0, 0.0},
    {2.0/9.0, 1.0/3.0, 4.0/9.0, 0.0}
  };
  inline const Vector<> BogackiShampineB {2.0/9.0, 1.0/3.0, 4.0/9.0, 0.0};
  inline const Vector<> BogackiShampineBHat {7.0/24.0, 1.0/4.0, 1.0/3.0, 1.0/8.0};
  inline const Vector<> BogackiShampineC {0.0, 0.5, 0.75, 1.0};

  // classical Runge-Kutta, order 4
  inline const Matrix<> RK4A {
    {0.0, 0.0, 0.0, 0.0},
    {0.5, 0.0, 0.0, 0.0},
    {0.0, 0.5, 0.0, 0.0},
    {0.0, 0.0, 1.0, 0.0}
  };
  inline const Vector<> RK4B {1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0};
  inline const Vector<> RK4C {0.0, 0.5, 0.5, 1.0};
}

#endif