#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <stdexcept>

using namespace ASC_ode;

#include <vector.hpp>
using namespace nanoblas;


template <int D>
class Mass
{
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel = 0.0;
  Vec<D> acc = 0.0;
};


template <int D>
class Fix
{
public:
  Vec<D> pos;
};


// refers to a fix or a mass, by its type and index
class Connector
{
public:
  enum CONTYPE { FIX=1, MASS=2 };
  CONTYPE type;
  size_t nr;
};

inline std::ostream & operator<< (std::ostream & ost, const Connector & con)
{
  ost << "type = " << int(con.type) << ", nr = " << con.nr;
  return ost;
}

class Spring
{
public:
  double length;  
  double stiffness;
  std::array<Connector,2> connectors;
};

class DistanceConstraint
{
public:
    double length;
    std::array<Connector, 2> connectors;
};

template <int D>
class MassSpringSystem
{
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  Vec<D> m_gravity=0.0;
public:
  void setGravity (Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  Connector addFix (Fix<D> p)
  {
    m_fixes.push_back(p);
    return { Connector::FIX, m_fixes.size()-1 };
  }

  Connector addMass (Mass<D> m)
  {
    m_masses.push_back (m);
    return { Connector::MASS, m_masses.size()-1 };
  }
  
  size_t addSpring (Spring s) 
  {
    m_springs.push_back (s); 
    return m_springs.size()-1;
  }

  size_t addConstraint(DistanceConstraint c)
  {
    m_constraints.push_back(c);
    return m_constraints.size() - 1;
  }

  auto & fixes() { return m_fixes; } 
  auto & masses() { return m_masses; } 
  auto & springs() { return m_springs; }
  auto & constraints() { return m_constraints; }

  void getState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        valmat.row(i) = m_masses[i].pos;
        dvalmat.row(i) = m_masses[i].vel;
        ddvalmat.row(i) = m_masses[i].acc;
      }
  }

  void setState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        m_masses[i].pos = valmat.row(i);
        m_masses[i].vel = dvalmat.row(i);
        m_masses[i].acc = ddvalmat.row(i);
      }
  }
};

template <int D>
std::ostream & operator<< (std::ostream & ost, MassSpringSystem<D> & mss)
{
  ost << "fixes:" << std::endl;
  for (auto f : mss.fixes())
    ost << f.pos << std::endl;

  ost << "masses: " << std::endl;
  for (auto m : mss.masses())
    ost << "m = " << m.mass << ", pos = " << m.pos << std::endl;

  ost << "springs: " << std::endl;
  for (auto sp : mss.springs())
    ost << "length = " << sp.length << ", stiffness = " << sp.stiffness
        << ", C1 = " << sp.connectors[0] << ", C2 = " << sp.connectors[1] << std::endl;
  return ost;
}


// right-hand side for the Newmark solvers: the accelerations M^{-1} F(x) of all masses
template <int D>
class MSS_Function : public NonlinearFunction
{
  MassSpringSystem<D> & mss;
public:
  MSS_Function (MassSpringSystem<D> & _mss)
    : mss(_mss) { }

  virtual size_t dimX() const override { return D*mss.masses().size(); }
  virtual size_t dimF() const override{ return D*mss.masses().size(); }

  virtual void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f = 0.0;

    auto xmat = x.asMatrix(mss.masses().size(), D);
    auto fmat = f.asMatrix(mss.masses().size(), D);

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) = mss.masses()[i].mass*mss.getGravity();

    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> p1, p2;
        if (c1.type == Connector::FIX)
          p1 = mss.fixes()[c1.nr].pos;
        else
          p1 = xmat.row(c1.nr);
        if (c2.type == Connector::FIX)
          p2 = mss.fixes()[c2.nr].pos;
        else
          p2 = xmat.row(c2.nr);

        double force = spring.stiffness * (norm(p1-p2)-spring.length);
        Vec<D> dir12 = 1.0/norm(p1-p2) * (p2-p1);
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += force*dir12;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= force*dir12;
      }

    for (size_t i = 0; i < mss.masses().size(); i++)
      fmat.row(i) *= 1.0/mss.masses()[i].mass;
  }

  
virtual void evaluateDeriv(VectorView<double> x,
                           MatrixView<double> df) const override
{
    df = 0.0;

    auto xmat = x.asMatrix(mss.masses().size(), D);

    for (auto spring : mss.springs())
    {
        auto [c1, c2] = spring.connectors;

        Vec<D> p1, p2;

        if (c1.type == Connector::FIX)
            p1 = mss.fixes()[c1.nr].pos;
        else
            p1 = xmat.row(c1.nr);

        if (c2.type == Connector::FIX)
            p2 = mss.fixes()[c2.nr].pos;
        else
            p2 = xmat.row(c2.nr);

        Vec<D> d = p2 - p1;

        double r = norm(d);
        double k = spring.stiffness;
        double l = spring.length;

        if (r == 0.0)
            throw std::runtime_error("Undefined spring direction");

        for (int i = 0; i < D; i++)
        {
            for (int j = 0; j < D; j++)
            {
                double K = k * ((1.0 - l/r) * (i == j)
                          + l/(r*r*r) * d(i) * d(j));

                if (c1.type == Connector::MASS)
                {
                    double m1 = mss.masses()[c1.nr].mass;

                    df(c1.nr*D+i, c1.nr*D+j) -= K/m1;

                    if (c2.type == Connector::MASS)
                        df(c1.nr*D+i, c2.nr*D+j) += K/m1;
                }

                if (c2.type == Connector::MASS)
                {
                    double m2 = mss.masses()[c2.nr].mass;

                    df(c2.nr*D+i, c2.nr*D+j) -= K/m2;

                    if (c1.type == Connector::MASS)
                        df(c2.nr*D+i, c1.nr*D+j) += K/m2;
                }
            }
        }
    }
}
};

template <int D>
class MSS_ConstrainedFunction : public NonlinearFunction
{
    MassSpringSystem<D>& mss;
    MSS_Function<D> m_rhs;

public:
    MSS_ConstrainedFunction(MassSpringSystem<D>& _mss)
        : mss(_mss), m_rhs(_mss) {}

    size_t dimX() const override
    {
        return D * mss.masses().size()
                 + mss.constraints().size();
    }

    size_t dimF() const override
    {
        return dimX();
    }

    void evaluate(VectorView<double> x,
              VectorView<double> f) const override
    {
      size_t n = D * mss.masses().size();

      m_rhs.evaluate(x.range(0, n), f.range(0, n));

      auto xmat = x.range(0, n).asMatrix(mss.masses().size(), D);

      for (size_t k = 0; k < mss.constraints().size(); k++)
      {
          auto constraint = mss.constraints()[k];
          auto [c1, c2] = constraint.connectors;

          Vec<D> p1, p2;

          if (c1.type == Connector::FIX)
              p1 = mss.fixes()[c1.nr].pos;
          else
              p1 = xmat.row(c1.nr);

          if (c2.type == Connector::FIX)
              p2 = mss.fixes()[c2.nr].pos;
          else
              p2 = xmat.row(c2.nr);

          Vec<D> d = p2 - p1;

          double lambda = x(n + k);
          double r = norm(d);
          double l = constraint.length;

          f(n + k) = 0.5 * (r*r - l*l);

          for (int i = 0; i < D; i++)
          {
              if (c1.type == Connector::MASS)
                  f(c1.nr*D + i) -=
                      lambda * d(i) / mss.masses()[c1.nr].mass;

              if (c2.type == Connector::MASS)
                  f(c2.nr*D + i) +=
                      lambda * d(i) / mss.masses()[c2.nr].mass;
          }
      }
  }

  void evaluateDeriv(VectorView<double> x,
                   MatrixView<double> df) const override
  {
    df = 0.0;

    size_t n = D * mss.masses().size();

    Matrix<> J(n, n);
    m_rhs.evaluateDeriv(x.range(0, n), J);

    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            df(i, j) = J(i, j);

    auto xmat = x.range(0, n).asMatrix(mss.masses().size(), D);

    for (size_t k = 0; k < mss.constraints().size(); k++)
    {
        auto [c1, c2] = mss.constraints()[k].connectors;

        Vec<D> p1, p2;

        if (c1.type == Connector::FIX)
            p1 = mss.fixes()[c1.nr].pos;
        else
            p1 = xmat.row(c1.nr);

        if (c2.type == Connector::FIX)
            p2 = mss.fixes()[c2.nr].pos;
        else
            p2 = xmat.row(c2.nr);

        Vec<D> d = p2 - p1;

        double lambda = x(n + k);

        for (int i = 0; i < D; i++)
        {
            if (c1.type == Connector::MASS)
            {
                size_t a = c1.nr * D + i;
                double m1 = mss.masses()[c1.nr].mass;

                df(a, a) += lambda / m1;
                df(a, n+k) -= d(i) / m1;
                df(n+k, a) -= d(i);

                if (c2.type == Connector::MASS)
                    df(a, c2.nr*D+i) -= lambda / m1;
            }

            if (c2.type == Connector::MASS)
            {
                size_t b = c2.nr * D + i;
                double m2 = mss.masses()[c2.nr].mass;

                df(b, b) += lambda / m2;
                df(b, n+k) += d(i) / m2;
                df(n+k, b) += d(i);

                if (c1.type == Connector::MASS)
                    df(b, c1.nr*D+i) -= lambda / m2;
            }
        }
    }
}
};

#endif
