// usage: test_ode [method [tau [tend]]]
// defaults: crank-nicolson, tau = tend/100, tend = 4 pi
// methods: explicit-euler, implicit-euler, improved-euler, crank-nicolson
// writes CSV to stdout and space separated columns to output_test_ode.txt
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
// #include <implicitRK.hpp>   // needed for the Gauss and Radau methods below

using namespace ASC_ode;

// m x'' = -k x, written as a first order system for y = (x, x')
class MassSpring : public NonlinearFunction
{
  double mass, stiffness;
public:
  MassSpring(double m, double k) : mass(m), stiffness(k) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -stiffness/mass*x(0);
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -stiffness/mass;
  }
};

std::unique_ptr<TimeStepper> makeStepper (const std::string & name,
                                          std::shared_ptr<NonlinearFunction> rhs)
{
  if (name == "explicit-euler") return std::make_unique<ExplicitEuler>(rhs);
  if (name == "implicit-euler") return std::make_unique<ImplicitEuler>(rhs);
  if (name == "improved-euler") return std::make_unique<ImprovedEuler>(rhs);
  if (name == "crank-nicolson") return std::make_unique<CrankNicolson>(rhs);

  // 2-stage Gauss-Legendre, tabulated Butcher tableau
  // if (name == "gauss2")
  //   return std::make_unique<ImplicitRungeKutta>(rhs, Gauss2a, Gauss2b, Gauss2c);

  // 3-stage Gauss-Legendre, points tabulated, compute a and b
  // if (name == "gauss3")
  // {
  //   auto [Gauss3a,Gauss3b] = computeABfromC (Gauss3c);
  //   return std::make_unique<ImplicitRungeKutta>(rhs, Gauss3a, Gauss3b, Gauss3c);
  // }

  /*
  // Gauss-Legendre of arbitrary order
  if (name == "gauss")
  {
    int stages = 5;
    Vector<> c(stages), b1(stages);
    GaussLegendre(c, b1);
    auto [a, b] = computeABfromC(c);
    return std::make_unique<ImplicitRungeKutta>(rhs, a, b, c);
  }
  */

  /*
  // Radau IIA of arbitrary order
  if (name == "radau")
  {
    int stages = 5;
    Vector<> c(stages), b1(stages);
    GaussRadau(c, b1);
    auto [a, b] = computeABfromC(c);
    return std::make_unique<ImplicitRungeKutta>(rhs, a, b, c);
  }
  */

  return nullptr;
}

// integrates from 0 to tend, the last step is shortened to end exactly at tend
void solve (TimeStepper & stepper, VectorView<double> y, double tau, double tend)
{
  std::ofstream outfile ("output_test_ode.txt");
  auto print = [&](double t)
  {
    std::cout << t << ',' << y(0) << ',' << y(1) << '\n';
    outfile << t << "  " << y(0) << " " << y(1) << '\n';
  };

  std::cout << std::setprecision(17) << "time,position,velocity\n";
  print(0);

  long steps = std::ceil(tend/tau - 1e-9);
  double t = 0;
  for (long i = 1; i <= steps; i++)
  {
    double tnew = (i == steps) ? tend : i*tau;
    stepper.doStep(tnew - t, y);
    print(t = tnew);
  }
}

int main (int argc, char * argv[])
{
  // default values, each can be overwritten on the command line
  std::string method = (argc > 1) ? argv[1] : "explicit-euler";
  double tend = (argc > 3) ? std::stod(argv[3]) : 4*std::numbers::pi;
  double tau = (argc > 2) ? std::stod(argv[2]) : tend/100;

  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  auto stepper = makeStepper(method, rhs);
  if (!stepper || argc > 4)
  {
    std::cerr << "usage: test_ode [explicit-euler|implicit-euler|improved-euler|crank-nicolson]"
                 " [tau] [tend]\n";
    return 1;
  }

  Vector<> y = { 1, 0 };
  solve(*stepper, y, tau, tend);
}