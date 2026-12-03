#include <iomanip>
#include <iostream>

#include <implicitRK.hpp>

using namespace ASC_ode;

static void printTableau(const char *name, const Vector<> &c)
{
  auto [a, b] = computeABfromC(c);
  std::cout << name << " Butcher tableau (A | b; c)\n" << std::setprecision(16);
  for (size_t i = 0; i < c.size(); ++i)
  {
    for (size_t j = 0; j < c.size(); ++j) std::cout << std::setw(22) << a(i,j) << ' ';
    std::cout << "| " << std::setw(22) << b(i) << " | " << c(i) << '\n';
  }
  std::cout << '\n';
}

int main()
{
  Vector<> gauss_c(2), gauss_w(2);
  GaussLegendre(gauss_c, gauss_w);
  printTableau("Two-stage Gauss-Legendre", gauss_c);

  Vector<> radau_c(2), radau_w(2);
  GaussRadau(radau_c, radau_w);
  printTableau("Two-point Radau IIA", radau_c);
}
