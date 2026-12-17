#include <iostream>
#include <cmath>
#include <vector>

#include <autodiff.hpp>
#include <implicitRK.hpp>
#include <legendre.hpp>

using namespace ASC_ode;

void GaussLegendreAD(VectorView<> x)
{
    int n = x.size();
    const double accuracy = 1.0e-14;

    for (int i = 0; i < n; i++)
    {
        double z = std::cos(M_PI * (i + 0.75) / (n + 0.5));

        while (true)
        {
            AutoDiff<1> adz = Variable<0>(z);
            std::vector<AutoDiff<1>> P;

            LegendrePolynomials(n, adz, P);

            double z_new = z - P[n].value() / P[n].deriv()[0];
            double difference = z_new - z;
            z = z_new;

            if (std::abs(difference) <= accuracy)
            {
                break;
            }
        }


        x(n - 1 - i) = (z + 1.0) / 2.0;
    }
}

int main()
{
    int n = 5;

    Vector<> x_ad(n);
    Vector<> x_ref(n);
    Vector<> w(n);

    GaussLegendreAD(x_ad);
    GaussLegendre(x_ref, w);

    std::cout << "AutoDiff\tReference\tError\n";

    for (int i = 0; i < n; i++)
    {
        std::cout << x_ad(i) << "\t"
                  << x_ref(i) << "\t"
                  << std::abs(x_ad(i) - x_ref(i)) << "\n";
    }

    return 0;
}