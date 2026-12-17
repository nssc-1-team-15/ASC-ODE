#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>

#include "mass_spring.hpp"
#include "Newmark.hpp"

int main()
{
    int N = 5;

    MassSpringSystem<2> mss;
    mss.setGravity({0, -9.81});

    auto previous = mss.addFix({{0, 0}});

    for (int i = 0; i < N; i++)
    {
        auto current = mss.addMass({1.0, {double(i+1), 0}});

        mss.addConstraint({1.0, {previous, current}});

        previous = current;
    }

    auto rhs = std::make_shared<MSS_ConstrainedFunction<2>>(mss);
    auto mass = std::make_shared<Projector>(3*N, 0, 2*N);

    Vector<> x(3*N), v(3*N), a(3*N);

    x = 0.0;
    v = 0.0;
    a = 0.0;

    for (int i = 0; i < N; i++)
        x(2*i) = i+1;

    rhs->evaluate(x, a);

    for (int i = 0; i < N; i++)
        a(2*N+i) = 0.0;

    std::ofstream out("output_chain.txt");
    out.precision(16);

    double max_error = 0.0;

    SolveODE_Alpha(5.0, 1000, 0.8, x, v, a, rhs, mass,
        [&](double t, VectorView<double> state)
        {
            out << t;

            double px = 0.0;
            double py = 0.0;

            for (int i = 0; i < N; i++)
            {
                double cx = state(2*i);
                double cy = state(2*i+1);

                double l = std::hypot(cx-px, cy-py);

                max_error = std::max(max_error, std::abs(l-1.0));

                out << " " << cx << " " << cy;

                px = cx;
                py = cy;
            }

            out << "\n";
        });

    std::cout << "Maximum distance error: "
              << max_error << std::endl;

    return 0;
}