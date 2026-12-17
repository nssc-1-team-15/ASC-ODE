#include <iostream>
#include <fstream>
#include <cmath>
#include <algorithm>

#include "mass_spring.hpp"
#include "Newmark.hpp"

int main()
{
    MassSpringSystem<2> mss;
    mss.setGravity({0, -9.81});

    auto fix = mss.addFix({{0, 0}});
    auto m1 = mss.addMass({1.0, {1, 0}});
    auto m2 = mss.addMass({1.0, {2, 0}});

    mss.addConstraint({1.0, {fix, m1}});
    mss.addConstraint({1.0, {m1, m2}});

    auto rhs = std::make_shared<MSS_ConstrainedFunction<2>>(mss);
    auto mass = std::make_shared<Projector>(6, 0, 4);

    Vector<> x(6), v(6), a(6);

    x = 0.0;
    v = 0.0;
    a = 0.0;

    x(0) = 1.0;
    x(2) = 2.0;

    rhs->evaluate(x, a);
    a(4) = 0.0;
    a(5) = 0.0;

    std::ofstream out("output_distance_constraints.txt");
    out.precision(16);
    
    out << "# t x1 y1 x2 y2 l1 l2\n";
    out << "0 1 0 2 0 1 1\n";

    double max_error = 0.0;

    SolveODE_Alpha(5.0, 1000, 0.8, x, v, a, rhs, mass,
        [&](double t, VectorView<double> state)
        {
            double l1 = std::hypot(state(0), state(1));

            double l2 = std::hypot(state(2) - state(0),
                                   state(3) - state(1));

            max_error = std::max(max_error, std::abs(l1 - 1.0));
            max_error = std::max(max_error, std::abs(l2 - 1.0));

            out << t << " "
                << state(0) << " " << state(1) << " "
                << state(2) << " " << state(3) << " "
                << l1 << " " << l2 << "\n";
        });

    std::cout << "Maximum distance error: "
              << max_error << std::endl;

    return 0;
}