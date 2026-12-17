#include <iostream>
#include <fstream>
#include <cmath>
#include <numbers>
#include <algorithm>

#include "mass_spring.hpp"
#include "Newmark.hpp"

int main()
{
    double R = 0.5;
    double H = 1.0;
    double omega = 8.0;
    double g = 9.81;

    MassSpringSystem<3> mss;
    mss.setGravity({0, 0, -g});

    auto fix = mss.addFix({{0, 0, 0}});

    std::array<Connector, 3> masses;

    Vector<> x(15), v(15), a(15);

    x = 0.0;
    v = 0.0;
    a = 0.0;

    for (int i = 0; i < 3; i++)
    {
        double phi = 2.0 * std::numbers::pi * i / 3.0;

        double px = R * std::cos(phi);
        double py = R * std::sin(phi);

        masses[i] = mss.addMass({1.0, {px, py, H}});

        x(3*i)   = px;
        x(3*i+1) = py;
        x(3*i+2) = H;

        v(3*i)   = -omega * py;
        v(3*i+1) =  omega * px;
    }

    double l_tip = std::sqrt(R*R + H*H);
    double l_edge = std::sqrt(3.0) * R;

    for (int i = 0; i < 3; i++)
        mss.addConstraint({l_tip, {fix, masses[i]}});

    for (int i = 0; i < 3; i++)
        mss.addConstraint({l_edge, {masses[i], masses[(i+1)%3]}});

    for (int i = 0; i < 3; i++)
    {
        x(9+i) = g/H;
        x(12+i) = (-omega*omega - g/H)/3.0;
    }

    auto rhs = std::make_shared<MSS_ConstrainedFunction<3>>(mss);
    auto mass = std::make_shared<Projector>(15, 0, 9);

    rhs->evaluate(x, a);

    for (int i = 9; i < 15; i++)
        a(i) = 0.0;

    std::ofstream out("output_spinning_top.txt");
    out.precision(16);

    SolveODE_Alpha(5.0, 2000, 0.8, x, v, a, rhs, mass,
        [&](double t, VectorView<double> state)
        {
            out << t;

            for (int i = 0; i < 9; i++)
                out << " " << state(i);

            out << "\n";
        });

    std::cout << "Spinning top simulation completed."
              << std::endl;

    return 0;
}