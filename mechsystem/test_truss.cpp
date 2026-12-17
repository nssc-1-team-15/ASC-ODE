#include <iostream>
#include <fstream>
#include <cmath>

#include "mass_spring.hpp"
#include "Newmark.hpp"

int main()
{
    constexpr int N = 3;

    double L = 1.0;
    double H = 0.5;
    double stiffness = 1000.0;

    MassSpringSystem<2> mss;
    mss.setGravity({0, 0});

    std::array<Connector, N+1> bottom, top;

    bottom[0] = mss.addFix({{0, 0}});
    top[0] = mss.addFix({{0, H}});

    for (int i = 1; i <= N; i++)
    {
        bottom[i] = mss.addMass({1.0, {i*L, 0}});
        top[i] = mss.addMass({1.0, {i*L, H}});

        mss.addSpring({L, stiffness, {bottom[i-1], bottom[i]}});
        mss.addSpring({L, stiffness, {top[i-1], top[i]}});

        mss.addSpring({H, stiffness, {bottom[i], top[i]}});

        double diagonal = std::hypot(L, H);

        mss.addSpring({diagonal, stiffness, {bottom[i-1], top[i]}});
        mss.addSpring({diagonal, stiffness, {top[i-1], bottom[i]}});
    }

    auto rhs = std::make_shared<MSS_Function<2>>(mss);
    auto mass = std::make_shared<IdentityFunction>(4*N);

    Vector<> x(4*N), v(4*N), a(4*N);

    mss.getState(x, v, a);

    v(4*N-1) = -0.5;

    rhs->evaluate(x, a);

    std::ofstream out("output_truss.txt");
    out.precision(16);

    SolveODE_Alpha(5.0, 1000, 1.0, x, v, a, rhs, mass,
        [&](double t, VectorView<double> state)
        {
            out << t;

            for (int i = 0; i < 4*N; i++)
                out << " " << state(i);

            out << "\n";
        });

    std::cout << "Truss simulation completed." << std::endl;

    return 0;
}