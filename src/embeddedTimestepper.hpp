#ifndef ASC_ODE_EMBEDDEDTIMESTEPPER_HPP
#define ASC_ODE_EMBEDDEDTIMESTEPPER_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <utility>

#include "timestepper.hpp"

namespace ASC_ode
{
    class EmbeddedTimeStepper : public TimeStepper
    {
    public:
        // Error estimate from the two solutions and the old value.
        using ErrorNorm = std::function<double(
            VectorView<double> high, VectorView<double> low, VectorView<double> old)>;

        using TimeStepper::TimeStepper;
        // Advances y by tau and returns the estimated local error.
        virtual double doStepWithError (double tau, VectorView<double> y) = 0;
        // Order p of the lower-order method used for the error estimate.
        virtual int order() const = 0;

        void doStep(double tau, VectorView<double> y) override
        {
            doStepWithError(tau, y);
        }
    };

    // Root-mean-square of the error, each component scaled by atol + rtol*|y_i|.
    inline double scaledRmsError(VectorView<double> high, VectorView<double> low,
                                 VectorView<double> old)
    {
        double sum = 0.0;
        for (size_t i = 0; i < old.size(); ++i)
        {
            constexpr double rtol = 1e-6;
            constexpr double atol = 1e-12;
            const double ratio = (high(i) - low(i)) / (atol + rtol * std::abs(old(i)));
            sum += ratio * ratio;
        }
        return std::sqrt(sum / old.size());
    }

    class EmbeddedPairTimeStepper : public EmbeddedTimeStepper
    {
        std::shared_ptr<TimeStepper> m_stepper1; // lower-order method
        std::shared_ptr<TimeStepper> m_stepper2; // more accurate method
        int m_err_order;
        ErrorNorm m_errorNorm;

    public:
        EmbeddedPairTimeStepper(
            const std::shared_ptr<NonlinearFunction>& rhs,
            std::shared_ptr<TimeStepper> stepper1,
            std::shared_ptr<TimeStepper> stepper2,
            int err_order,
            ErrorNorm errorNorm = {})
            : EmbeddedTimeStepper(rhs),
              m_stepper1(std::move(stepper1)),
              m_stepper2(std::move(stepper2)),
              m_err_order(err_order),
              m_errorNorm(std::move(errorNorm))
        {}

        double doStepWithError(double tau, VectorView<double> y) override
        {
            Vector<> y1(y);
            Vector<> y2(y);

            m_stepper1->doStep(tau, y1);
            m_stepper2->doStep(tau, y2);

            const double errest = m_errorNorm ? m_errorNorm(y2, y1, y) : norm(y2 - y1);
            y = y2;
            return errest;
        }

        int order() const override
        {
            return m_err_order;
        }
    };

    inline double getFactor(const double errest, const double tol, const int p)
    {
        double factor_tau = 0.5;
        if (std::isfinite(errest) && errest > 0)
        {
            factor_tau = std::pow(0.9 * tol / errest, 1.0 / (p + 1));
        }
        else if (errest == 0)
        {
            factor_tau = 5.0;
        }
        return std::clamp(factor_tau, 0.2, 5.0);
    }

    inline void SolveODE_Adaptive (EmbeddedTimeStepper & stepper,
                         const double tend, double tau, const double tol,
                         VectorView<double> y,
                         const std::function<void(double,VectorView<double>)>& callback = nullptr)
    {
        double t = 0.0;
        while (t < tend)
        {
            tau = std::min(tau, tend - t);

            Vector<> temp(y);
            double errest;

            try
            {
                errest = stepper.doStepWithError(tau, temp);
            }
            catch (const std::domain_error&) // Newton did not converge
            {
                tau *= 0.5;
                continue;
            }

            if (errest < tol)
            {
                y = temp;
                t += tau;
                if (callback) callback(t, y);
            }

            tau *= getFactor(errest, tol, stepper.order());
        }
    }
}

#endif // ASC_ODE_EMBEDDEDTIMESTEPPER_HPP