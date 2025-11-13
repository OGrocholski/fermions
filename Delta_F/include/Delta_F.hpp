#ifndef DELTA_F_HPP
#define DELTA_F_HPP

//------------------------------------------------------------------------------
/// \file  Delta_F.hpp
/// \brief Interface of class Delta_F
//
// Author: Oskar Grocholski
//
//------------------------------------------------------------------------------

#include "cheb.hpp"
#include <cmath>
#include <functional>
#include <type_traits>
#include <utility>

namespace fermions
{

static const double INF = std::numeric_limits<double>::infinity();

class Delta_F
{
    public:
        /// \name Constructor
        ///@{
        /**
        * \brief Constructs the instance at fixed (T, P)
        * \param T Temperature of the system (in the units of Fermi temperature)
        * \param P Polarization (must be between -1 and 1)
        * \param N Order of Chebyshev polynomials on the integration grid
        * \param N_fine The same but for the more precise special-purpose grid
        */
        Delta_F(const double T, const double P,
                const int N, const int N_fine = 256);
        ///@}

        /// \name Computation of the fixed-order corrections
        //
        //  The result is given in the units of
        //  [3 E_F / 5] / N where E_F is the Fermi energy
        //  and N is the total number of particles.
        //
        ///@{
        /**
        * \brief F^{(2)}(P, T) / C^2
        */
        double F2_over_C2() { return _compute_F2_over_C2(); };

        /**
        * \brief F^{(3) pp}(P, T) / C^3
        */
        double F3_pp_over_C3() { return _compute_F3_PP_over_C3(); };

        /**
        * \brief F^{(3) ph}(P, T) / C^3
        */
        double F3_ph_over_C3() { return _compute_F3_PH_over_C3(); };

        ///@}

        /// \name Computation of the resummed corrections
        //
        //        The result is given in the units of
        //        [3 E_F / 5] / N where E_F is the Fermi energy
        //        and N is the total number of particles.
        //
        //        Returned is a vector of the values of resummed corrections
        //        for each value of the coupling parameter C.
        //
        ///@{
        /**
        * \brief Resummed particle-particle contribution
        * \param C_vals Values of the coupling parameter C
        *
        */
        vector_d F_res_pp(const vector_d C_vals)
            { return _compute_F_PP_res(C_vals); };

        /**
        * \brief Resummed particle-hole contribution
        * \param C_vals Values of the coupling parameter C
        */
        vector_d F_res_ph(const vector_d C_vals)
            { return _compute_F_PH_res(C_vals); };

        ///@}

    private:
        // Chebyshev grids - for integration and interpolation
        Cheb _grid_default;
        Cheb _grid_precise;

        // Temperature
        const double _t;

        // gamma = 1/T for T!=0 and -1 for T=0
        const double _gamma;
        const double _sqrt_gamma;
        const double _sqrt_gamma_inv;

        // Polarization
        const double _p;

        // Chemical potentials divided by the Fermi energy
        const double _delta_1;
        const double _delta_2;

        // _cut_i = sqrt(_delta_i) for positive delta_i, and 0 otherwise
        const double _cut_1;
        const double _cut_2;

        // Grids used to interpolate the functions I_plus, I_minus
        const vector_d _grid_I_plus;
        const vector_d _grid_I_minus;

        // Interpolate functions I_plus and I_minus defined as
        // \int dp p log|(p-Q)/(p+Q)| n(p, delta_plus/minus)
        double _interpolate_I_plus(const double Q);
        double _interpolate_I_minus(const double Q);

        // Particle number density at momentum p
        double _density_N(const double p, const double delta)
        {
            if (p == INF)
            return 0.;

            // Temperature = 0
            if (_t == 0.)
                return (delta + 1e-15 >= p*p) ? 1. : 0.;

            return 1. / (std::exp(_gamma * (p*p - delta) ) + 1.);
        }

        // Particle number density times p^2
        double _p2_density_N(const double p, const double delta)
        {
            if (p == INF)
                return 0.;

            return p*p * _density_N(p, delta);
        }

        // q log|(q-Q)/(q+Q)| n(q, delta)
        double _nq_log_func(const double p, const double Q, const double delta)
        {
            // Regularize for singular argument of log
            // In the computation this singularity is removed by jacobian
            if (p == Q || p == -Q)
                return 0.0;

            if (p == INF)
                return 0.0;

            return p * std::log(std::abs((p-Q)/(p+Q))) * _density_N(p, delta);
        }

        // 1/b arctan[ Cb / (1 - Ca) ]
        double _resummed(const double C, const double a, const double b,
                         const bool truncation)
        {
            double result {0.0};

            // If using the truncated series
            if (truncation) {
                // sum_{n=0}^N_cut C/(1-Ca) (-1)^k (Cb/(1 - Ca))^{2*k} / (2k+1)
                // = sum_{n=0}^N_cut C/(1 - Ca) q^k / (2k + 1)
                const int N_cut = 5;
                double x = C / (1. - C*a);
                const double q = -std::pow(x * b, 2);

                for (int k=0; k <= N_cut; k++) {
                    result += x / (2.*k + 1.);
                    x = x*q;
                }
            }
            else {
                result = std::atan(C*b / (1. - C*a)) / b;
            }

            return result;
        }

        // Integrate over momenta assuming exponential vanishing of integrand
        // Parameter 'cut' determines where the exponential vanishing starts
        template<typename Func_t>
        auto _integrate_with_n(const Func_t& func, const double cut)
            -> std::invoke_result_t<Func_t, double>;

        // Integrate a function that vanishes like k1^{-2} over dk1,
        // assuming that there might be a singular point at k1 = k2
        template<typename Func_t>
        auto _integrate_k1(const Func_t& func, const double k2)
            -> std::invoke_result_t<Func_t, double>;

        // Integrate in the angular variable - no regularization
        template<typename Func_t>
        auto _integrate_ang(const Func_t& func)
            -> std::invoke_result_t<Func_t, double>;

        // Regularized angular integration: combine the function at
        // t and -t for t in [0, 1], apply a variable transformation
        // that gives a vanishing jacobian at t = 1
        template<typename Func_t>
        auto _integrate_ang_regularized(const Func_t& func)
            -> std::invoke_result_t<Func_t, double>;

        // Particle number density
        double _particle_number(const double delta);

        // Chemical potential divided by E_F for particle number = xN
        // where N is the total particle number (all polarizations)
        double _find_delta(const double x);

        // Compute the integral int_0^inf n(p) p log|(p-Q) / (p+Q)|
        // See Eq. (31) in the paper
        double _compute_I(const double Q, const double delta);

        // Compute the interpolation grid I_plus/minus
        vector_d _compute_I_grid(const double delta);

        // Apply variable transformation when interpolating I(Q)
        double _x_to_Q(const double x)
            { return (x==1.) ? INF : (1. + x) / (1. - x); }

        double _Q_to_x(const double Q)
            { return (Q==INF) ? 1. : (Q - 1.) / (Q + 1.); }

        // Block L in the particle-particle part
        //----------------------------------------------------------------------
        double _block_L(const double t, const double k1, const double k2);
        double _delta_L(const double t, const double k1, const double k2);

        double _block_L2(const double t, const double k1, const double k2);

        vector_d _block_L_resummed(const vector_d& C_values,
                                   const double t,
                                   const double k1, const double k2);

        // Block K in the particle-hole part
        //----------------------------------------------------------------------

        // Returns a 4-element vector of the values of
        // {K_plus, K_minus, K_delta_plus, K_delta_minus}
        vector_d _terms_K(const double t, const double k1, const double k2);

        // Computes the "n-part" and "1-part" of the particle-hole K^2 block
        // i.e. the terms that in the computation get multiplied
        // either by n(k1) or (-1).
        vector_d _block_K2(const double t, const double k1, const double k2);

        vector_d _block_K_resummed(const vector_d& C_values,
                                   const double t,
                                   const double k1, const double k2);

        // 2nd order
        //----------------------------------------------------------------------
        double _compute_F2_int_t(const double k1, const double k2);
        double _compute_F2_int_k1(const double k2);
        double _compute_F2_over_C2();

        // 3rd order, particle-particle part
        //----------------------------------------------------------------------
        double _compute_F3_PP_int_t(const double k1, const double k2);
        double _compute_F3_PP_int_k1(const double k2);
        double _compute_F3_PP_over_C3();

        // 3rd order, particle-hole part
        //----------------------------------------------------------------------
        vector_d _compute_F3_PH_int_t(const double k1, const double k2);
        double _compute_F3_PH_int_k1(const double k2);
        double _compute_F3_PH_over_C3();

        // Resummed particle-particle part
        //----------------------------------------------------------------------
        vector_d _compute_F_PP_res_int_t(const vector_d& C_values,
                                         const double k1, const double k2);
        vector_d _compute_F_PP_res_int_k1(const vector_d& C_values,
                                          const double k2);
        vector_d _compute_F_PP_res(const vector_d& C_values);

        // Resummed particle-hole part
        //----------------------------------------------------------------------
        vector_d _compute_F_PH_res_int_t(const vector_d& C_values,
                                         const double k1, const double k2);
        vector_d _compute_F_PH_res_int_k1(const vector_d& C_values,
                                          const double k2);
        vector_d _compute_F_PH_res(const vector_d& C_values);

        /// Variable transformations and corresponding jacobians

        // x in [-1, 1] to y in [y_down, infinity] with exponential behavior
        // y = 1 - 2 * exp[ sqrt(gamma) * (y_down - y) ]
        transf_res _transform_exp(const double x, const double y_down)
        {
            if (x == 1.)
                return transf_res{INF, 0.};

            const double variable
                { x == 1. ?
                    INF : y_down - _sqrt_gamma_inv * std::log(0.5 - 0.5*x) };

            // Assuming that the integrand vanishes faster
            // than the inverse of the jacobian
            const double jacobian
                { x == 1. ? 0. : _sqrt_gamma_inv / (1. - x) };

            return transf_res{variable, jacobian};
        }

        // x in [-1, 1] to y in [y_down, y_up] with linear scaling
        transf_res _transform_linear(const double x,
                                     const double y_down, const double y_up)
        {
            const double variable { 0.5*(y_down + y_up) + 0.5*(y_up-y_down)*x };
            const double jacobian { 0.5*(y_up-y_down) };

            return transf_res{variable, jacobian};
        }

        // x in [-1, 1] to y in [y_down, y_up] with jacobian prop. to (1-x)^2
        transf_res _transform_reg_right(const double x,
                                        const double y_down, const double y_up)
        {
            const double variable
                { y_up - 0.125 * (y_up - y_down) * std::pow(1. - x, 3) };
            const double jacobian
                { 0.375 * (y_up-y_down) * std::pow(1. - x, 2) };

            return transf_res{variable, jacobian};
        }

        // x in [-1, 1] to y in [y_down, y_up] with jacobian prop. to (1+x)^2
        transf_res _transform_reg_left(const double x,
                                       const double y_down, const double y_up)
        {
            const double variable
                { y_down + 0.125 * (y_up - y_down) * std::pow(1. + x, 3) };
            const double jacobian
                { 0.375 * (y_up - y_down) * std::pow(1. + x, 2) };

            return transf_res{variable, jacobian};
        }

        // x in [-1, 1] to y in [y_down, INF]
        // using x =  1 - 2 sqrt[y_down / y]
        transf_res _transform_inv_sqrt(const double x, const double y_down)
        {
            const double variable
                { x == 1. ? INF : 4. * y_down / std::pow(1. - x, 2) };

            // Assuming that the integrand vanishes faster than (1-x)^3 at x=1
            const double jacobian
                { x == 1. ? 0. : 8. * y_down / std::pow(1. - x, 3) };

            return transf_res{variable, jacobian};
        }

};

} // namespace fermions

#endif // DELTA_F_HPP
