//------------------------------------------------------------------------------
/// \file  Delta_F.cpp
/// \brief Implementation of class Delta_F
//
// Author: Oskar Grocholski
//
//------------------------------------------------------------------------------

#include <cmath>
#include <exception>
#include <iostream>
#include <functional>
#include <iomanip>
#include "../include/Delta_F.hpp"

namespace fermions
{

static const double PI = 3.14159265358979323846;
static const double PI2 = PI*PI;
static const double _1_PI = 1. / PI;

//------------------------------------------------------------------------------
// Public member functions
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
Delta_F::Delta_F(const double T, const double P, const int N, const int N_fine)
    : _grid_default(N), _grid_precise(N_fine),
      _t{T},
      _gamma{ (T==0.) ? -1. : 1./T },
      _sqrt_gamma{ (_gamma >= 0.) ? std::sqrt(_gamma) : -1. },
      _sqrt_gamma_inv{ 1. / _sqrt_gamma },
      _p{P},
      _delta_1{_find_delta(0.5 + 0.5*P)},
      _delta_2{_find_delta(0.5 - 0.5*P)},
      _cut_1{std::sqrt(std::max(0., _delta_1))},
      _cut_2{std::sqrt(std::max(0., _delta_2))},
      _grid_I_plus{_compute_I_grid(_delta_1)},
      _grid_I_minus{_compute_I_grid(_delta_2)}
{
    if (T < 0.)
        throw std::invalid_argument("Delta_F: T must be >= 0.");
    if (P >= 1. || P <= -1.)
        throw std::invalid_argument("Delta_F: |P| must be smaller than 1. Note that at P= +/-1 the considered corrections vanish.");
}

//------------------------------------------------------------------------------
// Private member functions
//------------------------------------------------------------------------------

// Compute the number of particles for given chemical potential
//------------------------------------------------------------------------------
double Delta_F::_particle_number(const double delta)
{
    const double cut = std::sqrt(std::max(0., delta));
    double aux {0.0};

    // T = 0
    if (_t == 0.)
        return 0.5 * std::pow(cut, 3);

    auto func
      { [this, delta](double p){ return _p2_density_N(p, delta); } };

    // Linear transformation on subgrid [0, sqrt(delta)]
    if (cut > 0.) {
        auto var_transf_1
          { [this, cut](double p)
            { return _transform_linear(p, 0., cut); } };

        // Interval [0, sqrt(delta)]
        aux += _grid_precise.integrate(func, var_transf_1);
    }

    // At T=0 integrate up to Fermi momentum
    if (_t == 0.)
        return 1.5 * aux;

    // Exponential transformation on subgrid [sqrt(delta), infinity].
    auto var_transf_2
      { [this, cut](double p){ return _transform_exp(p, cut); } };

    // Interval [sqrt(delta), infinity]
    aux += _grid_precise.integrate(func, var_transf_2);

    return 1.5 * aux;
}

// Find the chemical potential corresponding to given density
//------------------------------------------------------------------------------
double Delta_F::_find_delta(const double x)
{
    // Allowed error
    const double delta_tolerance = 1e-6;

    if (x <= 0.)
        throw std::invalid_argument("Delta_F::_find_delta particle number density x must be > 0.");

    // Zero-temperature value.
    double delta_0 = std::cbrt(4.*x*x);

    if (_t == 0.)
        return delta_0;

    // Lower and upper estimation for the scaled chemical potential
    double delta_upper = delta_0 - PI2/12. * _t*_t / delta_0;
    double delta_lower = delta_0 - PI2/6. * _t*_t / delta_0;

    double delta_mid;

    double n_upper = _particle_number(delta_upper);
    double n_lower = _particle_number(delta_lower);

    // Fall-back: make sure that n_upper > x > n_lower
    while (n_upper < x) {
        delta_upper += 1.;
        n_upper = _particle_number(delta_upper);
    }
    while (n_lower > x) {
        delta_lower -= 1.;
        n_lower = _particle_number(delta_lower);
    }

    // Find the value of delta(x) using binary search
    while (std::abs(delta_upper - delta_lower) > delta_tolerance)
    {
        delta_mid = 0.5 * (delta_upper + delta_lower);

        if (_particle_number(delta_mid) > x)
            delta_upper = delta_mid;
        else
            delta_lower = delta_mid;
    }

    return delta_mid;
}

// Integrate over momenta assuming the exponential vanishing
//------------------------------------------------------------------------------
template<typename Func_t>
auto Delta_F::_integrate_with_n(const Func_t& func, const double cut)
    -> std::invoke_result_t<Func_t, double>
{
    using T = std::invoke_result_t<Func_t, double>;

    // The case of non-positive chemical potential (cut = 0)
    if (cut == 0.) {
        auto var_transf
            { [this](double p)
                { return _transform_exp(p, 0.); } };

        return _grid_default.integrate(func, var_transf);
    }

    // Integrate on [0, cut] with linear variable tranformation
    auto var_transf_1
        { [this, cut](double p)
            { return _transform_linear(p, 0., cut); } };

    T result = _grid_default.integrate(func, var_transf_1);

    // At T=0 only need to integrate up to Fermi momentum
    if (_t == 0.)
        return result;

    // Integrate on [cut, inf]
    auto var_transf_2
        { [this, cut](double p)
            { return _transform_exp(p, cut); } };

    result += _grid_default.integrate(func, var_transf_2);

    return result;
}

// Integrate over k1 assuming that the integrand vanishes at least like k1^{-2}
//------------------------------------------------------------------------------
template<typename Func_t>
auto Delta_F::_integrate_k1(const Func_t& func, const double k2)
    -> std::invoke_result_t<Func_t, double>
{
    // Return zero at k2 = infinity or 0 (measure factor)
    if (k2 == INF || k2 == 0.)
        return 0. * func(1.);

    using T = std::invoke_result_t<Func_t, double>;

    T result;

    // The case of non-positive chemical potential mu_1
    if (_delta_1 <= 0.) {
        // Integrate on [0, k2] regularizing the upper integration limit
        auto var_transf_1
            { [this, k2](double k1)
                { return _transform_reg_right(k1, 0., k2); } };

        result = _grid_default.integrate(func, var_transf_1);

        // Integrate on [k2, 2*k2] regularizing the lower integration limit
        auto var_transf_2
            { [this, k2](double k1)
                { return _transform_reg_left(k1, k2, 2.*k2); } };

        result += _grid_default.integrate(func, var_transf_2);

        // Integrate on [2*k2, INF] using inverse-square variable transform
        auto var_transf_3
            { [this, k2](double k1)
                { return _transform_inv_sqrt(k1, 2.*k2); } };

        result += _grid_default.integrate(func, var_transf_3);

        return result;
    }

    if (_cut_1 > k2)
    {
        // Integrate on [0, k2] regularizing the upper integration limit
        auto var_transf_1
            { [this, k2](double k1)
                { return _transform_reg_right(k1, 0., k2); } };

        result = _grid_default.integrate(func, var_transf_1);

        // Integrate on [k2, cut_1]
        // regularizing the lower integration limit
        auto var_transf_2
            { [this, k2](double k1)
                { return _transform_reg_left(k1, k2, _cut_1); } };

        result += _grid_default.integrate(func, var_transf_2);

        // Integrate on [cut_1, INF]
        // using the inverse square variable transform
        auto var_transf_3
            { [this](double k1)
                { return _transform_inv_sqrt(k1, _cut_1); } };

        result += _grid_default.integrate(func, var_transf_3);
    }

    else
    {
        // Integrate on [0, cut_1]
        // regularizing the upper integration limit
        auto var_transf_1
            { [this](double k1)
                { return _transform_reg_right(k1, 0., _cut_1); } };

        result = _grid_default.integrate(func, var_transf_1);

        // Integrate on [cut_1, k2]
        // regularizing the upper integration limit
        auto var_transf_2
            { [this, k2](double k1)
                { return _transform_reg_right(k1, _cut_1, k2); } };

        result += _grid_default.integrate(func, var_transf_2);

        // Integrate on [k2, 2*k2] regularizing the lower integration limit
        auto var_transf_3
            { [this, k2](double k1)
                { return _transform_reg_left(k1, k2, 2.*k2); } };

        result += _grid_default.integrate(func, var_transf_3);

        // Integrate on [2*k2, INF] using inverse-square variable transform
        auto var_transf_4
            { [this, k2](double k1)
                { return _transform_inv_sqrt(k1, 2.*k2); } };

        result += _grid_default.integrate(func, var_transf_4);
    }

    return result;
}

// Integrate in the angular variable - no regularization
//------------------------------------------------------------------------------
template<typename Func_t>
auto Delta_F::_integrate_ang(const Func_t& func)
    -> std::invoke_result_t<Func_t, double>
{
    auto var_transf
        { [this](double t)
            { return _transform_linear(t, -1., 1.); } };

    return _grid_default.integrate(func, var_transf);
}

// Integrate in the angular variable - combine opposite directions
// and apply the variable transformation to regularize at t
//------------------------------------------------------------------------------
template<typename Func_t>
auto Delta_F::_integrate_ang_regularized(const Func_t& func)
    -> std::invoke_result_t<Func_t, double>
{
    auto var_transf
        { [this](double t)
            { return _transform_reg_right(t, 0., 1.); } };

    auto func_symmetrized = [func](double t) { return func(t) + func(-t); };

    return _grid_default.integrate(func_symmetrized, var_transf);
}

// Compute I(Q)
//------------------------------------------------------------------------------
 double Delta_F::_compute_I(const double Q, const double delta)
{
    if (Q == 0. || Q == INF)
        return 0.0;

    const double cut = std::sqrt(std::max(0., delta));

    double result;

    auto func
        {[this, delta, Q](double p) { return _nq_log_func(p, Q, delta); } };

    // The case of non-positive chemical potential
    if (cut == 0.) {
        // Integrate on [0, Q]
        auto var_transf_1
            { [this, Q](double p)
                { return _transform_reg_right(p, 0., Q); } };

        result = _grid_precise.integrate(func, var_transf_1);

        // Integrate on [Q, 2*Q]
        auto var_transf_2
            { [this, Q](double p)
                { return _transform_reg_left(p, Q, 2.*Q); } };

        result += _grid_precise.integrate(func, var_transf_2);

        // Integrate on [2*Q, infinity]
        auto var_transf_3
            { [this, Q](double p)
                { return _transform_exp(p, 2.*Q);} };

        result += _grid_precise.integrate(func, var_transf_3);
    }

    if (Q <= cut)
    {
        // Integrate on [0, Q]
        auto var_transf_1
            { [this, Q](double p)
                { return _transform_reg_right(p, 0., Q); } };

        result = _grid_precise.integrate(func, var_transf_1);

        // Integrate on [Q, sqrt(delta)]
        if (Q != sqrt(delta))
        {
            auto var_transf_2
                { [this, Q, cut](double p)
                    { return _transform_reg_left(p, Q, cut); } };

            result += _grid_precise.integrate(func, var_transf_2);
        }

        if (_t != 0.)
        {
            // Integrate on [sqrt(delta), infinity]
            auto var_transf_3
                { [this, Q, cut](double p)
                    { return _transform_exp(p, cut); } };

            result += _grid_precise.integrate(func, var_transf_3);
        }
    }
    else
    {
        // Integrate on [0, sqrt(delta)]
        auto var_transf_1
            { [this, cut](double p)
                { return _transform_reg_right(p, 0., cut); } };

        result = _grid_precise.integrate(func, var_transf_1);

        if (_t != 0.)
        {
            // Integrate on [sqrt(delta), Q]
            auto var_transf_2
                { [this, Q, cut](double p)
                    { return _transform_reg_right(p, cut, Q); } };

            result += _grid_precise.integrate(func, var_transf_2);

            // Integrate on [Q, 2*Q]
            auto var_transf_3
                { [this, Q](double p)
                    { return _transform_reg_left(p, Q, 2.*Q); } };

            result += _grid_precise.integrate(func, var_transf_3);

            // Integrate on [2*Q, infinity]
            auto var_transf_4
                { [this, Q](double p)
                    { return _transform_exp(p, 2.*Q);} };

            result += _grid_precise.integrate(func, var_transf_4);
        }
    }

    return result;
}

// Compute grid of I(Q)
//------------------------------------------------------------------------------
vector_d Delta_F::_compute_I_grid(const double delta)
{
    vector_d I_grid;
    I_grid.reserve(_grid_precise.grid_size());

    for (auto&& x : _grid_precise.grid_values())
    {
       I_grid.push_back(_compute_I(_x_to_Q(x), delta));
    }

    return I_grid;
}

// Interpolate I_plus/minus(Q)
//------------------------------------------------------------------------------
double Delta_F::_interpolate_I_plus(const double Q)
{
    const double x { _Q_to_x(std::abs(Q)) };

    const double sign = (Q > 0.) ? 1. : -1.;

    return sign * _grid_precise.interpolate(_grid_I_plus, x);
}

double Delta_F::_interpolate_I_minus(const double Q)
{
    const double x { _Q_to_x(std::abs(Q)) };

    const double sign = (Q > 0.) ? 1. : -1.;

    return sign * _grid_precise.interpolate(_grid_I_minus, x);
}

// Particle-particle block L
//------------------------------------------------------------------------------
double Delta_F::_block_L(const double t, const double k1, const double k2)
{
    if (k1 == INF || k2 == INF)
        return 0.;

    double k1_plus_k2 = std::sqrt(std::abs(k1*k1 + k2*k2 + 2.*k1*k2*t));
    double k1_minus_k2 = std::sqrt(std::abs(k1*k1 + k2*k2 - 2.*k1*k2*t));

    double Delta_plus = 0.5 * (k1_plus_k2 + k1_minus_k2);
    double Delta_minus = 0.5 * (k1_plus_k2 - k1_minus_k2);

    // Regularization at small |k1 + k2|
    if (k1_plus_k2 < 1e-4) {
        Delta_plus += 5e-5;
        Delta_minus += 5e-5;
        k1_plus_k2 += 1e-4;
    }

    double aux = _interpolate_I_plus(Delta_plus)
                    + _interpolate_I_plus(Delta_minus);

    aux += _interpolate_I_minus(Delta_plus)
                    + _interpolate_I_minus(Delta_minus);

    return  -_1_PI * aux / k1_plus_k2;
}

//------------------------------------------------------------------------------
double Delta_F::_delta_L(const double t, const double k1, const double k2)
{
    if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
        return 0.;

    double k1_plus_k2 = std::sqrt(std::abs(k1*k1 + k2*k2 + 2.*k1*k2*t));
    double k1_minus_k2 = std::sqrt(std::abs(k1*k1 + k2*k2 - 2.*k1*k2*t));

    double Delta_plus = 0.5 * (k1_plus_k2 + k1_minus_k2);
    double Delta_minus = 0.5 * (k1_plus_k2 - k1_minus_k2);

    // Regularization at small |k1 + k2|
    if (k1_plus_k2 < 1e-4) {
        Delta_plus += 5e-5;
        Delta_minus += 5e-5;
        k1_plus_k2 += 1e-4;
    }

    const double q2_plus
        = std::max(0., 0.5 * (k1*k1 + k2*k2 + k1_plus_k2 * k1_minus_k2) );
    const double q2_minus
        = std::max(0., 0.5 * (k1*k1 + k2*k2 - k1_plus_k2 * k1_minus_k2) );

    // Construct the final result
    double aux = -0.5 * (q2_plus - q2_minus);

    // T = 0
    if (_t == 0.) {
        aux += 0.5*(std::min(_delta_1, q2_plus) - std::min(_delta_1, q2_minus));

        aux += 0.5*(std::min(_delta_2, q2_plus) - std::min(_delta_2, q2_minus));
    }
    // T > 0
    else {
        aux += (0.5 * _t)
                * std::log((1. + std::exp(_gamma*(_delta_1 - q2_minus)))
                            / (1. + std::exp(_gamma*(_delta_1 - q2_plus))) );

        aux += (0.5 * _t)
                * std::log((1. + std::exp(_gamma*(_delta_2 - q2_minus)))
                            / (1. + std::exp(_gamma*(_delta_2 - q2_plus))) );
    }

    return - aux / k1_plus_k2;
}

// L^2 - L_delta^2/3
//------------------------------------------------------------------------------
double Delta_F::_block_L2(const double t, const double k1, const double k2)
{
    if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
        return 0.;

    const double L = _block_L(t, k1, k2);
    const double L_delta = _delta_L(t, k1, k2);

    return L*L - L_delta*L_delta / 3.;
}

// Resummed particle-particle block
//------------------------------------------------------------------------------
vector_d Delta_F::_block_L_resummed(const vector_d& C_values,
                                    const double t,
                                    const double k1, const double k2)
{
    if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
        return vector_d(C_values.size(), 0.0);

    const double L = _block_L(t, k1, k2);
    const double L_delta = _delta_L(t, k1, k2);

    vector_d L_resummed;

    for (auto&& C : C_values) {
        // Regularization at |1 - CL| -> 0
        if (std::abs(1. - C*L) < 1e-4) {
            L_resummed.push_back(0.);
        }
        else if (L_delta == 0.) {
            L_resummed.push_back( C / (1. - C*L) );
        }
        else
            L_resummed.push_back( std::atan(C*L_delta / (1. - C*L)) / L_delta);
    }

    return L_resummed;
}

// Particle-hole basic building blocks
//------------------------------------------------------------------------------
vector_d Delta_F::_terms_K(const double t, const double k1, const double k2)
{
    if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
        return vector_d{0., 0., 0., 0.};

    double sum_1 = k1*k1 + k1*k2*t;
    double sum_2 = k2*k2 + k1*k2*t;

    // Regularization at |k1 + k2| -> 0
    double inv_k1_plus_k2 = 1. / std::sqrt( std::max(1e-8, sum_1 + sum_2) );

    const double Delta_1 = sum_1 * inv_k1_plus_k2;
    const double Delta_2 = sum_2 * inv_k1_plus_k2;

    const double K_plus
        = -_1_PI * inv_k1_plus_k2 * _interpolate_I_plus(Delta_1);

    const double K_minus
        = -_1_PI * inv_k1_plus_k2 * _interpolate_I_minus(Delta_2);

    double K_d_plus, K_d_minus;

    // T = 0
    if (_t == 0.) {
        K_d_plus
            = -0.5 * std::max(0., _delta_1 - Delta_1*Delta_1) * inv_k1_plus_k2;
        K_d_minus
            = 0.5 * std::max(0., _delta_2 - Delta_2*Delta_2) * inv_k1_plus_k2;
    }
    // T > 0
    else {
        K_d_plus
            = -(0.5 * _t) * inv_k1_plus_k2 *
                std::log(1. + std::exp(_gamma * (_delta_1 -  Delta_1*Delta_1)));

        K_d_minus
            = (0.5 * _t) * inv_k1_plus_k2 *
                std::log(1. + std::exp(_gamma * (_delta_2 -  Delta_2*Delta_2)));
    }

    return vector_d{K_plus, K_minus, K_d_plus, K_d_minus};
}

// n-part and 1-part of the 3rd order particle-hole K^2-block
//------------------------------------------------------------------------------
vector_d Delta_F::_block_K2(const double t, const double k1, const double k2)
{
    if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
        return vector_d{0., 0.};

    const vector_d K_terms = _terms_K(t, k1, k2);
    const double K_plus = K_terms[0];
    const double K_minus = K_terms[1];
    const double K_d_plus = K_terms[2];
    const double K_d_minus = K_terms[3];

    const double K2_n_part = std::pow(K_plus + K_minus, 2)
                                - std::pow(K_d_plus + K_d_minus, 2) / 3.;

    const double K2_1_part = K_plus * (K_plus + 2.*K_minus)
                                - (K_d_plus * (K_d_plus + 2.*K_d_minus)) / 3.;

    return vector_d{K2_n_part, K2_1_part};
}

// Resummed particle-hole block
//------------------------------------------------------------------------------
vector_d Delta_F::_block_K_resummed(const vector_d& C_values,
                                    const double t,
                                    const double k1, const double k2)
{
    if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
        return vector_d(2*C_values.size(), 0.0);

    const vector_d K_terms = _terms_K(t, k1, k2);

    const double K_plus = K_terms[0];
    const double K_minus = K_terms[1];
    const double K = K_plus + K_minus;

    const double K_d_plus = K_terms[2];
    const double K_d_minus = K_terms[3];
    const double K_delta = K_d_plus + K_d_minus;

    vector_d K_resummed;

    // Truncate the resummed series at large k1 or small L_delta
    const bool truncation(k1 > 20. || std::abs(K_delta) < 1e-4);

    // For the j-th value of the coupling C, the 2j-th element of the result
    // is the corresponding 'n-part', and the 2j+1-st element is the '1-part'
    for (auto&& C : C_values) {
        // Regularize at small 1 - CK
        if (std::abs(1. - C*K < 1e-4)) {
            K_resummed.push_back(0.0);
            K_resummed.push_back(0.0);
            continue;
        }
        // Subtract the C^1 and C^2 - terms
        const double K_res_n_part
            = _resummed(C, K, K_delta, truncation) - C - C*C*K;

        // Term multiplied by 1 in [n(k1) - 1]
        double K_res_1_part;

        // Due to the delicate cancellations at large k1,
        // for small K_delta we use the explicit expansion
        // with K_minus^2, K_delta^2 terms removed
        if (std::abs(K_delta) < 1e-4) {
            K_res_1_part = C*std::pow(C*K, 3) / (1. - C*K)
                            + std::pow(C, 3) * K_plus * (K_plus + 2.*K_minus)
                            - C*std::pow(C * K_delta, 2)
                                * (std::pow(1/(1.-C*K), 3) - 1.) / 3.
                            + C*std::pow(C * K_delta, 4)
                                * (std::pow(1/(1.-C*K), 5)) / 5.;
        }
        else {
            K_res_1_part = K_res_n_part - std::pow(C, 3)
                                * (K_minus*K_minus - K_d_minus*K_d_minus / 3.);
        }

        // n-part
        K_resummed.push_back(K_res_n_part);
        // 1-part
        K_resummed.push_back(K_res_1_part);
    }

    return K_resummed;
}

// Computation of F2
//------------------------------------------------------------------------------
double Delta_F::_compute_F2_int_t(const double k1, const double k2)
{
    auto func = [this, k1, k2](double t) { return _block_L(t, k1, k2); };

    return _integrate_ang(func);
}

//------------------------------------------------------------------------------
double Delta_F::_compute_F2_int_k1(const double k2)
{
    auto func = [this, k2](double k1)
        { return _p2_density_N(k1, _delta_1) * _compute_F2_int_t(k1, k2); };

    return _integrate_with_n(func, _cut_1);
}

//------------------------------------------------------------------------------
double Delta_F::_compute_F2_over_C2()
{
    auto func = [this](double k2)
        { return _p2_density_N(k2, _delta_2) * _compute_F2_int_k1(k2); };

    return 5.*_1_PI * _integrate_with_n(func, _cut_2);
}

// Computation of the 3rd order particle-particle part
//------------------------------------------------------------------------------
double Delta_F::_compute_F3_PP_int_t(const double k1, const double k2)
{
    auto func = [this, k1, k2](double t) { return _block_L2(t, k1, k2); };

    return _integrate_ang(func);
}

//------------------------------------------------------------------------------
double Delta_F::_compute_F3_PP_int_k1(const double k2)
{
    auto func = [this, k2](double k1)
        { return _p2_density_N(k1, _delta_1) * _compute_F3_PP_int_t(k1, k2); };

    return _integrate_with_n(func, _cut_1);
}

//------------------------------------------------------------------------------
double Delta_F::_compute_F3_PP_over_C3()
{
    auto func = [this](double k2)
        { return _p2_density_N(k2, _delta_2) * _compute_F3_PP_int_k1(k2); };

    return 5.*_1_PI * _integrate_with_n(func, _cut_2);
}

// Computation of the resummed particle-particle part
//------------------------------------------------------------------------------
vector_d Delta_F::_compute_F_PP_res_int_t(const vector_d& C_values,
                                          const double k1, const double k2)
{
    auto func = [this, C_values, k1, k2](double t)
        { return _block_L_resummed(C_values, t, k1, k2); };

    return _integrate_ang(func);
}

//------------------------------------------------------------------------------
vector_d Delta_F::_compute_F_PP_res_int_k1(const vector_d& C_values,
                                           const double k2)
{
    auto func = [this, C_values, k2](double k1)
        { return _p2_density_N(k1, _delta_1)
                    * _compute_F_PP_res_int_t(C_values, k1, k2); };

    return _integrate_with_n(func, _cut_1);
}

//------------------------------------------------------------------------------
vector_d Delta_F::_compute_F_PP_res(const vector_d& C_values)
{
    auto func = [this, C_values](double k2)
        { return _p2_density_N(k2, _delta_2)
                    * _compute_F_PP_res_int_k1(C_values, k2); };

    return 5.*_1_PI * _integrate_with_n(func, _cut_2);
}

// Computation of the 3rd order particle-hole part
//------------------------------------------------------------------------------
vector_d Delta_F::_compute_F3_PH_int_t(const double k1, const double k2)
{
    auto func = [this, k1, k2](double t) { return _block_K2(t, k1, k2); };

    return _integrate_ang_regularized(func);
}

//------------------------------------------------------------------------------
double Delta_F::_compute_F3_PH_int_k1(const double k2)
{
    auto func = [this, k2](double k1)
        {
            if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
                return 0.;

            // n-part and 1-part are computed independently
            const vector_d aux = _compute_F3_PH_int_t(k1, k2);

            // 0-th element multiplied by k1^2 n(k1), 1-st by (-1) k1^2
            return _p2_density_N(k1, _delta_1) * aux[0] - k1*k1*aux[1];
        };

    return _integrate_k1(func, k2);
}

//------------------------------------------------------------------------------
double Delta_F::_compute_F3_PH_over_C3()
{
    auto func = [this](double k2)
        { return _p2_density_N(k2, _delta_2) * _compute_F3_PH_int_k1(k2); };

    return 5.*_1_PI * _integrate_with_n(func, _cut_2);
}

// Computation of the resummed particle-hole part
//------------------------------------------------------------------------------
vector_d Delta_F::_compute_F_PH_res_int_t(const vector_d& C_values,
                                          const double k1, const double k2)
{
    auto func = [this, C_values, k1, k2](double t)
        { return _block_K_resummed(C_values, t, k1, k2); };

    return _integrate_ang_regularized(func);
}

//------------------------------------------------------------------------------
vector_d Delta_F::_compute_F_PH_res_int_k1(const vector_d& C_values,
                                           const double k2)
{
    auto func = [this, C_values, k2](double k1)
        {
            if (k1 == 0. || k1 == INF || k2 == 0. || k2 == INF)
                return vector_d(C_values.size(), 0.0);

            vector_d result;
            const vector_d F_res = _compute_F_PH_res_int_t(C_values, k1, k2);

            for (unsigned int n=0; n < C_values.size(); n++) {
                // Even indices: 'n-part', odd: '1-part'
                result.push_back(_p2_density_N(k1, _delta_1) * F_res[2*n]
                                    - k1*k1 * F_res[2*n+1]);
            }
            return result;
        };

    return _integrate_k1(func, k2);
}

//------------------------------------------------------------------------------
vector_d Delta_F::_compute_F_PH_res(const vector_d& C_values)
{
    auto func = [this, C_values](double k2)
        { return _p2_density_N(k2, _delta_2)
                    * _compute_F_PH_res_int_k1(C_values, k2); };

    return 5.*_1_PI * _integrate_with_n(func, _cut_2);
}

} // namespace fermions

