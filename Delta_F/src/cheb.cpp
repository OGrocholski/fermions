//------------------------------------------------------------------------------
/// \file  cheb.cpp
/// \brief Implementation of class Cheb
//
// Author: Oskar Grocholski
//
//------------------------------------------------------------------------------

#include <cmath>
#include <exception>
#include <iostream>
#include <iomanip>
#include "../include/cheb.hpp"

namespace fermions
{

static const double PI = 3.14159265358979323846;
static const double PI2 = PI*PI;

//------------------------------------------------------------------------------
// Public member functions
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
Cheb::Cheb(const int N)
   : _n{N}, _grid{_make_cheb_grid(N)},
     _weights_cs{_make_cs_weights(N)}
{
   ;
}

//------------------------------------------------------------------------------
double Cheb::integrate(const vector_d& f_grid) const
{
    if (f_grid.size() != _grid.size())
        throw std::invalid_argument("Cheb::integrate: incorrect grid size.");

    double result {0.0};

    const double* p_f = f_grid.data();
    const double* p_weight = _weights_cs.data();
    const double* weight_end = _weights_cs.data() + _weights_cs.size();

    for (; p_weight != weight_end; ++p_f, ++p_weight) {
        result += (*p_f) * (*p_weight);
    }

    return result;
}

//------------------------------------------------------------------------------
vector_d Cheb::integrate(const matrix_d& f_grid) const
{
    vector_d result;

    const vector_d* p_matrix = f_grid.data();
    const vector_d* p_matrix_end = p_matrix + f_grid.size();

    for (; p_matrix != p_matrix_end; ++p_matrix) {
        if ((*p_matrix).size() != _grid.size())
            throw std::invalid_argument("Cheb::integrate: incorrect grid size.");

        double value {0.0};

        const double* p_f = (*p_matrix).data();
        const double* p_weights = _weights_cs.data();
        const double* weights_end = p_weights + _weights_cs.size();

        for (; p_weights != weights_end; ++p_f, ++p_weights) {
        value += (*p_f) * (*p_weights);
        }

        result.push_back(value);
    }

    return result;
}

//------------------------------------------------------------------------------
double Cheb::interpolate(const vector_d& f_grid, const double x)
{
    if (x>1. || x<-1.)
        throw std::invalid_argument("Cheb::interpolate: x must be between -1 and 1.");

    if (f_grid.size() != _grid.size())
        throw std::invalid_argument("Cheb::interpolate: incorrect grid size.");

    double weight_total {0.0};
    double aux {0.0};

    const double* p_f = f_grid.data();
    const double* p_grid = _grid.data();

    const double* p_f_end = f_grid.data() + f_grid.size();

    int sign = 1;

    for (int j=0; p_f != p_f_end; ++p_f, ++p_grid) {
        // x is a grid-point - return the exact value of the function.
        if (x == (*p_grid))
            return (*p_f);

        double weight_this = _beta(_n, j) * sign / (x - (*p_grid));
        aux += (*p_f) * weight_this;
        weight_total += weight_this;

        sign *= -1;
    }

    return aux / weight_total;
}

//------------------------------------------------------------------------------
// Private member functions
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
vector_d Cheb::_make_cheb_grid(const int N)
{
   vector_d grid;

   for (int j = 0; j <= N; j++) {
	  grid.push_back(std::cos(PI*j / N));
   }

   return grid;
}

//------------------------------------------------------------------------------
vector_d Cheb::_make_cs_weights(const int N)
{
   vector_d cs_weights;

   for (int j = 0; j <= N; j++) {
	  double weight{0.0};

	  for (int k = 0; k < std::floor(0.5*N); k++) {
		 weight += _beta(N, 2.*k) * std::cos(2*PI*k*j / N) / (1. - 4.*k*k);
	  }

	  cs_weights.push_back(4. * _beta(N, j) * weight / N);
   }

   return cs_weights;
}

} // namespace fermions
