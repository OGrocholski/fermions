//------------------------------------------------------------------------------
/// \file  cheb.hpp
/// \brief Interface of class Cheb handling Chebyshev grids
//
// Author: Oskar Grocholski
//
//------------------------------------------------------------------------------

#include <vector>
#include <functional>
#include "vector_algebra.hpp"
#include <type_traits>
#include <utility>

#ifndef CHEB_HPP
#define CHEB_HPP

namespace fermions
{

struct transf_res {double variable; double jacobian;};

class Cheb
{
    public:
        /// \name Constructor
        ///@{
        /**
        * \brief Constructs a standard Chebyshev grid on the interval [-1, 1].
        * \param N Order of the Chebyshev polynomials.
        *          \note The number of gridpoints is N+1.
        */
        Cheb(const int N);
        ///@}

        /**
        * \brief Integration with a custom variable transformation.
        * \param func       Function to integrate.
        * \param transf     Variable transformation, see struct transf_res.
        */
        template<typename Func_t, typename VarTransf_t>
        auto integrate(const Func_t& func, const VarTransf_t& transf) const
            -> std::invoke_result_t<Func_t, double>
        {
            using T = std::invoke_result_t<Func_t, double>;

            auto var_tr = transf(_grid[0]);

            // Initialize the result using the value of the function
            // at the first point multiplied by jacobian and CS weight.
            T result
                = func(var_tr.variable) * (var_tr.jacobian * _weights_cs[0]);

            for (std::size_t i = 1; i < _grid.size(); ++i) {
                var_tr = transf(_grid[i]);
                result += func(var_tr.variable)
                                * (var_tr.jacobian * _weights_cs[i]);
            }
            return result;
        }

        /**
        * \brief Integrates a scalar-valued function on a grid [-1, 1].
        * \param f_grid Function values on the grid.
        */
        double integrate(const vector_d& f_grid) const;

        /**
        * \brief Integrates a vector-valued function on a grid [-1, 1].
        * \param f_grid Function values on the grid.
        */
        vector_d integrate(const matrix_d& f_grid) const;

        ///@}

        /// \name Interpolation
        ///@{
        /**
        * \brief Interpolates a function on [-1, 1].
        * \param f_grid Function values on the grid.
        * \param x      Interpolation point, must be between -1 and 1.
        */
        double interpolate(const vector_d& f_grid, const double x);

        ///@}

        /// \name Accessors
        ///@{

        // Returns the number of grid points
        int grid_size() const { return _n + 1; }

        // Grid points.
        const vector_d& grid_values() { return _grid; }

        ///@}

    private:
        // Order of the Chebyshev polynomials.
        const int _n;

        // Internal Chebyshev grid
        const vector_d _grid;

        // Clenshaw-Curtis integration weights.
        const vector_d _weights_cs;

        // Make Chebyshed grid.
	    vector_d _make_cheb_grid(const int N);

        // Make CS weights.
        vector_d _make_cs_weights(const int N);

		// Returns 0.5 at j=0 or N, 1 otherwise.
		double _beta(const int N, const int j)
		{ return (j == 0 || j == N) ? 0.5 : 1.; }

};

} // namespace fermions

#endif // CHEB_HPP
