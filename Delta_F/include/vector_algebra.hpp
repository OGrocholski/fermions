#include <vector>
#include <functional>

#ifndef VECTOR_ALGEBRA_H
#define VECTOR_ALGEBRA_H

namespace fermions
{

using vector_d = std::vector<double>;
using matrix_d = std::vector<std::vector<double>>;
using func_d   = std::function<double(double)>;
using func_vec = std::function<vector_d(double)>;

vector_d operator+(const vector_d& vec_1, const vector_d& vec_2);

vector_d& operator+=(vector_d& vec_1, const vector_d& vec_2);

vector_d operator*(const vector_d& vec, const double a);

vector_d operator*(const double a, const vector_d& vec);

} // namespace fermions

#endif // VECTOR_ALGEBRA_H
