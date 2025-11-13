#include <cassert>
#include "../include/vector_algebra.hpp"

namespace fermions
{

//------------------------------------------------------------------------------
vector_d operator+(const vector_d& vec_1, const vector_d& vec_2)
{
    assert(vec_1.size() == vec_2.size());

    vector_d sum;
    sum.reserve(vec_1.size());

    const double* p_v1 = vec_1.data();
    const double* p_v2 = vec_2.data();

    const double* p_v1_end = p_v1 + vec_1.size();

    for (; p_v1 != p_v1_end; ++p_v1, ++p_v2) {
        sum.push_back((*p_v1) + (*p_v2));
    }

    return sum;
}

//------------------------------------------------------------------------------
vector_d& operator+=(vector_d& vec_1, const vector_d& vec_2)
{
    assert(vec_1.size() == vec_2.size());

    double* p_v1 = vec_1.data();
    const double* p_v2 = vec_2.data();

    const double* p_v1_end = p_v1 + vec_1.size();

    for (; p_v1 != p_v1_end; ++p_v1, ++p_v2) {
        (*p_v1) = (*p_v1) + (*p_v2);
    }

    return vec_1;
}

//------------------------------------------------------------------------------
vector_d operator*(const vector_d& vec, const double a)
{
    vector_d result;
    result.reserve(vec.size());

    const double* p_v = vec.data();
    const double* p_v_end = p_v + vec.size();

    for (; p_v != p_v_end; ++p_v) {
        result.push_back((*p_v) * a);
    }

    return result;
}

//------------------------------------------------------------------------------
vector_d operator*(const double a, const vector_d& vec) { return vec*a; }

} // namespace fermions
