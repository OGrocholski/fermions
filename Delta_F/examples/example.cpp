#include <iostream>
#include <cmath>
#include <iomanip>
#include "../include/cheb.hpp"
#include "../include/Delta_F.hpp"
#include "../include/vector_algebra.hpp"

using namespace fermions;

// Demonstration of the class Delta_F for computation of the corrections
// F^{(n), pp/ph} (fixed-order), F^{pp/ph} (resummed) described in [2510.22719].

// Author: Oskar Grocholski

int main()
{
    // Order of Chebyshev polynomials in the integration grids.
    const int N = 48;

    // Temperature
    const vector_d T_vals {0., 0.2};
    // Polarization
    const vector_d P_vals {0., 0.5};

    // Coupling parameter
    const vector_d C_vals {0.1, 0.5, 0.7, 1., 1.2};

    for (auto&& T : T_vals) {
        for (auto&& P : P_vals) {
            std::cout << "T = " << T << " [T_F] \n";
            std::cout << "Polarization = " << P << "\n\n";

            Delta_F F_manager(T, P, N);

            const double F2    = F_manager.F2_over_C2();
            const double F3_pp = F_manager.F3_pp_over_C3();
            const double F3_ph = F_manager.F3_ph_over_C3();

            std::cout << "F^{(2)}(P, T)/C^2 =     " << F2 << std::endl;
            std::cout << "F^{(3), pp}(P, T)/C^3 = " << F3_pp << std::endl;
            std::cout << "F^{(3), ph}(P, T)/C^3 = " << F3_ph << std::endl;

            const vector_d F_res_pp = F_manager.F_res_pp(C_vals);
            const vector_d F_res_ph = F_manager.F_res_ph(C_vals);

            std::cout << std::endl << "Resummed F: " << std::endl << std::endl;

            for (unsigned int n = 0; n < C_vals.size(); n++) {
                std::cout << "C = apF = " << C_vals[n] << std::endl;
                std::cout << "F^{pp, res} = " << F_res_pp[n] << std::endl;
                std::cout << "F^{ph, res} = " << F_res_ph[n]
                          << std::endl << std::endl;
            }
        }
        std::cout << "\n-------------------------------------------------\n\n";
    }

    return 0;
}
