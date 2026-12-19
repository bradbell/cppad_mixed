// SPDX-License-Identifier: AGPL-3.0-or-later
// SPDX-FileCopyrightText: University of Washington <https://www.washington.edu>
// SPDX-FileContributor: 2026 Joseph Wagner
// ----------------------------------------------------------------------------
/*
Test the Hessian of the fixed constraints when the second constraint
has a second derivative that the first does not; see
https://github.com/bradbell/cppad_mixed/pull/4

There are two fixed effects, no random effects, and two constraints

    c_0(theta) = ( theta_0^2 + theta_1^2 ) / 2
    c_1(theta) = theta_0 * theta_1

The Hessian of w_0 * c_0(theta) + w_1 * c_1(theta) is

    [ w_0 , w_1 ]
    [ w_1 , w_0 ]
*/
# include <cmath>
# include <cppad/cppad.hpp>
# include <cppad/mixed/cppad_mixed.hpp>

namespace {
    using CppAD::vector;
    using CppAD::mixed::a1_double;
    using CppAD::mixed::a1_vector;
    using CppAD::mixed::d_sparse_rcv;
    //
    class mixed_derived : public cppad_mixed {
    public:
        // constructor
        mixed_derived(
            size_t                 n_fixed       ,
            size_t                 n_random      ,
            bool                   quasi_fixed   ,
            bool                   bool_sparsity ,
            const d_sparse_rcv&    A_rcv         ) :
            cppad_mixed(n_fixed, n_random, quasi_fixed, bool_sparsity, A_rcv)
        {   assert( n_fixed == 2 );
            assert( n_random == 0 );
        }
        // implementation of fix_likelihood
        virtual a1_vector fix_likelihood(const a1_vector& theta)
        {   a1_vector vec(1);
            vec[0] = ( theta[0] * theta[0] + theta[1] * theta[1] ) / 2.0;
            return vec;
        }
        // implementation of fix_constraint
        virtual a1_vector fix_constraint(const a1_vector& theta)
        {   a1_vector vec(2);
            vec[0] = ( theta[0] * theta[0] + theta[1] * theta[1] ) / 2.0;
            vec[1] = theta[0] * theta[1];
            return vec;
        }
    };
}

bool fix_con_hes_pattern(void)
{
    bool   ok       = true;
    double eps      = 100. * std::numeric_limits<double>::epsilon();
    size_t n_fixed  = 2;
    size_t n_random = 0;
    vector<double> theta(n_fixed), u(n_random);
    theta[0] = 2.0;
    theta[1] = 0.5;

    // object that is derived from cppad_mixed
    bool quasi_fixed   = false;
    bool bool_sparsity = true;
    d_sparse_rcv A_rcv; // empty matrix
    mixed_derived mixed_object(
        n_fixed, n_random, quasi_fixed, bool_sparsity, A_rcv
    );
    mixed_object.initialize(theta, u);

    // Hessian of the weighted sum of the constraints
    vector<size_t> row, col;
    vector<double> weight(2), val;
    weight[0] = 3.0;
    weight[1] = 5.0;
    mixed_object.fix_con_hes(theta, weight, row, col, val);

    // check the lower triangle
    vector<bool> found(n_fixed * n_fixed);
    for(size_t k = 0; k < n_fixed * n_fixed; k++)
        found[k] = false;
    for(size_t k = 0; k < row.size(); k++)
    {   size_t r = row[k];
        size_t c = col[k];
        ok &= c <= r;
        double check = weight[1];
        if( r == c )
            check = weight[0];
        ok &= std::fabs( val[k] - check ) <= eps;
        found[r * n_fixed + c] = true;
        /*
        std::cout << "\nr = " << r << ", c = " << c
            << ", val = " << val[k] << ", check = " << check << "\n";
        */
    }
    ok &= found[0 * n_fixed + 0];
    ok &= found[1 * n_fixed + 0];
    ok &= found[1 * n_fixed + 1];

    return ok;
}
