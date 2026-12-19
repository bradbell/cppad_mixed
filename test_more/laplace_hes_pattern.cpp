// SPDX-License-Identifier: AGPL-3.0-or-later
// SPDX-FileCopyrightText: University of Washington <https://www.washington.edu>
// SPDX-FileContributor: 2026 Joseph Wagner
// ----------------------------------------------------------------------------
/*
Test the Hessian of the Laplace objective when its sparsity pattern is
tridiagonal; see https://github.com/bradbell/cppad_mixed/pull/4

There are four fixed effects and three random effects.
The random likelihood is

    f(theta, u) = sum_{i=0}^{2} [ ( r_i(theta) - u_i )^2 + u_i^2 ] / 2

where

    r_i(theta) = z_i - theta_i * theta_{i+1}

This is quadratic in u, so the Laplace approximation is exact:

    f_u(i)    (theta, u) = 2 u_i - r_i(theta)
    f_u(i)u(i)(theta, u) = 2
    uhat_i(theta)        = r_i(theta) / 2

and, up to a constant, the Laplace objective is

    h(theta) = sum_{i=0}^{2} r_i(theta)^2 / 4

Its Hessian is tridiagonal. For i = 0, 1, 2 the term r_i^2 / 4 contributes

    h_theta(i)theta(i)     += theta_{i+1}^2 / 2
    h_theta(i+1)theta(i+1) += theta_i^2 / 2
    h_theta(i+1)theta(i)    = theta_i * theta_{i+1} - z_i / 2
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
    private:
        const vector<double>& z_;
    public:
        // constructor
        mixed_derived(
            size_t                 n_fixed       ,
            size_t                 n_random      ,
            bool                   quasi_fixed   ,
            bool                   bool_sparsity ,
            const d_sparse_rcv&    A_rcv         ,
            const vector<double>&  z             ) :
            cppad_mixed(n_fixed, n_random, quasi_fixed, bool_sparsity, A_rcv),
            z_(z)
        {   assert( n_fixed == n_random + 1 );
            assert( z.size() == n_random );
        }
        // implementation of ran_likelihood
        virtual a1_vector ran_likelihood(
            const a1_vector& theta, const a1_vector& u
        )
        {   a1_vector vec(1);
            vec[0] = a1_double(0.0);
            for(size_t i = 0; i < u.size(); i++)
            {   a1_double r   = a1_double( z_[i] ) - theta[i] * theta[i+1];
                a1_double res = r - u[i];
                vec[0] += ( res * res + u[i] * u[i] ) / a1_double(2.0);
            }
            return vec;
        }
    };
    //
    // uhat
    vector<double> uhat(const vector<double>& z, const vector<double>& theta)
    {   vector<double> u( z.size() );
        for(size_t i = 0; i < z.size(); i++)
            u[i] = ( z[i] - theta[i] * theta[i+1] ) / 2.0;
        return u;
    }
    //
    // check_hes
    bool check_hes(
        const vector<double>& z     ,
        const vector<double>& theta ,
        const d_sparse_rcv&   hes   )
    {   bool   ok       = true;
        double eps      = 100. * std::numeric_limits<double>::epsilon();
        size_t n_fixed  = theta.size();
        size_t n_random = z.size();
        //
        // check
        // lower triangle of the Hessian of the Laplace objective
        vector<double> check(n_fixed * n_fixed);
        for(size_t k = 0; k < n_fixed * n_fixed; k++)
            check[k] = 0.0;
        for(size_t i = 0; i < n_random; i++)
        {   check[ i * n_fixed + i ]         += theta[i+1] * theta[i+1] / 2.0;
            check[ (i+1) * n_fixed + (i+1) ] += theta[i] * theta[i] / 2.0;
            check[ (i+1) * n_fixed + i ]      = theta[i] * theta[i+1] - z[i] / 2.0;
        }
        //
        // found
        vector<bool> found(n_fixed * n_fixed);
        for(size_t k = 0; k < n_fixed * n_fixed; k++)
            found[k] = false;
        //
        for(size_t k = 0; k < hes.nnz(); k++)
        {   size_t r = hes.row()[k];
            size_t c = hes.col()[k];
            ok &= c <= r;
            ok &= std::fabs( hes.val()[k] - check[r * n_fixed + c] ) <= eps;
            found[r * n_fixed + c] = true;
            /*
            std::cout << "\nr = " << r << ", c = " << c
                << ", val = " << hes.val()[k]
                << ", check = " << check[r * n_fixed + c] << "\n";
            */
        }
        //
        // every entry of the lower triangle that is not zero must be present
        for(size_t r = 0; r < n_fixed; r++)
        {   for(size_t c = 0; c <= r; c++)
            {   if( check[r * n_fixed + c] != 0.0 )
                    ok &= found[r * n_fixed + c];
            }
        }
        return ok;
    }
}

bool laplace_hes_pattern(void)
{
    bool   ok       = true;
    size_t n_fixed  = 4;
    size_t n_random = 3;
    vector<double> z(n_random), theta(n_fixed);
    z[0]     = 1.0;
    z[1]     = 2.0;
    z[2]     = 3.0;
    theta[0] = 0.5;
    theta[1] = 1.5;
    theta[2] = 2.5;
    theta[3] = 3.5;
    vector<double> u = uhat(z, theta);

    // object that is derived from cppad_mixed
    bool quasi_fixed   = false;
    bool bool_sparsity = true;
    d_sparse_rcv A_rcv; // empty matrix
    mixed_derived mixed_object(
        n_fixed, n_random, quasi_fixed, bool_sparsity, A_rcv, z
    );
    mixed_object.initialize(theta, u);

    // Hessian at the point where the object was initialized
    d_sparse_rcv hes = mixed_object.hes_fixed_obj(theta, u);
    ok &= check_hes(z, theta, hes);

    // Hessian at a different point
    theta[0] = 1.25;
    theta[1] = -0.75;
    theta[2] = 0.5;
    theta[3] = 2.0;
    u        = uhat(z, theta);
    hes      = mixed_object.hes_fixed_obj(theta, u);
    ok      &= check_hes(z, theta, hes);

    return ok;
}
