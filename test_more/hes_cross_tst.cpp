// SPDX-License-Identifier: AGPL-3.0-or-later
// SPDX-FileCopyrightText: University of Washington <https://www.washington.edu>
// SPDX-FileContributor: 2026 Joseph Wagner
// SPDX-FileContributor: 2026 Bradley M. Bell
// ----------------------------------------------------------------------------
/*
{xrst_begin hes_cross_tst dev}

Test Random Likelihood Cross Partial Derivatives
################################################
Test the cross second partial derivatives of the random likelihood
for a case where the random effects are coupled.

Random Likelihood
*****************
The random likelihood
:math:`f : \B{R}^2 \times \B{R}^2 \rightarrow \B{R}`
is defined by

.. math::

    f(\theta, u) = u_0^2 + u_1^2 + \sum_{i=0}^2
        \exp[ s_i(\theta, u) ] + y_i s_i( \theta, u )

where

.. math::

    s_0( \theta , u ) = \theta_1 + u_0 \W{,}
    s_1( \theta , u ) = \theta_0 + u_0 \W{,}
    s_2( \theta , u ) = \theta_0 + u_0 + u_1

The partials with respect to the random effects are given by

.. math::

    \partial_{u[j]} f (\theta, u) & =
        2 u_j + \sum_{i=0}^2
            \left( \exp[ s_i(\theta, u) ] + y_i \right)
                \partial_{u[j]} s_i( \theta, u )
    \\
    \partial_{u[j]} s_i( \theta , u ) & =
        \begin{cases}
            1 & \mbox{if j = 0} \\
            1 & \mbox{if j = 1 and i = 2} \\
            0 & \mbox{if j = 1 and i < 2}
        \end{cases}

Substituting for the partials
:math:`\partial_{u[j]} s_i ( \theta, u)` we obtain

.. math::

    \partial_{u[0]} f (\theta, u) & =
        2 u_0 + \sum_{i=0}^2 \exp[ s_i(\theta, u) ] + y_i
    \\
    \partial_{u[1]} f (\theta, u) & =
        2 u_1 + \exp[ s_2(\theta, u) ] + y_2

The second cross partials are given by

.. math::

    \partial_{u[0], \theta[k]} f (\theta, u) & =
        \sum_{i=0}^2 \exp[ s_i(\theta, u) ] \partial_{\theta[k]} s_i(\theta, u)
    \\
    \partial_{u[1], \theta[k]} f (\theta, u) & =
        \exp[ s_2(\theta, u) ] \partial_{\theta[k]} s_2(\theta, u)
    \\
    \partial_{\theta[k]} s_i( \theta , u ) & =
        \begin{cases}
            1 & \mbox{if k = 1 and i = 0} \\
            1 & \mbox{if k = 0 and i > 0} \\
            0 & \mbox{otherwise}
       \end{cases}

Substituting for the partials
:math:`\partial_{\theta[k]} s_i ( \theta, u)` we obtain

.. math::

    \\
    \partial_{u[0], \theta[0]} f (\theta, u) & =
        \exp[ s_1(\theta, u) ]  + \exp[ s_2(\theta, u) ]
    \\
    \partial_{u[0], \theta[1]} f (\theta, u) & = \exp[ s_0(\theta, u) ]
    \\
    \partial_{u[1], \theta[0]} f (\theta, u) & = \exp[ s_2(\theta, u) ]
    \\
    \partial_{u[1], \theta[1]} f (\theta, u) & =  0


{xrst_end hes_cross_tst}
*/
//
// f(theta, u) = sum_i [ exp( s_i ) - y_i * s_i ] + ( u_0^2 + u_1^2 ) / 2
// where
// s_0 = theta_1 + u_0
// s_1 = theta_0 + u_0
// s_2 = theta_0 + u_0 + u_1
//
// The non-zero cross terms are
// f_{u(0),theta(0)} = exp( s_1 ) + exp( s_2 )
// f_{u(1),theta(0)} = exp( s_2 )
// f_{u(0),theta(1)} = exp( s_0 )

# include <cppad/cppad.hpp>
# include <cppad/mixed/cppad_mixed.hpp>

namespace {
    using CppAD::vector;
    using CppAD::mixed::a1_double;
    using CppAD::mixed::a1_vector;
    //
    // s
    template <class Scalar>
    vector<Scalar> row_sum(const vector<Scalar>& theta, const vector<Scalar>& u)
    {   vector<Scalar> s(3);
        s[0] = theta[1] + u[0];
        s[1] = theta[0] + u[0];
        s[2] = theta[0] + u[0] + u[1];
        return s;
    }
    //
    class mixed_derived : public cppad_mixed {
    private:
        const vector<double>& y_;
    public:
        // constructor
        mixed_derived(
            size_t n_fixed                    ,
            size_t n_random                   ,
            bool   quasi_fixed                ,
            bool   bool_sparsity              ,
            const CppAD::mixed::d_sparse_rcv&    A_rcv,
            const vector<double>& y           )
            :
            cppad_mixed(n_fixed, n_random, quasi_fixed, bool_sparsity, A_rcv) ,
            y_(y)
        {   assert( n_fixed == 2 );
            assert( n_random == 2 );
            assert( y.size() == 3 );
        }
        // implementation of ran_likelihood
        virtual a1_vector ran_likelihood(
            const a1_vector& theta, const a1_vector& u
        )
        {   a1_vector vec(1);
            vec[0] = a1_double(0.0);
            a1_vector s = row_sum(theta, u);
            for(size_t i = 0; i < s.size(); i++)
                vec[0] += CppAD::exp( s[i] ) - y_[i] * s[i];
            for(size_t k = 0; k < u.size(); k++)
                vec[0] += u[k] * u[k] / a1_double(2.0);
            return vec;
        }
    };
    //
    // check_cross
    bool check_cross(
        size_t                        n_fixed    ,
        const vector<double>&         theta      ,
        const vector<double>&         u          ,
        const CppAD::mixed::s_vector& row        ,
        const CppAD::mixed::s_vector& col        ,
        const CppAD::mixed::d_vector& val        )
    {   bool   ok  = true;
        double eps = 100. * std::numeric_limits<double>::epsilon();
        vector<double> s = row_sum(theta, u);
        ok &= row.size() == 3;
        for(size_t k = 0; k < row.size(); k++)
        {   ok &= row[k] >= n_fixed;
            ok &= col[k] < n_fixed;
            size_t i = row[k] - n_fixed;
            size_t j = col[k];
            double check;
            if( i == 0 && j == 0 )
                check = std::exp( s[1] ) + std::exp( s[2] );
            else if( i == 1 && j == 0 )
                check = std::exp( s[2] );
            else
            {   ok   &= i == 0 && j == 1;
                check = std::exp( s[0] );
            }
            ok &= fabs( val[k] / check - 1.0 ) <= eps;
        }
        return ok;
    }
}

bool hes_cross_tst(void)
{
    bool   ok = true;
    size_t n_fixed  = 2;
    size_t n_random = 2;
    vector<double> data(3), theta(n_fixed), u(n_random);
    data[0]  = 1.0;
    data[1]  = 2.0;
    data[2]  = 3.0;
    theta[0] = 0.1;
    theta[1] = 0.2;
    u[0]     = 0.3;
    u[1]     = 0.4;

    // object that is derived from cppad_mixed
    bool quasi_fixed   = false;
    bool bool_sparsity = true;
    CppAD::mixed::d_sparse_rcv A_rcv; // empty matrix
    mixed_derived mixed_object(
        n_fixed, n_random, quasi_fixed, bool_sparsity, A_rcv, data
    );
    mixed_object.initialize(theta, u);

    // check the cross terms computed during initialization
    ok &= check_cross(
        n_fixed,
        theta,
        u,
        mixed_object.hes_cross_.subset.row(),
        mixed_object.hes_cross_.subset.col(),
        mixed_object.hes_cross_.subset.val()
    );

    // compute the cross terms at a different point, the way ran_obj_jac does
    theta[0] = 0.5;
    theta[1] = -0.3;
    u[0]     = -0.2;
    u[1]     = 0.6;
    vector<double> w(1), both(n_fixed + n_random);
    w[0] = 1.0;
    std::string              not_used_coloring;
    CppAD::mixed::sparse_rc  not_used_pattern;
    mixed_object.pack(theta, u, both);
    mixed_object.ran_like_fun_.sparse_hes(
        both,
        w,
        mixed_object.hes_cross_.subset,
        not_used_pattern,
        not_used_coloring,
        mixed_object.hes_cross_.work
    );
    ok &= check_cross(
        n_fixed,
        theta,
        u,
        mixed_object.hes_cross_.subset.row(),
        mixed_object.hes_cross_.subset.col(),
        mixed_object.hes_cross_.subset.val()
    );
    return ok;
}
