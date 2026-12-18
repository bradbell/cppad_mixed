// SPDX-License-Identifier: AGPL-3.0-or-later
// SPDX-FileCopyrightText: University of Washington <https://www.washington.edu>
// SPDX-FileContributor: 2014-26 Bradley M. Bell
// ----------------------------------------------------------------------------
/*
{xrst_begin test_more_devel.cpp dev}

Run C++ Examples
################

Syntax
******
``build/test_more/test_more``

Purpose
*******
This runs all the C++ tests and prints out their correctness
results together with a summary result at the end.

Documentation for Some Tests
****************************
{xrst_toc_table
    test_more/hes_cross_tst.cpp
}

{xrst_end test_more_devel.cpp}
*/
# include <iostream>
# include <cassert>
# include <cstring>

// BEGIN_SORT_THIS_LINE_PLUS_1
extern bool abs_fix_con(void);
extern bool binomial(void);
extern bool delta_ran_obj(void);
extern bool der_var_hes(void);
extern bool fix_con_hes_pattern(void);
extern bool fixed_eq_constrain(void);
extern bool fixed_lag(void);
extern bool hes_cross_tst(void);
extern bool laplace_hes_pattern(void);
extern bool laplace_obj_hes(void);
extern bool laplace_obj_tst(void);
extern bool ldlt_cholmod(void);
extern bool max_iter_neg(void);
extern bool n_mixture(void);
extern bool no_fix_likelihood(void);
extern bool no_random(void);
extern bool no_random_info(void);
extern bool opt_ran_fail(void);
extern bool ran_obj_tst(void);
extern bool sample_fixed_1(void);
extern bool sample_fixed_2(void);
extern bool scale_one(void);
extern bool scale_two(void);
extern bool solution_check(void);
extern bool zero_random_one(void);
extern bool zero_random_two(void);
// END_SORT_THIS_LINE_MINUS_1

// anonymous namespace
namespace {
    using std::cout;
    using std::endl;

    // function that runs one test
    static size_t Run_ok_count    = 0;
    static size_t Run_error_count = 0;
    void Run(bool test_fun(void), const char* test_name)
    {
        std::streamsize width = 30;
        cout.width( width );
        cout.setf( std::ios_base::left );
        cout << test_name << ':';
        assert( std::strlen(test_name) < size_t(width) );
        //
        bool ok = test_fun();
        if( ok )
        {   cout << "OK" << endl;
            Run_ok_count++;
        }
        else
        {   cout << "Error" << endl;
            Run_error_count++;
        }
    }
}
// macro for calls Run
# define RUN(test_name) Run( test_name, #test_name )

// main program that runs all the tests
int main(void)
{
    // This comment expected by tools/test_one.sh
    // BEGIN_SORT_THIS_LINE_PLUS_1
    RUN(abs_fix_con);
    RUN(binomial);
    RUN(delta_ran_obj);
    RUN(der_var_hes);
    RUN(fix_con_hes_pattern);
    RUN(fixed_eq_constrain);
    RUN(fixed_lag);
    RUN(hes_cross_tst);
    RUN(laplace_hes_pattern);
    RUN(laplace_obj_hes);
    RUN(laplace_obj_tst);
    RUN(ldlt_cholmod);
    RUN(max_iter_neg);
    RUN(n_mixture);
    RUN(no_fix_likelihood);
    RUN(no_random);
    RUN(no_random_info);
    RUN(opt_ran_fail);
    RUN(ran_obj_tst);
    RUN(sample_fixed_1);
    RUN(sample_fixed_2);
    RUN(scale_one);
    RUN(solution_check);
    RUN(zero_random_one);
    RUN(zero_random_two);
    // RUN(scale_two); not yet working
    // END_SORT_THIS_LINE_MINUS_2
    // This comment also expected by tools/test_one.sh

    // summary report
    int return_flag;
    if( Run_error_count == 0 )
    {   cout << "All " << Run_ok_count << " tests passed." << endl;
        return_flag = 0;
    }
    else
    {   cout << Run_error_count << " tests failed." << endl;
        return_flag = 1;
    }
    return return_flag;
}
