#include "supersingular_char2.h"

#include <stdbool.h>
#include <assert.h>
#include <flint/fq_nmod_poly.h>
#include <flint/fq_nmod_poly_factor.h>

// when a_3 is the cube, we can bring the curve into the form E: y^2 + y = x^3 + a_4x + a_6
static inline void handle_a_3_cube(
    fq_nmod_t a_4, fq_nmod_t a_6, const fq_nmod_t r, const fq_nmod_t a_4_in, const fq_nmod_t a_6_in, const fq_nmod_ctx_t GF
) {
    fq_nmod_t r_inv, T1; fq_nmod_init(r_inv, GF); fq_nmod_init(T1, GF);

    fq_nmod_inv(r_inv, r, GF);          // 1 / r

    // a_4 = a_4 / r^4
    fq_nmod_pow_ui(T1, r_inv,4, GF);    // 1 / r^4
    fq_nmod_mul(a_4, a_4_in, T1, GF);   // a_4' / r^4

    // a_6 = a_4 / r^6
    fq_nmod_pow_ui(T1, r_inv,6, GF);    // 1 / r^6
    fq_nmod_mul(a_6, a_6_in, T1, GF);   // a_6' / r^6

    fq_nmod_clear(r_inv, GF); fq_nmod_clear(T1, GF);
}

//
// count points on a supersingular curve over F_q with q = 2^d for odd d
//

static inline void count_points_supersingular_char2_odd(
    fmpz_t res, const fq_nmod_t a_3_in, const fq_nmod_t a_4_in, const fq_nmod_t a_6_in, const fq_nmod_ctx_t GF
) {
    const unsigned d = fq_nmod_ctx_degree(GF); assert(d % 2 == 1);
    fmpz_t q; fmpz_init(q); fq_nmod_ctx_order(q, GF);
    fmpz_t q_p_1; fmpz_init(q_p_1); fmpz_add_ui(q_p_1, q, 1);
    fq_nmod_t one; fq_nmod_init(one, GF); fq_nmod_one(one, GF);

    fq_nmod_t T1, T2, T3; fq_nmod_init(T1, GF); fq_nmod_init(T2, GF); fq_nmod_init(T3, GF);
    fq_nmod_t S; fq_nmod_init(S, GF);
    fmpz_t eq2_trace; fmpz_init(eq2_trace);

    // we want to bring the curve into the form
    // E: y^2 + y = x^3 + a_4x + a_6
    fq_nmod_t a_4, a_6; fq_nmod_init(a_4, GF); fq_nmod_init(a_6, GF);
    if(!fq_nmod_is_one(a_3_in, GF)) {
        // r = cbrt(a_3)
        // a_3 = r^3: set q = 3m+2, a_3^[ (q+1)/3 ] = a_3^(m+1) = r^(3m+3) = r^(q+1) = r^2
        fmpz_t r_exp; fmpz_init(r_exp);
        fmpz_divexact_ui(r_exp, q_p_1, 3);
        fq_nmod_pow(T1, a_3_in, r_exp, GF);
        fq_nmod_sqrt(T2, T1, GF);

        handle_a_3_cube(a_4, a_6, T2, a_4_in, a_6_in, GF);

        fmpz_clear(r_exp);
    } else {
        // already in this form
        fq_nmod_set(a_4, a_4_in, GF);
        fq_nmod_set(a_6, a_6_in, GF);
    }

    // check E_1: y^2 + y = x^3
    // there should be a root of X^4 + X + a_4
    // NOTE: we need to check ALL the roots before moving on
    fq_nmod_poly_t eq; fq_nmod_poly_init2(eq, 5, GF);
    fq_nmod_poly_set_coeff(eq, 0, a_4, GF);
    fq_nmod_poly_set_coeff(eq, 1, one, GF);
    fq_nmod_poly_set_coeff(eq, 4, one, GF);

    fq_nmod_poly_factor_t root; fq_nmod_poly_factor_init(root, GF);
    fq_nmod_poly_roots(root, eq, 0, GF);
    for(unsigned i = 0, in = root->num ; i < in ; ++i) {
        fq_nmod_poly_get_coeff(S, root->poly+i, 0, GF);
        fq_nmod_pow_ui(T2, S, 6, GF);   // s^6
        fq_nmod_add(T1, T2, a_6, GF);   // s^6 + a_6

        // X^2 + X + a has a solution iff Tr(a) == 0
        fq_nmod_trace(eq2_trace, T1, GF);
        if(fmpz_is_zero(eq2_trace)) {
            fmpz_set(res, q_p_1);
            goto _clear;
        }
    }

    // now we have one of
    // E_2: y^2 + y = x^3 + x
    // E_3: y^2 + y = x^3 + x + 1
    // and there should be a root s of X^4 + X + a_4 + 1
    // we distinguish cases by checking the trace of s^6 + s^2 + a_6
    fq_nmod_poly_zero(eq, GF);

    fq_nmod_add(T1, a_4, one, GF);
    fq_nmod_poly_set_coeff(eq, 0, T1, GF);
    fq_nmod_poly_set_coeff(eq, 1, one, GF);
    fq_nmod_poly_set_coeff(eq, 4, one, GF);

    fq_nmod_poly_roots(root, eq, 0, GF);
    assert(root->num > 0);
    if(root->num > 0) {
        fmpz_t sqrt_2q; fmpz_init(sqrt_2q);
        fmpz_ui_pow_ui(sqrt_2q, 2, (d+1)/2);

        fmpz_t cp, cm; fmpz_init(cp); fmpz_init(cm);
        fmpz_add(cp, q_p_1, sqrt_2q);
        fmpz_sub(cm, q_p_1, sqrt_2q);

        fq_nmod_poly_get_coeff(S, root->poly+0, 0, GF);
        fq_nmod_pow_ui(T1, S, 6, GF);   // s^6
        fq_nmod_pow_ui(T2, S, 2, GF);   // s^2
        fq_nmod_add(T3, T1, T2, GF);    // s^6 + s^2
        fq_nmod_add(T1, T3, a_6, GF);   // s^6 + s^2 + a_6

        // X^2 + X + a has a solution iff Tr(a) == 0
        fq_nmod_trace(eq2_trace, T1, GF);
        if(fmpz_is_zero(eq2_trace)) fmpz_set(res, (d % 8 == 1 || d % 8 == 7) ? cp : cm);    // E_2
        else                        fmpz_set(res, (d % 8 == 1 || d % 8 == 7) ? cm : cp);    // E_3

        fmpz_clear(sqrt_2q); fmpz_clear(cp); fmpz_clear(cm);
    }

_clear:

    fq_nmod_poly_clear(eq, GF); fq_nmod_poly_factor_clear(root, GF);
    fq_nmod_clear(T1, GF); fq_nmod_clear(T2, GF); fq_nmod_clear(T3, GF);
    fq_nmod_clear(S, GF); fmpz_clear(eq2_trace); fmpz_clear(q); fmpz_clear(q_p_1);
    fq_nmod_clear(one, GF); fq_nmod_clear(a_4, GF); fq_nmod_clear(a_6, GF);
}

//
// count points on a supersingular curve over F_q with q = 2^d for even d
//

static void count_points_supersingular_char2_even(
    fmpz_t res, const fq_nmod_t a_3, const fq_nmod_t a_4_in, const fq_nmod_t a_6_in, const fq_nmod_ctx_t GF
) {
    const unsigned d = fq_nmod_ctx_degree(GF); assert(d % 2 == 0);
    fmpz_t q; fmpz_init(q); fq_nmod_ctx_order(q, GF);                   // q
    fmpz_t q_p_1; fmpz_init(q_p_1); fmpz_add_ui(q_p_1, q, 1);           // q + 1
    fmpz_t sqrt_q; fmpz_init(sqrt_q); fmpz_ui_pow_ui(sqrt_q, 2, d/2);   // sqrt(q)
    fq_nmod_t one; fq_nmod_init(one, GF); fq_nmod_one(one, GF);

    fq_nmod_t T1, T2, T3; fq_nmod_init(T1, GF); fq_nmod_init(T2, GF); fq_nmod_init(T3, GF);
    fq_nmod_t S; fq_nmod_init(S, GF);
    fmpz_t eq_trace; fmpz_init(eq_trace);

    // check if a_3 is a cube (note that we preallocate more coefficients: we will need to solve quartic later)
    fq_nmod_poly_t eq; fq_nmod_poly_init2(eq, 5, GF);
    fq_nmod_poly_set_coeff(eq, 0, a_3, GF);
    fq_nmod_poly_set_coeff(eq, 3, one, GF);
    fq_nmod_poly_factor_t root; fq_nmod_poly_factor_init(root, GF);
    fq_nmod_poly_roots(root, eq, 0, GF);

    fq_nmod_t a_4, a_6; fq_nmod_init(a_4, GF); fq_nmod_init(a_6, GF);
    if(root->num > 0) {
        fq_nmod_t r; fq_nmod_init(r, GF);
        fq_nmod_poly_get_coeff(r, root->poly+0, 0, GF);

        handle_a_3_cube(a_4, a_6, r, a_4_in, a_6_in, GF);

        fq_nmod_clear(r, GF);
    } else {
        fq_nmod_set(a_4, a_4_in, GF);
        fq_nmod_set(a_6, a_6_in, GF);
    }

    if(root->num == 0) {
        // Type 1 curve

        // it is enough to consider u = 1, find the solution s of the second equation
        // and check the trace of [s^6 + a_6] / a_3^2

        // s^4 + a_3 s + a_4
        fq_nmod_poly_zero(eq, GF);
        fq_nmod_poly_set_coeff(eq, 0, a_4, GF);
        fq_nmod_poly_set_coeff(eq, 1, a_3, GF);
        fq_nmod_poly_set_coeff(eq, 4, one, GF);
        fq_nmod_poly_roots(root, eq, 0, GF);
        assert(root->num == 1);

        fq_nmod_poly_get_coeff(S, root->poly+0, 0, GF);
        fq_nmod_pow_ui(T1, S, 6, GF);       // s^6
        fq_nmod_add(T2, T1, a_6, GF);       // s^6 + a_6
        fq_nmod_pow_ui(T3, a_3, 2, GF);     // a_3^2
        fq_nmod_div(T1, T2, T3, GF);        // (s^6 + a_6) / a_3^2

        fmpz_t cp, cm; fmpz_init(cp); fmpz_init(cm);
        fmpz_add(cp, q_p_1, sqrt_q);
        fmpz_sub(cm, q_p_1, sqrt_q);

        fq_nmod_trace(eq_trace, T1, GF);
        if(fmpz_is_zero(eq_trace))  fmpz_set(res, (d % 4 == 0) ? cp : cm);    // E_1, E_3
        else                        fmpz_set(res, (d % 4 == 0) ? cm : cp);    // E_2, E_4

        fmpz_clear(cp); fmpz_clear(cm);
        goto _clear;
    }

    // Tr_4(a_4)
    fq_nmod_t a_4_trace_4; fq_nmod_init(a_4_trace_4, GF);
    {
        fq_nmod_set(a_4_trace_4, a_4, GF);

        fmpz_t tr_exp; fmpz_set_ui(tr_exp, 4);
        fq_nmod_set(T1, a_4, GF);                   // x

        for(unsigned i = 2 ; i < d ; i += 2) {
            fq_nmod_pow(T2, T1, tr_exp, GF);        // x^{2^i}
            fq_nmod_swap(a_4_trace_4, T3, GF);
            fq_nmod_add(a_4_trace_4, T2, T3, GF);   // x + ... + x^{2^i}
            fq_nmod_swap(T1, T2, GF);               // prepare next iteration
        }

        fmpz_clear(tr_exp);
    }

    // check Trace_F_4 of a_4
    if(fq_nmod_is_zero(a_4_trace_4, GF)) {
        // Type 3 curve
        // we check only u = 1
        // solve s^4 + s + a_4 [must have 4 roots in this case]
        fq_nmod_poly_zero(eq, GF);
        fq_nmod_poly_set_coeff(eq, 0, a_4, GF);
        fq_nmod_poly_set_coeff(eq, 1, one, GF);
        fq_nmod_poly_set_coeff(eq, 4, one, GF);
        fq_nmod_poly_roots(root, eq, 0, GF);
        assert(root->num == 4);

        // check Tr(s^6 + a_6)
        fq_nmod_poly_get_coeff(S, root->poly+0, 0, GF);
        fq_nmod_pow_ui(T1, S, 6, GF);       // s^6
        fq_nmod_add(T2, T1, a_6, GF);       // s^6 + a_6
        fq_nmod_trace(eq_trace, T2, GF);

        fmpz_t sqrt_q_mul_2; fmpz_mul_ui(sqrt_q_mul_2, sqrt_q, 2);
        fmpz_t cp, cm; fmpz_init(cp); fmpz_init(cm);
        fmpz_add(cp, q_p_1, sqrt_q_mul_2);
        fmpz_sub(cm, q_p_1, sqrt_q_mul_2);

        if(fmpz_is_zero(eq_trace))  fmpz_set(res, (d % 4 == 0) ? cm : cp);  // E_6
        else                        fmpz_set(res, (d % 4 == 0) ? cp : cm);  // E_7

        fmpz_clear(sqrt_q_mul_2); fmpz_clear(cp); fmpz_clear(cm);
        goto _clear;
    }

    // Type 2 curve
    fmpz_add_ui(res, q, 1);

_clear:

    fq_nmod_poly_clear(eq, GF); fq_nmod_poly_factor_clear(root, GF);
    fq_nmod_clear(T1, GF); fq_nmod_clear(T2, GF); fq_nmod_clear(T3, GF);
    fmpz_clear(q); fmpz_clear(sqrt_q); fq_nmod_clear(S, GF); fmpz_clear(eq_trace);
    fq_nmod_clear(one, GF); fq_nmod_clear(a_4, GF); fq_nmod_clear(a_6, GF);
}

//
// count points on a supersingular curve in characteristic 2
//

void count_points_supersingular_char2(
    fmpz_t res, const fq_nmod_t a_3, const fq_nmod_t a_4, const fq_nmod_t a_6, const fq_nmod_ctx_t GF
) {
    assert(fq_nmod_ctx_prime(GF) == 2);
    assert(!fq_nmod_is_zero(a_3, GF));
    if(fq_nmod_ctx_degree(GF) % 2 == 0) count_points_supersingular_char2_even(res, a_3,a_4,a_6, GF);
    else                                count_points_supersingular_char2_odd(res, a_3,a_4,a_6, GF);
}


