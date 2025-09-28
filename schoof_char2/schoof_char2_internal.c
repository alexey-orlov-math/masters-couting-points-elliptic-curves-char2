#include "schoof_char2_internal.h"
#include <assert.h>
#include <math.h>

//
// division polynomials
//

static void create_division_polynomials(
    unsigned N, fq_nmod_poly_struct div_poly[static N+1], const fq_nmod_t a_6, const fq_nmod_ctx_t GF
) {
    fq_nmod_poly_t T1, T2, T3, T4, T5, T6;
    fq_nmod_poly_init(T1, GF); fq_nmod_poly_init(T2, GF); fq_nmod_poly_init(T3, GF);
    fq_nmod_poly_init(T4, GF); fq_nmod_poly_init(T5, GF); fq_nmod_poly_init(T6, GF);

    fq_nmod_poly_init(div_poly+0, GF); fq_nmod_poly_zero(div_poly+0, GF);
    if(N < 1) goto _done;

    fq_nmod_poly_init(div_poly+1, GF); fq_nmod_poly_one(div_poly+1, GF);
    if(N < 2) goto _done;

    fq_nmod_poly_init(div_poly+2, GF); fq_nmod_poly_gen(div_poly+2, GF);
    if(N < 3) goto _done;

    fq_nmod_poly_init2(div_poly+3, 5, GF);
    fq_nmod_set   ((div_poly+3)->coeffs+0, a_6, GF);
    fq_nmod_set_ui((div_poly+3)->coeffs+3, 1,   GF);
    fq_nmod_set_ui((div_poly+3)->coeffs+4, 1,   GF);
    _fq_nmod_poly_set_length(div_poly+3, 5, GF);
    if(N < 4) goto _done;

    fq_nmod_poly_init2(div_poly+4, 7, GF);
    fq_nmod_set   ((div_poly+4)->coeffs+2, a_6, GF);
    fq_nmod_set_ui((div_poly+4)->coeffs+6, 1,   GF);
    _fq_nmod_poly_set_length(div_poly+4, 7, GF);
    if(N < 5) goto _done;

    for(unsigned i = 5 ; i <= N ; ++i) {
        fq_nmod_poly_init(div_poly+i, GF);

        const unsigned m = i/2;
        if(i % 2) {
            // f[m+2]*f[m]^3
            fq_nmod_poly_pow(T1, div_poly+(m), 3, GF); fq_nmod_poly_mul(T2, div_poly+(m+2), T1, GF);
            // f[m-1]*f[m+1]^3
            fq_nmod_poly_pow(T3, div_poly+(m+1), 3, GF); fq_nmod_poly_mul(T4, div_poly+(m-1), T3, GF);
            // f[m+2]*f[m]^3 + f[m-1]*f[m+1]^3
            fq_nmod_poly_add(div_poly+i, T2, T4, GF);
        } else {
            // f[m+2]*f[m-1]^2
            fq_nmod_poly_pow(T1, div_poly+(m-1), 2, GF); fq_nmod_poly_mul(T2, div_poly+(m+2), T1, GF);
            // f[m-2]*f[m+1]^2
            fq_nmod_poly_pow(T3, div_poly+(m+1), 2, GF); fq_nmod_poly_mul(T4, div_poly+(m-2), T3, GF);
            // (f[m+2]*f[m-1]^2 + f[m-2]*f[m+1]^2) * f[m]
            fq_nmod_poly_add(T5, T2, T4, GF); fq_nmod_poly_mul(T6, T5, div_poly+(m), GF);
            // (f[m+2]*f[m-1]^2 + f[m-2]*f[m+1]^2) * f[m] / x
            assert(T6->length >= 1); assert(fq_nmod_is_zero(T6->coeffs+0, GF));
            fq_nmod_poly_shift_right(div_poly+i, T6, 1, GF);
        }
    }

_done:
    fq_nmod_poly_clear(T1,GF); fq_nmod_poly_clear(T2,GF); fq_nmod_poly_clear(T3,GF);
    fq_nmod_poly_clear(T4,GF); fq_nmod_poly_clear(T5,GF); fq_nmod_poly_clear(T6,GF);
}

static void clear_division_polynomials(unsigned N, fq_nmod_poly_struct div_poly[static N+1], const fq_nmod_ctx_t GF) {
    for(unsigned i = 0 ; i <= N ; ++i)
        fq_nmod_poly_clear(div_poly+i, GF);
}

//
// calculation of X^q, X^{q^2}, Y^q, Y^{q^2}
//

static void schoof_compute_frobenius_X_storing_intermediates(
    fq_nmod_poly_t frob_X, unsigned exp_Q, fq_nmod_poly_struct X_pow[static exp_Q-1],
    const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    fq_nmod_poly_t T1, T2, X; fq_nmod_poly_init(T1, GF); fq_nmod_poly_init(T2, GF); fq_nmod_poly_init(X, GF);

    fq_nmod_poly_one(T1, GF);                                           // R = 1
    fq_nmod_poly_gen(X, GF);                                            // X
    for(unsigned i = 2 ; i <= exp_Q ; ++i) {
        fq_nmod_poly_mulmod_preinv(T2, T1,X, fl,fl_inv,GF);             // R = R*X
        fq_nmod_poly_powmod_ui_binexp_preinv(T1, T2,2, fl,fl_inv,GF);   // R = R*R
        fq_nmod_poly_set(X_pow + (i-2), T1, GF);                        // R = X^{2^m-2}
    }

    fq_nmod_poly_powmod_ui_binexp_preinv(T2, X,2, fl,fl_inv,GF);        // X^2
    fq_nmod_poly_mulmod_preinv(frob_X, T1,T2, fl,fl_inv,GF);            // R*X^2

    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(X, GF);
}
static void schoof_compute_frobenius_Y_with_intermediates(
    fq_nmod_poly_t x_qm1, fq_nmod_poly_t frob_Y_b, unsigned exp_Q, const fq_nmod_poly_struct X_pow[static exp_Q-1],
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    fq_nmod_poly_t T1, T2, C; fq_nmod_poly_init(T1, GF); fq_nmod_poly_init(T2, GF); fq_nmod_poly_init(C, GF);

    // X^{q-1} = X*X^{q-2}
    fq_nmod_poly_gen(T1, GF);                                                   // X
    fq_nmod_poly_mulmod_preinv(x_qm1, T1,X_pow+(exp_Q-2), fl,fl_inv,GF);        // X*X^{q-2}

    // reconstruct "free" coefficient iteratively
    schoof_x3_plus_a6(C, a_6, fl,fl_inv,GF);                                    // C = X^3 + a_6
    fq_nmod_poly_set(frob_Y_b, C, GF);                                          // b[1] = C
    for(unsigned i = 2 ; i <= exp_Q ; ++i) {
        fq_nmod_poly_powmod_ui_binexp_preinv(T1, frob_Y_b,2, fl,fl_inv,GF);     // b[m-1]^2
        fq_nmod_poly_mulmod_preinv(T2, C,X_pow+(i-2), fl,fl_inv,GF);            // X^{2^{m}-2}*C
        fq_nmod_poly_add(frob_Y_b, T1,T2, GF);                                  // X^{2^{m}-2}*C + b[m-1]^2
    }

    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(C, GF);
}

static void schoof_compute_frobenius_XY(
    fq_nmod_poly_t frob_X, fq_nmod_poly_t x_qm1, fq_nmod_poly_t frob_Y_b, unsigned exp_Q,
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    fq_nmod_poly_t T1, T2, T3; fq_nmod_poly_init(T1, GF); fq_nmod_poly_init(T2, GF); fq_nmod_poly_init(T3, GF);
    fq_nmod_poly_t C, X; fq_nmod_poly_init(C, GF); fq_nmod_poly_init(X, GF);

    fq_nmod_poly_gen(X, GF);
    schoof_x3_plus_a6(C, a_6, fl,fl_inv,GF);                                    // C = X^3 + a_6
    fq_nmod_poly_set(frob_Y_b, C, GF);                                          // b[1] = C
    fq_nmod_poly_one(T1, GF);                                                   // R = 1

    for(unsigned i = 2 ; i <= exp_Q ; ++i) {
        fq_nmod_poly_mulmod_preinv(T2, T1,X,  fl,fl_inv,GF);                    // R = R*X
        fq_nmod_poly_mulmod_preinv(T1, T2,T2, fl,fl_inv,GF);                    // R = R*R [X^{2^m-2}]

        fq_nmod_poly_powmod_ui_binexp_preinv(T2, frob_Y_b,2, fl,fl_inv,GF);     // b[m-1]^2
        fq_nmod_poly_mulmod_preinv(T3, T1,C, fl,fl_inv,GF);                     // X^{2^{m}-2}*C
        fq_nmod_poly_add(frob_Y_b, T2,T3, GF);                                  // X^{2^{m}-2}*C + b[m-1]^2
    }

    fq_nmod_poly_mulmod_preinv(x_qm1, T1,X,  fl,fl_inv,GF);                     // X^{2^n-1}
    fq_nmod_poly_mulmod_preinv(frob_X, x_qm1,X,  fl,fl_inv,GF);                 // X^{2^n}

    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(T3, GF);
    fq_nmod_poly_clear(C, GF); fq_nmod_poly_clear(X, GF);
}

static void schoof_compute_frobenius2_XY_composition(
    fq_nmod_poly_t frob2_X, fq_nmod_poly_t x_q2m1, fq_nmod_poly_t frob2_Y_b,
    const fq_nmod_poly_t frob_X, const fq_nmod_poly_t x_qm1, const fq_nmod_poly_t frob_Y_b,
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    fq_nmod_poly_t T1, T2, T3; fq_nmod_poly_init(T1, GF); fq_nmod_poly_init(T2, GF); fq_nmod_poly_init(T3, GF);

    // T1 = (X^q)^{q-1} -> f(X^q) with f(x) = x^{q-1}
    fq_nmod_poly_compose_mod_preinv(T1, x_qm1,frob_X, fl,fl_inv,GF);
    // coeff at Y: X^{q^2-1} = (X^q)^{q-1} * X^{q-1}
    fq_nmod_poly_mulmod_preinv(x_q2m1, T1,x_qm1, fl,fl_inv,GF);
    // X^q = (X^q)^{q-1} * X^q
    fq_nmod_poly_mulmod_preinv(frob2_X, T1,frob_X, fl,fl_inv,GF);
    // T2 = c_0(x^q)
    fq_nmod_poly_compose_mod_preinv(T2, frob_Y_b,frob_X, fl,fl_inv,GF);
    // free coeff: c_0(x^q) + (x^q)^{q-1} * c_0(x)
    fq_nmod_poly_mulmod_preinv(T3, T1,frob_Y_b, fl,fl_inv,GF);
    fq_nmod_poly_add(frob2_Y_b, T2,T3, GF);

    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(T3, GF);
}


//
// helpers
//

static void schoof_x3_plus_a6(
    fq_nmod_poly_t res,
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    fq_nmod_poly_t T; fq_nmod_poly_init2(T, 4, GF);
    fq_nmod_set_ui(T->coeffs+3, 1,   GF);
    fq_nmod_set   (T->coeffs+0, a_6, GF);
    _fq_nmod_poly_set_length(T, 4, GF);

    if(fq_nmod_poly_degree(fl,GF) > 3) {
        fq_nmod_poly_swap(T, res, GF);
    } else {
        fq_nmod_poly_rem(res, T, fl, GF);
    }

    fq_nmod_poly_clear(T, GF);
}

//
// primes
//

static unsigned schoof_find_max_prime_index_needed(unsigned exp2) {
    const double logQ = 2 + 0.5*exp2; double log_prime_prod = 0;
    for(unsigned i = 0 ; i < KNOWN_PRIME_COUNT ; ++i) {
        log_prime_prod += log2(_prime[i]);
        if(log_prime_prod > logQ) return i;
    }
    assert(false && "not enough primes were generated");
    return 0;
}
