#include "schoof_char2.h"
#include "schoof_char2_internal.h"

#include <stdbool.h>
#include <assert.h>
#include <stdlib.h>

//
// Schoof algorihtm: compute R_n, Q_n for the scalar point multiplication
//

// Note that R_n has f_n^2 term. Whenever we need R_n, we will also need f_n^2 later
//   so adding this as input does not add extra code, and avoids recomputation of it
static inline void schoof_point_mul_R_n(
    fq_nmod_poly_t R_n, unsigned n, const fq_nmod_poly_t X,
    const fq_nmod_poly_t fnm1, const fq_nmod_poly_t fn2, const fq_nmod_poly_t fnp1,
    const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    assert(n > 0);
    if(n == 1) {
        fq_nmod_poly_set(R_n, X, GF);
        return;
    }

    const unsigned fl_deg = fq_nmod_poly_degree(fl, GF);

    fq_nmod_poly_t T1, T2, T3;
    fq_nmod_poly_init2(T1, fl_deg+1, GF); fq_nmod_poly_init2(T2, fl_deg+1, GF); fq_nmod_poly_init2(T3, fl_deg+1, GF);

    // R_n = x f_n^2 + f_{n-1}f_{n+1}
    fq_nmod_poly_mulmod_preinv(T2, fn2,X, fl,fl_inv,GF);            // x f_n^2
    fq_nmod_poly_mulmod_preinv(T3, fnm1,fnp1, fl,fl_inv,GF);        // f_{n-1} f_{n+1}
    fq_nmod_poly_add(R_n, T2,T3, GF);                               // x f_n^2 + f_{n-1}f_{n+1}

    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(T3, GF);
}

static inline void schoof_point_mul_Q_n(
    fq_nmod_poly_t Q_n, unsigned n, const fq_nmod_poly_t X,
    const fq_nmod_poly_t fnm2, const fq_nmod_poly_t fnm1, const fq_nmod_poly_t fn, const fq_nmod_poly_t fnp1,
    const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    assert(n > 0);
    if(n == 1) {
        // we are not using Q_n for n = 1 but nevertheless, x^2 is correct value
        // fq_nmod_poly_zero(Q_n, GF);
        fq_nmod_poly_powmod_ui_binexp_preinv(Q_n, X,2, fl,fl_inv,GF);    // x^2
        return;
    }

    const unsigned fl_deg = fq_nmod_poly_degree(fl, GF);

    fq_nmod_poly_t T1, T2, T3, T4;
    fq_nmod_poly_init2(T1, fl_deg+1, GF); fq_nmod_poly_init2(T2, fl_deg+1, GF); fq_nmod_poly_init2(T3, fl_deg+1, GF);

    // Q_n = x^2 f_{n-1} f_n f_{n+1} + f_{n-2} f_{n+1}^2
    fq_nmod_poly_powmod_ui_binexp_preinv(T1, X,2, fl,fl_inv,GF);    // x^2
    fq_nmod_poly_mulmod_preinv(T2, fnm1,T1, fl,fl_inv,GF);          // x^2 f_{n-1}
    fq_nmod_poly_mulmod_preinv(T3, fn,T2, fl,fl_inv,GF);            // x^2 f_{n-1} f_n
    fq_nmod_poly_mulmod_preinv(T1, T3,fnp1, fl,fl_inv,GF);          // x^2 f_{n-1} f_n f_{n+1}
    fq_nmod_poly_powmod_ui_binexp_preinv(T2, fnp1,2, fl,fl_inv,GF); // f_{n+1}^2
    fq_nmod_poly_mulmod_preinv(T3, T2,fnm2, fl,fl_inv,GF);          // f_{n-2} f_{n+1}^2
    fq_nmod_poly_add(Q_n, T1,T3, GF);                               // x^2 f_{n-1} f_n f_{n+1} + f_{n-2} f_{n+1}^2

    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(T3, GF);
}

//
// Schoof algorihtm: naive eigenvalue search
//

static inline unsigned schoof_find_frobenius_eigenvelue_mod_L(
    unsigned L, const fq_nmod_poly_t frob_X, unsigned exp_Q, const fq_nmod_poly_struct X_pow[static exp_Q-1],
    unsigned DPN, const fq_nmod_poly_struct div_poly[static DPN+1],
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
) {
    assert(fq_nmod_ctx_prime(GF) == 2); assert(fq_nmod_ctx_degree(GF) >= 2); assert(!fq_nmod_is_zero(a_6, GF));
    const unsigned fl_deg = fq_nmod_poly_degree(fl, GF);

    unsigned eigen_w_abs = 0;

    fq_nmod_poly_t eigen_G, eigen_G_inv; fq_nmod_poly_init(eigen_G, GF); fq_nmod_poly_init(eigen_G_inv, GF);
    fq_nmod_poly_t Rw, Qw; fq_nmod_poly_init2(Rw, fl_deg+1, GF); fq_nmod_poly_init(Qw, GF);
    fq_nmod_poly_t T1, T2, T3, T4;
    fq_nmod_poly_init2(T1, fl_deg+1, GF); fq_nmod_poly_init2(T2, fl_deg+1, GF);
    fq_nmod_poly_init2(T3, fl_deg+1, GF); fq_nmod_poly_init2(T4, fl_deg+1, GF);

    // check Frob(P)_x == ([w]P)_x
    // we have Frob(P)_x + ([w]P)_x = (x^q f_w^2 + R_w) / f_w^2
    for(unsigned w = 1, wn = L/2 ; w <= wn && !eigen_w_abs ; ++w) {
        const fq_nmod_poly_struct *fw = div_poly+(w), *fwp1 = div_poly+(w+1), *fwm1 = div_poly+(w-1);
        fq_nmod_poly_gen(T1, GF);                                       // x
        fq_nmod_poly_powmod_ui_binexp_preinv(T2, fw,2, fl,fl_inv,GF);   // f_w^2
        schoof_point_mul_R_n(Rw, w,T1, fwm1,T2,fwp1, fl,fl_inv,GF);     // R_w
        fq_nmod_poly_mulmod_preinv(T3, frob_X,T2, fl,fl_inv,GF);        // x^q f_w^2
        fq_nmod_poly_add(T1, Rw, T3, GF);

        if(fq_nmod_poly_is_zero(T1, GF)) {          // whole E[l] is eigenspace
            fq_nmod_poly_one(eigen_G, GF);          // it will fail check deg(g) == (l-1)/2, and continue with fl below
            eigen_w_abs = w;
        } else {                                    // check if we have common roots
            fq_nmod_poly_gcd(eigen_G, T1,fl, GF);   // g(x) = gcd(<..,>, fl)
            if(!fq_nmod_poly_is_one(eigen_G, GF))
                eigen_w_abs = w;
        }
    }

    unsigned ret = 0;

    // check if the search failed completely
    if(eigen_w_abs == 0)
        goto _done;

    // check if our eigenvalues are +w, -w
    if(fq_nmod_poly_degree(eigen_G, GF) == L-1) {
        ret = eigen_w_abs;
        goto _done;
    }

    // we need to compare y coordinates and for this we need both X^q and Y^q
    // if g == f_l (we set g = 0 in this case above), compute Y^q from X^q and intermediates
    // otherwise deg(g) == (l-1)/2 and we compute both X^q and Y^q modulo g
    const bool found_fl_factor = (2*fq_nmod_poly_degree(eigen_G, GF) == L-1);
    if(found_fl_factor) {
        fq_nmod_poly_reverse(eigen_G_inv, eigen_G, eigen_G->length, GF);
        fq_nmod_poly_inv_series_newton(eigen_G_inv, eigen_G_inv, eigen_G->length, GF);
    }
    const fq_nmod_poly_struct *ff = found_fl_factor ? eigen_G : fl;
    const fq_nmod_poly_struct *ff_inv = found_fl_factor ? eigen_G_inv : fl_inv;

    // if we have g an actual factor of fl, we also need to reduce division polynomials modulo g
    const fq_nmod_poly_struct *fwm2 = 0, *fwm1 = 0, *fw = 0, *fwp1 = 0;
    fq_nmod_poly_t fwm2_holder, fwm1_holder; fq_nmod_poly_init(fwm2_holder, GF); fq_nmod_poly_init(fwm1_holder, GF);
    fq_nmod_poly_t fw_holder, fwp1_holder; fq_nmod_poly_init(fw_holder, GF); fq_nmod_poly_init(fwp1_holder, GF);
    if(found_fl_factor) {
        if(eigen_w_abs >=2) { fq_nmod_poly_rem(fwm2_holder, div_poly+(eigen_w_abs-2), ff, GF); fwm2 = fwm2_holder; }
        if(eigen_w_abs >=1) { fq_nmod_poly_rem(fwm1_holder, div_poly+(eigen_w_abs-1), ff, GF); fwm1 = fwm1_holder; }
        fq_nmod_poly_rem(fw_holder,   div_poly+(eigen_w_abs+0), ff, GF); fw   = fw_holder;
        fq_nmod_poly_rem(fwp1_holder, div_poly+(eigen_w_abs+1), ff, GF); fwp1 = fwp1_holder;

        // NOTE: we need to reduce R_w modulo g (we use it later)
        fq_nmod_poly_rem(T1, Rw, ff, GF); fq_nmod_poly_swap(Rw, T1, GF);
    } else {
        if(eigen_w_abs >=2) { fwm2 = div_poly+(eigen_w_abs-2); }
        if(eigen_w_abs >=1) { fwm1 = div_poly+(eigen_w_abs-1); }
        fw = div_poly+(eigen_w_abs);
        fwp1 = div_poly+(eigen_w_abs+1);
    }

    fq_nmod_poly_t x_q, x_qm1, y_b; fq_nmod_poly_init(x_q, GF); fq_nmod_poly_init(x_qm1, GF); fq_nmod_poly_init(y_b, GF);

    if(found_fl_factor)
        schoof_compute_frobenius_XY(x_q, x_qm1, y_b, exp_Q, a_6,ff,ff_inv,GF);
    else {
        fq_nmod_poly_set(x_q, frob_X, GF);
        schoof_compute_frobenius_Y_with_intermediates(x_qm1,y_b, exp_Q,X_pow, a_6,ff,ff_inv,GF);
    }

    // check Frob(P)_y == ([w]P)_y
    if(eigen_w_abs > 1) {
        // for n > 1: Frob(P)_y + ([w]P)_y = (x b f_w^3 + x R_w f_w + Q_w) / x f_w^3
        fq_nmod_poly_gen(T1, GF);
        schoof_point_mul_Q_n(Qw, eigen_w_abs,T1, fwm2,fwm1,fw,fwp1, ff,ff_inv,GF);
        fq_nmod_poly_powmod_ui_binexp_preinv(T1, fw,3, ff,ff_inv,GF);   // f_w^3
        fq_nmod_poly_mulmod_preinv(T2, y_b,T1, ff,ff_inv,GF);           // b f_w^3
        fq_nmod_poly_mulmod_preinv(T3, Rw,fw, ff,ff_inv,GF);            // R_w f_w
        fq_nmod_poly_add(T4, T2,T3, GF);                                // b f_w^3 + R_w f_w
        fq_nmod_poly_gen(T2, GF);                                       // x
        fq_nmod_poly_mulmod_preinv(T3, T2,T4, ff,ff_inv,GF);            // x b f_w^3 + x R_w f_w
        fq_nmod_poly_add(T1, T3,Qw, GF);                                // x b f_w^3 + x R_w f_w + Q_w
    } else {
        // for n = 1: Frob(P)_y + ([w]P)_y = b
        fq_nmod_poly_set(T1, y_b, GF);
    }

    ret = fq_nmod_poly_is_zero(T1, GF) ? eigen_w_abs : L - eigen_w_abs;

    fq_nmod_poly_clear(x_q, GF); fq_nmod_poly_clear(x_qm1, GF); fq_nmod_poly_clear(y_b, GF);
    fq_nmod_poly_clear(fwm2_holder, GF); fq_nmod_poly_clear(fwm1_holder, GF);
    fq_nmod_poly_clear(fw_holder, GF); fq_nmod_poly_clear(fwp1_holder, GF);

_done:
    fq_nmod_poly_clear(Rw, GF); fq_nmod_poly_clear(Qw, GF);
    fq_nmod_poly_clear(eigen_G, GF); fq_nmod_poly_clear(eigen_G_inv, GF);
    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(T3, GF); fq_nmod_poly_clear(T4, GF);

    return ret;
}

//
// Schoof algorithm: trace modulo prime l
//

static unsigned schoof_frobenius_trace_mod_L(
    unsigned L, const fmpz_t Q,
    unsigned DPN, const fq_nmod_poly_struct div_poly[static DPN+1], const fq_nmod_t a_6, const fq_nmod_ctx_t GF
) {
    assert(fq_nmod_ctx_prime(GF) == 2); assert(fq_nmod_ctx_degree(GF) >= 2); assert(!fq_nmod_is_zero(a_6, GF));

    unsigned ret = ~0;

    const unsigned Ql = fmpz_fdiv_ui(Q,L);
    const fq_nmod_poly_struct* fl = div_poly + L;
    const unsigned fl_deg = fq_nmod_poly_degree(fl, GF);

    fq_nmod_poly_t fl_inv; fq_nmod_poly_init2(fl_inv, fl_deg+1, GF);
    fq_nmod_poly_reverse(fl_inv, fl, fl->length, GF);
    fq_nmod_poly_inv_series_newton(fl_inv, fl_inv, fl->length, GF);

    fq_nmod_poly_t frob_X, frob2_X, x_qm1, x_q2m1, frob_Y_b, frob2_Y_b;
    fq_nmod_poly_init2(frob_X, fl_deg+1, GF); fq_nmod_poly_init2(frob2_X, fl_deg+1, GF);
    fq_nmod_poly_init2(x_q2m1, fl_deg+1, GF); fq_nmod_poly_init2(x_qm1, fl_deg+1, GF);
    fq_nmod_poly_init2(frob_Y_b, fl_deg+1, GF); fq_nmod_poly_init2(frob2_Y_b, fl_deg+1, GF);

    // we start with calculating X^q, storing X^{2^m-2} that will be needed for Y^q
    const unsigned exp_Q = fq_nmod_ctx_degree(GF); assert(exp_Q > 1);
    fq_nmod_poly_struct* X_pow = malloc(sizeof(fq_nmod_poly_struct[exp_Q-1]));
    for(unsigned i = 0, in = exp_Q-1 ; i < in ; ++i) fq_nmod_poly_init2(X_pow + i, fl_deg+1, GF);

    // try to find an eigenvalue
    schoof_compute_frobenius_X_storing_intermediates(frob_X, exp_Q,X_pow, fl,fl_inv,GF);
    const unsigned w = schoof_find_frobenius_eigenvelue_mod_L(L, frob_X, exp_Q, X_pow, DPN,div_poly,a_6,fl,fl_inv,GF);

    // if we didn't find eigenvalue, we need to compute Y^q
    if(w == 0) {
        schoof_compute_frobenius_Y_with_intermediates(x_qm1,frob_Y_b, exp_Q,X_pow, a_6,fl,fl_inv,GF);
    }

    // we can free intermediate powers of X
    for(unsigned i = 0, in = exp_Q-1 ; i < in ; ++i) fq_nmod_poly_clear(X_pow + i, GF);
    free(X_pow);

    // if we have found eigenvalue we are done
    if(w > 0) {
        ret = (w + Ql*n_invmod(w,L)) % L;
        goto _done_eigen;
    }

    // calculate Frobenius square
    schoof_compute_frobenius2_XY_composition(frob2_X,x_q2m1,frob2_Y_b, frob_X,x_qm1,frob_Y_b, a_6,fl,fl_inv,GF);

    //
    // LHS
    //

    fq_nmod_poly_t T1, T2, T3, T4, T5, T6;
    fq_nmod_poly_init2(T1, fl_deg+1, GF); fq_nmod_poly_init2(T2, fl_deg+1, GF); fq_nmod_poly_init2(T3, fl_deg+1, GF);
    fq_nmod_poly_init2(T4, fl_deg+1, GF); fq_nmod_poly_init2(T5, fl_deg+1, GF); fq_nmod_poly_init2(T6, fl_deg+1, GF);

    // we will need f_{q-2}, f_{q-1}, f_q, f_{q+1} to compute [q]P
    // we also compute f_q^2 immediately since it is needed both for R_q and for common denominator
    const fq_nmod_poly_struct *fqm2 = Ql > 1 ? div_poly+(Ql-2) : 0, *fqm1 = div_poly+(Ql-1);
    const fq_nmod_poly_struct *fq = div_poly+(Ql), *fqp1 = div_poly+(Ql+1);
    fq_nmod_poly_t fq2; fq_nmod_poly_init(fq2, GF);
    fq_nmod_poly_powmod_ui_binexp_preinv(fq2, fq,2, fl,fl_inv,GF);  // f_q^2

    // first we need to compute x^{q^2} and ([q]P)_x to do a check for Frob^2(P) = \pm [q]P
    fq_nmod_poly_t Rq, Qq; fq_nmod_poly_init(Rq, GF); fq_nmod_poly_init(Qq, GF);
    fq_nmod_poly_gen(T1, GF);
    schoof_point_mul_R_n(Rq, Ql,T1, fqm1,fq2,fqp1, fl,fl_inv,GF);
    schoof_point_mul_Q_n(Qq, Ql,T1, fqm2,fqm1,fq,fqp1, fl,fl_inv,GF);

    // zeta_x: polynomial we acquire comparing points by adding x coordinates
    fq_nmod_poly_t zeta_x; fq_nmod_poly_init(zeta_x, GF);
    fq_nmod_poly_mulmod_preinv(T2, frob2_X,fq2, fl,fl_inv,GF);  // x^{q^2} f_q^2
    fq_nmod_poly_add(zeta_x, Rq,T2, GF);                        // x^{q^2} f_q^2 + R_q

    fq_nmod_poly_gcd(T1, zeta_x,fl, GF);
    if(!fq_nmod_poly_is_one(T1, GF)) {  // we have found a point giving zero
        ret = 0;
        goto _done_tau0;
    }

    // we proceed with LHS calculation
    //
    // LHS_x
    // we compute lambda = y/x + LN(x)/LD(x)
    // then we have   lambda + lambda^2 = (y2 + xy)/x^2 + LN(x)^2/LD(x)^2 + LN(x)/LD(x)
    //                                  = (x^3 + a_6)/x^2 + LN(x)^2/LD(x)^2 + LN(x)/LD(x)

    fq_nmod_poly_t LHS_X_numer, LHS_X_denom, LHS_Y_numer, LHS_Y_denom, lambda_numer, lambda_denom, mu_numer;
    fq_nmod_poly_init2(LHS_X_numer, fl_deg+1, GF); fq_nmod_poly_init2(LHS_X_denom, fl_deg+1, GF);
    fq_nmod_poly_init2(LHS_Y_numer, fl_deg+1, GF); fq_nmod_poly_init2(LHS_Y_denom, fl_deg+1, GF);
    fq_nmod_poly_init2(lambda_numer, fl_deg+1, GF); fq_nmod_poly_init2(lambda_denom, fl_deg+1, GF);
    fq_nmod_poly_init2(mu_numer, fl_deg+1, GF);

    if(Ql > 1) {
        fq_nmod_poly_gen(T5, GF);                                       // x
        fq_nmod_poly_mulmod_preinv(T6, T5,fq, fl,fl_inv,GF);            // x f_q

        // LN = x f_n (b_2 f_n^2 + R_n) + Q_n
        fq_nmod_poly_mulmod_preinv(T4, fq2,frob2_Y_b, fl,fl_inv,GF);    // b_2 f_q^2
        fq_nmod_poly_add(T3, T4,Rq, GF);                                // b_2 f_q^2 + R_q
        fq_nmod_poly_mulmod_preinv(T2, T3,T6, fl,fl_inv,GF);            // x f_q (b_2 f_q^2 + R_q)
        fq_nmod_poly_add(lambda_numer, T2,Qq, GF);                      // x f_q (b_2 f_q^2 + R_q) + Q_q

        // LD = x f_n (x^{q^2} f_n^2 + R_n)
        fq_nmod_poly_mulmod_preinv(T4, fq2,frob2_X, fl,fl_inv,GF);      // x^{q^2} f_n^2
        fq_nmod_poly_add(T3, T4,Rq, GF);                                // x^{q^2} f_n^2 + R_n
        fq_nmod_poly_mulmod_preinv(lambda_denom, T3,T6, fl,fl_inv,GF);  // x f_q (x^{q^2} f_n^2 + R_n)
    } else {
        // LN = b_2 f_n^2 = b_2
        fq_nmod_poly_set(lambda_numer, frob2_Y_b, GF);  // b_2

        // LD = x^{q^2} f_n^2 + R_n = x^{q^2} + R_n [ = x^{q^2} + x]
        fq_nmod_poly_add(lambda_denom, frob2_X,Rq, GF);                    // x^{q^2} + R_n
    }

    // now we collect lambda^2 + lambda
    // we bring to the common denominator ignoring the fact that x^2 is common to both
    fq_nmod_poly_mulmod_preinv(T6, lambda_numer,lambda_denom, fl,fl_inv,GF);    // LN LD
    fq_nmod_poly_powmod_ui_binexp_preinv(T4, lambda_numer,2, fl,fl_inv,GF);     // LN^2
    fq_nmod_poly_add(T1, T4,T6, GF);                                            // LN^2 + LN LD
    fq_nmod_poly_powmod_ui_binexp_preinv(T2, lambda_denom,2, fl,fl_inv,GF);     // LD^2
    // now LN(x)^2/LD(x)^2 + LN(x)/LD(x) = T1 / T2

    schoof_x3_plus_a6(T3, a_6, fl,fl_inv,GF);                       // y^2 + xy = x^3 + a_6
    fq_nmod_poly_gen(T5, GF);                                       // x
    fq_nmod_poly_powmod_ui_binexp_preinv(T4, T5,2, fl,fl_inv,GF);   // x^2
    // now y^2/x^2 + y/x = T3 / T4

    fq_nmod_poly_mulmod_preinv(T5, T1,T4, fl,fl_inv,GF);
    fq_nmod_poly_mulmod_preinv(T6, T2,T3, fl,fl_inv,GF);
    fq_nmod_poly_add(T1, T5,T6, GF);
    fq_nmod_poly_mulmod_preinv(T6, T2,T4, fl,fl_inv,GF);
    fq_nmod_poly_swap(T2, T6, GF);
    // now lambda^2+lambda = T1 / T2

    // x_1 + x_2 = zeta_x / f_q^2
    // and we compute lambda^2+lambda + x_1 + x_2
    fq_nmod_poly_mulmod_preinv(T4, T1,fq2, fl,fl_inv,GF);
    fq_nmod_poly_mulmod_preinv(T5, zeta_x,T2, fl,fl_inv,GF);
    fq_nmod_poly_add(LHS_X_numer, T4,T5, GF);
    fq_nmod_poly_mulmod_preinv(LHS_X_denom, T2,fq2, fl,fl_inv,GF);

    // LHS_y

    // mu = ( Frob^2(P)_x [q]P_y + Frob^2(P)_y [q]P_x ) / ( Frob^2(P)_x + [q]P_x )
    // in the formulae in the paper we can see that denom(lambda) = x * denom(mu)
    //   NOTE: actually denom(lambda) = denom(mu) because x | Q_q, but we skip reducing fractions
    // thus we will compute numer(mu) as in the paper, and later we use
    // numer(mu) / denom(mu) = x * numer(mu) / denom(lambda)
    // this way bringing fractions to common denominator is way simpler
    if(Ql > 1) {
        fq_nmod_poly_mulmod_preinv(T1, fq,Rq, fl,fl_inv,GF);            // f_q R_q
        fq_nmod_poly_add(T2, frob2_X,frob2_Y_b, GF);                    // x^q + b_2
        fq_nmod_poly_mulmod_preinv(T3, T1,T2, fl,fl_inv,GF);            // f_q R_q (x^q + b_2)
        fq_nmod_poly_mulmod_preinv(T4, x_q2m1,Qq, fl,fl_inv,GF);        // x^{q^2-1} Q_q
        fq_nmod_poly_add(mu_numer, T4,T3, GF);                          // f_q R_q (x^q + b_2) + x^{q^2-1} Q_q
    } else {
        fq_nmod_poly_set(mu_numer, frob2_Y_b, GF);   // b_2
    }

    // LHS_Y = (lambda + 1)LHS_X + mu = (LN/LD + 1)LHS_X + (x MN)/LD =
    //       = (LN + LD)/LD * LHS_XN / LHS_XD + (x MN)/LD
    //       = ( (LN + LD) LHS_XN + x MN LHS_XD ) / (LD LHS_XD)
    fq_nmod_poly_add(T1, lambda_numer,lambda_denom, GF);                // LN + LD
    fq_nmod_poly_mulmod_preinv(T2, T1,LHS_X_numer, fl,fl_inv,GF);       // (LN + LD) * LHS_XN
    fq_nmod_poly_mulmod_preinv(T3, mu_numer,LHS_X_denom, fl,fl_inv,GF); // MN * LHS_XD
    fq_nmod_poly_gen(T1, GF);                                           // x
    fq_nmod_poly_mulmod_preinv(T4, T1,T3, fl,fl_inv,GF);                // x * MN * LHS_XD
    fq_nmod_poly_add(LHS_Y_numer, T2,T4, GF);                           //  (LN + LD) * LHS_XN + x * MN * LHS_XD
    fq_nmod_poly_mulmod_preinv(LHS_Y_denom, lambda_denom,LHS_X_denom, fl,fl_inv,GF);    // LD * LHS_XD

    //
    // Schoof iteration
    //

    unsigned tau = 0;

    // [tau]Frob(P) candidate
    fq_nmod_poly_t wX, wY; fq_nmod_poly_init2(wX, fl_deg+1, GF); fq_nmod_poly_init2(wY, fl_deg+1, GF);

    // we need q-th powers: we will do a rolling update
    fq_nmod_poly_t fwm2, fwm1, fw, fwp1;
    fq_nmod_poly_init2(fwm2, fl_deg+1, GF); fq_nmod_poly_zero(fwm2, GF);
    fq_nmod_poly_init2(fwm1, fl_deg+1, GF); fq_nmod_poly_zero(fwm1, GF);
    fq_nmod_poly_init2(fw, fl_deg+1, GF);   fq_nmod_poly_zero(fw, GF);
    fq_nmod_poly_init2(fwp1, fl_deg+1, GF); fq_nmod_poly_one(fwp1, GF);

    for(unsigned w = 1, wn = L/2 ; w <= wn && !tau ; ++w) {
        fq_nmod_poly_swap(fwm2, fwm1, GF);
        fq_nmod_poly_swap(fwm1, fw, GF);
        fq_nmod_poly_swap(fw,   fwp1, GF);
        fq_nmod_poly_powmod_fmpz_binexp_preinv(fwp1, div_poly+(w+1),Q, fl,fl_inv,GF);

        fq_nmod_poly_powmod_ui_binexp_preinv(T1, fw,2, fl,fl_inv,GF);   // f_w^{2q}
        schoof_point_mul_R_n(wX, w,frob_X, fwm1,T1,fwp1, fl,fl_inv,GF); // numer ([w]P)_x = R_w^q

        // bring to common denominator and compare
        fq_nmod_poly_mulmod_preinv(T4, LHS_X_numer,T1, fl,fl_inv,GF);
        fq_nmod_poly_mulmod_preinv(T5, wX,LHS_X_denom, fl,fl_inv,GF);
        fq_nmod_poly_add(T1, T4,T5, GF);

        if(fq_nmod_poly_is_zero(T1, GF))
            tau = w;
    }
    assert(tau);


    // determine sign
    // if LHS_y == ([tau]P)_y (that is LHS_y + ([tau]P)_y = 0 mod fl) then we have plus sign, otherwise minus

    // ([tau]Frob(P))_y
    // note that we ignore terms involving y variable since they will cancel (see paper)
    // for tau > 1 we will keep the denominator x^q f_w^{3q}, to simplify our lives
    // otherwise (tau = 1) we have wY = b_1
    // we set wY to the numerator and T1 to the denominator
    if(tau > 1) {
        schoof_point_mul_Q_n(T1, tau,frob_X, fwm2,fwm1,fw,fwp1, fl,fl_inv,GF);  // Q_w^q
        fq_nmod_poly_add(T2, frob_Y_b,frob_X, GF);                              // b_1 + x^q
        fq_nmod_poly_mulmod_preinv(T3, fw,wX, fl,fl_inv,GF);                    // f_w^{q} R_w^q [R_w^q = wX]
        fq_nmod_poly_mulmod_preinv(T4, T2,T3, fl,fl_inv,GF);                    // (b_1 + x^q) f_w^{q} R_w^q
        fq_nmod_poly_add(wY, T1,T4, GF);                                        // (b_1 + x^q) f_w^{q} R_w^q + Q_w^q

        // bring to common denominator and compare with zero
        fq_nmod_poly_powmod_ui_binexp_preinv(T2, fw,3, fl,fl_inv,GF);           // f_w^{3q}
        fq_nmod_poly_mulmod_preinv(T1, T2,frob_X, fl,fl_inv,GF);                // RHS_denom = x^q f_w^{3q}
    } else {
        fq_nmod_poly_set(wY, frob_Y_b, GF); // b_1
        fq_nmod_poly_one(T1, GF);           // 1
    }

    // bring to common denominator and compare with zero
    fq_nmod_poly_mulmod_preinv(T2, LHS_Y_numer,T1, fl,fl_inv,GF);           // LHS_numer * RHS_denom
    fq_nmod_poly_mulmod_preinv(T3, LHS_Y_denom,wY, fl,fl_inv,GF);           // LHS_denom * RHS_numer
    fq_nmod_poly_add(T4, T2,T3, GF);                                        // sum numerator

    ret = fq_nmod_poly_is_zero(T4, GF) ? tau : L - tau;

    fq_nmod_poly_clear(fwm2, GF); fq_nmod_poly_clear(fwm1, GF);
    fq_nmod_poly_clear(fw, GF); fq_nmod_poly_clear(fwp1, GF);
    fq_nmod_poly_clear(wX, GF); fq_nmod_poly_clear(wY, GF);
    fq_nmod_poly_clear(LHS_X_numer, GF); fq_nmod_poly_clear(LHS_X_denom, GF);
    fq_nmod_poly_clear(LHS_Y_numer, GF); fq_nmod_poly_clear(LHS_Y_denom, GF);
    fq_nmod_poly_clear(lambda_numer, GF); fq_nmod_poly_clear(lambda_denom, GF); fq_nmod_poly_clear(mu_numer, GF);

_done_tau0:
    fq_nmod_poly_clear(Rq, GF); fq_nmod_poly_clear(Qq, GF); fq_nmod_poly_clear(fq2, GF);
    fq_nmod_poly_clear(zeta_x, GF);
    fq_nmod_poly_clear(T1, GF); fq_nmod_poly_clear(T2, GF); fq_nmod_poly_clear(T3, GF);
    fq_nmod_poly_clear(T4, GF); fq_nmod_poly_clear(T5, GF); fq_nmod_poly_clear(T6, GF);

_done_eigen:
    fq_nmod_poly_clear(fl_inv, GF);
    fq_nmod_poly_clear(frob_X, GF); fq_nmod_poly_clear(frob2_X, GF);
    fq_nmod_poly_clear(x_qm1, GF); fq_nmod_poly_clear(x_q2m1, GF);
    fq_nmod_poly_clear(frob_Y_b, GF); fq_nmod_poly_clear(frob2_Y_b, GF);

    return ret;
}

//
// Schoof Algorithm driver
//   calculates trace modulo enough primes and gather result with CRT
//

void schoof_frobenius_trace(fmpz_t trace, const fq_nmod_t a_6, const fq_nmod_ctx_t GF) {
    assert(fq_nmod_ctx_prime(GF) == 2); assert(fq_nmod_ctx_degree(GF) >= 2); assert(!fq_nmod_is_zero(a_6, GF));

    fmpz_t Q; fmpz_init(Q); fq_nmod_ctx_order(Q, GF);

    // count how many primes do we need
    const unsigned max_prime_index = schoof_find_max_prime_index_needed(fq_nmod_ctx_degree(GF));
    const unsigned prime_count = max_prime_index + 1;

    // generate division polynomials
    // for computing trace modulo l we need l-th division polynomial (we operate modulo f[l])
    // and we never need division polynomials of bigger index
    const unsigned DPN = _prime[max_prime_index];
    fq_nmod_poly_struct div_poly[DPN+1];
    create_division_polynomials(DPN, div_poly, a_6, GF);

    mp_limb_t* l       = calloc(prime_count, sizeof(mp_limb_t));
    mp_limb_t* t_mod_l = calloc(prime_count, sizeof(mp_limb_t));

    l[0] = 2; t_mod_l[0] = 1; // non-supersingular curve
    for(unsigned i = 1 ; i < prime_count ; ++i) {
        l[i] = _prime[i];
        t_mod_l[i] = schoof_frobenius_trace_mod_L(_prime[i], Q, DPN,div_poly,a_6,GF);
    }

    fmpz_comb_t comb; fmpz_comb_temp_t comb_temp;
    fmpz_comb_init(comb, l, prime_count); fmpz_comb_temp_init(comb_temp, comb);

    fmpz_multi_CRT_ui(trace, t_mod_l, comb, comb_temp, 1);

    fmpz_comb_temp_clear(comb_temp); fmpz_comb_clear(comb);
    free(l); free(t_mod_l);
    clear_division_polynomials(DPN, div_poly, GF);
    fmpz_clear(Q);
}

#include "schoof_char2_internal.c"
