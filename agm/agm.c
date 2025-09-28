#include "agm.h"
#include <assert.h>
#include <string.h>

void agm_create_qadic_context_conway(qadic_ctx_t ret, unsigned d) {
    fmpz_t P; fmpz_init_set_ui(P,2);

    assert(d > 2);
    const unsigned N = (d+1)/2 + 3;
    qadic_ctx_init(ret, P, d, 0,N, "t", PADIC_SERIES);

    fmpz_clear(P);
}

static inline void _qadic_ctx_init(
    qadic_ctx_t ctx, const nmod_poly_t modulus, const fmpz_t p, slong d, slong min, slong max, const char *var, enum padic_print_mode mode) {
    // NOTE: alas flint does not provide qadic context initialization with custom modulus
    // NOTE: i should probably try to make a pr for that, but for now we copy-pase code from normal init
    // NOTE:   just using provided modulus instead of a random/conway polynomial

    slong i, j;

    /* Find number of non-zero coefficients */
    ctx->len = 1;
    for (i = 0; i < d; i++)
    {
        if (modulus->coeffs[i])
            ++ctx->len;
    }

    ctx->a = _fmpz_vec_init(ctx->len);
    ctx->j = flint_malloc(ctx->len*sizeof(slong));

    /* Copy the polynomial */
    j = 0;
    for (i = 0; i < d; i++)
    {
        if (modulus->coeffs[i])
        {
            fmpz_set_si(ctx->a + j, modulus->coeffs[i]);
            ctx->j[j] = i;
            j++;
        }
    }

    fmpz_set_ui(ctx->a + j, 1);
    ctx->j[j] = d;

    /* Complete the initialisation of the context */
    padic_ctx_init(&ctx->pctx, p, min, max, mode);

    ctx->var = flint_malloc(strlen(var) + 1);
    strcpy(ctx->var, var);
}

void agm_create_qadic_context(qadic_ctx_t ret, unsigned d, const nmod_poly_t modulus) {
    fmpz_t P; fmpz_init_set_ui(P,2);

    assert(d > 2);
    const unsigned N = (d+1)/2 + 3;
    _qadic_ctx_init(ret, modulus, P, d, 0,N, "t", PADIC_SERIES);

    fmpz_clear(P);
}

// we need a special case for d=3: 4 > sqrt(8) hence our bound computation overshoots heavily
static inline void _agm_frobenius_trace_8(fmpz_t res, const nmod_poly_t a_6) {
    // it is easy to precompute trace for all a_6 in F_8 \ F_2
    // 1  for t, t^2, t^2 + t
    // -3 for t+1, t^2 + 1, t^2 + t + 1
    // note that we may assume a_6 is not 0,1
    // thus we need to check only for 1 being present
    if(nmod_poly_get_coeff_ui(a_6, 0))  fmpz_set_si(res, -3);
    else                                fmpz_one(res);
}

void agm_frobenius_trace(fmpz_t res, const nmod_poly_t a_6, const qadic_ctx_t ctx) {
    const unsigned d = qadic_ctx_degree(ctx);
    if(d == 3) {
        _agm_frobenius_trace_8(res, a_6);
        return;
    }

    const unsigned N = (d+1)/2 + 3;

    // 1 + 8*a_6
    qadic_t z; qadic_init2(z, 4);
    {
        const unsigned z_len = nmod_poly_length(a_6);
        padic_poly_fit_length(z, z_len);
        fmpz_set_ui(z->coeffs + 0, 1 + 8*nmod_poly_get_coeff_ui(a_6, 0));
        for(unsigned i = 1 ; i < z_len ; ++i) {
            const unsigned zi = nmod_poly_get_coeff_ui(a_6, i);
            if(zi) {
                assert(zi == 1);
                fmpz_set_ui(z->coeffs + i, 8);
            }
        }
        _padic_poly_set_length(z, z_len);
    }

    qadic_t T1, T2, T3;

    for(unsigned k = 5 ; k <= N; ++k) {
        qadic_init2(T1, k);
        const int sqrt_res = qadic_sqrt(T1, z, ctx);        // sqrt(zeta)
        assert(sqrt_res >= 1);

        qadic_init2(T2, k+1); qadic_one(T2);                // 1
        qadic_init2(T3, k+1); qadic_add(T3, T2, z, ctx);    // 1 + zeta
        assert(T3->val == 1);
        T3->val = 0;                                        // (1 + zeta) / 2

        qadic_inv(T2, T1, ctx);                             // 1 / sqrt(zeta)
        qadic_mul(T1, T2, T3, ctx);                         // (1 + zeta) / (2 * sqrt(zeta))
        padic_poly_swap(z, T1);

        qadic_clear(T1); qadic_clear(T2); qadic_clear(T3);
    }

    qadic_init2(T1, N+1); qadic_one(T1);                    // 1
    qadic_init2(T2, N+1); qadic_add(T2, T1, z, ctx);        // 1 + zeta
    assert(T2->val == 1);
    T2->val = 0;                                            // (1 + zeta) / 2

    qadic_init2(T3, N); qadic_inv(T3, T2, ctx);             // 2 / (1 + zeta)
    qadic_mul(T1, T3, z, ctx);                              // 2 * zeta / (1 + zeta)

    padic_t norm_p; padic_init2(norm_p, N-1); qadic_norm(norm_p, T1, ctx);
    qadic_clear(T1); qadic_clear(T2); qadic_clear(T3); qadic_clear(z);

    fmpz_t norm; fmpz_init(norm);
    padic_get_fmpz(norm, norm_p, &ctx->pctx);
    padic_clear(norm_p);

    {
        fmpz_t T1, T2, T3; fmpz_init(T1); fmpz_init(T2); fmpz_init(T3);

        fmpz_mul(T1, norm, norm);       // t^2

        fmpz_init_set_ui(T3,2);
        fmpz_pow_ui(T2, T3, d+2);       // 2^{d+2}

        if(fmpz_cmp(T1, T2) > 0) {
            fmpz_pow_ui(T2, T3, N-1);
            fmpz_sub(res, norm, T2);    // t - 2^{N-1}
        } else {
            fmpz_swap(res, norm);       // t
        }

        fmpz_clear(T1); fmpz_clear(T2); fmpz_clear(T3);
    }
}

void agm_bivariate_frobenius_trace(fmpz_t res, const nmod_poly_t a_6, const qadic_ctx_t ctx) {
    const unsigned d = qadic_ctx_degree(ctx);
    if(d == 3) {
        _agm_frobenius_trace_8(res, a_6);
        return;
    }

    const unsigned N = (d+1)/2 + 3;

    // 1 + 8*a_6, 1
    qadic_t a, b; qadic_init2(a, 4); qadic_init2(b, 4);
    {
        const unsigned a_len = nmod_poly_length(a_6);
        padic_poly_fit_length(a, a_len);
        fmpz_set_ui(a->coeffs + 0, 1 + 8*nmod_poly_get_coeff_ui(a_6, 0));
        for(unsigned i = 1 ; i < a_len ; ++i) {
            const unsigned ai = nmod_poly_get_coeff_ui(a_6, i);
            if(ai) {
                assert(ai == 1);
                fmpz_set_ui(a->coeffs + i, 8);
            }
        }
        _padic_poly_set_length(a, a_len);
        qadic_one(b);
    }

    qadic_t T1, T2, T3;
    for(unsigned k = 5 ; k <= N; ++k) {
        qadic_init2(T1, k+1);
        qadic_add(T1, a, b, ctx);
        assert(T1->val == 1);
        T1->val = 0;

        qadic_init2(T2, k+1);
        qadic_mul(T2, a, b, ctx);

        qadic_init2(T3, k+1);
        const int res = qadic_sqrt(T3, T2, ctx);
        assert(res >= 1);

        padic_poly_swap(a, T1);
        padic_poly_swap(b, T3);

        qadic_clear(T1); qadic_clear(T2); qadic_clear(T3);
    }

    qadic_init2(T1, N);
    qadic_add(T1, a, b, ctx);
    assert(T1->val == 1);
    T1->val = 0;

    qadic_init2(T2, N);
    qadic_inv(T2, T1, ctx);

    qadic_init2(T3, N);
    qadic_mul(T3, a, T2, ctx);

    padic_t norm_p; padic_init2(norm_p, N-1); qadic_norm(norm_p, T3, ctx);
    qadic_clear(T1); qadic_clear(T2); qadic_clear(T3); qadic_clear(a); qadic_clear(b);

    fmpz_t norm; fmpz_init(norm);
    padic_get_fmpz(norm, norm_p, &ctx->pctx);
    padic_clear(norm_p);

    {
        fmpz_t T1, T2, T3; fmpz_init(T1); fmpz_init(T2); fmpz_init(T3);

        fmpz_mul(T1, norm, norm);       // t^2

        fmpz_init_set_ui(T3,2);
        fmpz_pow_ui(T2, T3, d+2);       // 2^{d+2}

        if(fmpz_cmp(T1, T2) > 0) {
            fmpz_pow_ui(T2, T3, N-1);
            fmpz_sub(res, norm, T2);    // t - 2^N
        } else {
            fmpz_swap(res, norm);       // t
        }

        fmpz_clear(T1); fmpz_clear(T2); fmpz_clear(T3);
    }
}
