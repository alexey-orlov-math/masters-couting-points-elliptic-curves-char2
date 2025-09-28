#include "../agm/agm.h"

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/fmpz.h>
#include <flint/fq_nmod.h>
#include <flint/fq_nmod_embed.h>
#include <flint/nmod_poly.h>

//
// E: y^2 + xy = x^3 + t, where t is generator of F_{2^n} considered as a subfield of F_{2^{nk}}
// we can calculate trace trivially with "Subfield Curve" approach
//

static inline void test_subfield_curve(unsigned d, unsigned N) {
    fq_nmod_ctx_t GF2d; fq_nmod_ctx_init_ui(GF2d,2,d,"t");
    fmpz_t agm_trace; fmpz_init(agm_trace);
    fmpz_t agm_bivariate_trace; fmpz_init(agm_bivariate_trace);

    // subfield curve: t_0 = 2, t_1 = trace over F_{2^d}
    // we then have t_n[ext] = t_1*t_c[ur] - 2^d*t_p[rev]

    fmpz_t T_1,T_P,T_C; fmpz_init_set_ui(T_P,2); fmpz_init(T_1); fmpz_init(T_C);
    fmpz_t T1,T2; fmpz_init(T1); fmpz_init(T2);
    const unsigned q = 1u << d;

    // subfield curve init - we need trace over F_d
    {
        qadic_ctx_t agm_ctx; agm_create_qadic_context_conway(agm_ctx, d);

        nmod_poly_t a_6_poly; nmod_poly_init(a_6_poly, 2);
        nmod_poly_set_coeff_ui(a_6_poly, 1, 1);

        agm_frobenius_trace(T_1, a_6_poly, agm_ctx);
        fmpz_set(T_C, T_1);

        nmod_poly_clear(a_6_poly);
        qadic_ctx_clear(agm_ctx);
    }

    for(unsigned n = 2 ; n <= N ; ++n) {
        // subfield curve update
        fmpz_mul(T1, T_C,T_1); fmpz_mul_ui(T2, T_P,q);
        fmpz_set(T_P, T_C);
        fmpz_sub(T_C, T1,T2);

        fq_nmod_ctx_t GFn; fq_nmod_ctx_init_ui(GFn,2,d*n,"T");
        fq_nmod_t a_6; fq_nmod_init(a_6, GFn);

        fq_nmod_t gen_sub; fq_nmod_init(gen_sub, GF2d); nmod_poly_t minpoly; nmod_poly_init(minpoly, 2);
        fq_nmod_embed_gens(gen_sub, a_6, minpoly, GF2d, GFn);

        nmod_poly_t a_6_poly; nmod_poly_init(a_6_poly, 2);
        fq_nmod_get_nmod_poly(a_6_poly, a_6, GFn);

        qadic_ctx_t agm_ctx; agm_create_qadic_context(agm_ctx, d*n, fq_nmod_ctx_modulus(GFn));

        agm_frobenius_trace(agm_trace, a_6_poly, agm_ctx);
        assert(fmpz_equal(agm_trace, T_C));

        agm_bivariate_frobenius_trace(agm_bivariate_trace, a_6_poly, agm_ctx);
        assert(fmpz_equal(agm_bivariate_trace, T_C));

        nmod_poly_clear(a_6_poly); nmod_poly_clear(minpoly); fq_nmod_clear(gen_sub, GF2d); fq_nmod_clear(a_6, GFn);
        qadic_ctx_clear(agm_ctx); fq_nmod_ctx_clear(GFn);
    }

    fmpz_clear(agm_trace); fmpz_clear(agm_bivariate_trace);
    fmpz_clear(T1); fmpz_clear(T2); fmpz_clear(T_1); fmpz_clear(T_P); fmpz_clear(T_C);
    fq_nmod_ctx_clear(GF2d);
}

int main() {
    test_subfield_curve(3,50);
    test_subfield_curve(4,50);
    test_subfield_curve(5,50);
    test_subfield_curve(6,50);

    printf("DONE!\n");
    return 0;
}

#include "../agm/agm.c"
