#include "../agm/agm.h"

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/fmpz.h>
#include <flint/fq_nmod.h>
#include <flint/nmod_poly.h>

//
// it is expected that you generate "expected" test results via gen_test_trace_all.gp
//   $ gp -q gen_test_trace_all.gp > test_trace_all_small_n.h
//   we do not want to add this to the repo because file might get huge
//
#include "test_trace_all_small_n.h"

static inline void test_agm_n(unsigned d, const int trace_check[]) {
    const unsigned N = 1u << d;
    qadic_ctx_t ctx; agm_create_qadic_context_conway(ctx, d);
    fq_nmod_ctx_t GF; fq_nmod_ctx_init_ui(GF,2,d,"t");

    fmpz_t agm_trace; fmpz_init(agm_trace);
    fmpz_t agm_bivariate_trace; fmpz_init(agm_bivariate_trace);

    for(unsigned i = 1 ; i < N ; ++i) {
        nmod_poly_t a_6_poly; nmod_poly_init(a_6_poly, 2);
        for(unsigned j = 0, ii = i ; ii ; ++j, ii >>= 1) {
            if(ii & 0x1) nmod_poly_set_coeff_ui(a_6_poly, j, 1);
        }
        fq_nmod_t a_6; fq_nmod_init(a_6, GF); fq_nmod_set_nmod_poly(a_6, a_6_poly, GF);

        fq_nmod_t a_6_4; fq_nmod_init(a_6_4, GF);
        fq_nmod_pow_ui(a_6_4, a_6, 4, GF);

        if(!fq_nmod_equal(a_6, a_6_4, GF)) {
            agm_frobenius_trace(agm_trace, a_6_poly, ctx);
            assert(fmpz_get_si(agm_trace) == trace_check[i-1]);

            agm_bivariate_frobenius_trace(agm_bivariate_trace, a_6_poly, ctx);
            assert(fmpz_get_si(agm_bivariate_trace) == trace_check[i-1]);
        }

        nmod_poly_clear(a_6_poly); fq_nmod_clear(a_6, GF); fq_nmod_clear(a_6_4, GF);
    }

    fmpz_clear(agm_trace); fmpz_clear(agm_bivariate_trace);
    qadic_ctx_clear(ctx); fq_nmod_ctx_clear(GF);
}

int main() {
    test_agm_n(3,trace_check_3);
    test_agm_n(4,trace_check_4);
    test_agm_n(5,trace_check_5);
    test_agm_n(6,trace_check_6);
    test_agm_n(7,trace_check_7);
    test_agm_n(8,trace_check_8);
    test_agm_n(9,trace_check_9);
    test_agm_n(10,trace_check_10);
    test_agm_n(11,trace_check_11);
    test_agm_n(12,trace_check_12);
    test_agm_n(13,trace_check_13);
    test_agm_n(14,trace_check_14);
    test_agm_n(15,trace_check_15);

    printf("DONE!\n");
    return 0;
}

#include "../agm/agm.c"
