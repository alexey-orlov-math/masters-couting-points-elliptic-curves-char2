#include "../schoof_char2/schoof_char2.h"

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

static inline void test_schoof_n(unsigned d, const int trace_check[]) {
    const unsigned N = 1u << d;
    fq_nmod_ctx_t ctx; fq_nmod_ctx_init_ui(ctx,2,d,"t");
    fmpz_t trace; fmpz_init(trace);

    for(unsigned i = 1 ; i < N ; ++i) {
        nmod_poly_t a_6_poly; nmod_poly_init(a_6_poly, 2);
        for(unsigned j = 0, ii = i ; ii ; ++j, ii >>= 1) {
            if(ii & 0x1) nmod_poly_set_coeff_ui(a_6_poly, j, 1);
        }
        fq_nmod_t a_6; fq_nmod_init(a_6, ctx); fq_nmod_set_nmod_poly(a_6, a_6_poly, ctx);

        schoof_frobenius_trace(trace, a_6, ctx);
        assert(fmpz_get_si(trace) == trace_check[i-1]);

        nmod_poly_clear(a_6_poly); fq_nmod_clear(a_6, ctx);
    }

    fmpz_clear(trace); fq_nmod_ctx_clear(ctx);
}

int main() {
    test_schoof_n(3,trace_check_3);
    test_schoof_n(4,trace_check_4);
    test_schoof_n(5,trace_check_5);
    test_schoof_n(6,trace_check_6);
    test_schoof_n(7,trace_check_7);
    test_schoof_n(8,trace_check_8);
    test_schoof_n(9,trace_check_9);
    test_schoof_n(10,trace_check_10);
    test_schoof_n(11,trace_check_11);
    test_schoof_n(12,trace_check_12);


    printf("DONE!\n");
    return 0;
}

#include "../schoof_char2/schoof_char2.c"
