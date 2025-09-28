#include "../schoof_char2/schoof_char2.h"

#include <stdio.h>
#include <assert.h>
#include <flint/fmpz.h>
#include <flint/fq_nmod.h>
#include <flint/nmod_poly.h>

// thus test schoof point counting on the curve Y^2 + XY = X^3 + 1
// while in real life this should be done with subfield curves, it is a good test, since we can calculate
//   the answer in both ways and compare, and do so for a quite high exponent of 2

#define TEST_MAX_N 50

int main() {
    // subfield curve init: t0 = 2, t1 = -1 (trace over F_2)
    fmpz_t T_1, T_P, T_C; fmpz_init_set_si(T_1, -1); fmpz_init_set_ui(T_P, 2); fmpz_init_set_si(T_C, -1);
    fmpz_t T1,T2; fmpz_init(T1); fmpz_init(T2);

    fmpz_t trace; fmpz_init(trace);
    for(unsigned n = 2 ; n <= TEST_MAX_N ; ++n) {
        fq_nmod_ctx_t GF; fq_nmod_ctx_init_ui(GF,2,n,"t");
        fq_nmod_t a_6; fq_nmod_init(a_6, GF); fq_nmod_set_ui(a_6,1,GF);

        fmpz_mul(T1, T_C,T_1); fmpz_mul_ui(T2, T_P,2);
        fmpz_set(T_P, T_C);
        fmpz_sub(T_C, T1,T2);

        schoof_frobenius_trace(trace, a_6, GF);
        assert(fmpz_equal(trace, T_C));

        fq_nmod_clear(a_6, GF);
        fq_nmod_ctx_clear(GF);
    }

    fmpz_clear(trace); fmpz_clear(T1); fmpz_clear(T2); fmpz_clear(T_1); fmpz_clear(T_P); fmpz_clear(T_C);

    printf("DONE!\n");
    return 0;
}

#include "../schoof_char2/schoof_char2.c"
