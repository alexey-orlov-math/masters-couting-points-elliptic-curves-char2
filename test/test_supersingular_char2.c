#include "../supersingular_char2/supersingular_char2.h"

#include <stdio.h>
#include <assert.h>
#include <flint/nmod_poly.h>

//
// it is expected that you generate "expected" test results via gen_test_supersingular_char2_all.gp
//   $ gp -q gen_test_supersingular_char2_all.gp > test_supersingular_char2.h
//   we do not want to add this to the repo because file might get huge
//   also this is quite hopeless past 7 since the "results" header grows too large
// on the other hand we can always do a bruteforce algorithm, by enumerating all the (x,y) in (F_q)^2
//   this is quite slow but allow to do some tests without doing generation (this is quite hopeless past 5)
//

#define HAS_GENERATED_RESULTS 1

#if HAS_GENERATED_RESULTS
#include "test_supersingular_char2.h"
#endif

static inline void decode(nmod_poly_t poly, unsigned key) {
    nmod_poly_zero(poly);
    for(unsigned i = 0 ; key ; ++i, key >>= 1) {
        if(key & 0x1) nmod_poly_set_coeff_ui(poly, i, 1);
    }
}

static inline unsigned count_points_bruteforce(const fq_nmod_t a_3, const fq_nmod_t a_4, const fq_nmod_t a_6, fq_nmod_ctx_t GF) {
    const unsigned d = fq_nmod_ctx_degree(GF), N = 1u << d;

    nmod_poly_t X_poly, Y_poly; nmod_poly_init(X_poly, 2); nmod_poly_init(Y_poly, 2);
    fq_nmod_t X, Y; fq_nmod_init(X, GF); fq_nmod_init(Y, GF);
    fq_nmod_t T1, T2, T3; fq_nmod_init(T1, GF); fq_nmod_init(T2, GF); fq_nmod_init(T3, GF);

    unsigned ret = 1;
    for(unsigned i = 0 ; i < N ; ++i) {
        decode(X_poly, i); fq_nmod_set_nmod_poly(X, X_poly, GF);
        for(unsigned j = 0 ; j < N ; ++j) {
            decode(Y_poly, j); fq_nmod_set_nmod_poly(Y, Y_poly, GF);

            fq_nmod_pow_ui(T1, Y,2, GF);    // y^2
            fq_nmod_mul(T2, a_3,Y, GF);     // a_3 * y
            fq_nmod_add(T3, T1,T2, GF);     // y^2 + a_3 * y
            fq_nmod_pow_ui(T1, X,3, GF);    // x^3
            fq_nmod_add(T2, T1,T3, GF);     // y^2 + a_3 * y + x^3
            fq_nmod_mul(T3, a_4,X, GF);     // a_4*x
            fq_nmod_add(T1, T2,T3, GF);     // y^2 + a_3 * y + x^3 + a_4*x
            fq_nmod_add(T2, T1,a_6, GF);    // y^2 + a_3 * y + x^3 + a_4*x + a_6

            if(fq_nmod_is_zero(T2, GF))
                ++ret;
        }
    }

    nmod_poly_clear(X_poly); nmod_poly_clear(Y_poly);
    fq_nmod_clear(X, GF); fq_nmod_clear(Y, GF);
    fq_nmod_clear(T1, GF); fq_nmod_clear(T2, GF); fq_nmod_clear(T3, GF);

    return ret;
}


static inline void test_all_coeffs(unsigned d
#if HAS_GENERATED_RESULTS
    , const unsigned count_check[]
#endif
) {
    const unsigned N = 1u << d;
    fq_nmod_ctx_t GF; fq_nmod_ctx_init_ui(GF,2,d,"t");

    nmod_poly_t a_3_poly, a_4_poly, a_6_poly;
    fq_nmod_t a_3, a_4, a_6;

    nmod_poly_init(a_3_poly, 2); nmod_poly_init(a_4_poly, 2); nmod_poly_init(a_6_poly, 2);
    fq_nmod_init(a_3, GF); fq_nmod_init(a_4, GF); fq_nmod_init(a_6, GF);

#if HAS_GENERATED_RESULTS
    unsigned test_i = 0;
#endif

    fmpz_t point_count; fmpz_init(point_count);
    for(unsigned i = 1 ; i < N ; ++i) {
        decode(a_3_poly, i); fq_nmod_set_nmod_poly(a_3, a_3_poly, GF);
        for(unsigned j = 0 ; j < N ; ++j) {
            decode(a_4_poly, j); fq_nmod_set_nmod_poly(a_4, a_4_poly, GF);
            for(unsigned k = 0 ; k < N ; ++k) {
                decode(a_6_poly, k); fq_nmod_set_nmod_poly(a_6, a_6_poly, GF);

                count_points_supersingular_char2(point_count, a_3,a_4,a_6, GF);
            #if HAS_GENERATED_RESULTS
                assert(fmpz_get_ui(point_count) == count_check[test_i]);
                ++test_i;
            #else
                const unsigned expected = count_points_bruteforce(a_3,a_4,a_6, GF);
                const unsigned actual = (unsigned)fmpz_get_ui(point_count);
                assert(actual == expected);
            #endif
            }
        }
    }

    fq_nmod_clear(a_3, GF); fq_nmod_clear(a_4, GF); fq_nmod_clear(a_6, GF);
    nmod_poly_clear(a_3_poly); nmod_poly_clear(a_4_poly); nmod_poly_clear(a_6_poly);
    fq_nmod_ctx_clear(GF);
}

int main() {
#if HAS_GENERATED_RESULTS
    test_all_coeffs(2, point_count_check_2);
    test_all_coeffs(3, point_count_check_3);
    test_all_coeffs(4, point_count_check_4);
    test_all_coeffs(5, point_count_check_5);
    test_all_coeffs(6, point_count_check_6);
    test_all_coeffs(7, point_count_check_7);
#else
    test_all_coeffs(2);
    test_all_coeffs(3);
    test_all_coeffs(4);
    test_all_coeffs(5);
#endif

    printf("DONE!\n");


    return 0;
}

#include "../supersingular_char2/supersingular_char2.c"
