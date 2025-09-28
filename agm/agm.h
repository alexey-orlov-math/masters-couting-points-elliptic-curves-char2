#pragma once

#include <flint/fmpz.h>
#include <flint/nmod_poly.h>
#include <flint/qadic.h>

// calculates the frobenius trace for Y^2 + XY = X^3 + a_6 over F_q with q = 2^d
// assumes a_6 is not in F_4

void agm_create_qadic_context_conway(qadic_ctx_t ret, unsigned d);
void agm_create_qadic_context(qadic_ctx_t ret, unsigned d, const nmod_poly_t modulus);

void agm_frobenius_trace(fmpz_t res, const nmod_poly_t a_6, const qadic_ctx_t ZQ);
void agm_bivariate_frobenius_trace(fmpz_t res, const nmod_poly_t a_6, const qadic_ctx_t ZQ);
