#pragma once
#include <flint/fmpz.h>
#include <flint/fq_nmod.h>

// calculates the frobenius trace for Y^2 + XY = X^3 + a_6 over F_q with q power of two
void schoof_frobenius_trace(fmpz_t trace, const fq_nmod_t a_6, const fq_nmod_ctx_t GF);

