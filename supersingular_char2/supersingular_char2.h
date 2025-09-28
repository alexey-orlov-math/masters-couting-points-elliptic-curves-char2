#pragma once

#include <flint/fmpz.h>
#include <flint/fq_nmod.h>

// count points on the curve
// E: y^2 + a_3y = x^3 + a_4x + a_6
// assumes non-singular (that is a_3 != 0)
void count_points_supersingular_char2(
    fmpz_t res, const fq_nmod_t a_3, const fq_nmod_t a_4, const fq_nmod_t a_6, const fq_nmod_ctx_t GF
);
