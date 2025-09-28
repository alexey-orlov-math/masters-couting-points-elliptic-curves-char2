//
// Schoof Algorithm internal header
//   we extract some implementation details in separate c-file for ease of reading
//   in here we gather prototypes for all the functions used by Schoof Algorithm
//

#pragma once
#include <flint/fmpz.h>
#include <flint/fq_nmod.h>
#include <flint/fq_nmod_poly.h>
#include <flint/ulong_extras.h>

//
// division polynomials
//

static void create_division_polynomials(
    unsigned N, fq_nmod_poly_struct div_poly[static N+1], const fq_nmod_t a_6, const fq_nmod_ctx_t GF
);
static void clear_division_polynomials(
    unsigned N, fq_nmod_poly_struct div_poly[static N+1], const fq_nmod_ctx_t GF
);

//
// calculation of X^q, X^{q^2}, Y^q, Y^{q^2}
//

// calculate X^q storing intermediates that can be used for calculating Y^q efficiently
static void schoof_compute_frobenius_X_storing_intermediates(
    fq_nmod_poly_t frob_X, unsigned exp_Q, fq_nmod_poly_struct X_pow[static exp_Q-1],
    const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
);
// calculate Y^q using intermediates from the calculation of X^q
// NB: we know that in characteristic 2 the y terms will cancel
// NB: but we still need x^{q-1} to compute phi^2 action, so we still generate it
static void schoof_compute_frobenius_Y_with_intermediates(
    fq_nmod_poly_t x_qm1, fq_nmod_poly_t frob_Y_b, unsigned exp_Q, const fq_nmod_poly_struct X_pow[static exp_Q-1],
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
);
// calculate X^q, Y^q together, without storing intermediates
// NB: we know that in characteristic 2 the y terms will cancel
// NB: but we still need x^{q-1} to compute phi^2 action, so we still generate it
static void schoof_compute_frobenius_XY(
    fq_nmod_poly_t frob_X, fq_nmod_poly_t x_qm1, fq_nmod_poly_t frob_Y_b, unsigned exp_Q,
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
);
// calculate X^{q^2}, Y^{q^2} together from X^q, Y^q using polynomial composition
static void schoof_compute_frobenius2_XY_composition(
    fq_nmod_poly_t frob2_X, fq_nmod_poly_t x_q2m1, fq_nmod_poly_t frob2_Y_b,
    const fq_nmod_poly_t frob_X, const fq_nmod_poly_t x_qm1, const fq_nmod_poly_t frob_Y_b,
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
);

//
// helpers
//

// we need x^3+a_6 in several places
// for primes 3,5,7 this is "problematic", since the modulo might be polynomial of degree <= 3
static void schoof_x3_plus_a6(
    fq_nmod_poly_t res,
    const fq_nmod_t a_6, const fq_nmod_poly_t fl, const fq_nmod_poly_t fl_inv, const fq_nmod_ctx_t GF
);

//
// primes: we need not that many primes (naive schoof quickly becomes hopeless)
//   so we just precalculate them an store in the table
// * we need Prod(l) > 4*sqrt(q) or sum[log(l)] > 2 + log2(q)/2 = 2 + n/2
// * the sum of log for primes below 2000 is ~ 2798.59: this is good enough for n <= 5593

#define KNOWN_PRIME_COUNT 303
static const unsigned _prime[KNOWN_PRIME_COUNT] = {
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107,
    109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233,
    239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373,
    379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
    521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659,
    661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823,
    827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983,
    991, 997, 1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069, 1087, 1091, 1093, 1097, 1103,
    1109, 1117, 1123, 1129, 1151, 1153, 1163, 1171, 1181, 1187, 1193, 1201, 1213, 1217, 1223, 1229, 1231, 1237, 1249,
    1259, 1277, 1279, 1283, 1289, 1291, 1297, 1301, 1303, 1307, 1319, 1321, 1327, 1361, 1367, 1373, 1381, 1399, 1409,
    1423, 1427, 1429, 1433, 1439, 1447, 1451, 1453, 1459, 1471, 1481, 1483, 1487, 1489, 1493, 1499, 1511, 1523, 1531,
    1543, 1549, 1553, 1559, 1567, 1571, 1579, 1583, 1597, 1601, 1607, 1609, 1613, 1619, 1621, 1627, 1637, 1657, 1663,
    1667, 1669, 1693, 1697, 1699, 1709, 1721, 1723, 1733, 1741, 1747, 1753, 1759, 1777, 1783, 1787, 1789, 1801, 1811,
    1823, 1831, 1847, 1861, 1867, 1871, 1873, 1877, 1879, 1889, 1901, 1907, 1913, 1931, 1933, 1949, 1951, 1973, 1979,
    1987, 1993, 1997, 1999,
};

static unsigned schoof_find_max_prime_index_needed(unsigned exp2);
