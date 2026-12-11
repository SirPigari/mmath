#ifndef MMATH_INTERNAL_H
#define MMATH_INTERNAL_H

#include <stdbool.h>
#include <math.h>
#include "mmath.h"

#if defined(__SIZEOF_INT128__)
    typedef unsigned __int128 uint128_t;
    #define INT128_MAX ((int128_t)(((uint128_t)1 << 127) - 1))
    #define INT128_MIN (-INT128_MAX - 1)
#elif defined(MMATH_USE_INT64)
    typedef uint64_t uint128_t;
    #define INT128_MAX ((int64_t)(((uint64_t)1 << 63) - 1))
    #define INT128_MIN (-INT128_MAX - 1)
#endif

#ifndef MMATH_MAX_Q
    #define MMATH_MAX_Q 4
#endif

extern bool overflow_flag;

bool      mmath_is_zero(MNumber num);
bool      mmath_is_well_formed(MNumber num);

int128_t  mmath_abs(int128_t value);
uint128_t mmath_uabs(int128_t value);
int128_t  mmath_gcd(int128_t a, int128_t b);
int128_t  mmath_lcm(int128_t a, int128_t b);

MResult   num_result(MNumber v);
MResult   err_result(MError e);
MResult   plain_result(int128_t rn, int128_t rd, int128_t in, int128_t id, int128_t q);
bool      is_plain(MNumber x);
bool      is_supported(MNumber x);

double    mmath_real_root(double x, int128_t m);
void      mmath_complex_pow(double re, double im, int128_t n, int128_t m,
                            double* out_re, double* out_im);
double    mmath_pow10(int128_t q);

bool      mmath_add_checked(int128_t x, int128_t y, int128_t* out);
bool      mmath_sub_checked(int128_t x, int128_t y, int128_t* out);
bool      mmath_mul_checked(int128_t x, int128_t y, int128_t* out);
bool      mmath_pow10_checked(int128_t k, int128_t* out);

uint128_t mmath_ugcd(uint128_t x, uint128_t y);
bool      mmath_rat_add(int128_t a, int128_t b, int128_t c, int128_t d, int128_t* n, int128_t* m);
bool      mmath_rat_mul(int128_t a, int128_t b, int128_t c, int128_t d, int128_t* n, int128_t* m);
bool      mmath_rat_div(int128_t a, int128_t b, int128_t c, int128_t d, int128_t* n, int128_t* m);

#endif /* MMATH_INTERNAL_H */
