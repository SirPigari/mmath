#include <mmath_internal.h>

bool overflow_flag = false;

bool mmath_is_zero(MNumber num) {
    return num.a == 0 && num.c == 0;
}

bool mmath_is_well_formed(MNumber num) {
    if (num.b <= 0 || num.d <= 0 || num.m <= 0) {
        return false;
    }

    if (mmath_gcd(num.a, num.b) != 1 || mmath_gcd(num.c, num.d) != 1) {
        return false;
    }

    if (mmath_gcd(num.n, num.m) != 1) {
        return false;
    }

    return true;
}

uint128_t mmath_uabs(int128_t value) {
    return value < 0 ? (uint128_t)0 - (uint128_t)value : (uint128_t)value;
}

int128_t mmath_abs(int128_t value) {
    if (value == INT128_MIN) {
        overflow_flag = true;
        return INT128_MAX;
    }
    return value < 0 ? (int128_t)(mmath_uabs(value)) : value;
}

int128_t mmath_gcd(int128_t a, int128_t b) {
    uint128_t x = mmath_uabs(a);
    uint128_t y = mmath_uabs(b);
    while (y != 0) {
        uint128_t t = x % y;
        x = y;
        y = t;
    }
    if (x > (uint128_t)INT128_MAX) {
        overflow_flag = true;
        return INT128_MAX;
    }
    return (int128_t)x;
}

int128_t mmath_lcm(int128_t a, int128_t b) {
    if (a == 0 || b == 0) {
        return 0;
    }

    uint128_t g  = mmath_uabs(mmath_gcd(a, b));
    uint128_t qa = mmath_uabs(a) / g;
    uint128_t ub = mmath_uabs(b);

    if (qa > (uint128_t)INT128_MAX / ub) {
        overflow_flag = true;
        return 0;
    }

    return (int128_t)(qa * ub);
}

double mmath_real_root(double x, int128_t m) {
    /* Odd m: the real root exists for negative x, so keep the sign. */
    double magnitude = pow(fabs(x), 1.0 / (double)m);
    return x < 0.0 ? -magnitude : magnitude;
}

void mmath_complex_pow(double re, double im, int128_t n, int128_t m,
                       double* out_re, double* out_im) {
    double exponent = (double)n / (double)m;
    double r = hypot(re, im);
    double theta = atan2(im, re);

    /* z^(n/m) = exp((n/m) * (ln r + i*theta)) = r^(n/m) * (cos(e*theta) + i*sin(e*theta)) */
    double mag = pow(r, exponent);
    double angle = exponent * theta;

    *out_re = mag * cos(angle);
    *out_im = mag * sin(angle);
}

double mmath_pow10(int128_t q) {
    double value = pow(10.0, (double)q);
    if (isinf(value)) {
        overflow_flag = true;
    }
    return value;
}

bool mmath_add_checked(int128_t x, int128_t y, int128_t* out) {
    if ((y > 0 && x > INT128_MAX - y) || (y < 0 && x < INT128_MIN - y)) return false;
    *out = x + y;
    return true;
}

bool mmath_sub_checked(int128_t x, int128_t y, int128_t* out) {
    if ((y < 0 && x > INT128_MAX + y) || (y > 0 && x < INT128_MIN + y)) return false;
    *out = x - y;
    return true;
}

bool mmath_mul_checked(int128_t x, int128_t y, int128_t* out) {
    if (x == 0 || y == 0) { *out = 0; return true; }
    bool neg = (x < 0) != (y < 0);
    uint128_t ux = mmath_uabs(x), uy = mmath_uabs(y);
    if (ux > (uint128_t)INT128_MAX / uy) return false;
    uint128_t mag = ux * uy;
    if (neg) {
        if (mag > (uint128_t)INT128_MAX + 1) return false;
        *out = (int128_t)(0 - mag);
    } else {
        if (mag > (uint128_t)INT128_MAX) return false;
        *out = (int128_t)mag;
    }
    return true;
}

bool mmath_pow10_checked(int128_t k, int128_t* out) {
    if (k < 0) return false;
    int128_t p = 1;
    for (int128_t i = 0; i < k; i++) {
        if (p > INT128_MAX / 10) return false;   /* stops after ~38 iterations */
        p *= 10;
    }
    *out = p;
    return true;
}

uint128_t mmath_ugcd(uint128_t x, uint128_t y) {
    while (y != 0) {
        uint128_t t = x % y;
        x = y;
        y = t;
    }
    return x;
}

bool mmath_rat_add(int128_t a, int128_t b, int128_t c, int128_t d, int128_t* n, int128_t* m) {
    /* a/b + c/d = (a*(d/g) + c*(b/g)) / ((b/g)*d) with g = gcd(b, d). */
    uint128_t g = mmath_ugcd((uint128_t)b, (uint128_t)d);
    int128_t bg = b / (int128_t)g;
    int128_t dg = d / (int128_t)g;

    int128_t t1, t2, num, den;
    if (!mmath_mul_checked(a, dg, &t1)) return false;
    if (!mmath_mul_checked(c, bg, &t2)) return false;
    if (!mmath_add_checked(t1, t2, &num)) return false;
    if (!mmath_mul_checked(bg, d, &den)) return false;

    if (num == 0) { *n = 0; *m = 1; return true; }
    uint128_t h = mmath_ugcd(mmath_uabs(num), (uint128_t)den);
    *n = num / (int128_t)h;
    *m = den / (int128_t)h;
    return true;
}

bool mmath_rat_mul(int128_t a, int128_t b, int128_t c, int128_t d, int128_t* n, int128_t* m) {
    if (a == 0 || c == 0) { *n = 0; *m = 1; return true; }

    uint128_t g1 = mmath_ugcd(mmath_uabs(a), (uint128_t)d);
    uint128_t g2 = mmath_ugcd(mmath_uabs(c), (uint128_t)b);
    int128_t an = a / (int128_t)g1, dn = d / (int128_t)g1;
    int128_t cn = c / (int128_t)g2, bn = b / (int128_t)g2;

    int128_t num, den;
    if (!mmath_mul_checked(an, cn, &num)) return false;
    if (!mmath_mul_checked(bn, dn, &den)) return false;
    *n = num;
    *m = den;
    return true;
}

bool mmath_rat_div(int128_t a, int128_t b, int128_t c, int128_t d, int128_t* n, int128_t* m) {
    /* (a/b) / (c/d) = (a/b) * (d/c). Move the sign of c onto the numerator. */
    if (c == 0 || c == INT128_MIN) return false;
    int128_t rn = c < 0 ? -d : d;
    int128_t rd = c < 0 ? -c : c;
    return mmath_rat_mul(a, b, rn, rd, n, m);
}

MResult num_result(MNumber v) {
    return (MResult){ .type = MMATH_NUMBER, .number = v, .flags = MMATH_FLAG_NONE };
}

 MResult err_result(MError e) {
    return (MResult){ .type = MMATH_ERROR, .error = e, .flags = MMATH_FLAG_NONE };
}

/* Builds a plain result a/b + c/d*i times 10^q, mapping a zero value to MMATH_ZERO. */
MResult plain_result(int128_t rn, int128_t rd, int128_t in, int128_t id, int128_t q) {
    if (rn == 0 && in == 0) return num_result(MMATH_ZERO);
    MNumber v = { rn, rd, in, id, 1, 1, q };
    return num_result(v);
}

bool is_plain(MNumber x) {
    return x.n == 1 && x.m == 1;
}

/* An operand is usable if it is zero or a plain value. Powers are not closed here. */
bool is_supported(MNumber x) {
    return mmath_is_zero(x) || is_plain(x);
}