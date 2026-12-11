#include <math.h>
#include <mmath_internal.h>

MResult mmath_normalize(MNumber num) {
    MResult result = { .type = MMATH_NUMBER, .flags = MMATH_FLAG_NONE };

    if (num.b == 0 || num.d == 0 || num.m == 0) {
        result.type = MMATH_ERROR;
        result.error = MMATH_ERROR_DIVISION_BY_ZERO;
        return result;
    }

    if (mmath_is_zero(num)) {
        result.number = MMATH_ZERO;
        return result;
    }

    if (num.b == INT128_MIN || num.d == INT128_MIN || num.m == INT128_MIN) {
        result.type = MMATH_ERROR;
        result.error = MMATH_ERROR_OVERFLOW;
        return result;
    }
    if (num.b < 0) { num.a = -num.a; num.b = -num.b; }
    if (num.d < 0) { num.c = -num.c; num.d = -num.d; }
    if (num.m < 0) { num.n = -num.n; num.m = -num.m; }

    overflow_flag = false;
    int128_t g;

    g = mmath_gcd(num.a, num.b);
    if (overflow_flag) goto gcd_overflow;
    if (g > 1) { num.a /= g; num.b /= g; }

    g = mmath_gcd(num.c, num.d);
    if (overflow_flag) goto gcd_overflow;
    if (g > 1) { num.c /= g; num.d /= g; }

    g = mmath_gcd(num.n, num.m);
    if (overflow_flag) goto gcd_overflow;
    if (g > 1) { num.n /= g; num.m /= g; }

    result.number = num;
    return result;

gcd_overflow:
    result.type = MMATH_ERROR;
    result.error = MMATH_ERROR_OVERFLOW;
    return result;
}

MApproximation mmath_approx(MNumber num) {
    MApproximation out = { 0.0, 0.0, MMATH_FLAG_NONE };

    if (mmath_is_zero(num)) {
        return out;
    }

    overflow_flag = false;

    double re = (double)num.a / (double)num.b;
    double im = (double)num.c / (double)num.d;
    if (isinf(re) || isinf(im)) {
        overflow_flag = true;
    }

    if (num.c == 0 && num.m % 2 != 0 && re < 0.0) {
        out.real = pow(mmath_real_root(re, num.m), (double)num.n);
    } else if (num.c == 0 && re >= 0.0) {
        out.real = pow(re, (double)num.n / (double)num.m);
    } else {
        mmath_complex_pow(re, im, num.n, num.m, &out.real, &out.imag);
    }

    double scale = mmath_pow10(num.q);
    out.real *= scale;
    out.imag *= scale;

    if (num.q != 0) {
        out.flags |= MMATH_FLAG_EXP_APPROXIMATION;
    }
    if (overflow_flag) {
        out.flags |= MMATH_FLAG_APPROX_OVERFLOW;
    }

    return out;
}