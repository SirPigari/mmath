#include <stdio.h>
#include <string.h>
#include <mmath_internal.h>

#define UMAX ((uint128_t)0 - 1)

static bool copy_out_to(char* buffer, size_t buffer_size, const char* s) {
    int written = snprintf(buffer, buffer_size, "%s", s);
    return written >= 0 && (size_t)written < buffer_size;
}

static bool put(char** p, size_t* rem, const char* s) {
    size_t n = strlen(s);
    if (n + 1 > *rem) return false;
    memcpy(*p, s, n + 1);
    *p += n;
    *rem -= n;
    return true;
}

static bool put_u128(char** p, size_t* rem, uint128_t u) {
    char tmp[64];
    size_t i = sizeof tmp - 1;
    tmp[i] = '\0';
    do {
        tmp[--i] = (char)('0' + (int)(u % 10));
        u /= 10;
    } while (u != 0);
    return put(p, rem, tmp + i);
}

static bool put_frac(char** p, size_t* rem, int128_t num, int128_t den) {
    if (!put_u128(p, rem, mmath_uabs(num))) return false;
    if (den == 1) return true;
    if (!put(p, rem, "/")) return false;
    return put_u128(p, rem, mmath_uabs(den));
}

static bool i128_to_str(int128_t v, char* out, size_t cap) {
    char* p = out;
    size_t rem = cap;
    out[0] = '\0';
    if (v < 0) {
        if (!put(&p, &rem, "-")) return false;
    }
    return put_u128(&p, &rem, mmath_uabs(v));
}

static bool build_body(MNumber num, char* out, size_t cap) {
    char* p = out;
    size_t rem = cap;
    out[0] = '\0';

    bool has_real = num.a != 0;
    bool has_imag = num.c != 0;

    if (has_real) {
        if (num.a < 0 && !put(&p, &rem, "-")) return false;
        if (!put_frac(&p, &rem, num.a, num.b)) return false;
    }

    if (has_imag) {
        if (has_real) {
            if (!put(&p, &rem, num.c < 0 ? " - " : " + ")) return false;
        } else if (num.c < 0) {
            if (!put(&p, &rem, "-")) return false;
        }

        if (num.d == 1) {
            if (mmath_uabs(num.c) != 1 && !put_u128(&p, &rem, mmath_uabs(num.c))) return false;
        } else {
            /* Fractional coefficient: (1/2)i */
            if (!put(&p, &rem, "(")) return false;
            if (!put_frac(&p, &rem, num.c, num.d)) return false;
            if (!put(&p, &rem, ")")) return false;
        }
        if (!put(&p, &rem, "i")) return false;
    }

    return true;
}

/* Formats the base with its power applied: body, sqrt(), cbrt(), or (body)^(n/m). */
static bool build_term(MNumber num, char* out, size_t cap) {
    char body[768];
    if (!build_body(num, body, sizeof body)) return false;

    if (num.n == 1 && num.m == 1) {
        return copy_out_to(out, cap, body);
    }
    if (num.n == 1 && num.m == 2) {
        return snprintf(out, cap, "sqrt(%s)", body) < (int)cap;
    }
    if (num.n == 1 && num.m == 3) {
        return snprintf(out, cap, "cbrt(%s)", body) < (int)cap;
    }

    char nstr[80], mstr[80];
    if (!i128_to_str(num.n, nstr, sizeof nstr)) return false;
    if (!i128_to_str(num.m, mstr, sizeof mstr)) return false;
    return snprintf(out, cap, "(%s)^(%s/%s)", body, nstr, mstr) < (int)cap;
}

static bool pow10_checked(int128_t k, int128_t* out) {
    int128_t p = 1;
    for (int128_t i = 0; i < k; i++) {
        if (p > INT128_MAX / 10) return false;
        p *= 10;
    }
    *out = p;
    return true;
}

static bool mul_checked(int128_t x, int128_t y, int128_t* out) {
    if (x == 0 || y == 0) { *out = 0; return true; }
    bool neg = (x < 0) != (y < 0);
    uint128_t ux = mmath_uabs(x), uy = mmath_uabs(y);
    if (ux > (uint128_t)INT128_MAX / uy) return false;
    uint128_t mag = ux * uy;
    if (mag > (uint128_t)INT128_MAX) return false;
    *out = neg ? -(int128_t)mag : (int128_t)mag;
    return true;
}

static bool umul_checked(uint128_t x, uint128_t y, uint128_t* out) {
    if (x != 0 && y > UMAX / x) return false;
    *out = x * y;
    return true;
}

static bool put_exp(char** p, size_t* rem, int128_t e) {
    if (!put(p, rem, "x10^")) return false;
    if (e < 0) {
        if (!put(p, rem, "(")) return false;
    }
    if (!put_u128(p, rem, mmath_uabs(e))) return false;
    if (e < 0) {
        if (!put(p, rem, ")")) return false;
    }
    return true;
}

static bool emit_sci(bool neg, const char* digs, int L, int128_t e, char* buffer, size_t buffer_size) {
    char out[400];
    char* p = out;
    size_t rem = sizeof out;
    out[0] = '\0';

    if (neg && !put(&p, &rem, "-")) return false;

    int fe = L;
    while (fe > 1 && digs[fe - 1] == '0') fe--;

    char d0[2] = { digs[0], '\0' };
    if (!put(&p, &rem, d0)) return false;
    if (fe > 1) {
        if (!put(&p, &rem, ".")) return false;
        char rest[300];
        memcpy(rest, digs + 1, (size_t)(fe - 1));
        rest[fe - 1] = '\0';
        if (!put(&p, &rem, rest)) return false;
    }

    if (!put_exp(&p, &rem, e)) return false;
    return copy_out_to(buffer, buffer_size, out);
}

static uint128_t factor_25(int128_t b, int* k) {
    uint128_t u = (uint128_t)b;
    int x = 0, y = 0;
    while (u % 2 == 0) { u /= 2; x++; }
    while (u % 5 == 0) { u /= 5; y++; }
    *k = x > y ? x : y;
    return u;
}

static bool scale_to_pow10(uint128_t ua, int128_t b, int k, uint128_t* N) {
    int x = 0, y = 0;
    uint128_t u = (uint128_t)b;
    while (u % 2 == 0) { u /= 2; x++; }
    while (u % 5 == 0) { u /= 5; y++; }

    uint128_t mult = 1;
    for (int i = 0; i < k - x; i++) if (!umul_checked(mult, 2, &mult)) return false;
    for (int i = 0; i < k - y; i++) if (!umul_checked(mult, 5, &mult)) return false;
    return umul_checked(ua, mult, N);
}

static bool is_terminating(int128_t b) {
    uint128_t u = mmath_uabs(b);
    while (u % 2 == 0 && u != 0) u /= 2;
    while (u % 5 == 0 && u != 0) u /= 5;
    return u == 1;
}

static bool fmt_large_fraction(int128_t a, int128_t b, int128_t q, char* buffer, size_t buffer_size) {
    char out[400];
    char* p = out;
    size_t rem = sizeof out;

    if (a < 0 && !put(&p, &rem, "-")) return false;
    if (!put_frac(&p, &rem, a, b)) return false;
    if (q != 0 && !put_exp(&p, &rem, q)) return false;
    return copy_out_to(buffer, buffer_size, out);
}

static bool fmt_large_terminating(int128_t a, int128_t b, int128_t q, char* buffer, size_t buffer_size) {
    int k;
    factor_25(b, &k);

    uint128_t N;
    if (!scale_to_pow10(mmath_uabs(a), b, k, &N)) return false;

    char digs[128];
    char* p = digs;
    size_t rem = sizeof digs;
    if (!put_u128(&p, &rem, N)) return false;

    int L = (int)strlen(digs);
    int128_t e = (int128_t)(L - 1) + q - k;
    return emit_sci(a < 0, digs, L, e, buffer, buffer_size);
}

static bool fmt_folded(int128_t a, int128_t b, char* buffer, size_t buffer_size) {
    if (a == 0) return copy_out_to(buffer, buffer_size, "0");

    bool neg = a < 0;
    int k;
    uint128_t rest = factor_25(b, &k);

    if (rest != 1) {
        return fmt_large_fraction(a, b, 0, buffer, buffer_size);
    }

    uint128_t N;
    if (!scale_to_pow10(mmath_uabs(a), b, k, &N)) return false;

    char digs[128];
    char* p = digs;
    size_t rem = sizeof digs;
    if (!put_u128(&p, &rem, N)) return false;

    int L = (int)strlen(digs);
    int e = L - 1 - k;

    if (e > -MMATH_MAX_Q && e < MMATH_MAX_Q) {
        char padded[300];
        int padn = (k + 1 > L) ? (k + 1 - L) : 0;
        memset(padded, '0', (size_t)padn);
        memcpy(padded + padn, digs, (size_t)L);
        int len = padn + L;
        padded[len] = '\0';

        int ip = len - k;
        int fe = len;
        while (fe > ip && padded[fe - 1] == '0') fe--;

        char out[400];
        if (fe == ip) {
            snprintf(out, sizeof out, "%s%.*s", neg ? "-" : "", ip, padded);
        } else {
            snprintf(out, sizeof out, "%s%.*s.%.*s", neg ? "-" : "",
                     ip, padded, fe - ip, padded + ip);
        }
        return copy_out_to(buffer, buffer_size, out);
    }

    return emit_sci(neg, digs, L, e, buffer, buffer_size);
}

bool mmath_fmt(MNumber num, char* buffer, size_t buffer_size) {
    if (buffer == NULL || buffer_size == 0) return false;
    buffer[0] = '\0';

    if (mmath_is_zero(num)) {
        return copy_out_to(buffer, buffer_size, "0");
    }
    if (!mmath_is_well_formed(num)) return false;

    int128_t absq = num.q < 0 ? -num.q : num.q;
    bool plain = (num.c == 0 && num.n == 1 && num.m == 1);

    if (plain) {
        int128_t a = num.a, b = num.b;
        int128_t g = mmath_gcd(a, b);
        if (g > 1) { a /= g; b /= g; }

        if (absq <= MMATH_MAX_Q) {
            if (num.q != 0) {
                int128_t p;
                bool ok = pow10_checked(absq, &p);
                if (ok) {
                    if (num.q > 0) ok = mul_checked(a, p, &a);
                    else           ok = mul_checked(b, p, &b);
                }
                if (!ok) return false;

                g = mmath_gcd(a, b);
                if (g > 1) { a /= g; b /= g; }
            }
            return fmt_folded(a, b, buffer, buffer_size);
        }

        if (is_terminating(b)) {
            return fmt_large_terminating(a, b, num.q, buffer, buffer_size);
        }
        return fmt_large_fraction(a, b, num.q, buffer, buffer_size);
    }

    if (num.n == 1 && num.m == 1 && num.q != 0 && absq <= MMATH_MAX_Q) {
        int128_t p, a = num.a, b = num.b, c = num.c, d = num.d;
        if (!pow10_checked(absq, &p)) return false;
        if (num.q > 0) {
            if (!mul_checked(a, p, &a) || !mul_checked(c, p, &c)) return false;
        } else {
            if (!mul_checked(b, p, &b) || !mul_checked(d, p, &d)) return false;
        }

        int128_t g = mmath_gcd(a, b);
        if (g > 1) { a /= g; b /= g; }
        g = mmath_gcd(c, d);
        if (g > 1) { c /= g; d /= g; }

        MNumber s = { a, b, c, d, 1, 1, 0 };
        return mmath_fmt(s, buffer, buffer_size);
    }

    char term[768], qstr[80], out[1024];
    if (!build_term(num, term, sizeof term)) return false;
    if (!i128_to_str(num.q, qstr, sizeof qstr)) return false;

    if (num.q == 0) {
        snprintf(out, sizeof out, "%s", term);
    } else {
        bool wrap = strpbrk(term, " /+-^*") != NULL;
        char wrapped[800];
        snprintf(wrapped, sizeof wrapped, wrap ? "(%s)" : "%s", term);

        const char* lp = num.q < 0 ? "(" : "";
        const char* rp = num.q < 0 ? ")" : "";
        if (absq <= MMATH_MAX_Q) {
            snprintf(out, sizeof out, "%s*10^%s%s%s", wrapped, lp, qstr, rp);
        } else {
            snprintf(out, sizeof out, "%sx10^%s%s%s", wrapped, lp, qstr, rp);
        }
    }

    return copy_out_to(buffer, buffer_size, out);
}

bool mmath_repr(MNumber num, char* buffer, size_t buffer_size) {
    if (buffer == NULL || buffer_size == 0) return false;
    buffer[0] = '\0';

    char a[80], b[80], c[80], d[80], n[80], m[80], q[80];
    if (!i128_to_str(num.a, a, sizeof a)) return false;
    if (!i128_to_str(num.b, b, sizeof b)) return false;
    if (!i128_to_str(num.c, c, sizeof c)) return false;
    if (!i128_to_str(num.d, d, sizeof d)) return false;
    if (!i128_to_str(num.n, n, sizeof n)) return false;
    if (!i128_to_str(num.m, m, sizeof m)) return false;
    if (!i128_to_str(num.q, q, sizeof q)) return false;

    char out[512];
    int written = snprintf(out, sizeof out,
        "(%s/%s + (%s/%s)*i)^(%s/%s) * 10^%s",
        a, b, c, d, n, m, q);
    if (written < 0 || (size_t)written >= sizeof out) return false;

    return copy_out_to(buffer, buffer_size, out);
}
