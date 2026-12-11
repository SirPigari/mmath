#include <mmath_internal.h>

/*
    Returns the components of x with numerators scaled by 10^(x.q - target),
    so that x equals (a/b + c/d*i) * 10^target. Requires target <= x.q.
*/
static bool scale_parts(MNumber x, int128_t target,
                        int128_t* a, int128_t* b, int128_t* c, int128_t* d) {
    int128_t k, p;
    if (!mmath_sub_checked(x.q, target, &k)) return false;
    if (!mmath_pow10_checked(k, &p)) return false;
    if (!mmath_mul_checked(x.a, p, a)) return false;
    *b = x.b;
    if (!mmath_mul_checked(x.c, p, c)) return false;
    *d = x.d;
    return true;
}

static bool neg_checked(int128_t x, int128_t* out) {
    if (x == INT128_MIN) return false;
    *out = -x;
    return true;
}


static MResult add_plain(MNumber x, MNumber y) {
    int128_t qmin = x.q < y.q ? x.q : y.q;
    int128_t a1, b1, c1, d1, a2, b2, c2, d2;
    if (!scale_parts(x, qmin, &a1, &b1, &c1, &d1)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!scale_parts(y, qmin, &a2, &b2, &c2, &d2)) return err_result(MMATH_ERROR_OVERFLOW);

    int128_t rn, rd, in, id;
    if (!mmath_rat_add(a1, b1, a2, b2, &rn, &rd)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_add(c1, d1, c2, d2, &in, &id)) return err_result(MMATH_ERROR_OVERFLOW);
    return plain_result(rn, rd, in, id, qmin);
}

MResult mmath_add(MNumber a, MNumber b) {
    if (!mmath_is_well_formed(a) || !mmath_is_well_formed(b))
        return err_result(MMATH_ERROR_INVALID_ARGUMENT);
    if (mmath_is_zero(a)) return num_result(b);
    if (mmath_is_zero(b)) return num_result(a);
    if (!is_supported(a) || !is_supported(b)) return err_result(MMATH_ERROR_DOMAIN);
    return add_plain(a, b);
}

MResult mmath_sub(MNumber a, MNumber b) {
    if (!mmath_is_well_formed(a) || !mmath_is_well_formed(b))
        return err_result(MMATH_ERROR_INVALID_ARGUMENT);
    if (mmath_is_zero(b)) return num_result(a);
    if (!is_plain(b) && !mmath_is_zero(b)) return err_result(MMATH_ERROR_DOMAIN);

    /* a - b = a + (-b), negating the real and imaginary numerators of b. */
    MNumber nb = b;
    if (!neg_checked(b.a, &nb.a) || !neg_checked(b.c, &nb.c))
        return err_result(MMATH_ERROR_OVERFLOW);
    return mmath_add(a, nb);
}

MResult mmath_mul(MNumber a, MNumber b) {
    if (!mmath_is_well_formed(a) || !mmath_is_well_formed(b))
        return err_result(MMATH_ERROR_INVALID_ARGUMENT);
    if (mmath_is_zero(a) || mmath_is_zero(b)) return num_result(MMATH_ZERO);
    if (!is_supported(a) || !is_supported(b)) return err_result(MMATH_ERROR_DOMAIN);

    int128_t q;
    if (!mmath_add_checked(a.q, b.q, &q)) return err_result(MMATH_ERROR_OVERFLOW);

    /* (a1 + c1 i)(a2 + c2 i) = (a1 a2 - c1 c2) + (a1 c2 + c1 a2) i,
       with each product taken as an exact rational. */
    int128_t p1, q1, p2, q2, p3, q3, p4, q4;
    int128_t rn, rd, in, id;

    if (!mmath_rat_mul(a.a, a.b, b.a, b.b, &p1, &q1)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_mul(a.c, a.d, b.c, b.d, &p2, &q2)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!neg_checked(p2, &p2)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_add(p1, q1, p2, q2, &rn, &rd)) return err_result(MMATH_ERROR_OVERFLOW);

    if (!mmath_rat_mul(a.a, a.b, b.c, b.d, &p3, &q3)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_mul(a.c, a.d, b.a, b.b, &p4, &q4)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_add(p3, q3, p4, q4, &in, &id)) return err_result(MMATH_ERROR_OVERFLOW);

    return plain_result(rn, rd, in, id, q);
}

MResult mmath_div(MNumber a, MNumber b) {
    if (!mmath_is_well_formed(a) || !mmath_is_well_formed(b))
        return err_result(MMATH_ERROR_INVALID_ARGUMENT);
    if (mmath_is_zero(b)) return err_result(MMATH_ERROR_DIVISION_BY_ZERO);
    if (mmath_is_zero(a)) return num_result(MMATH_ZERO);
    if (!is_supported(a) || !is_supported(b)) return err_result(MMATH_ERROR_DOMAIN);

    int128_t q;
    if (!mmath_sub_checked(a.q, b.q, &q)) return err_result(MMATH_ERROR_OVERFLOW);

    /* With p = b.a/b.b and r = b.c/b.d:
       (x + y i)/(p + r i) = ((x p + y r) + (y p - x r) i) / (p^2 + r^2),
       where x = a.a/a.b and y = a.c/a.d. */
    int128_t pp_n, pp_d, rr_n, rr_d, D_n, D_d;
    if (!mmath_rat_mul(b.a, b.b, b.a, b.b, &pp_n, &pp_d)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_mul(b.c, b.d, b.c, b.d, &rr_n, &rr_d)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_add(pp_n, pp_d, rr_n, rr_d, &D_n, &D_d)) return err_result(MMATH_ERROR_OVERFLOW);

    int128_t t1_n, t1_d, t2_n, t2_d, Sre_n, Sre_d;
    int128_t t3_n, t3_d, t4_n, t4_d, Sim_n, Sim_d;

    /* x p + y r */
    if (!mmath_rat_mul(a.a, a.b, b.a, b.b, &t1_n, &t1_d)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_mul(a.c, a.d, b.c, b.d, &t2_n, &t2_d)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_add(t1_n, t1_d, t2_n, t2_d, &Sre_n, &Sre_d)) return err_result(MMATH_ERROR_OVERFLOW);

    /* y p - x r */
    if (!mmath_rat_mul(a.c, a.d, b.a, b.b, &t3_n, &t3_d)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_mul(a.a, a.b, b.c, b.d, &t4_n, &t4_d)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!neg_checked(t4_n, &t4_n)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_add(t3_n, t3_d, t4_n, t4_d, &Sim_n, &Sim_d)) return err_result(MMATH_ERROR_OVERFLOW);

    int128_t rn, rd, in, id;
    if (!mmath_rat_div(Sre_n, Sre_d, D_n, D_d, &rn, &rd)) return err_result(MMATH_ERROR_OVERFLOW);
    if (!mmath_rat_div(Sim_n, Sim_d, D_n, D_d, &in, &id)) return err_result(MMATH_ERROR_OVERFLOW);

    return plain_result(rn, rd, in, id, q);
}