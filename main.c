#include "mmath.h"
#include <stdio.h>

int main(void) {
    MNumber a = {
        .a = 1,
        .b = 4,
        .c = 0,
        .d = 1,
        .m = 1,
        .n = 1,
        .q = 0
    };
    MNumber b = {
        .a = 1,
        .b = 2,
        .c = 0,
        .d = 1,
        .m = 1,
        .n = 1,
        .q = 0
    };

    MResult sum = mmath_mul(a, b);
    if (sum.type == MMATH_ERROR) {
        printf("Multiplication error\n");
        return 1;
    }
    MNumber sum_num = sum.number;

    MApproximation approx = mmath_approx(sum_num);
    if (MMATH_FLAGS_IS_ERROR(approx.flags)) {
        printf("Approximation error\n");
        return 1;
    }
    char buffer[32];
    if (mmath_fmt(sum_num, buffer, sizeof buffer)) {
        printf("Formatted: %s\n", buffer);
    } else {
        printf("Formatting error\n");
    }
    if (mmath_repr(sum_num, buffer, sizeof buffer)) {
        printf("Repr: %s\n", buffer);
    } else {
        printf("Repr error\n");
    }

    return 0;
}
