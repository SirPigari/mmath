#ifndef MMATH_H
#define MMATH_H

#include <stdint.h>
#include <stddef.h>

#if defined(__SIZEOF_INT128__)
    typedef __int128 int128_t;
    #elif defined(MMATH_USE_INT64)
    typedef int64_t int128_t;
#else
    #error "128-bit integers are not supported on this platform, define MMATH_USE_INT64 to use 64-bit integers instead"
#endif

/*
    MNumber structure represents an algebraic number with form:
    (a/b + (c/d)*i)^(n/m) * 10^q        a,b,c,d,n,m,q are all integers and b,d,m are non-zero.

    This way, all components of the algebraic number are represented as integers, allowing for exact arithmetic operations without floating-point errors.
    (With exception of values outside of the range or sums of roots, like sqrt(2) + sqrt(3))
    For real bases with odd m, the power returns the real m-th root raised to n, so (-8)^(1/3) = -2 and (-8)^(-1/3) = -1/2. 
    For all other cases, including negative real bases with even m, the power uses the principal branch of the complex logarithm: z^(n/m) = exp((n/m) * Log z). 
    Powers of zero are handled by the special case above and never evaluate Log(0).
    Zero is defined by a = c = 0.
    q is the exponent of 10, allowing for representation of numbers in scientific notation,
    which are numbers exceeding the range and will be just approximated by scaling with powers of 10. Flag will be set accordingly.

    All fractions are assumed to be reduced and normalized before any evaluation.

    This form allows us to represent a wide range of algebraic numbers, the exact range is defined by this set:

    M = Q[i] ∪ (Q[i]^Q * 10^Z)
    Where
        Q represents the set of rational numbers,
        i is the imaginary unit (i^2 = -1),
        Z represents the set of integers.
        Q[i] represents the set of Gaussian rationals

    Remember that for all the sets above the domain is restricted to -2^127 <= x < 2^127.
*/
typedef struct {
    int128_t a, b, c, d, n, m, q;
} MNumber;

#define MMATH_ZERO ((MNumber){0, 1, 0, 1, 0, 1, 0})

typedef struct MConstant MConstant;     /* TODO */
typedef struct MExpression MExpression; /* TODO */
typedef enum {
    MMATH_ERROR_INVALID_ARGUMENT,
    MMATH_ERROR_OVERFLOW,
    MMATH_ERROR_UNDERFLOW,
    MMATH_ERROR_DIVISION_BY_ZERO,
    MMATH_ERROR_DOMAIN,
    MMATH_ERROR_UNKNOWN
} MError;

typedef uint32_t MFlags;
typedef enum {
    MMATH_FLAG_NONE              =      0, /* No flags set */
    MMATH_FLAG_EXP_APPROXIMATION = 1 << 0, /* Flag indicating that the number is an approximation due to scaling */
    MMATH_FLAG_APPROX_OVERFLOW   = 1 << 1, /* Flag indicating that the approximation overflowed */
    MMATH_FLAG_APPROX_UNDERFLOW  = 1 << 2, /* Flag indicating that the approximation underflowed */
} MFlag;

typedef struct {
    enum {
        MMATH_NUMBER,
        MMATH_CONST,
        MMATH_EXPR,
        MMATH_ERROR
    } type;

    union {
        MNumber number;
        MConstant* constant;     /* reference to a static constant */
        MExpression* expression; /* reference to an expression, owned */
        MError error;
    };

    MFlags flags;
} MResult;

#define MMATH_RESULT_IS_OWNED(result) ((result).type == MMATH_EXPR)
#define MMATH_FLAGS_IS_ERROR(flags) ((flags) & (MMATH_FLAG_APPROX_OVERFLOW | MMATH_FLAG_APPROX_UNDERFLOW))

typedef struct {
    double real;
    double imag;
    MFlags flags;
} MApproximation;

MResult mmath_normalize(MNumber num);
MApproximation mmath_approx(MNumber num);

bool mmath_fmt(MNumber num, char* buffer, size_t buffer_size);
bool mmath_repr(MNumber num, char* buffer, size_t buffer_size);

MResult mmath_add(MNumber a, MNumber b);
MResult mmath_sub(MNumber a, MNumber b);
MResult mmath_mul(MNumber a, MNumber b);
MResult mmath_div(MNumber a, MNumber b);

#endif /* MMATH_H */
