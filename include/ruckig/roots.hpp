#pragma once

#include <algorithm>
#include <array>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <utility>


namespace ruckig {

template<typename T>
inline T pow2(T v) {
    return v * v;
}


namespace roots {

// Use own set class on stack for real-time capability
template<typename T, size_t N>
class Set {
protected:
    using Container = typename std::array<T, N>;
    using iterator = typename Container::iterator;

    Container data;
    size_t size {0};

public:
    // Sort when accessing the elements
    const iterator begin() {
        if constexpr (N <= 8) {
            for (size_t i = 1; i < size; ++i) {
                T key = data[i];
                size_t j = i;
                while (j > 0 && key < data[j - 1]) {
                    data[j] = data[j - 1];
                    --j;
                }
                data[j] = key;
            }
        } else {
            std::sort(data.begin(), data.begin() + size);
        }
        return data.begin();
    }

    const iterator end() {
        return data.begin() + size;
    }

    void insert(T value) {
        data[size] = value;
        ++size;
    }
};


// Set that only inserts positive values
template<typename T, size_t N>
class PositiveSet: public Set<T, N> {
public:
    void insert(T value) {
        if (value >= 0) {
            Set<T, N>::insert(value);
        }
    }
};


namespace detail {

// Fast IEEE-754 cube root: exponent/mantissa split + degree-5 Chebyshev minimax
// polynomial on [1, 2] (~20 bits) + 1 Halley iteration (<= 3 ULP).
inline double cbrt_fast(double x) {
    if (x == 0.0) {
        return x;
    }
    uint64_t bits;
    std::memcpy(&bits, &x, sizeof(bits));
    const uint64_t sign = bits & 0x8000000000000000ULL;
    const uint64_t abs_bits = bits & 0x7fffffffffffffffULL;
    const uint64_t exp_biased = abs_bits >> 52;
    if (exp_biased == 0 || exp_biased >= 0x7fdULL) {
        return std::cbrt(x);
    }

    const uint64_t m_bits = (abs_bits & 0x000fffffffffffffULL) | 0x3ff0000000000000ULL;
    double m;
    std::memcpy(&m, &m_bits, sizeof(m));

    const uint64_t e_shift = exp_biased + 2046ULL;
    const uint64_t q_biased = e_shift / 3ULL;
    const uint64_t rem = e_shift - q_biased * 3ULL;

    const uint64_t pow2q_bits = (q_biased << 52) | sign;
    double pow2q;
    std::memcpy(&pow2q, &pow2q_bits, sizeof(pow2q));

    constexpr double cbrt2[3] = {
        1.0,
        1.25992104989487316476721060727822835,
        1.58740105196819947475170563927230826
    };
    constexpr double c0 = 0.4751469362387697;
    constexpr double c1 = 0.8317431442484484;
    constexpr double c2 = -0.4602977267704075;
    constexpr double c3 = 0.19665479701418503;
    constexpr double c4 = -0.04831832068187337;
    constexpr double c5 = 0.00507295332530768;

    const double p = ((((c5 * m + c4) * m + c3) * m + c2) * m + c1) * m + c0;
    const double y = p * (pow2q * cbrt2[rem]);
    const double y3 = y * y * y;
    return y * ((y3 + 2.0 * x) / (2.0 * y3 + x));
}

// Compute (cos(acos(t) / 3), sin(acos(t) / 3)) for t in [-1, 1] without libm
// trigonometric calls: degree-6 Chebyshev minimax + 1 cancellation-free Halley
// step on h(d) = d^2 * (2d + 3) - (1 + t)/2 = 0 (<= 3 ULP on [-1, 1]).
inline std::pair<double, double> cos_sin_third_acos(double t) {
    const double u2 = std::max(0.5 * (1.0 + t), 0.0);
    const double u = std::sqrt(u2);

    constexpr double g0 = 0.5773501270742957;
    constexpr double g1 = -0.11109707089404557;
    constexpr double g2 = 0.053224363323506496;
    constexpr double g3 = -0.03139860642703865;
    constexpr double g4 = 0.01783341064318996;
    constexpr double g5 = -0.007435605226763626;
    constexpr double g6 = 0.0015234612046947458;

    const double p = (((((g6 * u + g5) * u + g4) * u + g3) * u + g2) * u + g1) * u + g0;
    double d = u * p;
    const double h = d * d * (2.0 * d + 3.0) - u2;
    const double hp = 6.0 * d * (d + 1.0);
    const double denom = hp * hp - 3.0 * h * (2.0 * d + 1.0);
    if (denom > 0.0) {
        d -= (h * hp) / denom;
    }

    const double ct = 0.5 + d;
    const double st = std::sqrt(std::max((1.0 - t) * (1.0 + ct), 0.0)) / (2.0 * ct + 1.0);
    return {ct, st};
}

} // namespace detail


//! Calculate all roots of a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 3> solve_cubic(double a, double b, double c, double d) {
    PositiveSet<double, 3> roots;

    if (std::abs(d) < DBL_EPSILON) {
        // First solution is x = 0
        roots.insert(0.0);

        // Converting to a quadratic equation
        d = c;
        c = b;
        b = a;
        a = 0.0;
    }

    if (std::abs(a) < DBL_EPSILON) {
        if (std::abs(b) < DBL_EPSILON) {
            // Linear equation
            if (std::abs(c) > DBL_EPSILON) {
                roots.insert(-d / c);
            }

        } else {
            // Quadratic equation
            const double discriminant = c * c - 4 * b * d;
            if (discriminant >= 0) {
                const double inv2b = 1.0 / (2 * b);
                const double y = std::sqrt(discriminant);
                roots.insert((-c + y) * inv2b);
                roots.insert((-c - y) * inv2b);
            }
        }

    } else {
        // Cubic equation
        const double inva = 1.0 / a;
        const double invaa = inva * inva;
        const double bb = b * b;
        const double bover3a = b * inva / 3;
        const double p = (a * c - bb / 3) * invaa;
        const double halfq = (2 * bb * b - 9 * a * b * c + 27 * a * a * d) / 54 * invaa * inva;
        const double yy = p * p * p / 27 + halfq * halfq;

        constexpr double cos120 = -0.50;
        constexpr double sin120 = 0.866025403784438646764;

        if (yy > DBL_EPSILON) {
            // Sqrt is positive: one real solution
            const double y = std::sqrt(yy);
            const double uuu = -halfq + y;
            const double vvv = -halfq - y;
            const double www = std::abs(uuu) > std::abs(vvv) ? uuu : vvv;
            const double w = detail::cbrt_fast(www);
            roots.insert(w - p / (3 * w) - bover3a);
        } else if (yy < -DBL_EPSILON) {
            // Sqrt is negative: three real solutions
            const double r_half = std::sqrt(-p / 3.0);
            const double r = 2.0 * r_half;
            const double t = std::min(std::max(-halfq / (r_half * r_half * r_half), -1.0), 1.0);
            const auto [ct, st] = detail::cos_sin_third_acos(t);
            const double ux = ct * r;
            const double uyi = st * r;

            roots.insert(ux - bover3a);
            roots.insert(ux * cos120 - uyi * sin120 - bover3a);
            roots.insert(ux * cos120 + uyi * sin120 - bover3a);
        } else {
            // Sqrt is zero: two real solutions
            const double www = -halfq;
            const double w = 2 * detail::cbrt_fast(www);

            roots.insert(w - bover3a);
            roots.insert(w * cos120 - bover3a);
        }
    }
    return roots;
}

// Solve resolvent eqaution of corresponding Quartic equation
// The input x must be of length 3
// Number of zeros are returned
inline int solve_resolvent(std::array<double, 3>& x, double a, double b, double c) {
    constexpr double cos120 = -0.50;
    constexpr double sin120 = 0.866025403784438646764;

    a /= 3;
    const double a2 = a * a;
    double q = a2 - b / 3;
    const double r = (a * (2 * a2 - b) + c) / 2;
    const double r2 = r * r;
    const double q3 = q * q * q;

    if (r2 < q3) {
        const double qsqrt = std::sqrt(q);
        const double t = std::min(std::max(r / (q * qsqrt), -1.0), 1.0);
        q = -2 * qsqrt;

        const auto [ct, st] = detail::cos_sin_third_acos(t);
        const double ux = ct * q;
        const double uyi = st * q;
        x[0] = ux - a;
        x[1] = ux * cos120 - uyi * sin120 - a;
        x[2] = ux * cos120 + uyi * sin120 - a;
        return 3;

    } else {
        double A = -detail::cbrt_fast(std::abs(r) + std::sqrt(r2 - q3));
        if (r < 0.0) {
            A = -A;
        }
        const double B = (0.0 == A ? 0.0 : q / A);

        x[0] = (A + B) - a;
        x[1] = -(A + B) / 2 - a;
        x[2] = sin120 * (A - B);
        if (std::abs(x[2]) < DBL_EPSILON) {
            x[2] = x[1];
            return 2;
        }

        return 1;
    }
}

//! Calculate all roots of the monic quartic equation: x^4 + a*x^3 + b*x^2 + c*x + d = 0
inline PositiveSet<double, 4> solve_quart_monic(double a, double b, double c, double d) {
    PositiveSet<double, 4> roots;

    if (std::abs(d) < DBL_EPSILON) {
        if (std::abs(c) < DBL_EPSILON) {
            roots.insert(0.0);

            const double D = a * a - 4 * b;
            if (std::abs(D) < DBL_EPSILON) {
                roots.insert(-a / 2);
            } else if (D > 0.0) {
                const double sqrtD = std::sqrt(D);
                roots.insert((-a - sqrtD) / 2);
                roots.insert((-a + sqrtD) / 2);
            }
            return roots;
        }

        if (std::abs(a) < DBL_EPSILON && std::abs(b) < DBL_EPSILON) {
            roots.insert(0.0);
            roots.insert(-detail::cbrt_fast(c));
            return roots;
        }
    }

    const double a3 = -b;
    const double b3 = a * c - 4 * d;
    const double c3 = -a * a * d - c * c + 4 * b * d;

    std::array<double, 3> x3;
    const int number_zeroes = solve_resolvent(x3, a3, b3, c3);

    double y = x3[0];
    // Choosing Y with maximal absolute value.
    if (number_zeroes != 1) {
        if (std::abs(x3[1]) > std::abs(y)) {
            y = x3[1];
        }
        if (std::abs(x3[2]) > std::abs(y)) {
            y = x3[2];
        }
    }

    double q1, q2, p1, p2;

    double D = y * y - 4 * d;
    if (std::abs(D) < DBL_EPSILON) {
        q1 = q2 = y / 2;
        D = a * a - 4 * (b - y);
        if (std::abs(D) < DBL_EPSILON) {
            p1 = p2 = a / 2;
        } else {
            const double sqrtD = std::sqrt(D);
            p1 = (a + sqrtD) / 2;
            p2 = (a - sqrtD) / 2;
        }
    } else {
        const double sqrtD = std::sqrt(D);
        q1 = (y + sqrtD) / 2;
        q2 = (y - sqrtD) / 2;
        const double inv_dq = 1.0 / (q1 - q2);
        p1 = (a * q1 - c) * inv_dq;
        p2 = (c - a * q2) * inv_dq;
    }

    constexpr double eps {16 * DBL_EPSILON};

    D = p1 * p1 - 4 * q1;
    if (std::abs(D) < eps) {
        roots.insert(-p1 / 2);
    } else if (D > 0.0) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p1 - sqrtD) / 2);
        roots.insert((-p1 + sqrtD) / 2);
    }

    D = p2 * p2 - 4 * q2;
    if (std::abs(D) < eps) {
        roots.insert(-p2 / 2);
    } else if (D > 0.0) {
        const double sqrtD = std::sqrt(D);
        roots.insert((-p2 - sqrtD) / 2);
        roots.insert((-p2 + sqrtD) / 2);
    }

    return roots;
}

//! Calculate the quartic equation: x^4 + b*x^3 + c*x^2 + d*x + e = 0
inline PositiveSet<double, 4> solve_quart_monic(const std::array<double, 4>& polynom) {
    return solve_quart_monic(polynom[0], polynom[1], polynom[2], polynom[3]);
}


//! Evaluate a polynomial of order N at x
template<size_t N>
inline double poly_eval(const std::array<double, N>& p, double x) {
    if constexpr (N == 0) {
        return 0.0;
    } else {
        double retVal = p[0];
        for (size_t i = 1; i < N; ++i) {
            retVal = retVal * x + p[i];
        }
        return retVal;
    }
}

// Calculate the derivative poly coefficients of a given poly
template<size_t N>
inline std::array<double, N-1> poly_derivative(const std::array<double, N>& coeffs) {
    std::array<double, N-1> deriv;
    for (size_t i = 0; i < N - 1; ++i) {
        deriv[i] = (N - 1 - i) * coeffs[i];
    }
    return deriv;
}

template<size_t N>
inline std::array<double, N-1> poly_monic_derivative(const std::array<double, N>& monic_coeffs) {
    std::array<double, N-1> deriv;
    deriv[0] = 1.0;
    for (size_t i = 1; i < N - 1; ++i) {
        deriv[i] = (N - 1 - i) * monic_coeffs[i] / (N - 1);
    }
    return deriv;
}

// Safe Newton Method
constexpr double tolerance {1e-14};

// Calculate a single zero of polynom p(x) inside [lbound, ubound]
// Requirements: p(lbound)*p(ubound) < 0, lbound < ubound
template<size_t N, size_t maxIts = 128>
inline double shrink_interval(const std::array<double, N>& p, double l, double h) {
    const double fl = poly_eval(p, l);
    const double fh = poly_eval(p, h);
    if (fl == 0.0) {
        return l;
    }
    if (fh == 0.0) {
        return h;
    }
    if (fl > 0.0) {
        std::swap(l, h);
    }

    double rts = (l + h) / 2;
    double dxold = std::abs(h - l);
    double dx = dxold;
    const auto deriv = poly_derivative(p);
    double f = poly_eval(p, rts);
    double df = poly_eval(deriv, rts);
    double temp;
    for (size_t j = 0; j < maxIts; j++) {
        if ((((rts - h) * df - f) * ((rts - l) * df - f) > 0.0) || (std::abs(2 * f) > std::abs(dxold * df))) {
            dxold = dx;
            dx = (h - l) / 2;
            rts = l + dx;
            if (l == rts) {
                break;
            }
        } else {
            dxold = dx;
            dx = f / df;
            temp = rts;
            rts -= dx;
            if (temp == rts) {
                break;
            }
        }

        if (std::abs(dx) < tolerance) {
            break;
        }

        f = poly_eval(p, rts);
        df = poly_eval(deriv, rts);
        if (f < 0.0) {
            l = rts;
        } else {
            h = rts;
        }
    }

    return rts;
}

} // namespace roots

} // namespace ruckig
