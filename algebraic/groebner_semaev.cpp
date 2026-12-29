//
// Created by User on 30/12/2026.
//

#include "base_num.hpp"
#include <cstdint>
#include <iostream>
#include <stdexcept>

using u64 = uint64_t;
using i64 = int64_t;

Point pt_double(const Curve& c, const Point& P) {
        if (P.is_infinity || P.y == 0) return Point::infinity();
        u64 num = add_mod(mul_mod(3, mul_mod(P.x, P.x, c.p), c.p), c.a, c.p);
        u64 lam = mul_mod(num, inv_mod(mul_mod(2, P.y, c.p), c.p), c.p);
        u64 x3 = sub_mod(mul_mod(lam, lam, c.p), mul_mod(2, P.x, c.p), c.p);
        u64 y3 = sub_mod(mul_mod(lam, sub_mod(P.x, x3, c.p), c.p), P.y, c.p);
        return Point{x3, y3, false};
}

Point pt_add(const Curve& c, const Point& P, const Point& Q) {
        if (P.is_infinity) return Q;
        if (Q.is_infinity) return P;
        if (P.x == Q.x) {
                if (add_mod(P.y, Q.y, c.p) == 0) return Point::infinity();
                return pt_double(c, P);
        }
        u64 lam = mul_mod(sub_mod(Q.y, P.y, c.p), inv_mod(sub_mod(Q.x, P.x, c.p), c.p), c.p);
        u64 x3 = sub_mod(sub_mod(mul_mod(lam, lam, c.p), P.x, c.p), Q.x, c.p);
        u64 y3 = sub_mod(mul_mod(lam, sub_mod(P.x, x3, c.p), c.p), P.y, c.p);
        return Point{x3, y3, false};
}

Point pt_neg(const Curve& c, const Point& P) {
        if (P.is_infinity) return P;
        return Point{P.x, P.y == 0 ? 0 : c.p - P.y, false};
}

Point pt_mul(const Curve& c, u64 k, Point P) {
        Point r = Point::infinity();
        while (k > 0) {
                if (k & 1ULL) r = pt_add(c, r, P);
                k >>= 1ULL;
                if (k > 0) P = pt_double(c, P);
        }
        return r;
}

u64 semaev_s3(const Curve& c, u64 x1, u64 x2, u64 x3) {
    u64 p = c.p;
    u64 dx = sub_mod(x1, x2, p);
    u64 dx2 = mul_mod(dx, dx, p);
    u64 x3_2 = mul_mod(x3, x3, p);

    u64 sum_x = add_mod(x1, x2, p);
    u64 prod_x = mul_mod(x1, x2, p);

    u64 c2 = mul_mod(dx2, x3_2, p);
    u64 inner = add_mod(mul_mod(sum_x, add_mod(prod_x, c.a, p), p), mul_mod(2, c.b, p), p);
    u64 c1 = mul_mod(mul_mod(2, inner, p), x3, p);

    u64 term_a = sub_mod(prod_x, c.a, p);
    u64 c0 = sub_mod(mul_mod(term_a, term_a, p), mul_mod(mul_mod(4, c.b, p), sum_x, p), p);

    return add_mod(sub_mod(c2, c1, p), c0, p);
}

int main() {
    // y^2 = x^3 + 2x + 3 over F_97; G = (3, 6) has order 5
    Curve c{2, 3, 97};
    Point G = Point::affine(3, 6, c.p);

    Point P1 = pt_mul(c, 1, G);
    Point P2 = pt_mul(c, 2, G);
    Point P3 = pt_neg(c, pt_add(c, P1, P2)); // P1 + P2 + P3 = O

    u64 val = semaev_s3(c, P1.x, P2.x, P3.x);
    std::cout << "S3(x1, x2, x3) mod " << c.p << " = " << val << " (expected 0)\n";

    // Rough degree-2 monomial-space scale: C(n + d, d) for d = 2, n = m variables
    for (u64 m = 3; m <= 12; ++m) {
        u64 deg2_monomials = (m + 2) * (m + 1) / 2;
        std::cout << "  m=" << m << " summation terms -> C(m+2,2)=" << deg2_monomials << "\n";
    }
    return (val == 0) ? 0 : 1;
}