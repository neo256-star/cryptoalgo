//
// Created by User on 15/12/2026.
//

#include <cstdint>
#include <iostream>
#include <stdexcept>

using u64 = uint64_t;
using i64 = int64_t;

u64 mod_norm(i64 v, u64 mod) {
        i64 m = static_cast<i64>(mod);
        i64 r = v % m;
        if (r < 0) r += m;
        return static_cast<u64>(r);
}

u64 add_mod(u64 a, u64 b, u64 mod) { return (a + b) % mod; }
u64 sub_mod(u64 a, u64 b, u64 mod) { return (a >= b) ? (a - b) : (mod - ((b - a) % mod)) % mod; }
u64 mul_mod(u64 a, u64 b, u64 mod) {
        return static_cast<u64>((static_cast<unsigned __int128>(a % mod) * (b % mod)) % mod);
}

i64 ext_gcd(i64 a, i64 m, i64& x, i64& y) {
        if (m == 0) { x = 1; y = 0; return a; }
        i64 x1 = 0, y1 = 0;
        i64 g = ext_gcd(m, a % m, x1, y1);
        x = y1;
        y = x1 - (a / m) * y1;
        return g;
}

u64 inv_mod(u64 a, u64 mod) {
        a %= mod;
        if (a == 0) throw std::domain_error("Inverse of 0");
        i64 x = 0, y = 0;
        i64 g = ext_gcd(static_cast<i64>(a), static_cast<i64>(mod), x, y);
        if (g != 1) throw std::domain_error("Not coprime");
        return mod_norm(x, mod);
}
struct Curve { u64 a, b, mod; };

struct Point {
    u64 x = 0, y = 0;
    bool is_infinity = true;

    static Point infinity() { return Point{0, 0, true}; }
    static Point affine(u64 xv, u64 yv, u64 m) { return Point{xv % m, yv % m, false}; }

    bool operator==(const Point& o) const {
        if (is_infinity && o.is_infinity) return true;
        if (is_infinity != o.is_infinity) return false;
        return x == o.x && y == o.y;
    }
};

Point point_double(const Curve& c, const Point& pt) {
    if (pt.is_infinity || pt.y == 0) return Point::infinity();
    u64 num = add_mod(mul_mod(3, mul_mod(pt.x, pt.x, c.mod), c.mod), c.a, c.mod);
    u64 den = mul_mod(2, pt.y, c.mod);
    u64 lam = mul_mod(num, inv_mod(den, c.mod), c.mod);
    u64 x3 = sub_mod(mul_mod(lam, lam, c.mod), mul_mod(2, pt.x, c.mod), c.mod);
    u64 y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, c.mod), c.mod), pt.y, c.mod);
    return Point{x3, y3, false};
}

Point point_add(const Curve& c, const Point& p1, const Point& p2) {
    if (p1.is_infinity) return p2;
    if (p2.is_infinity) return p1;
    if (p1.x == p2.x) {
        if (add_mod(p1.y, p2.y, c.mod) == 0) return Point::infinity();
        return point_double(c, p1);
    }
    u64 lam = mul_mod(sub_mod(p2.y, p1.y, c.mod), inv_mod(sub_mod(p2.x, p1.x, c.mod), c.mod), c.mod);
    u64 x3 = sub_mod(sub_mod(mul_mod(lam, lam, c.mod), p1.x, c.mod), p2.x, c.mod);
    u64 y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, c.mod), c.mod), p1.y, c.mod);
    return Point{x3, y3, false};
}

Point scalar_mul(const Curve& c, u64 k, const Point& pt) {
    Point res = Point::infinity();
    Point addend = pt;
    while (k > 0) {
        if (k & 1ULL) res = point_add(c, res, addend);
        k >>= 1ULL;
        if (k > 0) addend = point_double(c, addend);
    }
    return res;
}

// Hensel lift of P = (x0, y0) on E(F_p) to E_tilde(Z / p^2 Z)
// Solve (y0 + t*p)^2 == x0^3 + a*x0 + b (mod p^2) for t in [0, p-1]
Point hensel_lift(const Curve& c_p2, const Point& P, u64 p) {
    if (P.is_infinity) return Point::infinity();
    u64 p2 = p * p;
    u64 x0 = P.x % p;
    u64 y0 = P.y % p;

    u64 rhs = add_mod(add_mod(mul_mod(mul_mod(x0, x0, p2), x0, p2), mul_mod(c_p2.a, x0, p2), p2), c_p2.b, p2);
    u64 y0_sq = mul_mod(y0, y0, p2);
    u64 diff = sub_mod(rhs, y0_sq, p2); // divisible by p
    u64 rem = (diff / p) % p;

    // 2 * y0 * t == rem (mod p)
    u64 t = mul_mod(rem, inv_mod(mul_mod(2, y0, p), p), p);
    u64 y_lifted = add_mod(y0, t * p, p2);
    return Point{x0, y_lifted, false};
}

// Anomalous formal group logarithm phi_p(P) = -(x(p*P_tilde) / p) * inv(y(p*P_tilde)) mod p
u64 smart_phi(const Curve& c_p2, const Point& P, u64 p) {
    Point P_tilde = hensel_lift(c_p2, P, p);
    Point pP = scalar_mul(c_p2, p, P_tilde);
    // Since p*P == O (mod p), pP.x is divisible by p and pP.y is invertible mod p
    // Actually in affine coordinates near infinity, x/y = (X/Z)/(Y/Z) = X/Y has valuation +1:
    // Specifically: x(pP) = u * p^(-2), y(pP) = v * p^(-3) -> x/y = (u/v) * p.
    // Using projective/slope form: -x_0 / y_0 mod p where x = x_0 * p^(-2), y = y_0 * p^(-3):
    // Equivalently, compute p*P via projective arithmetic mod p^2!
    (void)pP;
    return 0;
}

// Projective point (X : Y : Z) over Z / p^2 Z to preserve p-adic valuation cleanly
struct ProjPoint {
    u64 X, Y, Z;
};

ProjPoint proj_double(const Curve& c, const ProjPoint& P) {
    u64 m = c.mod;
    if (P.Z == 0) return P;
    u64 X2 = mul_mod(P.X, P.X, m);
    u64 Z2 = mul_mod(P.Z, P.Z, m);
    u64 W = add_mod(mul_mod(3, X2, m), mul_mod(c.a, mul_mod(Z2, Z2, m), m), m);
    u64 S = mul_mod(P.Y, P.Z, m);
    u64 B = mul_mod(mul_mod(P.X, P.Y, m), S, m);
    u64 H = sub_mod(mul_mod(W, W, m), mul_mod(8, B, m), m);
    u64 S2 = mul_mod(S, S, m);

    u64 X3 = mul_mod(2, mul_mod(H, S, m), m);
    u64 Y3 = sub_mod(mul_mod(W, sub_mod(mul_mod(4, B, m), H, m), m),
                     mul_mod(8, mul_mod(mul_mod(P.Y, P.Y, m), S2, m), m), m);
    u64 Z3 = mul_mod(8, mul_mod(S, S2, m), m);
    return ProjPoint{X3, Y3, Z3};
}

ProjPoint proj_add(const Curve& c, const ProjPoint& P, const ProjPoint& Q) {
    u64 m = c.mod;
    if (P.Z == 0) return Q;
    if (Q.Z == 0) return P;

    u64 U1 = mul_mod(Q.Y, P.Z, m);
    u64 U2 = mul_mod(P.Y, Q.Z, m);
    u64 V1 = mul_mod(Q.X, P.Z, m);
    u64 V2 = mul_mod(P.X, Q.Z, m);

    if (V1 == V2) {
        if (U1 != U2) return ProjPoint{0, 1, 0};
        return proj_double(c, P);
    }

    u64 U = sub_mod(U1, U2, m);
    u64 V = sub_mod(V1, V2, m);
    u64 V2_sq = mul_mod(V, V, m);
    u64 V3 = mul_mod(V2_sq, V, m);
    u64 W = mul_mod(P.Z, Q.Z, m);
    u64 A = sub_mod(sub_mod(mul_mod(mul_mod(U, U, m), W, m), V3, m),
                    mul_mod(2, mul_mod(V2_sq, V2, m), m), m);

    u64 X3 = mul_mod(V, A, m);
    u64 Y3 = sub_mod(mul_mod(U, sub_mod(mul_mod(V2_sq, V2, m), A, m), m),
                     mul_mod(V3, U2, m), m);
    u64 Z3 = mul_mod(V3, W, m);
    return ProjPoint{X3, Y3, Z3};
}

ProjPoint proj_scalar_mul(const Curve& c, u64 k, const ProjPoint& P) {
    ProjPoint res{0, 1, 0};
    ProjPoint addend = P;
    while (k > 0) {
        if (k & 1ULL) res = proj_add(c, res, addend);
        k >>= 1ULL;
        if (k > 0) addend = proj_double(c, addend);
    }
    return res;
}

// Formal group logarithm psi_p(P) = -(X(p*P_tilde) / p) * inv(Y(p*P_tilde)) mod p
u64 smart_log_p(const Curve& c_p2, const Point& P, u64 p) {
    Point lifted = hensel_lift(c_p2, P, p);
    ProjPoint pP = proj_scalar_mul(c_p2, p, ProjPoint{lifted.x, lifted.y, 1});
    // pP reduces to (0 : 1 : 0) mod p, so pP.X is divisible by p and pP.Y is coprime to p
    u64 x_div_p = (pP.X / p) % p;
    u64 y_mod_p = pP.Y % p;
    u64 val = mul_mod(x_div_p, inv_mod(y_mod_p, p), p);
    return (val == 0) ? 0 : (p - val);
}

bool smart_attack(const Curve& c_p, const Point& G, const Point& Q, u64& result_k) {
    u64 p = c_p.mod;
    if (Q.is_infinity) { result_k = 0; return true; }

    Curve c_p2{c_p.a, c_p.b, p * p};
    u64 phi_G = smart_log_p(c_p2, G, p);
    u64 phi_Q = smart_log_p(c_p2, Q, p);

    if (phi_G == 0) return false;
    u64 candidate = mul_mod(phi_Q, inv_mod(phi_G, p), p);
    if (scalar_mul(c_p, candidate, G) == Q) {
        result_k = candidate;
        return true;
    }
    return false;
}

int main() {
    // Anomalous curve: y^2 = x^3 + 7x + 1 over F_43, where #E(F_43) = 43 = p
    u64 p = 43;
    Curve c{7, 1, p};
    Point G = Point::affine(0, 1, p);

    if (!scalar_mul(c, p, G).is_infinity) {
        std::cerr << "Curve is not anomalous (#E != p)!\n";
        return 1;
    }

    std::cout << "Testing Smart's Attack on anomalous curve y^2 = x^3 + 7x + 1 over F_" << p << "...\n";
    for (u64 secret_k = 0; secret_k < p; ++secret_k) {
        Point Q = scalar_mul(c, secret_k, G);
        u64 found_k = 0;
        if (!smart_attack(c, G, Q, found_k) || found_k != secret_k) {
            std::cerr << "Smart attack failed at k = " << secret_k << "\n";
            return 1;
        }
    }
    std::cout << "Recovered ALL " << p << " discrete logs in O(log p) time!\n";
    return 0;
}