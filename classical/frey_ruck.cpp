//
// Created by User on 15/12/2026.
//

#include <random>
#include "../include/base_num.hpp"

// Quadratic Extension Field F_{p^2} = F_p[i] / (i^2 + 1)
// Valid when p == 3 (mod 4), where -1 is a quadratic non-residue mod p.

struct Fp2 {
    u64 c0 = 0;
    u64 c1 = 0;

    static Fp2 zero() { return Fp2{0, 0}; }
    static Fp2 one()  { return Fp2{1, 0}; }

    bool operator==(const Fp2& other) const {
        return c0 == other.c0 && c1 == other.c1;
    }
    bool operator!=(const Fp2& other) const {
        return !(*this == other);
    }
};

Fp2 fp2_add(const Fp2& a, const Fp2& b, u64 p) {
    return Fp2{add_mod(a.c0, b.c0, p), add_mod(a.c1, b.c1, p)};
}

Fp2 fp2_sub(const Fp2& a, const Fp2& b, u64 p) {
    return Fp2{sub_mod(a.c0, b.c0, p), sub_mod(a.c1, b.c1, p)};
}

Fp2 fp2_neg(const Fp2& a, u64 p) {
    return Fp2{a.c0 == 0 ? 0 : p - a.c0, a.c1 == 0 ? 0 : p - a.c1};
}

Fp2 fp2_mul(const Fp2& a, const Fp2& b, u64 p) {
    u64 ac = mul_mod(a.c0, b.c0, p);
    u64 bd = mul_mod(a.c1, b.c1, p);
    u64 ad = mul_mod(a.c0, b.c1, p);
    u64 bc = mul_mod(a.c1, b.c0, p);
    return Fp2{sub_mod(ac, bd, p), add_mod(ad, bc, p)};
}

Fp2 fp2_inv(const Fp2& a, u64 p) {
    u64 norm = add_mod(mul_mod(a.c0, a.c0, p), mul_mod(a.c1, a.c1, p), p);
    u64 inv_norm = inv_mod(norm, p);
    u64 neg_c1 = (a.c1 == 0) ? 0 : (p - a.c1);
    return Fp2{mul_mod(a.c0, inv_norm, p), mul_mod(neg_c1, inv_norm, p)};
}

Fp2 fp2_div(const Fp2& a, const Fp2& b, u64 p) {
    return fp2_mul(a, fp2_inv(b, p), p);
}

Fp2 fp2_pow(Fp2 base, u64 exp, u64 p) {
    Fp2 res = Fp2::one();
    while (exp > 0) {
        if (exp & 1ULL) res = fp2_mul(res, base, p);
        base = fp2_mul(base, base, p);
        exp >>= 1ULL;
    }
    return res;
}

// Square root in F_{p^2} when p == 3 (mod 4)
bool fp2_sqrt(const Fp2& a, u64 p, Fp2& root) {
    if (a == Fp2::zero()) {
        root = Fp2::zero();
        return true;
    }
    // Check if norm = c0^2 + c1^2 is a quadratic residue in F_p
    u64 norm = add_mod(mul_mod(a.c0, a.c0, p), mul_mod(a.c1, a.c1, p), p);
    if (pow_mod(norm, (p - 1) / 2, p) != 1) {
        return false;
    }
    u64 s = pow_mod(norm, (p + 1) / 4, p); // s^2 == norm (mod p)

    // Try candidate x0^2 = (c0 + s) / 2 (mod p)
    u64 two_inv = inv_mod(2, p);
    u64 cand = mul_mod(add_mod(a.c0, s, p), two_inv, p);
    if (pow_mod(cand, (p - 1) / 2, p) != 1 && cand != 0) {
        cand = mul_mod(sub_mod(a.c0, s, p), two_inv, p);
    }
    if (cand != 0 && pow_mod(cand, (p - 1) / 2, p) != 1) {
        return false;
    }

    u64 x0 = (cand == 0) ? 0 : pow_mod(cand, (p + 1) / 4, p);
    u64 x1 = (x0 == 0) ? pow_mod(sub_mod(0, a.c0, p), (p + 1) / 4, p)
                       : mul_mod(a.c1, inv_mod(mul_mod(2, x0, p), p), p);

    Fp2 r{x0, x1};
    if (fp2_mul(r, r, p) == a) {
        root = r;
        return true;
    }
    return false;
}

//Elliptic Curve Over F_{p^2}

struct CurveFp2 {
    Fp2 a;
    Fp2 b;
    u64 p;
};

struct PointFp2 {
    Fp2 x;
    Fp2 y;
    bool is_infinity = true;

    static PointFp2 infinity() {
        return PointFp2{Fp2::zero(), Fp2::zero(), true};
    }

    static PointFp2 affine(const Fp2& xv, const Fp2& yv) {
        return PointFp2{xv, yv, false};
    }

    bool operator==(const PointFp2& other) const {
        if (is_infinity && other.is_infinity) return true;
        if (is_infinity != other.is_infinity) return false;
        return x == other.x && y == other.y;
    }
};

bool is_on_curve(const CurveFp2& c, const PointFp2& pt) {
    if (pt.is_infinity) return true;
    Fp2 lhs = fp2_mul(pt.y, pt.y, c.p);
    Fp2 x2 = fp2_mul(pt.x, pt.x, c.p);
    Fp2 x3 = fp2_mul(x2, pt.x, c.p);
    Fp2 ax = fp2_mul(c.a, pt.x, c.p);
    Fp2 rhs = fp2_add(fp2_add(x3, ax, c.p), c.b, c.p);
    return lhs == rhs;
}

PointFp2 point_double(const CurveFp2& c, const PointFp2& pt) {
    if (pt.is_infinity || pt.y == Fp2::zero()) return PointFp2::infinity();

    Fp2 x2 = fp2_mul(pt.x, pt.x, c.p);
    Fp2 three_x2 = fp2_mul(Fp2{3 % c.p, 0}, x2, c.p);
    Fp2 num = fp2_add(three_x2, c.a, c.p);
    Fp2 two_y = fp2_mul(Fp2{2 % c.p, 0}, pt.y, c.p);
    Fp2 lam = fp2_div(num, two_y, c.p);

    Fp2 x3 = fp2_sub(fp2_mul(lam, lam, c.p), fp2_mul(Fp2{2 % c.p, 0}, pt.x, c.p), c.p);
    Fp2 y3 = fp2_sub(fp2_mul(lam, fp2_sub(pt.x, x3, c.p), c.p), pt.y, c.p);
    return PointFp2{x3, y3, false};
}

PointFp2 point_add(const CurveFp2& c, const PointFp2& p1, const PointFp2& p2) {
    if (p1.is_infinity) return p2;
    if (p2.is_infinity) return p1;

    if (p1.x == p2.x) {
        if (fp2_add(p1.y, p2.y, c.p) == Fp2::zero()) {
            return PointFp2::infinity();
        }
        return point_double(c, p1);
    }

    Fp2 lam = fp2_div(fp2_sub(p2.y, p1.y, c.p), fp2_sub(p2.x, p1.x, c.p), c.p);
    Fp2 x3 = fp2_sub(fp2_sub(fp2_mul(lam, lam, c.p), p1.x, c.p), p2.x, c.p);
    Fp2 y3 = fp2_sub(fp2_mul(lam, fp2_sub(p1.x, x3, c.p), c.p), p1.y, c.p);
    return PointFp2{x3, y3, false};
}

PointFp2 scalar_mul(const CurveFp2& c, u64 k, const PointFp2& pt) {
    PointFp2 res = PointFp2::infinity();
    PointFp2 addend = pt;
    while (k > 0) {
        if (k & 1ULL) res = point_add(c, res, addend);
        k >>= 1ULL;
        if (k > 0) addend = point_double(c, addend);
    }
    return res;
}

// Miller's Algorithm & Reduced Tate Pairing

Fp2 eval_line(const CurveFp2& c, const PointFp2& P1, const PointFp2& P2, const PointFp2& Q) {
    if (P1.is_infinity || P2.is_infinity || Q.is_infinity) {
        return Fp2::one();
    }
    if (P1.x == P2.x && fp2_add(P1.y, P2.y, c.p) == Fp2::zero()) {
        return fp2_sub(Q.x, P1.x, c.p);
    }

    Fp2 lam;
    if (P1 == P2) {
        Fp2 x2 = fp2_mul(P1.x, P1.x, c.p);
        Fp2 num = fp2_add(fp2_mul(Fp2{3 % c.p, 0}, x2, c.p), c.a, c.p);
        Fp2 den = fp2_mul(Fp2{2 % c.p, 0}, P1.y, c.p);
        lam = fp2_div(num, den, c.p);
    } else {
        lam = fp2_div(fp2_sub(P2.y, P1.y, c.p), fp2_sub(P2.x, P1.x, c.p), c.p);
    }

    Fp2 dx = fp2_sub(Q.x, P1.x, c.p);
    Fp2 dy = fp2_sub(Q.y, P1.y, c.p);
    return fp2_sub(dy, fp2_mul(lam, dx, c.p), c.p);
}

Fp2 miller(const CurveFp2& c, const PointFp2& P, const PointFp2& Q, u64 n) {
    Fp2 f = Fp2::one();
    PointFp2 T = P;

    int top_bit = 63;
    while (top_bit > 0 && ((n >> top_bit) & 1ULL) == 0) {
        --top_bit;
    }

    for (int bit = top_bit - 1; bit >= 0; --bit) {
        f = fp2_mul(f, f, c.p);
        f = fp2_mul(f, eval_line(c, T, T, Q), c.p);
        T = point_double(c, T);

        if ((n >> bit) & 1ULL) {
            f = fp2_mul(f, eval_line(c, T, P, Q), c.p);
            T = point_add(c, T, P);
        }
    }
    return f;
}

// Reduced Tate pairing tau_n(P, R) = (f_{n,P}(R + S) / f_{n,P}(S))^((p^2 - 1) / n)
bool tate_pairing(
    const CurveFp2& c,
    const PointFp2& P,
    const PointFp2& R,
    const PointFp2& S,
    u64 order_n,
    Fp2& out_val
) {
    PointFp2 RS = point_add(c, R, S);
    if (RS.is_infinity || S.is_infinity || RS == P || S == P) {
        return false;
    }

    Fp2 num = miller(c, P, RS, order_n);
    Fp2 den = miller(c, P, S, order_n);
    if (den == Fp2::zero()) {
        return false;
    }

    Fp2 raw = fp2_div(num, den, c.p);
    u64 final_exp = (c.p * c.p - 1) / order_n;
    out_val = fp2_pow(raw, final_exp, c.p);
    return true;
}

//Frey-Ruck Attack

PointFp2 random_point_fp2(const CurveFp2& c, std::mt19937_64& rng) {
    std::uniform_int_distribution<u64> dist(0, c.p - 1);
    while (true) {
        Fp2 x{dist(rng), dist(rng)};
        Fp2 x2 = fp2_mul(x, x, c.p);
        Fp2 rhs = fp2_add(fp2_add(fp2_mul(x2, x, c.p), fp2_mul(c.a, x, c.p), c.p), c.b, c.p);
        Fp2 y;
        if (fp2_sqrt(rhs, c.p, y)) {
            return PointFp2::affine(x, y);
        }
    }
}

bool solve_fp2_dlog(const Fp2& alpha, const Fp2& beta, u64 order_n, u64 p, u64& out_m) {
    Fp2 curr = Fp2::one();
    for (u64 m = 0; m < order_n; ++m) {
        if (curr == beta) {
            out_m = m;
            return true;
        }
        curr = fp2_mul(curr, alpha, p);
    }
    return false;
}

bool frey_ruck_attack(const CurveFp2& c, const PointFp2& G, const PointFp2& Q, u64 order_n, u64& result_m) {
    if (Q.is_infinity) {
        result_m = 0;
        return true;
    }

    std::mt19937_64 rng(1337);

    // Pick random auxiliary point S and random point R in E(F_{p^2}) until tau_n(G, R) != 1
    for (int attempt = 0; attempt < 64; ++attempt) {
        PointFp2 S = random_point_fp2(c, rng);
        PointFp2 R = random_point_fp2(c, rng);

        Fp2 alpha, beta;
        if (!tate_pairing(c, G, R, S, order_n, alpha)) continue;
        if (alpha == Fp2::one()) continue; // non-primitive root; pick another R

        if (!tate_pairing(c, Q, R, S, order_n, beta)) continue;

        u64 candidate = 0;
        if (solve_fp2_dlog(alpha, beta, order_n, c.p, candidate) && scalar_mul(c, candidate, G) == Q) {
            result_m = candidate;
            return true;
        }
    }

    return false;
}

// Verification

int main() {
    // Supersingular curve: y^2 = x^3 + x over F_59 (59 == 3 mod 4)
    // Generator G = (25, 30) has prime order n = 5, embedding degree k = 2 (5 | 59^2 - 1)
    u64 p = 59;
    CurveFp2 c{Fp2{1, 0}, Fp2{0, 0}, p};
    PointFp2 G = PointFp2::affine(Fp2{25, 0}, Fp2{30, 0});
    u64 n = 5;

    if (!is_on_curve(c, G) || !scalar_mul(c, n, G).is_infinity) {
        std::cerr << "Invalid generator G or order n!\n";
        return 1;
    }

    std::cout << "Testing Frey-Ruck Attack (Tate Pairing reduction to F_" << p << "^2) for m in [0, " << (n - 1) << "]...\n";
    for (u64 secret_m = 0; secret_m < n; ++secret_m) {
        PointFp2 Q = scalar_mul(c, secret_m, G);
        u64 found_m = 0;

        if (!frey_ruck_attack(c, G, Q, n, found_m) || found_m != secret_m) {
            std::cerr << "Frey-Ruck attack failed at m = " << secret_m << "\n";
            return 1;
        }

        std::cout << "  secret m = " << secret_m
                  << " -> Q = (" << Q.x.c0 << ", " << Q.y.c0 << (Q.is_infinity ? "inf" : "")
                  << ") -> recovered m = " << found_m << "\n";
    }

    return 0;
}