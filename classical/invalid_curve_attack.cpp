//
// Created by User on 15/12/2026.
//

#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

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

struct Point {
    u64 x = 0, y = 0;
    bool is_infinity = true;
    static Point infinity() { return Point{0, 0, true}; }
    static Point affine(u64 xv, u64 yv, u64 p) { return Point{xv % p, yv % p, false}; }
    bool operator==(const Point& o) const {
        if (is_infinity && o.is_infinity) return true;
        if (is_infinity != o.is_infinity) return false;
        return x == o.x && y == o.y;
    }
};

// Notice: point_double and point_add ONLY use 'a' and 'p' — 'b' is never used!
Point point_double_a(u64 a, u64 p, const Point& pt) {
    if (pt.is_infinity || pt.y == 0) return Point::infinity();
    u64 num = add_mod(mul_mod(3, mul_mod(pt.x, pt.x, p), p), a, p);
    u64 lam = mul_mod(num, inv_mod(mul_mod(2, pt.y, p), p), p);
    u64 x3 = sub_mod(mul_mod(lam, lam, p), mul_mod(2, pt.x, p), p);
    u64 y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, p), p), pt.y, p);
    return Point{x3, y3, false};
}

Point point_add_a(u64 a, u64 p, const Point& p1, const Point& p2) {
    if (p1.is_infinity) return p2;
    if (p2.is_infinity) return p1;
    if (p1.x == p2.x) {
        if (add_mod(p1.y, p2.y, p) == 0) return Point::infinity();
        return point_double_a(a, p, p1);
    }
    u64 lam = mul_mod(sub_mod(p2.y, p1.y, p), inv_mod(sub_mod(p2.x, p1.x, p), p), p);
    u64 x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), p1.x, p), p2.x, p);
    u64 y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, p), p), p1.y, p);
    return Point{x3, y3, false};
}

Point scalar_mul_a(u64 a, u64 p, u64 k, const Point& pt) {
    Point res = Point::infinity();
    Point addend = pt;
    while (k > 0) {
        if (k & 1ULL) res = point_add_a(a, p, res, addend);
        k >>= 1ULL;
        if (k > 0) addend = point_double_a(a, p, addend);
    }
    return res;
}

// Vulnerable static ECDH oracle: forgets to check y^2 == x^3 + a*x + b (mod p)
class VulnerableECDHServer {
    u64 a_, b_, p_, secret_d_;
public:
    VulnerableECDHServer(u64 a, u64 b, u64 p, u64 d) : a_(a), b_(b), p_(p), secret_d_(d) {}
    Point compute_shared_secret(const Point& client_pub) const {
        // BUG: missing on-curve check for b_!
        return scalar_mul_a(a_, p_, secret_d_, client_pub);
    }
};

u64 crt_combine(const std::vector<u64>& rems, const std::vector<u64>& mods) {
    u64 M = 1;
    for (size_t i = 0; i < mods.size(); ++i) M *= mods[i];
    u64 x = 0;
    for (size_t i = 0; i < mods.size(); ++i) {
        u64 mi = mods[i];
        u64 Mi = M / mi;
        u64 inv_Mi = inv_mod(Mi % mi, mi);
        x = add_mod(x, mul_mod(mul_mod(rems[i] % M, Mi % M, M), inv_Mi, M), M);
    }
    return x;
}

int main() {
    // Legitimate curve: E: y^2 = x^3 + 2x + 3 over F_101 (prime order n = 113)
    u64 a = 2, b_legit = 3, p = 101, order_n = 113;
    u64 secret_d = 87; // static server private key in [1, 112]
    VulnerableECDHServer server(a, b_legit, p, secret_d);

    // Invalid curves with same 'a = 2, p = 101' but different b', yielding points of small coprime orders:
    // b' = 1  -> P1 = (0, 1)  has order q1 = 5
    // b' = 4  -> P2 = (0, 2)  has order q2 = 7
    // b' = 11 -> P3 = (1, 14) has order q3 = 11  (5 * 7 * 11 = 385 > 113)
    struct Probe { Point pt; u64 order; };
    std::vector<Probe> probes = {
        {Point::affine(0, 1, p), 5},
        {Point::affine(0, 2, p), 7},
        {Point::affine(1, 14, p), 11}
    };

    std::vector<u64> rems, mods;
    for (size_t i = 0; i < probes.size(); ++i) {
        Point P = probes[i].pt;
        u64 q = probes[i].order;

        // Verify P has exact order q under (a, p)
        if (!scalar_mul_a(a, p, q, P).is_infinity) {
            std::cerr << "Invalid probe order\n";
            return 1;
        }

        Point leaked = server.compute_shared_secret(P);

        // Solve d_mod_q * P == leaked for d_mod_q in [0, q-1]
        Point curr = Point::infinity();
        for (u64 r = 0; r < q; ++r) {
            if (curr == leaked) {
                rems.push_back(r);
                mods.push_back(q);
                std::cout << "Probe order q = " << q << " -> leaked d mod " << q << " = " << r << "\n";
                break;
            }
            curr = point_add_a(a, p, curr, P);
        }
    }

    u64 recovered_d = crt_combine(rems, mods) % order_n;
    std::cout << "Recovered static private key d = " << recovered_d
              << " (actual = " << secret_d << ")\n";
    return (recovered_d == secret_d) ? 0 : 1;
}