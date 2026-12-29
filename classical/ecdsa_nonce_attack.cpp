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

struct Curve { u64 a, b, p; };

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

Point point_double(const Curve& c, const Point& pt) {
    if (pt.is_infinity || pt.y == 0) return Point::infinity();
    u64 num = add_mod(mul_mod(3, mul_mod(pt.x, pt.x, c.p), c.p), c.a, c.p);
    u64 lam = mul_mod(num, inv_mod(mul_mod(2, pt.y, c.p), c.p), c.p);
    u64 x3 = sub_mod(mul_mod(lam, lam, c.p), mul_mod(2, pt.x, c.p), c.p);
    u64 y3 = sub_mod(mul_mod(lam, sub_mod(pt.x, x3, c.p), c.p), pt.y, c.p);
    return Point{x3, y3, false};
}

Point point_add(const Curve& c, const Point& p1, const Point& p2) {
    if (p1.is_infinity) return p2;
    if (p2.is_infinity) return p1;
    if (p1.x == p2.x) {
        if (add_mod(p1.y, p2.y, c.p) == 0) return Point::infinity();
        return point_double(c, p1);
    }
    u64 lam = mul_mod(sub_mod(p2.y, p1.y, c.p), inv_mod(sub_mod(p2.x, p1.x, c.p), c.p), c.p);
    u64 x3 = sub_mod(sub_mod(mul_mod(lam, lam, c.p), p1.x, c.p), p2.x, c.p);
    u64 y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, c.p), c.p), p1.y, c.p);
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

struct ECDSASig {
    u64 r;
    u64 s;
};

ECDSASig ecdsa_sign(const Curve& c, const Point& G, u64 n, u64 priv_d, u64 z_hash, u64 nonce_k) {
    Point R = scalar_mul(c, nonce_k, G);
    u64 r = R.x % n;
    u64 s = mul_mod(inv_mod(nonce_k, n), add_mod(z_hash % n, mul_mod(r, priv_d, n), n), n);
    return ECDSASig{r, s};
}

// Attack A: Exact private key recovery when two signatures share the same nonce k
bool recover_from_reused_nonce(
    u64 n,
    u64 z1, const ECDSASig& sig1,
    u64 z2, const ECDSASig& sig2,
    u64& out_priv_d
) {
    if (sig1.r != sig2.r || sig1.r == 0) return false;
    u64 ds = sub_mod(sig1.s, sig2.s, n);
    if (ds == 0) return false;

    u64 dz = sub_mod(z1 % n, z2 % n, n);
    u64 k_nonce = mul_mod(dz, inv_mod(ds, n), n);
    u64 num = sub_mod(mul_mod(sig1.s, k_nonce, n), z1 % n, n);
    out_priv_d = mul_mod(num, inv_mod(sig1.r, n), n);
    return true;
}

// Attack B: Hidden Number Problem filter when nonces are biased (0 <= k_nonce < bound_B)
// Each signature gives k_i = (s_i^-1 * r_i) * d + (s_i^-1 * z_i) (mod n)
bool recover_from_biased_nonces(
    const Curve& c,
    const Point& G,
    const Point& pub_Q,
    u64 n,
    u64 bound_B,
    const std::vector<u64>& hashes,
    const std::vector<ECDSASig>& sigs,
    u64& out_priv_d
) {
    // Use signature 0: d = (s0 * k0 - z0) * r0^-1 (mod n) for k0 in [1, bound_B - 1]
    u64 inv_r0 = inv_mod(sigs[0].r, n);
    for (u64 k0 = 1; k0 < bound_B; ++k0) {
        u64 d_cand = mul_mod(sub_mod(mul_mod(sigs[0].s, k0, n), hashes[0] % n, n), inv_r0, n);
        if (d_cand == 0) continue;

        bool all_biased = true;
        for (size_t i = 1; i < sigs.size(); ++i) {
            u64 inv_si = inv_mod(sigs[i].s, n);
            u64 ki = mul_mod(inv_si, add_mod(hashes[i] % n, mul_mod(sigs[i].r, d_cand, n), n), n);
            if (ki >= bound_B) {
                all_biased = false;
                break;
            }
        }
        if (all_biased && scalar_mul(c, d_cand, G) == pub_Q) {
            out_priv_d = d_cand;
            return true;
        }
    }
    return false;
}

int main() {
    // Curve: y^2 = x^3 + 2x + 3 over F_101, G = (6, 20) has prime order n = 113
    Curve c{2, 3, 101};
    Point G = Point::affine(6, 20, c.p);
    u64 n = 113;

    if (!scalar_mul(c, n, G).is_infinity) {
        std::cerr << "Invalid generator order!\n";
        return 1;
    }

    u64 priv_d = 74;
    Point pub_Q = scalar_mul(c, priv_d, G);

    // --- Part A: Nonce Reuse ---
    u64 reused_k = 39;
    u64 z1 = 15, z2 = 92;
    ECDSASig sig1 = ecdsa_sign(c, G, n, priv_d, z1, reused_k);
    ECDSASig sig2 = ecdsa_sign(c, G, n, priv_d, z2, reused_k);

    u64 recovered_a = 0;
    if (!recover_from_reused_nonce(n, z1, sig1, z2, sig2, recovered_a) || recovered_a != priv_d) {
        std::cerr << "Nonce reuse recovery failed!\n";
        return 1;
    }
    std::cout << "[Part A] Reused nonce -> recovered d = " << recovered_a << " (actual = " << priv_d << ")\n";

    // --- Part B: Biased Nonces (e.g., top 3 bits of 7-bit nonce forced to 0 -> k < 16) ---
    u64 bound_B = 16;
    std::vector<u64> hashes = {11, 29, 53, 88};
    std::vector<u64> biased_nonces = {9, 4, 13, 7};
    std::vector<ECDSASig> biased_sigs;
    for (size_t i = 0; i < hashes.size(); ++i) {
        biased_sigs.push_back(ecdsa_sign(c, G, n, priv_d, hashes[i], biased_nonces[i]));
    }

    u64 recovered_b = 0;
    if (!recover_from_biased_nonces(c, G, pub_Q, n, bound_B, hashes, biased_sigs, recovered_b) ||
        recovered_b != priv_d) {
        std::cerr << "Biased nonce recovery failed!\n";
        return 1;
    }
    std::cout << "[Part B] Biased nonces -> recovered d = " << recovered_b << " (actual = " << priv_d << ")\n";

    return 0;
}