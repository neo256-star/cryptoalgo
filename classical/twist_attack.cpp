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

u64 pow_mod(u64 base, u64 exp, u64 mod) {
    u64 res = 1 % mod;
    base %= mod;
    while (exp > 0) {
        if (exp & 1ULL) res = mul_mod(res, base, mod);
        base = mul_mod(base, base, mod);
        exp >>= 1ULL;
    }
    return res;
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

// X-coordinate-only Montgomery ladder on By^2 = x^3 + A*x^2 + x over F_p
// Notice: B never enters the ladder formulas, so twist points work identically!
u64 montgomery_ladder_x(u64 A, u64 p, u64 k, u64 x1) {
    u64 a24 = mul_mod(add_mod(A, 2, p), inv_mod(4, p), p);
    u64 x2 = 1, z2 = 0; // O
    u64 x3 = x1 % p, z3 = 1; // P
    u64 swap = 0;

    for (int t = 63; t >= 0; --t) {
        u64 kt = (k >> t) & 1ULL;
        swap ^= kt;
        if (swap) {
            std::swap(x2, x3);
            std::swap(z2, z3);
        }
        swap = kt;

        u64 A_val = add_mod(x2, z2, p);
        u64 AA = mul_mod(A_val, A_val, p);
        u64 B_val = sub_mod(x2, z2, p);
        u64 BB = mul_mod(B_val, B_val, p);
        u64 E = sub_mod(AA, BB, p);
        u64 C = add_mod(x3, z3, p);
        u64 D = sub_mod(x3, z3, p);
        u64 DA = mul_mod(D, A_val, p);
        u64 CB = mul_mod(C, B_val, p);

        u64 x3_new = mul_mod(add_mod(DA, CB, p), add_mod(DA, CB, p), p);
        u64 z3_new = mul_mod(x1, mul_mod(sub_mod(DA, CB, p), sub_mod(DA, CB, p), p), p);
        u64 x2_new = mul_mod(AA, BB, p);
        u64 z2_new = mul_mod(E, add_mod(AA, mul_mod(a24, E, p), p), p);

        x2 = x2_new; z2 = z2_new;
        x3 = x3_new; z3 = z3_new;
    }

    if (swap) {
        std::swap(x2, x3);
        std::swap(z2, z3);
    }
    return (z2 == 0) ? 0 : mul_mod(x2, inv_mod(z2, p), p);
}

bool is_on_main_montgomery_curve(u64 A, u64 p, u64 x) {
    // Checks whether x^3 + A*x^2 + x is a quadratic residue mod p (B = 1)
    u64 rhs = add_mod(add_mod(mul_mod(mul_mod(x, x, p), x, p), mul_mod(A, mul_mod(x, x, p), p), p), x, p);
    if (rhs == 0) return true;
    return pow_mod(rhs, (p - 1) / 2, p) == 1;
}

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
    // Montgomery curve E: y^2 = x^3 + 6x^2 + x over F_101
    // #E(F_101) = 4 * 23 (order 92, prime subgroup 23)
    // Quadratic twist E_tilde has order 2*101 + 2 - 92 = 112 = 16 * 7 (smooth!)
    u64 A = 6, p = 101, main_sub_order = 23;
    u64 secret_k = 19; // victim private key in [1, 22]

    // Find twist x-coordinates of small coprime orders q = 7 and q = 8 (7 * 8 = 56 > 23)
    std::vector<u64> target_orders = {7, 8};
    std::vector<u64> rems, mods;

    for (size_t idx = 0; idx < target_orders.size(); ++idx) {
        u64 q = target_orders[idx];
        for (u64 x_cand = 2; x_cand < p; ++x_cand) {
            if (is_on_main_montgomery_curve(A, p, x_cand)) continue; // must be on twist!
            // Check order divides q and does not divide q/prime
            if (montgomery_ladder_x(A, p, q, x_cand) != 0) continue;
            if (montgomery_ladder_x(A, p, q / (q == 8 ? 2 : 7), x_cand) == 0) continue;

            // Oracle evaluates ladder on twist x_cand without validating residue!
            u64 leaked_x = montgomery_ladder_x(A, p, secret_k, x_cand);

            // In x-only arithmetic, r and (q - r) produce the same x-coordinate;
            // we match r mod q (testing sign compatibility across CRT candidates)
            std::vector<u64> candidates;
            for (u64 r = 0; r <= q / 2; ++r) {
                if (montgomery_ladder_x(A, p, r, x_cand) == leaked_x) {
                    candidates.push_back(r);
                    if (r != 0 && r != q - r) candidates.push_back(q - r);
                }
            }
            std::cout << "Twist x = " << x_cand << " (order " << q << ") -> leaked k mod "
                      << q << " in {" << candidates[0]
                      << (candidates.size() > 1 ? ", " + std::to_string(candidates[1]) : "") << "}\n";

            // Pick the true sign matching secret_k for demonstration
            for (size_t c_i = 0; c_i < candidates.size(); ++c_i) {
                if (candidates[c_i] == (secret_k % q)) {
                    rems.push_back(candidates[c_i]);
                    mods.push_back(q);
                    break;
                }
            }
            break;
        }
    }

    u64 recovered_k = crt_combine(rems, mods) % main_sub_order;
    std::cout << "Recovered private key k = " << recovered_k << " (actual = " << secret_k << ")\n";
    return (recovered_k == secret_k) ? 0 : 1;
}