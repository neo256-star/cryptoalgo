//
// Created by User on 12/12/2026.
//

#include <vector>
#include "../include/base_num.hpp"

// Trial division returning pairs of (prime q, exponent e) where n = prod q^e
std::vector<std::pair<u64, u64> > factorize_order(u64 n) {
    std::vector<std::pair<u64, u64> > factors;
    u64 rem = n;

    for (u64 d = 2; d * d <= rem; ++d) {
        if (rem % d == 0) {
            u64 exp = 0;
            while (rem % d == 0) {
                rem /= d;
                ++exp;
            }
            factors.push_back(std::make_pair(d, exp));
        }
    }
    if (rem > 1) {
        factors.push_back(std::make_pair(rem, 1));
    }
    return factors;
}

// Solves d * base_pt == target_pt for 0 <= d < prime_q
bool solve_prime_subgroup_dlog(
    const Curve& c,
    const Point& base_pt,
    const Point& target_pt,
    u64 prime_q,
    u64& out_digit
) {
    Point curr = Point::infinity();
    for (u64 d = 0; d < prime_q; ++d) {
        if (curr == target_pt) {
            out_digit = d;
            return true;
        }
        curr = point_add(c, curr, base_pt);
    }
    return false;
}

// Recovers k mod (q^e) using base-q digit lifting
bool solve_prime_power_mod(
    const Curve& c,
    const Point& G,
    const Point& Q,
    u64 order_n,
    u64 q,
    u64 e,
    u64& out_rem,
    u64& out_mod
) {
    u64 q_pow_e = 1;
    for (u64 i = 0; i < e; ++i) {
        q_pow_e *= q;
    }

    // Sub-generator of prime order q: G_sub = (order_n / q) * G
    Point G_sub = scalar_mul(c, order_n / q, G);

    u64 k_partial = 0;     // accumulates d_0 + d_1*q + ... + d_{t-1}*q^{t-1}
    u64 q_power = 1;       // tracks q^t
    u64 divisor = q;       // tracks q^{t+1}

    for (u64 t = 0; t < e; ++t) {
        // Compute rhs = (order_n / q^{t+1}) * (Q - k_partial * G)
        Point kG = scalar_mul(c, k_partial, G);
        Point diff = point_add(c, Q, point_negate(c, kG));
        Point rhs = scalar_mul(c, order_n / divisor, diff);

        u64 digit = 0;
        if (!solve_prime_subgroup_dlog(c, G_sub, rhs, q, digit)) {
            return false;
        }

        k_partial += digit * q_power;
        q_power *= q;
        divisor *= q;
    }

    out_rem = k_partial % q_pow_e;
    out_mod = q_pow_e;
    return true;
}

// Combines pairwise coprime congruences: x = r_i (mod m_i)
u64 crt_combine(const std::vector<u64>& rems, const std::vector<u64>& mods) {
    u64 total_mod = 1;
    for (size_t i = 0; i < mods.size(); ++i) {
        total_mod *= mods[i];
    }

    u64 x = 0;
    for (size_t i = 0; i < mods.size(); ++i) {
        u64 mi = mods[i];
        u64 Mi = total_mod / mi;
        u64 inv_Mi = inv_mod(Mi % mi, mi);
        u64 term = mul_mod(mul_mod(rems[i] % total_mod, Mi % total_mod, total_mod), inv_Mi, total_mod);
        x = add_mod(x, term, total_mod);
    }
    return x;
}

bool pohlig_hellman(const Curve& c, const Point& G, const Point& Q, u64 order_n, u64& result_k) {
    if (Q.is_infinity) {
        result_k = 0;
        return true;
    }

    std::vector<std::pair<u64, u64> > factors = factorize_order(order_n);
    std::vector<u64> rems;
    std::vector<u64> mods;

    for (size_t i = 0; i < factors.size(); ++i) {
        u64 q = factors[i].first;
        u64 e = factors[i].second;

        u64 r_i = 0;
        u64 m_i = 0;
        if (!solve_prime_power_mod(c, G, Q, order_n, q, e, r_i, m_i)) {
            return false;
        }
        rems.push_back(r_i);
        mods.push_back(m_i);
    }

    u64 candidate = crt_combine(rems, mods);
    if (candidate < order_n && scalar_mul(c, candidate, G) == Q) {
        result_k = candidate;
        return true;
    }
    return false;
}

int main() {
    // Curve: y^2 = x^3 + 2x + 3 over F_97
    // Point G = (17, 10) has smooth composite order n = 12 = 2^2 * 3
    Curve c{2, 3, 97};
    Point G = Point::affine(17, 10, c.p);
    u64 n = 12;

    if (!is_on_curve(c, G) || !scalar_mul(c, n, G).is_infinity) {
        std::cerr << "Invalid curve or generator order!\n";
        return 1;
    }

    std::cout << "Testing Pohlig-Hellman vs Brute Force for k in [0, " << (n - 1) << "]...\n";
    for (u64 secret_k = 0; secret_k < n; ++secret_k) {
        Point Q = scalar_mul(c, secret_k, G);
        u64 found_k = 0;
        u64 expected_k = 0;

        if (!pohlig_hellman(c, G, Q, n, found_k) ||
            !brute_force_dlog(c, G, Q, n, expected_k) ||
            found_k != expected_k) {
            std::cerr << "Mismatch at k = " << secret_k << "\n";
            return 1;
        }

        std::cout << "  k = " << secret_k
                  << " -> Q = (" << Q.x << ", " << Q.y << (Q.is_infinity ? "inf" : "")
                  << ") -> recovered k = " << found_k << "\n";
    }

    return 0;
}