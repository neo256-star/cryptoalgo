//
// Created by User on 12/12/2026.
//


#include <vector>
#include "../include/base_num.hpp"

bool pollard_kangaroo(
    const Curve& c,
    const Point& G,
    const Point& Q,
    u64 order_n,
    u64 low,
    u64 high,
    u64& result_k
) {
    if (low > high) return false;
    if (low == high) {
        if (scalar_mul(c, low, G) == Q) {
            result_k = low;
            return true;
        }
        return false;
    }

    u64 width = high - low;

    // Build power-of-two jump sizes {1, 2, 4, ...} whose mean is roughly sqrt(width) / 2
    int num_jumps = 1;
    while ((1ULL << num_jumps) < width && num_jumps < 32) {
        ++num_jumps;
    }
    if (num_jumps < 2) num_jumps = 2;

    std::vector<u64> jump_sizes(num_jumps);
    std::vector<Point> jump_points(num_jumps);
    u64 jump_sum = 0;
    for (int i = 0; i < num_jumps; ++i) {
        jump_sizes[i] = 1ULL << i;
        jump_points[i] = scalar_mul(c, jump_sizes[i], G);
        jump_sum += jump_sizes[i];
    }
    u64 mean_jump = jump_sum / static_cast<u64>(num_jumps);
    if (mean_jump == 0) mean_jump = 1;

    // Tame kangaroo starts at high * G and takes ~2 * sqrt(width) hops
    u64 tame_steps = static_cast<u64>(2.0 * std::sqrt(static_cast<long double>(width))) + 4;

    // Retry with slightly shifted jump tables if a walk misses the tame trap
    for (int attempt = 0; attempt < 16; ++attempt) {
        Point tame_pt = scalar_mul(c, high, G);
        u64 tame_dist = 0;

        for (u64 s = 0; s < tame_steps; ++s) {
            u64 idx = (tame_pt.is_infinity ? 0 : (tame_pt.x + static_cast<u64>(attempt))) % static_cast<u64>(num_jumps);
            tame_pt = point_add(c, tame_pt, jump_points[idx]);
            tame_dist += jump_sizes[idx];
        }

        // Wild kangaroo starts at Q = k * G and hops until it hits tame_pt
        // or travels past the maximum possible distance (width + tame_dist)
        Point wild_pt = Q;
        u64 wild_dist = 0;
        u64 max_wild_dist = width + tame_dist;

        while (wild_dist <= max_wild_dist) {
            if (wild_pt == tame_pt) {
                // (k + wild_dist) * G == (high + tame_dist) * G
                u64 total_tame = (high + tame_dist) % order_n;
                u64 total_wild = wild_dist % order_n;
                u64 candidate = sub_mod(total_tame, total_wild, order_n);

                if (candidate >= low && candidate <= high && scalar_mul(c, candidate, G) == Q) {
                    result_k = candidate;
                    return true;
                }
                break;
            }

            u64 idx = (wild_pt.is_infinity ? 0 : (wild_pt.x + static_cast<u64>(attempt))) % static_cast<u64>(num_jumps);
            wild_pt = point_add(c, wild_pt, jump_points[idx]);
            wild_dist += jump_sizes[idx];
        }
    }

    return false;
}

int main() {
        // Curve: y^2 = x^3 + 2x + 3 over F_97
        // Generator G = (3, 6) has prime order n = 5
        Curve c{2, 3, 97};
        Point G = Point::affine(3, 6, c.p);
        u64 n = 5;

        if (!is_on_curve(c, G) || !scalar_mul(c, n, G).is_infinity) {
                std::cerr << "Invalid curve or generator order!\n";
                return 1;
        }

        std::cout << "Testing Pollard's Kangaroo vs Brute Force for k in [0, " << (n - 1) << "]...\n";
        for (u64 secret_k = 0; secret_k < n; ++secret_k) {
                Point Q = scalar_mul(c, secret_k, G);
                u64 found_k = 0;
                u64 expected_k = 0;

                if (!pollard_kangaroo(c, G, Q, n, 0, n - 1, found_k) ||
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