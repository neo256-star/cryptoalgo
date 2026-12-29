//
// Created by User on 10/12/2026.
//
#include "../include/base_num.hpp"


struct PointHash {
    size_t operator()(const Point& pt) const {
        if (pt.is_infinity) {
            return 0x9e3779b97f4a7c15ULL;
        }
        size_t h1 = std::hash<u64>{}(pt.x);
        size_t h2 = std::hash<u64>{}(pt.y);
        return h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2));
    }
};
//is a hash function so Point can be a key in unordered_map
//uses a boost-style hash-combine with the golden-ratio constant 0x9e3779b97f4a7c15ULL

// Baby-Step Giant-Step
//we write the unknown k as k = i·m + j,   where m = ⌈√n⌉,  0 ≤ j < m,  0 ≤ i ≤ m
//Then Q = k·G = (i·m + j)·G
//Q − i·(m·G) = j·G
//Baby steps.
//Precompute j·G for j = 0 … m−1 and store point → j in a hash table (baby_table).
// 'emplace' only inserts if the key isn't present, so the smallest j wins on duplicates.
//Giant steps
//Compute S = m·G and −S
//Then start at curr = Q and repeatedly subtract S (add −S),
//checking each time whether curr is in the table:
/*
i=0: Q
i=1: Q − S
i=2: Q − 2S ...
A hit at step i with table value j means Q − i·m·G = j·G, so k = i·m + j
Verification.
The code checks candidate < order_n && scalar_mul(candidate, G) == Q before accepting.
This guards against false matches from the degenerate cases (like Q = 𝒪, handled up front with k = 0).
*/
bool bsgs(const Curve& c, const Point& G, const Point& Q, u64 order_n, u64& result_k) {
    if (Q.is_infinity) {
        result_k = 0;
        return true;
    }

    u64 m = static_cast<u64>(std::ceil(std::sqrt(static_cast<long double>(order_n))));
     //setting m to be ⌈√n⌉
    if (m == 0) m = 1;

    std::unordered_map<Point, u64, PointHash> baby_table;
    baby_table.reserve(m);

    Point baby_pt = Point::infinity();
    for (u64 j = 0; j < m; ++j) {
        if (baby_table.find(baby_pt) == baby_table.end()) {
            baby_table.emplace(baby_pt, j);
        }
        baby_pt = point_add(c, baby_pt, G);
    }

    Point giant_stride = scalar_mul(c, m, G);
    Point neg_giant_stride = point_negate(c, giant_stride);

    Point curr = Q;
    for (u64 i = 0; i <= m; ++i) {
        auto it = baby_table.find(curr);
        if (it != baby_table.end()) {
            u64 j = it->second;
            u64 candidate = i * m + j;
            if (candidate < order_n && scalar_mul(c, candidate, G) == Q) {
                result_k = candidate;
                return true;
            }
        }
        curr = point_add(c, curr, neg_giant_stride);
    }

    return false;
}



//  Verification

int main() {
    Curve c{2, 3, 97};
    Point G = Point::affine(3, 6, c.p);
    u64 n = 5;
//Check that (3, 6) is on the curve
//G has order 5, so 5·G = 𝒪

    if (!is_on_curve(c, G)) {
        std::cerr << "Generator G is not on curve!\n";
        return 1;
    }

    if (!scalar_mul(c, n, G).is_infinity) {
        std::cerr << "Order check failed: n*G is not infinity!\n";
        return 1;
    }

    std::cout << "Testing BSGS vs Brute Force for all k in [0, " << (n - 1) << "]...\n";
    for (u64 secret_k = 0; secret_k < n; ++secret_k) {
        Point Q = scalar_mul(c, secret_k, G);
        u64 found_k = 0;
        u64 expected_k = 0;

        if (!bsgs(c, G, Q, n, found_k) || !brute_force_dlog(c, G, Q, n, expected_k) || found_k != expected_k) {
            std::cerr << "Mismatch at k = " << secret_k << "\n";
            return 1;
        }

        std::cout << "  k = " << secret_k
                  << " -> Q = (" << Q.x << ", " << Q.y << (Q.is_infinity ? "inf" : "")
                  << ") -> recovered k = " << found_k << "\n";
    }

    return 0;
}