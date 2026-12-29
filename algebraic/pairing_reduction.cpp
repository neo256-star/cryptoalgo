//
// Created by User on 30/12/2026.
//

#include "base_num.hpp"
#include <cstdint>
#include <iostream>

using u64 = uint64_t;


// Smallest k in [1, max_k] such that p^k == 1 (mod n), or 0 if none found
u64 embedding_degree(u64 p, u64 n, u64 max_k) {
        if (n <= 1) return 0;
        u64 cur = p % n;
        for (u64 k = 1; k <= max_k; ++k) {
                if (cur == 1) return k;
                cur = static_cast<u64>((static_cast<unsigned __int128>(cur) * (p % n)) % n);
        }
        return 0;
}

// Toy multiplicative-group DLP solver in (Z/mZ)* for verifying small-k reductions
bool dlog_mod_m(u64 alpha, u64 beta, u64 m, u64 order_n, u64& out_k) {
        u64 cur = 1 % m;
        for (u64 k = 0; k < order_n; ++k) {
                if (cur == (beta % m)) {
                        out_k = k;
                        return true;
                }
                cur = static_cast<u64>((static_cast<unsigned __int128>(cur) * (alpha % m)) % m);
        }
        return false;
}

int main() {
        struct Target { u64 p; u64 n; const char* name; };
        Target targets[] = {
                {59, 5, "MOV/FR toy curve (59^2 = 1 mod 5)"},
                {97, 5, "Non-pairing toy subgroup (order 5, k > 32)"}
        };

        for (int i = 0; i < 2; ++i) {
                u64 k = embedding_degree(targets[i].p, targets[i].n, 32);
                std::cout << targets[i].name << " -> embedding degree k = " << k << "\n";
        }

        // Toy check in (Z/11Z)* where 3 has order 5 (since 3^5 = 243 = 22*11 + 1)
        u64 m = 11, n = 5, alpha = 3, secret = 4;
        u64 beta = pow_mod(alpha, secret, m);
        u64 recovered = 0;
        if (!dlog_mod_m(alpha, beta, m, n, recovered) || recovered != secret) {
                return 1;
        }
        std::cout << "Reduced F_p* DLP check: recovered k = " << recovered << "\n";
        return 0;
}