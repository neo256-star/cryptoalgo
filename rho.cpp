//
// Created by User on 11/12/2026.
//

#include "base_num.hpp"
#include <random>

struct RhoState{
        Point X;
        u64 a; //coefficient of G (mod n)
        u64 b; //coefficient of Q (mod n)
};

// Deterministic step function partitioning points into 3 subsets by X.x mod 3
void rho_step(const Curve& c, const Point& G, const Point& Q, u64 order_n, RhoState& st) {
    u64 bucket = st.X.is_infinity ? 0 : (st.X.x % 3);

    if (bucket == 0) {
        // X_{i+1} = X_i + G
        st.X = point_add(c, st.X, G);
        st.a = add_mod(st.a, 1, order_n);
    } else if (bucket == 1) {
        // X_{i+1} = 2 * X_i
        st.X = point_double(c, st.X);
        st.a = mul_mod(st.a, 2, order_n);
        st.b = mul_mod(st.b, 2, order_n);
    } else {
        // X_{i+1} = X_i + Q
        st.X = point_add(c, st.X, Q);
        st.b = add_mod(st.b, 1, order_n);
    }
}

bool pollard_rho(const Curve& c, const Point& G, const Point& Q, u64 order_n, u64& result_k) {
    if (Q.is_infinity) {
        result_k = 0;
        return true;
    }

    std::mt19937_64 rng(42); // deterministic seed; change for randomized runs
    std::uniform_int_distribution<u64> dist(0, order_n - 1);

    const int max_restarts = 20;
    for (int attempt = 0; attempt < max_restarts; ++attempt) {
        u64 a0 = (attempt == 0) ? 0 : dist(rng);
        u64 b0 = (attempt == 0) ? 0 : dist(rng);

        Point X0 = point_add(c, scalar_mul(c, a0, G), scalar_mul(c, b0, Q));
        RhoState tortoise{X0, a0, b0};
        RhoState hare{X0, a0, b0};

        // Floyd's cycle-finding loop
        for (u64 steps = 0; steps < order_n * 4 + 10; ++steps) {
            rho_step(c, G, Q, order_n, tortoise);
            rho_step(c, G, Q, order_n, hare);
            rho_step(c, G, Q, order_n, hare);

            if (tortoise.X == hare.X) {
                u64 db = sub_mod(hare.b, tortoise.b, order_n);
                if (db == 0) {
                    // Degenerate collision (b_hare == b_tortoise mod n); restart with new seed
                    break;
                }
                u64 da = sub_mod(tortoise.a, hare.a, order_n);
                u64 candidate = mul_mod(da, inv_mod(db, order_n), order_n);

                if (scalar_mul(c, candidate, G) == Q) {
                    result_k = candidate;
                    return true;
                }
                break;
            }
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

        if (!is_on_curve(c, G)) {
                std::cerr << "Generator G is not on curve!\n";
                return 1;
        }

        if (!scalar_mul(c, n, G).is_infinity) {
                std::cerr << "Order check failed: n*G is not infinity!\n";
                return 1;
        }

        std::cout << "Testing Pollard's Rho vs Brute Force for all k in [0, " << (n - 1) << "]...\n";
        for (u64 secret_k = 0; secret_k < n; ++secret_k) {
                Point Q = scalar_mul(c, secret_k, G);
                u64 found_k = 0;
                u64 expected_k = 0;

                if (!pollard_rho(c, G, Q, n, found_k) || !brute_force_dlog(c, G, Q, n, expected_k) || found_k != expected_k) {
                        std::cerr << "Mismatch at k = " << secret_k << "\n";
                        return 1;
                }

                std::cout << "  k = " << secret_k
                          << " -> Q = (" << Q.x << ", " << Q.y << (Q.is_infinity ? "inf" : "")
                          << ") -> recovered k = " << found_k << "\n";
        }

        return 0;
}0