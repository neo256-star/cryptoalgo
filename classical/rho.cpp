//
// Created by User on 11/12/2026.
//

#include <random>
#include "../include/base_num.hpp"

// We walk through the group in a pseudo-random way,
//and track each point as a combination of the two things we know:

//X = a·G + b·Q        (a, b are known integers mod n)

struct RhoState{
        Point X;
        u64 a; //coefficient of G (mod n)
        u64 b; //coefficient of Q (mod n)
};
//Since Q = k·G, every X is really (a + b·k)·G
/*
 * The group has only n points, so by the birthday paradox the walk repeats a point after about √n steps.
 * When two different (a, b) pairs land on the same point:
* a₁·G + b₁·Q = a₂·G + b₂·Q
 (a₁ − a₂)·G = (b₂ − b₁)·Q = (b₂ − b₁)·k·G
 so mod n
k = (a₁ − a₂) / (b₂ − b₁)
 */
// Deterministic step function partitioning points into 3 equal subsets by X.x mod 3

//the walk
//bucket = X.x mod 3
//bucket 0:  X ← X + G    a ← a + 1
//bucket 1:  X ← 2X       a ← 2a,  b ← 2b
//bucket 2:  X ← X + Q    b ← b + 1
/*
 *
* The next move depends only on the current point, so the walk is deterministic.
* Once a point repeats, the sequence loops forever, giving the "ρ" shape: a tail leading into a cycle.
Each branch updates (a, b) in lockstep with X, so the invariant X = aG + bQ always holds.
Doubling a point doubles both coefficients, which is why the second branch multiplies both a and b by 2.
x mod 3 is a cheap pseudo-random partition. The infinity point has no x, so it's forced into bucket 0.
 */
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

/*
* Floyd's cycle finding

You can't store every visited point (that would be BSGS's memory problem), so it uses Floyd's tortoise and hare:

The tortoise moves 1 step per iteration and the hare moves 2.
Once both are inside the cycle, the hare gains one position per iteration, so they must meet.
At the meeting, tortoise.X == hare.X with (usually) different (a, b), and you solve for k.

Start and restarts.
Attempt 0 starts at X₀ = 𝒪 with a = b = 0.
Later attempts pick random (a₀, b₀) and set X₀ = a₀G + b₀Q, so the invariant still holds.
The RNG is created once outside the loop, so each attempt gets fresh values.

Why restarts are needed.
A collision of points doesn't guarantee a useful relation.
If b_hare == b_tortoise (mod n), then db = 0 and there's no inverse,
because the equation only says (a₁−a₂)G = 0.
The code breaks and tries a new start.
For a large n this is rare (about 1/n), but for n = 5 it happens often, which is why there are up to 20 attempts.

Verification.
scalar_mul(candidate, G) == Q makes false answers impossible. The only failure mode is giving up.
 */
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
}