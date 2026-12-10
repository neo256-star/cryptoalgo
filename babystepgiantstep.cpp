//
// Created by User on 10/12/2026.
//
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>

using u64 = uint64_t;
using i64 = int64_t;

//  Modular Arithmetic

u64 mod_norm(i64 v, u64 mod) {
    i64 m = static_cast<i64>(mod);
    i64 r = v % m;
    if (r < 0) r += m;
    return static_cast<u64>(r);
}

u64 add_mod(u64 a, u64 b, u64 mod) {
    return (a + b) % mod;
}

u64 sub_mod(u64 a, u64 b, u64 mod) {
    return (a >= b) ? (a - b) : (mod - ((b - a) % mod)) % mod;
}

u64 mul_mod(u64 a, u64 b, u64 mod) {
    unsigned __int128 prod = static_cast<unsigned __int128>(a % mod) * (b % mod);
    return static_cast<u64>(prod % mod);
}

i64 ext_gcd(i64 a, i64 m, i64& x, i64& y) {
    if (m == 0) {
        x = 1;
        y = 0;
        return a;
    }
    i64 x1 = 0, y1 = 0;
    i64 g = ext_gcd(m, a % m, x1, y1);
    x = y1;
    y = x1 - (a / m) * y1;
    return g;
}

u64 inv_mod(u64 a, u64 mod) {
    a %= mod;
    if (a == 0) {
        throw std::domain_error("Modular inverse of 0 does not exist");
    }
    i64 x = 0, y = 0;
    i64 g = ext_gcd(static_cast<i64>(a), static_cast<i64>(mod), x, y);
    if (g != 1) {
        throw std::domain_error("Modular inverse does not exist (not coprime)");
    }
    return mod_norm(x, mod);
}

// Elliptic Curve & Point

struct Curve {
    u64 a;
    u64 b;
    u64 p;
};

struct Point {
    u64 x = 0;
    u64 y = 0;
    bool is_infinity = true;

    static Point infinity() {
        return Point{0, 0, true};
    }

    static Point affine(u64 x_val, u64 y_val, u64 p) {
        return Point{x_val % p, y_val % p, false};
    }

    bool operator==(const Point& other) const {
        if (is_infinity && other.is_infinity) return true;
        if (is_infinity != other.is_infinity) return false;
        return x == other.x && y == other.y;
    }
};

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

bool is_on_curve(const Curve& c, const Point& pt) {
    if (pt.is_infinity) return true;
    u64 lhs = mul_mod(pt.y, pt.y, c.p);
    u64 x2 = mul_mod(pt.x, pt.x, c.p);
    u64 x3 = mul_mod(x2, pt.x, c.p);
    u64 ax = mul_mod(c.a, pt.x, c.p);
    u64 rhs = add_mod(add_mod(x3, ax, c.p), c.b, c.p);
    return lhs == rhs;
}

Point point_negate(const Curve& c, const Point& pt) {
    if (pt.is_infinity) return Point::infinity();
    u64 neg_y = (pt.y == 0) ? 0 : (c.p - pt.y);
    return Point{pt.x, neg_y, false};
}

Point point_double(const Curve& c, const Point& pt) {
    if (pt.is_infinity) return Point::infinity();
    if (pt.y == 0) return Point::infinity();

    u64 x2 = mul_mod(pt.x, pt.x, c.p);
    u64 three_x2 = mul_mod(3, x2, c.p);
    u64 num = add_mod(three_x2, c.a, c.p);
    u64 two_y = mul_mod(2, pt.y, c.p);
    u64 lam = mul_mod(num, inv_mod(two_y, c.p), c.p);

    u64 lam2 = mul_mod(lam, lam, c.p);
    u64 two_x = mul_mod(2, pt.x, c.p);
    u64 x3 = sub_mod(lam2, two_x, c.p);

    u64 dx = sub_mod(pt.x, x3, c.p);
    u64 y3 = sub_mod(mul_mod(lam, dx, c.p), pt.y, c.p);

    return Point{x3, y3, false};
}

Point point_add(const Curve& c, const Point& p1, const Point& p2) {
    if (p1.is_infinity) return p2;
    if (p2.is_infinity) return p1;

    if (p1.x == p2.x) {
        if (add_mod(p1.y, p2.y, c.p) == 0) {
            return Point::infinity();
        }
        return point_double(c, p1);
    }

    u64 dy = sub_mod(p2.y, p1.y, c.p);
    u64 dx = sub_mod(p2.x, p1.x, c.p);
    u64 lam = mul_mod(dy, inv_mod(dx, c.p), c.p);

    u64 lam2 = mul_mod(lam, lam, c.p);
    u64 x3 = sub_mod(sub_mod(lam2, p1.x, c.p), p2.x, c.p);

    u64 y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, c.p), c.p), p1.y, c.p);

    return Point{x3, y3, false};
}

Point scalar_mul(const Curve& c, u64 k, const Point& pt) {
    Point result = Point::infinity();
    Point addend = pt;

    while (k > 0) {
        if (k & 1ULL) {
            result = point_add(c, result, addend);
        }
        k >>= 1ULL;
        if (k > 0) {
            addend = point_double(c, addend);
        }
    }
    return result;
}

// Baby-Step Giant-Step

bool bsgs(const Curve& c, const Point& G, const Point& Q, u64 order_n, u64& result_k) {
    if (Q.is_infinity) {
        result_k = 0;
        return true;
    }

    u64 m = static_cast<u64>(std::ceil(std::sqrt(static_cast<long double>(order_n))));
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

bool brute_force_dlog(const Curve& c, const Point& G, const Point& Q, u64 order_n, u64& result_k) {
    Point curr = Point::infinity();
    for (u64 k = 0; k < order_n; ++k) {
        if (curr == Q) {
            result_k = k;
            return true;
        }
        curr = point_add(c, curr, G);
    }
    return false;
}

//  Verification

int main() {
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