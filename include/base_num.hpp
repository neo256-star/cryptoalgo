//
// Created by User on 11/12/2026.
//

//THE MAIN INCLUDE FOLDER
#ifndef  BASE_NUM_HPP
#define BASE_NUM_HPP

#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>

using u64 = uint64_t;
using i64 = int64_t;

//  Modular Arithmetic

//ensure negative remainders are returned as positives
u64 mod_norm(i64 v, u64 mod) {
        i64 m = static_cast<i64>(mod);
        i64 r = v % m;
        if (r < 0) r += m;
        return static_cast<u64>(r);
}
//modular addition
u64 add_mod(u64 a, u64 b, u64 mod) {
        return (a + b) % mod;
}

//modular subtraction
u64 sub_mod(u64 a, u64 b, u64 mod) {
        return (a >= b) ? (a - b) : (mod - ((b - a) % mod)) % mod;
}


//modular multiplication
u64 mul_mod(u64 a, u64 b, u64 mod) {
        unsigned __int128 prod = static_cast<unsigned __int128>(a % mod) * (b % mod);
        return static_cast<u64>(prod % mod);
}

//modular exponentiation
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

//using ax + my =gcd(a,m)
i64 ext_gcd(i64 a, i64 m, i64& x, i64& y){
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

//finding modular inverse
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
        //if the gcd(a, mod) = 1.Then ax is congruent to 1 so x is the inverse
        return mod_norm(x, mod);
}

// Elliptic Curve & Point

struct Curve {
        u64 a;
        u64 b;
        u64 p;
};
// y² = x³ + ax + b  (mod p)

struct Point {
        u64 x = 0;
        u64 y = 0;
        bool is_infinity = true;
        //has an is_infinity flag because the group needs an identity element,
        //the point at infinity (𝒪), which has no affine coordinates.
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
        //treats all infinity points as equal and otherwise compares coordinates.
};
bool is_on_curve(const Curve& c, const Point& pt) {
        if (pt.is_infinity) return true;
        u64 lhs = mul_mod(pt.y, pt.y, c.p);
        u64 x2 = mul_mod(pt.x, pt.x, c.p);
        u64 x3 = mul_mod(x2, pt.x, c.p);
        u64 ax = mul_mod(c.a, pt.x, c.p);
        u64 rhs = add_mod(add_mod(x3, ax, c.p), c.b, c.p);
        return lhs == rhs;
}//checks y² == x³ + ax + b (mod p)

Point point_negate(const Curve& c, const Point& pt) {
    if (pt.is_infinity) return Point::infinity();
    u64 neg_y = (pt.y == 0) ? 0 : (c.p - pt.y);
    return Point{pt.x, neg_y, false};
}
//Since -(x, y) = (x, -y), since the curve is symmetric about the x-axis.
// p - y is -y mod p, and y = 0 stays 0.

//The Group Law
//Doubling 2P. The tangent line at P hits the curve at a third point, and reflecting it gives 2P
/*
λ  = (3x² + a) / (2y)
x₃ = λ² − 2x
y₃ = λ(x − x₃) − y
*/
Point point_double(const Curve& c, const Point& pt) {
    if (pt.is_infinity) return Point::infinity();
    if (pt.y == 0) return Point::infinity();
    //If y = 0, the tangent is vertical, so the result is 𝒪.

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
    //If either point is 𝒪, return the other.

    if (p1.x == p2.x) {
        if (add_mod(p1.y, p2.y, c.p) == 0) {
            return Point::infinity();
        }
        return point_double(c, p1);
    }/*
     If x₁ == x₂:
        If y₁ + y₂ ≡ 0, they are inverses (P + (−P)), so the result is 𝒪
        Otherwise they are the same point, so call point_double
   */

    //Otherwise, use the chord slope
    /*
    λ  = (y₂ − y₁) / (x₂ − x₁)
    x₃ = λ² − x₁ − x₂
    y₃ = λ(x₁ − x₃) − y₁
    */

    u64 dy = sub_mod(p2.y, p1.y, c.p);
    u64 dx = sub_mod(p2.x, p1.x, c.p);
    u64 lam = mul_mod(dy, inv_mod(dx, c.p), c.p);

    u64 lam2 = mul_mod(lam, lam, c.p);
    u64 x3 = sub_mod(sub_mod(lam2, p1.x, c.p), p2.x, c.p);

    u64 y3 = sub_mod(mul_mod(lam, sub_mod(p1.x, x3, c.p), c.p), p1.y, c.p);
    //Every division is mul_mod(num, inv_mod(den))

    return Point{x3, y3, false};
}

Point scalar_mul(const Curve& c, u64 k, const Point& pt) {
    Point result = Point::infinity();
    Point addend = pt;

    //uses double-and-add
     /*
        Walk through the bits of k from least significant.
        If the bit is 1, add the current addend to result.
        Each step doubles addend (P, 2P, 4P, 8P, …).
    */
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
/* It walks 0·G, 1·G, 2·G, … until it matches Q
   loops for k values from 0 to n-1, once that kG = Q, it returns k
 */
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

#endif
