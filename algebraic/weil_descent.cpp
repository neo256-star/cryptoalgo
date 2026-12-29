//
// Created by User on 30/12/2026.
//

#include "base_num.hpp"
#include <cstdint>
#include <iostream>
#include <vector>

using u64 = uint64_t;

struct GhsAudit {
        u64 q;
        u64 m;
        bool has_composite_descent;
        u64 smallest_divisor;
        u64 naive_genus_bound;
};

GhsAudit audit_weil_descent(u64 q, u64 m) {
        GhsAudit out{q, m, false, 0, 0};
        for (u64 d = 2; d * d <= m; ++d) {
                if (m % d == 0) {
                        out.has_composite_descent = true;
                        out.smallest_divisor = d;
                        break;
                }
        }
        if (!out.has_composite_descent) {
                return out;
        }

        // Illustrative upper-bound scaling (not a tight GHS theorem for every curve):
        u64 base = (q == 2) ? 2 : q;
        u64 bound = 1;
        for (u64 i = 0; i < out.smallest_divisor - 1; ++i) {
                if (bound > UINT64_MAX / base) {
                        bound = UINT64_MAX;
                        break;
                }
                bound *= base;
        }
        if (q == 2 && bound > 0) bound -= 1;
        out.naive_genus_bound = bound;
        return out;
}

int main() {
        struct Case { u64 q; u64 m; const char* label; };
        std::vector<Case> cases = {
                {2, 163, "Prime-degree binary (NIST B-163 style)"},
                {2, 155, "Composite binary (m = 5 * 31)"},
                {3, 6,   "Small composite extension F_{3^6}"},
                {97, 1,  "Prime field F_97"}
        };

        for (size_t i = 0; i < cases.size(); ++i) {
                GhsAudit a = audit_weil_descent(cases[i].q, cases[i].m);
                std::cout << cases[i].label << " (F_" << a.q << "^" << a.m << "): ";
                if (!a.has_composite_descent) {
                        std::cout << "no nontrivial subfield descent divisor\n";
                } else {
                        std::cout << "divisor d=" << a.smallest_divisor
                                  << ", illustrative genus bound=" << a.naive_genus_bound << "\n";
                }
        }
        return 0;
}