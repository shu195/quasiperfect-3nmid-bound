#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <chrono>
#include <mutex>
#include <omp.h>

using u64 = uint64_t;
using u128 = unsigned __int128;

std::vector<u64> PRIMES;

void sieve_primes(u64 limit) {
    std::vector<uint8_t> is_p(limit + 1, 1);
    is_p[0] = is_p[1] = 0;
    for (u64 i = 2; i * i <= limit; ++i)
        if (is_p[i])
            for (u64 j = i * i; j <= limit; j += i) is_p[j] = 0;
    for (u64 i = 5; i <= limit; i += 2)
        if (is_p[i]) PRIMES.push_back(i);
}

inline int fast_min_2e_mod8(u64 p) {
    u64 r = p & 7;
    if (r == 5) return 6;
    if (r == 3) return 4;
    return 2;
}

inline double I_val(u64 p, int two_e) {
    double dp = (double)p;
    double pe = std::pow(dp, (double)two_e);
    return (dp * pe - 1.0) / ((dp - 1.0) * pe);
}

inline double U_val(u64 p) {
    return (double)p / (double)(p - 1);
}

// Precomputed admissible exponents for small primes p <= 10000 (conservative: mod-8 + small factor check)
std::vector<int> next_adm_list[10001];

void precompute_small_adm() {
    for (u64 p : PRIMES) {
        if (p > 10000) break;
        for (int e = 1; e <= 18; ++e) {
            u64 r = p & 7;
            if (r == 5 && (e % 4 == 1 || e % 4 == 2)) continue;
            if (r == 3 && (e % 2 == 1)) continue;
            if (r == 1 && (e % 4 == 2 || e % 4 == 3)) continue;
            // Check small prime factors of sigma(p^(2e)) mod 8
            bool bad = false;
            if (e <= 4 && p <= 1000) {
                u128 val = 1, pw = 1;
                for (int k = 1; k <= 2 * e; ++k) { pw *= p; val += pw; }
                u128 tmp = val;
                for (u64 d = 3; d * d <= tmp && d <= 2000; d += 2) {
                    if (tmp % d == 0) {
                        if ((d & 7) != 1 && (d & 7) != 3) { bad = true; break; }
                        while (tmp % d == 0) tmp /= d;
                    }
                }
            }
            if (!bad) next_adm_list[p].push_back(2 * e);
        }
        if (next_adm_list[p].empty()) next_adm_list[p].push_back(36);
    }
}

inline int next_e_for(u64 p, int cur_2e) {
    if (p <= 10000) {
        for (int e2 : next_adm_list[p]) {
            if (e2 > cur_2e) return e2;
        }
        return -1;
    }
    int e = cur_2e / 2 + 1;
    u64 r = p & 7;
    while (e <= 18) {
        if (r == 5 && (e % 4 == 1 || e % 4 == 2)) { ++e; continue; }
        if (r == 3 && (e % 2 == 1)) { ++e; continue; }
        if (r == 1 && (e % 4 == 2 || e % 4 == 3)) { ++e; continue; }
        return 2 * e;
    }
    return -1;
}

bool close_s9_double(const u64 s9[9], int& nodes_out) {
    int cur_e[9];
    bool fixed[9] = {false};
    for (int i = 0; i < 9; ++i) {
        cur_e[i] = (s9[i] <= 10000) ? next_adm_list[s9[i]][0] : fast_min_2e_mod8(s9[i]);
    }
    int nodes = 0;
    bool borderline = false;

    auto rec = [&](auto&& self) -> void {
        if (++nodes > 1000) { borderline = true; return; }
        double lb = 1.0, ub = 1.0;
        bool all_f = true;
        int best_i = -1;
        double best_gap = 1.0;
        for (int i = 0; i < 9; ++i) {
            double v = I_val(s9[i], cur_e[i]);
            lb *= v;
            if (fixed[i]) {
                ub *= v;
            } else {
                all_f = false;
                double u = U_val(s9[i]);
                ub *= u;
                double g = u / v;
                if (g > best_gap) { best_gap = g; best_i = i; }
            }
        }
        if (ub < 2.0 - 1e-11) return; // KILLED
        if (lb > 2.0 + 1e-11) return; // KILLED
        if (all_f || best_i == -1) {
            borderline = true; // within 1e-11 of 2.0 -> send to exact Fraction verifier
            return;
        }
        fixed[best_i] = true;
        self(self);
        fixed[best_i] = false;
        if (borderline) return;

        int saved = cur_e[best_i];
        int ne = next_e_for(s9[best_i], saved);
        if (ne < 0) { borderline = true; return; }
        cur_e[best_i] = ne;
        self(self);
        cur_e[best_i] = saved;
    };

    rec(rec);
    nodes_out = nodes;
    return !borderline;
}

int main() {
    auto t0 = std::chrono::high_resolution_clock::now();
    sieve_primes(5500000);
    precompute_small_adm();

    // Collect Part B 8-stems with p8 <= 10000
    std::vector<u64> P8;
    for (u64 p : PRIMES) { if (p > 10000) break; P8.push_back(p); }

    struct Stem8 { u64 p[8]; double ub8; };
    std::vector<Stem8> stems;
    u64 chosen[8];

    auto dfs8 = [&](auto&& self, size_t start, int depth, double prod) -> void {
        int rem = 8 - depth;
        if (rem == 0) {
            if (prod <= 2.0 + 1e-12 && prod * U_val(P8[start]) > 2.0 - 1e-12) {
                Stem8 st;
                for (int i = 0; i < 8; ++i) st.p[i] = chosen[i];
                st.ub8 = prod;
                stems.push_back(st);
            }
            return;
        }
        for (size_t i = start; i + rem < P8.size(); ++i) {
            double ub = prod * U_val(P8[i]);
            for (int j = 1; j <= rem; ++j) ub *= U_val(P8[i + j]);
            if (ub <= 2.0 - 1e-12) break;
            chosen[depth] = P8[i];
            self(self, i + 1, depth + 1, prod * U_val(P8[i]));
        }
    };
    dfs8(dfs8, 0, 0, 1.0);

    u64 total_checked = 0, total_killed = 0, total_borderline = 0;
    std::vector<std::vector<u64>> borderlines;
    std::mutex mtx;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total_checked, total_killed, total_borderline)
    for (int idx = 0; idx < (int)stems.size(); ++idx) {
        const Stem8& st = stems[idx];
        double lb8 = 1.0;
        for (int i = 0; i < 8; ++i) lb8 *= I_val(st.p[i], next_adm_list[st.p[i]][0]);
        if (lb8 > 2.0 + 1e-11) continue;

        u64 min_p9 = st.p[7] + 2;
        if (lb8 < 2.0 - 1e-12) {
            u64 m = (u64)(lb8 / (2.0 - lb8));
            if (m > min_p9) min_p9 = m - 1;
        }
        u64 max_p9 = (st.ub8 < 2.0 - 1e-12) ? (u64)(st.ub8 / (2.0 - st.ub8)) + 2 : 5500000;
        if (max_p9 < min_p9) continue;

        auto it_lo = std::lower_bound(PRIMES.begin(), PRIMES.end(), min_p9);
        auto it_hi = std::upper_bound(PRIMES.begin(), PRIMES.end(), max_p9);

        u64 s9[9];
        for (int i = 0; i < 8; ++i) s9[i] = st.p[i];

        for (auto it = it_lo; it != it_hi; ++it) {
            u64 p9 = *it;
            ++total_checked;
            int e9 = fast_min_2e_mod8(p9);
            if (lb8 * I_val(p9, e9) > 2.0 + 1e-11) {
                ++total_killed;
                continue;
            }
            s9[8] = p9;
            int nodes = 0;
            if (close_s9_double(s9, nodes)) {
                ++total_killed;
            } else {
                ++total_borderline;
                if (borderlines.size() < 20000) {
                    std::lock_guard<std::mutex> lock(mtx);
                    borderlines.emplace_back(s9, s9 + 9);
                }
            }
        }
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    double dt = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "Part B OpenMP C++ done in " << dt << "s:\n"
              << "  partB_8stems    = " << stems.size() << "\n"
              << "  total_checked   = " << total_checked << "\n"
              << "  total_killed    = " << total_killed << "\n"
              << "  total_borderline= " << total_borderline << "\n";
    if (!borderlines.empty()) {
        std::ofstream fout("C:\\Users\\Admin\\.gemini\\antigravity\\scratch\\quasiperfect_3nmid\\borderline_partB.txt");
        for (auto& v : borderlines) {
            for (int i = 0; i < 9; ++i) fout << (i ? " " : "") << v[i];
            fout << "\n";
        }
    }
    return 0;
}
