import time
from fractions import Fraction
from check_stems_9 import PRIMES, is_prime, next_admissible_2e, I_frac, U_frac
from solve_k9_pinned import has_phi3_supplier, sigma_pe

def collect_partA_s9():
    stems7_lt2 = []
    def dfs7(start, chosen, prod):
        rem = 7 - len(chosen)
        if rem == 0:
            if prod < Fraction(2, 1):
                stems7_lt2.append((tuple(chosen), prod))
            return
        for i in range(start, len(PRIMES) - rem + 1):
            p = PRIMES[i]
            ub = prod * U_frac(p)
            for j in range(i + 1, i + rem + 1):
                if j >= len(PRIMES):
                    ub = Fraction(0, 1)
                    break
                ub *= U_frac(PRIMES[j])
            if ub <= Fraction(2, 1):
                break
            dfs7(i + 1, chosen + [p], prod * U_frac(p))

    dfs7(0, [], Fraction(1, 1))
    s9_set_unique = set()

    for s7, pr7 in stems7_lt2:
        diff = Fraction(2, 1) - pr7
        max_p8 = (Fraction(2, 1) / diff).__floor__()
        for p8 in range(s7[-1] + 2, max_p8 + 1, 2):
            if not is_prime(p8):
                continue
            s8 = s7 + (p8,)
            s8_set = set(s8)
            mins = [next_admissible_2e(p, 1, s8_set) for p in s8]
            lb0 = Fraction(1, 1)
            ub0 = Fraction(1, 1)
            for i, p in enumerate(s8):
                lb0 *= I_frac(p, mins[i])
                ub0 *= U_frac(p)
            if lb0 > Fraction(2, 1) or ub0 <= Fraction(2, 1):
                continue

            nodes = 0
            def rec(fixed, cur_e):
                nonlocal nodes
                nodes += 1
                if nodes > 5000:
                    return
                lb = Fraction(1, 1)
                ub = Fraction(1, 1)
                for i, p in enumerate(s8):
                    v = I_frac(p, cur_e[i])
                    lb *= v
                    ub *= v if fixed[i] else U_frac(p)
                if lb > Fraction(2, 1) or all(fixed):
                    return
                if ub < Fraction(2, 1):
                    min_p9 = max(p8 + 2, (lb / (Fraction(2, 1) - lb)).__floor__())
                    max_p9 = (ub / (Fraction(2, 1) - ub)).__floor__() + 1
                    if max_p9 - min_p9 <= 200:
                        for p9 in range(min_p9 | 1, max_p9 + 1, 2):
                            if not is_prime(p9):
                                continue
                            e9 = next_admissible_2e(p9, 1, s8_set | {p9})
                            if lb * I_frac(p9, e9) <= Fraction(2, 1) < ub * U_frac(p9):
                                s9 = s8 + (p9,)
                                if has_phi3_supplier(s9):
                                    s9_set_unique.add(s9)
                        return
                best_i = max((i for i in range(8) if not fixed[i]),
                             key=lambda i: U_frac(s8[i]) / I_frac(s8[i], cur_e[i]))
                f1 = list(fixed); f1[best_i] = True
                rec(f1, cur_e)
                e2 = list(cur_e)
                ne = next_admissible_2e(s8[best_i], cur_e[best_i] // 2 + 1, s8_set)
                if ne <= cur_e[best_i]:
                    return
                e2[best_i] = ne
                rec(fixed, e2)

            rec([False] * 8, mins)
    return sorted(s9_set_unique)

def close_s9(s9):
    s9_set = set(s9)
    mins = [next_admissible_2e(p, 1, s9_set) for p in s9]
    nodes = 0
    capped = False
    sols = []

    def rec(fixed, cur_e):
        nonlocal nodes, capped
        nodes += 1
        if nodes > 2000:
            capped = True
            return
        lb = Fraction(1, 1)
        ub = Fraction(1, 1)
        for i, p in enumerate(s9):
            v = I_frac(p, cur_e[i])
            lb *= v
            ub *= v if fixed[i] else U_frac(p)
        if ub <= Fraction(2, 1):
            return
        if lb > Fraction(2, 1):
            n_min = 1
            for i, p in enumerate(s9):
                n_min *= (p ** cur_e[i])
            if lb > Fraction(2, 1) + Fraction(1, n_min):
                return
        if all(fixed):
            sig = 1
            n = 1
            for i, p in enumerate(s9):
                sig *= sigma_pe(p, cur_e[i])
                n *= (p ** cur_e[i])
            if sig == 2 * n + 1:
                sols.append((s9, list(cur_e)))
            return
        best_i = max((i for i in range(9) if not fixed[i]),
                     key=lambda i: U_frac(s9[i]) / I_frac(s9[i], cur_e[i]))
        f1 = list(fixed); f1[best_i] = True
        rec(f1, cur_e)
        if capped:
            return
        e2 = list(cur_e)
        ne = next_admissible_2e(s9[best_i], cur_e[best_i] // 2 + 1, s9_set)
        if ne <= cur_e[best_i]:
            capped = True
            return
        e2[best_i] = ne
        rec(fixed, e2)

    rec([False] * 9, mins)
    return capped, sols

def main():
    t0 = time.time()
    s9_list = collect_partA_s9()
    t1 = time.time()
    print(f"Collected {len(s9_list)} unique S9 candidates in {t1 - t0:.2f}s")

    closed = 0
    capped = 0
    all_sols = []
    for s9 in s9_list:
        is_cap, sols = close_s9(s9)
        if is_cap:
            capped += 1
        else:
            closed += 1
        all_sols.extend(sols)

    t2 = time.time()
    print(f"Closure done in {t2 - t1:.2f}s (total {t2 - t0:.2f}s):")
    print(f"  closed    = {closed}")
    print(f"  capped    = {capped}")
    print(f"  solutions = {len(all_sols)}")

if __name__ == "__main__":
    main()
