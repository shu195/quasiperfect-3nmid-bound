import time
from fractions import Fraction
from check_stems_9 import PRIMES, is_prime, next_admissible_2e, I_frac, U_frac

def sigma_pe(p, two_e):
    return (p**(two_e + 1) - 1) // (p - 1)

_PHI3_CACHE = {}

def phi3_admissible(p, forbidden_set):
    if p % 3 != 1:
        return False
    if p not in _PHI3_CACHE:
        val = 1 + p + p * p
        facs = set()
        bad = False
        d = 3
        while d * d <= val and d <= 50000:
            if val % d == 0:
                if d % 8 not in (1, 3):
                    bad = True
                    break
                facs.add(d)
                while val % d == 0:
                    val //= d
            d += 2
        if not bad and val > 1 and is_prime(val):
            if val % 8 not in (1, 3):
                bad = True
            else:
                facs.add(val)
        _PHI3_CACHE[p] = (facs, bad)
    facs, bad = _PHI3_CACHE[p]
    if bad:
        return False
    return not any(r in forbidden_set for r in facs)

def has_phi3_supplier(s9):
    s9_set = set(s9)
    return any(phi3_admissible(p, s9_set) for p in s9)

def main():
    t0 = time.time()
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

    eliminated_stems = 0
    capped_stems = 0
    pinned_hits = 0
    raw_candidates = 0
    survivors = []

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
            hit_cap = False

            def rec(fixed, cur_e):
                nonlocal nodes, hit_cap, pinned_hits, raw_candidates
                nodes += 1
                if nodes > 5000:
                    hit_cap = True
                    return

                lb = Fraction(1, 1)
                ub = Fraction(1, 1)
                for i, p in enumerate(s8):
                    v = I_frac(p, cur_e[i])
                    lb *= v
                    ub *= v if fixed[i] else U_frac(p)

                if lb > Fraction(2, 1):
                    return

                if all(fixed):
                    # Exact 1-integer pin!
                    A = 1
                    B = 1
                    for i, p in enumerate(s8):
                        A *= sigma_pe(p, cur_e[i])
                        B *= (p ** cur_e[i])
                    D = 2 * B - A
                    if D <= 0:
                        return
                    p9 = (A // D) + 1
                    if p9 <= p8 or p9 % 2 == 0:
                        return
                    if (A - 1) % p9 != 0:
                        return
                    if is_prime(p9):
                        pinned_hits += 1
                        survivors.append((s8 + (p9,), list(cur_e), "pinned"))
                    return

                if ub < Fraction(2, 1):
                    min_p9 = max(p8 + 2, (lb / (Fraction(2, 1) - lb)).__floor__())
                    max_p9 = (ub / (Fraction(2, 1) - ub)).__floor__() + 1
                    if max_p9 < min_p9:
                        return
                    if max_p9 - min_p9 <= 200:
                        for p9 in range(min_p9 | 1, max_p9 + 1, 2):
                            if not is_prime(p9):
                                continue
                            e9 = next_admissible_2e(p9, 1, s8_set | {p9})
                            if lb * I_frac(p9, e9) <= Fraction(2, 1) < ub * U_frac(p9):
                                raw_candidates += 1
                                s9 = s8 + (p9,)
                                if has_phi3_supplier(s9):
                                    survivors.append((s9, list(cur_e), "span<=200"))
                        return

                best_i = -1
                best_gap = Fraction(1, 1)
                for i, p in enumerate(s8):
                    if not fixed[i]:
                        g = U_frac(p) / I_frac(p, cur_e[i])
                        if g > best_gap:
                            best_gap = g
                            best_i = i
                if best_i == -1:
                    return

                f1 = list(fixed)
                f1[best_i] = True
                rec(f1, cur_e)
                if hit_cap:
                    return
                e2 = list(cur_e)
                next_e = next_admissible_2e(s8[best_i], cur_e[best_i] // 2 + 1, s8_set)
                if next_e <= cur_e[best_i]:
                    hit_cap = True
                    return
                e2[best_i] = next_e
                rec(fixed, e2)

            rec([False] * 8, mins)
            if hit_cap:
                capped_stems += 1
            else:
                eliminated_stems += 1

    dt = time.time() - t0
    print(f"Part A (477 straddling 8-stems) done in {dt:.3f}s:")
    print(f"  eliminated_stems = {eliminated_stems}")
    print(f"  capped_stems     = {capped_stems}")
    print(f"  pinned_hits      = {pinned_hits}")
    print(f"  raw_candidates   = {raw_candidates}")
    print(f"  survivors (Phi3) = {len(survivors)}")
    for s in survivors[:10]:
        print("   ", s)

if __name__ == "__main__":
    main()
