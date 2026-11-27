import time
from fractions import Fraction

def sieve(limit):
    s = bytearray([1]) * (limit + 1)
    s[0] = s[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if s[i]:
            s[i*i:limit+1:i] = bytearray(len(s[i*i:limit+1:i]))
    return [i for i in range(5, limit + 1) if s[i]]

PRIMES = sieve(500)

def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        if a >= n:
            break
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

_SIGMA_CACHE = {}

def sigma_info(p, e):
    key = (p, e)
    if key in _SIGMA_CACHE:
        return _SIGMA_CACHE[key]
    if p % 8 == 5 and (e % 4) in (1, 2):
        _SIGMA_CACHE[key] = (set(), True)
        return _SIGMA_CACHE[key]
    if p % 8 == 3 and (e % 2) == 1:
        _SIGMA_CACHE[key] = (set(), True)
        return _SIGMA_CACHE[key]
    if p % 8 == 1 and (e % 4) in (2, 3):
        _SIGMA_CACHE[key] = (set(), True)
        return _SIGMA_CACHE[key]

    val = (p**(2*e + 1) - 1) // (p - 1)
    facs = set()
    d = 3
    while d * d <= val and d <= 50000:
        if val % d == 0:
            if d % 8 not in (1, 3):
                _SIGMA_CACHE[key] = (facs, True)
                return _SIGMA_CACHE[key]
            facs.add(d)
            while val % d == 0:
                val //= d
        d += 2
    if val > 1 and is_prime(val):
        if val % 8 not in (1, 3):
            _SIGMA_CACHE[key] = (facs, True)
            return _SIGMA_CACHE[key]
        facs.add(val)
    _SIGMA_CACHE[key] = (facs, False)
    return _SIGMA_CACHE[key]

def next_admissible_2e(p, min_e, forbidden_set):
    for e in range(min_e, 18):
        facs, bad = sigma_info(p, e)
        if bad:
            continue
        if any(r in forbidden_set for r in facs):
            continue
        return 2 * e
    return 36

def I_frac(p, two_e):
    return Fraction(p**(two_e + 1) - 1, (p - 1) * (p**two_e))

def U_frac(p):
    return Fraction(p, p - 1)

def main():
    t0 = time.time()
    stems7_gt2 = []
    stems7_lt2 = []

    def dfs7(start, chosen, prod):
        rem = 7 - len(chosen)
        if rem == 0:
            if prod > Fraction(2, 1):
                stems7_gt2.append((tuple(chosen), prod))
            else:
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
    print(f"(a) 7-stems with prod > 2: {len(stems7_gt2)}")
    for s7, _ in stems7_gt2:
        s7_set = set(s7)
        lb = Fraction(1, 1)
        n_min = 1
        for p in s7:
            e2 = next_admissible_2e(p, 1, s7_set)
            lb *= I_frac(p, e2)
            n_min *= (p**e2)
        ok = lb > Fraction(2, 1) + Fraction(1, n_min)
        print(f"    {s7}: exact lb = {float(lb):.8f} > 2 + 1/n_min ? {ok}")
        assert ok

    print(f"(b) 7-stems with prod < 2 that can reach > 2 with an 8th prime: {len(stems7_lt2)}")

    unseparated = []
    finite_branches = 0
    total_straddling_8 = 0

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
            total_straddling_8 += 1

            def rec(fixed, cur_e, depth):
                nonlocal finite_branches
                lb = Fraction(1, 1)
                ub = Fraction(1, 1)
                for i, p in enumerate(s8):
                    if fixed[i]:
                        v = I_frac(p, cur_e[i])
                        lb *= v
                        ub *= v
                    else:
                        lb *= I_frac(p, cur_e[i])
                        ub *= U_frac(p)
                if lb > Fraction(2, 1):
                    return True
                if ub <= Fraction(2, 1):
                    finite_branches += 1
                    return True
                if depth >= 8:
                    return False
                best_i = -1
                best_gap = Fraction(1, 1)
                for i, p in enumerate(s8):
                    if not fixed[i]:
                        g = U_frac(p) / I_frac(p, cur_e[i])
                        if g > best_gap:
                            best_gap = g
                            best_i = i
                if best_i == -1:
                    return False
                f1 = list(fixed)
                f1[best_i] = True
                if not rec(f1, cur_e, depth + 1):
                    return False
                e2 = list(cur_e)
                e2[best_i] = next_admissible_2e(s8[best_i], cur_e[best_i] // 2 + 1, s8_set)
                return rec(fixed, e2, depth + 1)

            if not rec([False] * 8, mins, 0):
                unseparated.append(s8)

    dt = time.time() - t0
    print(f"Total straddling 8-stems: {total_straddling_8}")
    print(f"Finite 8-stem branches (ub <= 2, bounding p_9): {finite_branches}")
    print(f"Unseparated infinite 8-stems (depth <= 8): {len(unseparated)}")
    for u in unseparated:
        print("  UNSEPARATED:", u)
    print(f"Done in {dt:.3f}s")

if __name__ == "__main__":
    main()
