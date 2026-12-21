"""Small, independent checks for descent-remainder.md. No integer-orbit search."""
from fractions import Fraction
from math import comb, floor, log, sqrt, fsum, pi

def require(ok, message):
    if not ok:
        raise ArithmeticError(message)

def lattice_checks(limit):
    # Exact floor(log_3(2^n)) using monotonic powers, and dates of the drop.
    p3, k = 1, 0
    floors = [0]
    legal = [{0: 1}]
    free = [{}]
    summed = [1]
    endpoints = 0
    drops = 0
    for n in range(1, limit+1):
        while 3*p3 < 2**n:
            p3 *= 3
            k += 1
        floors.append(k)
        row = {j: legal[n-1].get(j, 0)+legal[n-1].get(j-1, 0)
               for j in range(k+1, n+1)}
        legal.append(row)
        free.append({j: comb(n, j) for j in row})
        summed.append(sum(row.values()))
        # Compare the positive endpoint kernel to the logarithmic derivative
        # recurrence (7), with an integer formal parameter for the number of ones.
        check = {}
        for l in range(n):
            for a, c in legal[l].items():
                for b, d in free[n-l].items():
                    check[a+b] = check.get(a+b, 0) + c*d
        require(check == {j: n*v for j, v in row.items()}, ('recurrence', n))
        endpoints += len(row)
        if n == 1:
            continue
        drop = 2*summed[n-1]-summed[n]
        require(drop == legal[n-1].get(k, 0), ('last zero', n))
        require(bool(drop) == (floors[n] > floors[n-1]), ('phase', n))
        if drop:
            drops += 1
            require(n == (3**k).bit_length(), ('clocks', n))
            require((n-1)*drop >= comb(n-1, k), ('rotations', n))
    return endpoints, drops

def saw(t):
    return t % 1 - Fraction(1, 2)

def phase_checks():
    # Identity preceding (15) after removing common fractional powers.
    tests = 0
    for i, j in [(0, 0), (0, 4), (6, 6), (6, 0), (7, 4),
                 (10, -5), (-2, -7), (14, 28), (1, 13), (-1, -1)]:
        t, u = Fraction(i, 7), Fraction(j, 7)
        e = u%1+(t-u)%1-t%1
        require(e in [0, 1], 'exponent')
        for r in (Fraction(1, 5), Fraction(3, 7), Fraction(7, 8)):
            require(r**(1-e)/(1-r) == r/(1-r)+e, ('product', t, u))
            require(e == saw(u)+saw(t-u)+1-t%1, 'saw')
            tests += 1
    return tests

def congruences():
    # Last few ternary digits from a nonperiodic handcrafted word.
    word = '1101100111101011100011010111'
    J, A, m = 0, 0, len(word)
    for b, c in enumerate(map(int, word)):
        A = 3**c*A+c*(1 << b)
        J += c
    total = 0
    for width in (1, 2, 3, 4, 7, 11, m):
        for h in range(1, word[-width:].count('1') + 1):
            mod = 3**h
            j = residue = 0
            for b, v in enumerate(map(int, reversed(word[-width:])), 1):
                residue += v*3**j*pow(2, -b, mod)
                j += v
            require((A*pow(2, -m, mod)-residue) % mod == 0,
                    ('ternary', width, h))
            total += 1
    return total

def arithmetic_check(n):
    # (18) and its two endpoint terms. Use an irrational quadratic surrogate
    # with a tightly controlled truncation. These checks are numerical only.
    p = (sqrt(5)-1)/2
    k = 1/sqrt(2*pi*p*(1-p))
    # Compute C_n-C_{n-1} after aligning the shifted sawtooth exactly.
    # Beyond n the resulting weights are absolutely O(j^-3/2).
    def s(m):
        return (m*p)%1-0.5
    def w(m, j):
        if not j:
            return 0
        if j < m:
            root = sqrt(1-j/m)
            return 1/(sqrt(j)*root*(1+root))
        return -m/(j*sqrt(j))
    def term(j):
        return ((w(n,j)-w(n-1,j))*s(j)
                +(w(n,j)-w(n-1,j-1))*s(n-j))
    cut = 32*n
    lhs = k*fsum(term(j) for j in range(1,cut+1))
    rhs = 1.5*k*(s(n-1)+fsum((1/sqrt(j)-1/sqrt(j-1))*s(n-j)
                               for j in range(2,cut+1)))
    require(abs(lhs-rhs) < 8/sqrt(n), ('increment', n))
    return lhs, rhs

if __name__ == '__main__':
    e, d = lattice_checks(112)
    print(f'Exact identities: {e} endpoints, {d} allowed dates above one')
    print(f'Exact products at and away from jumps: {phase_checks()}')
    print(f'Exact suffix congruences: {congruences()}')
    for n in (128, 729, 4096):
        l, r = arithmetic_check(n)
        print(f'Truncated (18) at n={n}, two sides {l:.8f} and {r:.8f}')
