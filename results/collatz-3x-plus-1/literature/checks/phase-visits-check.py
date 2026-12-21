"""Selected orbit segments for (10), (11), (18) of phase-visits.md.

The checks use rational numbers at both thresholds. They perform no search
for long orbits. The infinite-cycle and asymptotic claims use proofs.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations


def odd_step(x):
    a = 3*x + 1
    g = (a & -a).bit_length()-1
    return a >> g, g


def sample(x, n):
    pts, divisions, heights = [x], [0], [F(x)]
    for _ in range(n):
        y, g = odd_step(pts[-1])
        pts.append(y)
        divisions.append(divisions[-1]+g)
        heights.append(heights[-1]*(3*pts[-2]+1)/(3*pts[-2]))
        assert heights[-1] == F(y << divisions[-1], 3**(len(pts)-1))
    return pts, divisions, heights


def check(x, n):
    z, s, h = sample(x, n+1)
    octaves = [a.bit_length()-1 for a in z]
    edges = [(F(a, 1 << i), F(3*a+1, 3 << i)) for a, i in zip(z, octaves)]
    tests = Counter()
    for i in {0, 1, 3, n//2, n-1, n}:
        for v in (edges[i][0], sum(edges[i])/2, edges[i][1]):
            hits = [j for j, (a, b) in enumerate(edges[:-1]) if a <= v < b]
            assert (i in hits) == (v < edges[i][1])
            tests["arcs"] += 1
            # Keep only pairs whose two successors still belong to the
            # distinct part. A visit at 5 followed by 1 meets the boundary.
            first_repeat = next((j for j in range(1,len(z)) if z[j] in z[:j]), len(z))
            for left, right in combinations(hits, 2):
                a, b = sorted((z[left], z[right]))
                if a == b:
                    continue
                gap_bits = b.bit_length() - a.bit_length()
                excess = b-(a << gap_bits)
                assert gap_bits > 0 and excess % 2 == 1
                assert 0 < 3*excess < (1 << gap_bits)
                if right+1 < first_repeat:
                    assert gap_bits >= 3
                    tests["spacing"] += 1
                if gap_bits == 2:
                    assert b == 4*a+1 and z[left+1] == z[right+1]
                    tests["coalescing pair"] += 1
            for l, r in zip(hits, hits[1:]):
                gap = r-l
                power = 3**gap
                p = s[r]-s[l]+octaves[r]-octaves[l]
                assert p >= power.bit_length()
                assert F(1 << p, power) <= h[r+1]/h[l]
                # ln(2)*Delta >= 1-3**gap / 2**ceil(gap*gamma).
                assert (1-F(power, 1 << power.bit_length()))*(z[r]+1) <= 2*F(3,2)**gap
                if z[l] != z[r]:
                    assert octaves[l] != octaves[r]
                    tests["distinct hits"] += 1
                tests["gaps"] += 1
    for i in (1, 2, 3, n//2, n-1, n):
        assert (z[i] in z[:i]) == (len(z[:i+1]) != len(set(z[:i+1])))
        if z[i] != 1:
            continue
        for cutoff in (h[i], (h[i]+h[i+1])/2, h[i+1]):
            here = z[i] in z[:i] and h[i] <= cutoff < h[i+1]
            old = z[i-1] == 1 and h[i-1] <= cutoff*F(3,4) < h[i]
            assert here == old
            assert int(here)/cutoff == F(3,4)*int(old)/(cutoff*F(3,4))
            tests["last lap"] += 1
    return tests


totals = Counter()
for start, count in [(1, 8), (5, 9), (3, 21), (27, 62), (6171, 152), (2**31-1, 145)]:
    totals += check(start, count)
assert totals["distinct hits"] >= 1 and totals["last lap"] >= 3
assert totals["spacing"] and totals["coalescing pair"]
print("Selected identities", dict(totals))
