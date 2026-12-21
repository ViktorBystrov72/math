"""Exact rational comparisons and selected descents from the mantissa 8/7."""
from collections import Counter
from fractions import Fraction as F


def verify_cost():
    # Evaluate jumps of K at all its symbolic endpoints in [0,81).
    jumps = Counter()
    at_zero = 0
    for m in (1,3,9,27):
        p = 2
        while p < 4*m:
            lo, hi = 27*(F(p,m)-1), 81*F(p,m)
            if lo <= 0 < hi:
                at_zero += 1
            if 0 < lo < 81:
                jumps[lo] += 1
            if hi < 81:
                jumps[hi] -= 1
            p *= 2
    plus = [(5,6),(9,12),(45,48)]
    minus = [(18,21),(24,27),(36,37),(54,69),(72,81)]
    exact = Counter()
    for pairs, sig in ((plus,1),(minus,-1)):
        for a,b in pairs:
            exact[a] += sig
            if b < 81:
                exact[b] -= sig
    assert at_zero == 8 and jumps == exact
    for a,b in plus:
        for c,d in plus:
            lower, upper = 3*a+81, 3*b+81
            factor = 2
            while c*factor < upper:
                assert d*factor <= lower
                factor *= 2
    print('Exact jumps (8) and cost of two consecutive odd inputs verified.')


def constants():
    gl,gu = F(158496,100000), F(158497,100000)
    assert 2**158496 < 3**100000 < 2**158497
    c = F(649,1000)
    a2 = 6*(1-c/2)**2-2*gu*c*c-(F(17,2)-4*gl)*c
    a1 = 48*(1-c/2)-12*gu*c-4
    a0 = 96-18*gu-24
    assert min(a0,a1,a2)>0
    def log_bounds(x):
        u = F(x-1,x+1)
        v = 2*sum(u**(2*i+1)/(2*i+1) for i in range(30))
        return v, v+2*u**61/(61*(1-u*u))
    gamma = log_bounds(3)[1]/log_bounds(2)[0]
    assert (F(3,2)/(gamma-1)+c)*F(557862,1000000)**2 > 1
    print('Positive coefficients in (13) and the rounding in (4) verified.')


def example(heights, floor, expect_overlap):
    u = F(8,7)
    occupied,triples = set(),set()
    collisions = overlaps = total = 0
    for h in heights:
        x = int(2**h*u)
        a = x-2**h*u
        assert -F(1,3) < a <= 0 and x%2 == 1
        q = s = unmarked = 0
        while x>=2**floor:
            assert s<500
            if s:
                assert x == 3**q*F(2)**(h-s)*u + a and a>0 and x%3
                label = h-s,q,x
                collisions += label in triples
                triples.add(label)
                for j in range(4):
                    if 3**j*a < 1:
                        mark = h-s,q+j
                        overlaps += mark in occupied
                        occupied.add(mark)
                    else:
                        unmarked += 1
            if x%2:
                x,a,q = (3*x+1)//2,(3*a+1)/2,q+1
            else:
                x,a = x//2,a/2
            s += 1
        assert 2**(s+floor) > 2**h * 3**q
        assert 2*unmarked <= 17*q
        total += q
    assert bool(collisions)==bool(overlaps)==expect_overlap
    if not expect_overlap:
        assert 1000*total >= 649*max(0,len(heights)-6)**2
    print('Floor exponent',floor,'heights',heights,'odd inputs',total,
          'repeated triples',collisions,'repeated marks',overlaps)


if __name__=='__main__':
    verify_cost()
    constants()
    example((3,6,9,12,15,18,24,27,30),3,False)
    example((18,21),12,True)
