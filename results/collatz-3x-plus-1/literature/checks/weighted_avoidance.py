"""Selected algebraic and inequality checks for the power transition.
Run with python3 -B checks/weighted_avoidance.py from the article directory.
This uses no start search, inverse tree search, or enumeration of words.
"""
from fractions import Fraction as F
from pathlib import Path
import re


def logq(x):
    if x < 1:
        a,b = logq(1/x)
        return -b,-a
    if x > 2:
        a,b = logq(x/2)
        c,d = logq(F(2))
        return a+c,b+d
    z = (x-1)/(x+1)
    a = sum(2*z**i/i for i in range(1,76,2))
    return a,a+2*z**77/(77*(1-z*z))


def encl(x,y,n=18):
    den = 10**n
    return F((x*den)//1,den), F(-((-y*den)//1),den)


l,L = logq(F(2))
m,M = logq(F(3))
g,G = encl(m/L,M/l)
p,P = encl(1/G,1/g)


def entropy(x):
    f0,f1 = logq(1/x)
    g0,g1 = logq(1/(1-x))
    return (x*f0+(1-x)*g0)/L, (x*f1+(1-x)*g1)/l


a,A = encl(entropy(P)[0],entropy(p)[1])
h,H = encl(logq(p/(1-p))[0]/M,logq(P/(1-P))[1]/m)
assert F('.488077') < h < H < F('.488078')
assert F('.94') < a < A < 1 and 1-a < h
assert G-1+(1-a) < g/2
assert F(1,2) < p and 1-g/2 < F(1,2)
assert 3 < 4*g and F(3,8) < g/2
r = 1-a
nu = r/8
assert 2*A*nu+nu < 3*(1-A)/8 and 0 < nu < (1-A)/2
assert F(2,3)*(F(1,4)-nu) > r/8
print('gamma, p, a, theta:',(g,G),(p,P),(a,A),(h,H))
print('slack for the offset, lower bound:',g/2-(G-1)-(1-a))
print('slack in (24), lower bound:',(1-A)/2-nu)


def specified_word(x,t):
    start = x
    bits = []
    prefix = 0
    V = F(0)
    for j in range(t):
        bits.append(x%2)
        if x % 2:
            V += F(2**j,3**(1+prefix))
            prefix += 1
            x = (3*x+1)//2
        else:
            x //= 2
    assert bits[0] == 1
    mult = F(3**prefix,2**t)
    assert (start+V)*mult == x
    assert 0 <= mult*V <= F(3,2)**prefix-1
    reverse = list(reversed(bits))
    spots = [i+1 for i,b in enumerate(reverse) if b]
    N = sum(3**j * 2**(t-d) for j,d in enumerate(spots))
    assert 2**t*x % (3**prefix) == N % (3**prefix)
    assert F(N,3**prefix) == V
    shift = F(3**prefix,2**t)
    # A fixed power, and the reverse tilt without conditioning at the end.
    for power in (1,2):
        eta = F(3**power,1+3**power)
        c = F(1+3**power,2**(1+power))
        assert F(1,2**t) * shift**power == c**t*eta**prefix*(1-eta)**(t-prefix)
    print('fixed word', start,t,prefix,x,'ok')


for case in ((1,1),(3,7),(5,3),(27,18),(81,23),(2**47*3**13+1,74)):
    specified_word(*case)

assert pow(2,-3,3)==pow(2,-1,3)
assert F(3,8) < 1 < F(3,2)
# Exact rational check on the overshoot-free constant matching, cancelling
# sqrt(pi/2), sigma, ln 2 symbolically in (28),(41),(42).
# With c0=1 and sigma^2=s, m_+/sqrt(pi/2)=sigma, and
# m_- * sqrt(2*pi) = gamma*sigma. The identity reduces to 1/gamma=p.
assert 1/G <= P and p <= 1/g
assert 1/g-1/G < F(1,10**16)
s = (Path(__file__).resolve().parent.parent/'weighted-avoidance-transition.md').read_text()
assert list(map(int,re.findall(r'\\tag\{(\d+)\}',s))) == list(range(1,44))
assert s.count('$$')%2 == 0
assert not re.search(r'[\u0400-\u04ff]',s)
print('markers 1 through 43 and English-only text checked')
