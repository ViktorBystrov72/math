"""Rational checks on numeric margins in ternary-excess and prescribed-excess.

All analytic estimates use inequalities. This does not search Collatz orbits.
Run with Python 3.9+ without -O. It does not certify the cited theorems.
"""
from fractions import Fraction as F

digits = 10**14
checks = []

def bounds(low, high):
    return F(low * digits // 1, digits), F(-(-high * digits // 1), digits)

def log_series(t, length=36):
    """Enclose a natural logarithm through twice the atanh series."""
    t = F(t)
    assert t > 0
    if t < 1:
        a, b = log_series(1/t)
        return -b, -a
    z = (t-1)/(t+1)
    assert z <= F(1,2)
    a = 2*sum(z**(2*i+1)/(2*i+1) for i in range(length))
    return bounds(a, a+2*z**(2*length+1)/((2*length+1)*(1-z*z)))

ln2lo, ln2hi = log_series(2)
def log2(t):
    a,b = log_series(t)
    return bounds(min(a/ln2lo,a/ln2hi), max(b/ln2lo,b/ln2hi))

def entropy(z):
    a,b = log2(z)
    c,d = log2(1-z)
    return bounds(-z*b-(1-z)*d, -z*a-(1-z)*c)

def check(name, v):
    assert v > 0, (name,v)
    checks.append(name)

gamma, gamma_hi = log2(3)
p0, p0_hi = bounds(1/gamma_hi,1/gamma)
check("critical above .63092",p0-F('.63092'))
check("critical below .63094",F('.63094')-p0_hi)
h0, h0_hi = entropy(p0_hi)[0],entropy(p0)[1]
check("entropy lower", h0-F('.94995552'))
check("entropy upper", F('.94995553')-h0_hi)
z = F('.633')
check("piece height", F('.984')-F('.98')*z*gamma_hi)
check("separation margin", 1-F('.994')-F('.005'))
B = (1+(1-2*z)**4)/2
check("fourth moment", -F('.98')*log2(B)[1]-F('.9729'))
check("avoiding 111", F('.958')-1-F(2,9)*log2(F(7,8))[1])
check("entropy derivative magnitude",1-log2(z/(1-z))[1])
cross = -p0*log2(z)[0]-(1-p0)*log2(1-z)[0]
check("tilted derivative",F('.951')-cross)
check("short competitors",F('.019')-5*F('.0001'))
check("long competitors",F('.019')-F('.001')-3*F('.0001')/10)
ell = gamma_hi-1
check("loss on suffix",F(1,40)-ell/1000-F(1,100))
check("trit margin",F(1,6)/gamma_hi-F(1,100)-F(1,20))
check("exponential moment tail",20*log2(F(4,3))[0]-gamma_hi-1)
d = F('.0001')  # delta/alpha
r = d/100       # upper bound on r/alpha
ratio = 1-1/gamma_hi
check("all gains",4-2*r-ratio*(5+2*r)-1)
check("other gains",2-d-2*r-ratio*(1-d+2*r))
check("power on forced predecessors",d-2*r-d/4)
check("late image",F('.943')-F('1.005')*F(15,16))
check("bad records",F('.938')-1+F('1.005')/16-d/2)
check("record deadline",10**6-400000*F('1.005'))
check("power fall", F('1e-5')*F(43,32)*F('1.005')-F('1e-6'))
check("time bound", 3-F(43,32)*F('1.005'))
check("filler cost",F(1,20)-F(1,10**5)*(4/gamma+1)*2)
check("filler lower",p0-F(1,10))
check("filler upper",1-p0_hi-F(1,10))
check("source selection",F(1,2)-F(6,10**5))
check("quarter lengths", F(1,4)-F(1,6)*F('1.01'))
check("mass ratio and trit exponent",F(1,100)-F(2,10**5))
print("Positive rational margins:",len(checks))
print("H2(log_3 2) in",float(h0),float(h0_hi))
print("upper bound on the entropy derivative in TEA Lemma 4:",float(cross))
