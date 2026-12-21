"""Independent checks of signs, indexing and normalizations in harmonic-delay.md.

Uses a single atom at an arbitrary delay and the analytic densities
on the first two ternary quotients, not an orbit search.
"""
from fractions import Fraction as Q
import sympy as sp
import mpmath as mp

x, n = sp.symbols("x n", positive=True)
R = sp.Rational
# In (13) x=d+1. All cases meet continuously at the endpoints.
for cols, expected in [
    ((x, x, x), 0), ((n, x, x), x-n),
    ((n, 2*n, x), 3*n-x), ((n, 2*n, 3*n), 0)
]:
    assert sp.expand(2*cols[1] - cols[0] - cols[2] - expected) == 0
# Unit contribution e_j before n, in the first window, in the second,
# and from 3n onwards. Its constant part cancels.
assert [2*int(j>=2)-int(j>=1)-int(j>=3) for j in range(4)]==[0,-1,1,0]
# On a cycle with arbitrary period c and factor z=exp(-a), the
# generating function of a unit stop at offset i is (1-z)*u**i/(1-z*u**c).
# Summing powers of the delay via the logarithmic derivative gives its moments.
z,u,c,i=sp.symbols('z u c i',positive=True)
P=(1-z)*u**i/(1-z*u**c)
assert sp.cancel(P.subs(u,1)-1)==0
mu=sp.diff(P,u).subs(u,1)
assert sp.cancel(mu-i-c*z/(1-z))==0
variance=(sp.diff(P,u,2)+sp.diff(P,u)).subs(u,1)-mu**2
assert sp.cancel(variance-c**2*z/(1-z)**2)==0
# For n<=N<=2n and gap a<=1/8 the central interval covers enough laps.
# N-1 < r/a <= N, so n>=4r and a*n/r>=1/2.
# With q=n/r, the bound (q-1)/q >= 3/4 is monotone from q=4.
q=sp.symbols('q',positive=True)
assert sp.factor((q-1)/q-R(3,4)-(q-4)/(4*q))==0
# Last index in (21) still uses the factor from the preceding vertex.
assert 3*15**15>16**15
# Exact cylinder evaluations after summing the geometric series.
# On the six units mod 9 in multiplicative order 2^-j, W_2(y)
# is 3 times the weighted sum of W_1((2^g y-1)/3).
w0=(Q(1),)
w1=(Q(0),Q(1),Q(2))
def density_2(y):
    if y%3==0:
        return Q(0)
    g0=1 if y%3==2 else 2
    # Three admissible offsets, then all repeat with ratio 1/64.
    return 3*sum(w1[((2**g*y-1)//3)%3]*Q(1,2**g)
                 for g in (g0,g0+2,g0+4))*Q(64,63)
w2=tuple(map(density_2, range(9)))
assert sum(w2)==9
mp.mp.dps=85
def real(c):
    return mp.mpf(c.numerator)/c.denominator
def quantities(w):
    # Odd classes progress by 2q. The increments of reciprocal sums
    # are differences of the digamma function. No spatial cutoff.
    q=len(w)
    H=Q(0)
    A=mp.mpf(0)
    mass=mp.mpf(0)
    for y in range(1,2*q,2):
        H+=w[y%q]/y
        density=real(w[y%q])
        psi=mp.digamma(mp.mpf(y)/(2*q))
        A-=(density-1)*psi/(2*q)
        mass+=density*(mp.digamma((mp.mpf(y)+mp.mpf(1)/3)/(2*q))-psi)/(2*q)
    return H,A,mass
q0,q1,q2=map(quantities,(w0,w1,w2))
assert q0[0]==1 and q1[0]==Q(7,5)
for before,after in [(q0,q1),(q1,q2)]:
    error=after[1]-before[1]+before[2]-mp.log(mp.mpf(4)/3)/2
    assert abs(error)<mp.mpf('1e-80')
    print("H =",after[0],"flux residual",mp.nstr(abs(error),4))
print("Boundary and sign checks passed.")
