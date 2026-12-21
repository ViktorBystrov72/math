"""Identities in corrected-height-resonances on prescribed data.
No orbit search. No comparison to extrapolated dynamics.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, log, log2, pi, exp, sqrt
from cmath import exp as cexp
from hashlib import sha256
import re

def odd_step(x):
    v=3*x+1
    g=(v & -v).bit_length()-1
    return v>>g, g

for x,m in ((1,0),(1,1),(3,2),(5,1),(13,2),(21,1),(27,8),(85,2),(405,17),(2**48-1,3)):
    w=[]; a=x; f=Q(1)
    for i in range(m):
        f*=Q(3*a,3*a+1)
        a,g=odd_step(a)
        w.append(g)
    z=a
    full=Q(z*2**sum(w),3**m)
    assert full==x/f>=x
    d=0; u=z; B=Q(0)
    for g in reversed(w):
        B+=Q(3**d,2**(sum(w[m-d-1:])))
        d+=1
        assert u%3==(-1)**g%3
        u=(2**g*u-1)//3
        assert u%2==1 and u>=1
    assert u==x and (z-B)*2**sum(w)==3**m*x
    assert z-B>0
    if z<2*3**m:
        assert sum(w)>=x.bit_length()-1
    assert Q(3**m)*Q(3**m,4**sum(w))*Q(1,z*z)==full**-2
print("Heights, inverse congruences, early depth bound and normalization of (26) OK")

for s in (1,2,3,7):
    legal=[0,Q(3**s,4**s-1),Q(6**s,4**s-1)]
    assert sum(legal)/3==Q(3**(s-1),2**s-1)
    for g,x in ((1,5),(2,1),(3,11),(6,13)):
        assert 2**g*x%3==1
        y=(2**g*x-1)//3
        assert odd_step(y)==(x,g)
        assert Q(2**g*x,3)==y+Q(1,3)
        assert Q(3,2**g)**s*Q(1,x)**s==Q(3,3*y+1)**s
assert 1-Q(3,4)==Q(1,4)
print("Legal gains in (13), first-visit lap at 1, color average OK")

# Exact gap masses and moments via geometric-series identities.
for j,l in ((1,1),(2,5),(5,12),(21,42)):
    prob=Q(comb(l-1,j-1),2**l)
    assert prob==Q(j,l)*Q(comb(l,j),2**l)
z=Q(1,2)
assert z/(1-z)==1 and z/(1-z)**2==2
assert z*(1+z)/(1-z)**3-4==2
gamma=log2(3)
d=2-gamma
D=d*log(2)
assert abs(D-log(4/3))<1e-15
assert abs(sqrt(d/(4*pi))*sqrt(4*pi/d**3)-1/d)<1e-15
assert abs(sqrt(d**3/(4*pi))*sqrt(4*pi/d**3)-1)<1e-15
assert abs((1/D)*(2*log(2))-2/d)<1e-14
for k in (0,1,11,53):
    z=log(2)+2j*pi*k
    assert abs(2*(1-cexp(-z))/z-1/z)<1e-13
print("Ordinary drift, variance, transform of B, Gaussian, entropy scale and maximum normalization OK")

# Taylor at the shifted center in (24), at fixed phases.
for eps in (-0.00001,0.00001):
    phase=2j*pi*eps/d
    value=cexp(2*phase)/(2*cexp(phase)-1)
    assert abs(1-value-4*pi**2*eps**2/d**2)<5000*abs(eps)**3
    for v in (-3,0,2):
        a=cexp(2*phase+1j*v*eps**2*log(3))/(2*cexp(phase+1j*v*eps**2*log(2))-1)
        assert abs((1-a)/eps**2-(4*pi**2/d**2+1j*D*v))<5000*abs(eps)
print("Peak center, quadratic coefficient and imaginary sign in (24)-(25) OK")

name='corrected-height-resonances.md'
body=Path(name).read_bytes()
s=body.decode()
assert [int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]==list(range(1,39))
assert s.count("$$")%2==0
assert all(c.count("{")==c.count("}") for c in s.split("$$")[1::2])
for section in s.split("$$")[::2]:
    for line in section.splitlines():
        assert line.count("$")%2==0, line
        for chunk in line.split('$')[1::2]:
            assert chunk.count('{')==chunk.count('}'),line
print(name,len(body),sha256(body).hexdigest(),38,"numbered displays")
