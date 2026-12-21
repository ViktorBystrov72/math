"""Exact examples for sharp-loss-clocks. Only the listed words and starts."""
from fractions import Fraction as Q
from math import gcd, pi, sqrt, log, log2, exp
from pathlib import Path
from hashlib import sha256
import re

def two_pow(i):
    return Q(2)**i

def binary_floor(q):
    assert q>0
    a=q.numerator.bit_length()-q.denominator.bit_length()
    a-=q<two_pow(a)
    assert two_pow(a)<=q<two_pow(a+1)
    return a

def history(x,n):
    states=[x]; dates=[0]; heights=[Q(x)]; scores=[Q(1)]; f=[Q(1)]
    for _ in range(n):
        w=3*states[-1]+1
        g=(w & -w).bit_length()-1
        dates.append(dates[-1]+g)
        scores.append(scores[-1]*Q(2**(7*g),3**8))
        f.append(f[-1]*Q(w-1,w))
        states.append(w>>g)
        heights.append(Q(states[-1]*2**dates[-1],3**(len(states)-1)))
        assert heights[-1]==x/f[-1]>heights[-2]
    return states,dates,heights,scores,f

for x,n in ((1,1),(1,3),(3,2),(5,1),(7,5),(13,2),(27,9),(27,19),(35,3),(49,7),(999,13)):
    v,T,H,R,f=history(x,n+1)
    k=max(range(1,n+1),key=R.__getitem__)
    j=n-k
    u=v[k]; z=v[n]
    assert u%3 and z%3
    assert all(R[k]>R[h] for h in range(1,k))
    assert all(R[k]>R[h] for h in range(k+1,n+1))
    assert Q(2**(T[n]-T[k])*z,3**j)==u*f[k]/f[n]
    assert H[n+1]-H[n]==Q(2**T[n],3**(n+1))
    for X in (H[n], (H[n]+H[n+1])/2,H[n+1]):
        a=Q(3**n)*X/z
        s=binary_floor(a)
        b=two_pow(s)/a
        arc=(b>Q(3*z,3*z+1))
        assert arc==(X<H[n+1])
        if arc:
            assert s==T[n]
            c=Q(3**k)*X/(u*f[k]/f[n])
            assert binary_floor(c)==T[k]
            assert 1/X==b*f[n]/(f[k]*u)*Q(3**k,2**T[k])
    jstar=n+1
    joint=3/(2/H[k]+1/H[jstar])
    assert H[k]<joint<H[jstar]
    assert joint==Q(2**T[k],3**k)*3*u/(2+f[jstar]/f[k])
print("Exact crossings, record maximum, fixed phase, both endpoints, inverse total and weights in (12)-(13),(33) OK")

assert 3**8*2**7>7**7 and 3**8<4**7
for u,r in ((1,1),(5,1),(13,1),(35,2),(7,5)):
    v,T,H,R,f=history(u,r)
    assert u%3 and R[-1]>1 and all(x<1 for x in R[1:-1]),(u,r,v,T)
    z=v[r]; e=T[r]
    N=2**e*z-3**r*u
    a=gcd(u,z)
    Q0=2**(e+1)*z+3**r*u
    assert a==gcd(Q0,u)==gcd(Q0,z)
    assert N%a==0 and N==sum(3**(r-i-1)*2**T[i] for i in range(r))
    assert 0<N<2**(e+1) and a*a<Q0
    y=2*u/(2+f[-1])
    assert y==Q(2**(e+1)*u*z,Q0)
    assert y.denominator%2 and y.denominator>1 and y.numerator%3 and y.denominator%3
    if u==35: assert a==5
print("One-third normalization and reduced denominator in (36)-(37), including common divisor 5, OK")

# Arc and Gaussian integrals.
d=2-log2(3)
for z in (1,5,53,81):
    a=log2(1+1/(3*z))
    assert abs((1-2**(-a))/(z*log(2))-1/(z*(3*z+1)*log(2)))<1e-15
assert abs(sqrt(d/(4*pi))*sqrt(4*pi/d**3)-1/d)<1e-14
print("Integral of the phase, normal density and total mass in (5),(23) OK")
name="sharp-loss-clocks.md"
raw=Path(name).read_bytes()
s=raw.decode()
assert [int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]==list(range(1,38))
assert s.count("$$")%2==0
assert all(c.count("{")==c.count("}") for c in s.split("$$")[1::2])
for sec in s.split("$$")[::2]:
    for line in sec.splitlines():
        assert line.count("$")%2==0,line
        for chunk in line.split("$")[1::2]:
            assert chunk.count("{")==chunk.count("}"),line
print(name,len(raw),sha256(raw).hexdigest(),37,'numbered displays')
