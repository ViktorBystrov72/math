"""Exact audits of LP (6),(11),(12),(16)–(18),(22a) and HW (15),(20),(23)–(24),(30).
Use python3.13 -B checks/linear_and_window.py from the manuscript directory.
Only prescribed examples and algebraic identities. No orbit or parameter search.
The analytic probability bounds and arithmetic inputs require proof separately.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re


def center(f,r):
    if r == 1:
        return 0
    return (f.numerator*pow(f.denominator,-1,r)+r//2)%r-r//2


def ratio12(bits,frequency,b,h):
    n=len(bits)
    J=[0]
    for bit in bits:
        J.append(J[-1]+bit)
    R={i:2**(n-i) if b==2 else 3**(h-J[i]) for i in range(0,n+1,2)}
    Z={i:center(frequency/(3**(1+J[i]) if b==2 else 2**(i+2)),R[i]) for i in R}
    C={}
    for i in range(0,n-1,2):
        C[i]=F((3**(J[i+2]-J[i]) if b==2 else 4)*Z[i+2]-Z[i],R[i+2])
        assert C[i].denominator==1 and abs(C[i])<=6
        if 14*abs(Z[i])<=R[i] and 14*abs(Z[i+2])<=R[i+2]:
            assert not C[i]
    for j,t in [(0,10),(6,12),(10,8)]:
        if b==2:
            S=sum(2**(t-l-2)*3**(J[j+l]-J[j])*C[j+l] for l in range(0,t,2))
            assert Z[j]+R[j+t]*S==Z[j+t]*3**(J[j+t]-J[j])
        else:
            S=sum(F(2**l,3**(J[j+l+2]-J[j]))*C[j+l] for l in range(0,t,2))
            assert Z[j]+R[j]*S==Z[j+t]*2**t
    return J,Z,C


bits=tuple(map(int,'1000100110100001010011101001000111000101'))
h=52
for b,d in [(2,F(7,5)),(3,F(9,17)),(2,F(-3,11)),(3,F(-17,8))]:
    ratio12(bits,d,b,h)
print('LP (6), both telescopes for (11) and (12) on prescribed rational frequencies OK')

i,w=4,10
# A prescribed frequency difference giving the small starting difference 2^w.
# This checks the correction algebra even when it is too large for the asymptotic list.
d1=F(7,5)
d2=d1+2**(i+w+2)
J,Z1,C1=ratio12(bits,d1,3,h)
_,Z2,C2=ratio12(bits,d2,3,h)
assert all(C1[j]==C2[j] for j in range(i,i+w,2))
v=Z2[i+w]-Z1[i+w]
assert 2**w*v==Z2[i]-Z1[i]
W=2**(i+w+2)*v
assert (W-(d2-d1))%3**(h-J[i])==0
# Nonzero correction model, no search for a real collision.
r=40
P=5
e=11
u=center(F(P,2**e),3**r)
W=2**e*u
assert (W-P)%3**r==0 and (W-P)%2==1
assert abs((W-P)//3**r)<=2**e
# Endpoint cancellation equals one whole width per window in (22b).
I=(30,48,66,104)
w=18
assert -(I[-1]+w+2)+(I[0]+2)+sum(y-x-w for x,y in zip(I,I[1:]))==-len(I)*w
print('LP (17), (22a), (22b) prescribed ternary collision and endpoint algebra OK')

for seq,D in [('1111011011110111001',4),('11011010111111110101001',7),('10001100001101',2)]:
    bts=tuple(map(int,seq));n=len(seq); j=sum(bts)
    g=F(3**j,2**n)
    p=F(3**j,4**n)
    twos=g/D
    assert D*2**0*F(1,2**n)/twos==p/twos**2==F(D*D,3**j)
    assert D*F(1,2**n)==p/twos
    V=sum(F(x*2**i,3**(1+sum(bts[:i]))) for i,x in enumerate(bts))
    assert 0<=g*V<=F(3,2)**j-1
    x=center(-V,2**n)+2**n
    y=x
    ordinary=[]
    for a in bts:
        assert y%2==a
        if a:
            y=3*y+1
            ordinary.append(y)
        y//=2
        ordinary.append(y)
    assert y==g*(x+V) and len(ordinary)==n+j and ordinary[-2]==2*y
print('HW (15), (20), (23), (24), (30) exact gain, tilt and ordinary clock OK')
# Base 2 identities after exponentiation, without approximating log_2(3).
assert 2*F(1,4)*2==1   # theta(3/4)=2(1/4) * 3^(1/gamma)
assert 2*F(1,2)+F(1,4)==F(5,4)
assert F(1,2)*F(1,2)==F(1,4)
# Exponential offset margins with ell < .59 and 1/gamma < .64.
assert 3**100<2**159 and 3**64>2**100
assert F(59,100)*F(264,200)<1 and F(59,100)*F(66,100)<1
print('HW normalizations and offset margins OK')
for name in ('linear-source-precision.md','high-target-window.md'):
    f=Path(name);txt=f.read_text()
    tags=re.findall(r'\\tag\{([0-9]+[a-z]?)\}',txt)
    seq=[int(t) for t in tags if t.isdigit()]
    assert seq==list(range(1,len(seq)+1)) and len(set(tags))==len(tags)
    assert txt.count('$$')%2==0 and not re.search(r'\]\(/|file:',txt)
    display=False
    for i,line in enumerate(txt.splitlines(),1):
        if line.strip()=='$$':
            display=not display
        elif display:
            assert line.strip(),(name,i)
    print(name,len(f.read_bytes()),sha256(f.read_bytes()).hexdigest(),len(tags),'tags')
