"""Local rational, algebraic and layout checks for PS, CE and UE.
Use python3.13 -B checks/period_and_energy.py in this directory.
All inputs below are hand-selected. No orbit search or enumeration.
The analytic estimates and limits require the proofs in the manuscripts.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import re
from math import comb


def v2(a):
    assert a > 0
    return (a & -a).bit_length()-1


def lifted(x, m):
    z = x
    gaps = []
    weights = [Q(1,x)]
    for _ in range(m):
        assert z%2
        k = v2(3*z+1)
        gaps.append(k)
        weights.append(weights[-1]*Q(3*z,3*z+1))
        z = (3*z+1)//2**k
    return z,gaps,weights


def F(gaps, start):
    w = Q(1)
    b = Q(0)
    for g in gaps:
        w *= Q(3,2**g)
        b += w/3
    return w*start+b, w, b


def odd_inverse(z,gaps):
    for g in gaps:
        u = z*2**g-1
        assert u%3==0
        z = u//3
    return z


def record_cost(gs):
    # sign of s - beta*i, beta = 16 log_2(3)/15, by positive rational comparison
    return Q(2**(15*sum(gs)),3**(16*len(gs)))


def record(gs):
    return all(record_cost(gs)<record_cost(gs[:j]) for j in range(len(gs)))


def check_record(x,m,tail):
    z,seq,weights=lifted(x,m)
    t=sum(seq)
    assert weights[-1]==Q(3**m,z*2**t)
    assert z+1<=Q(3,2)**m*(x+1)
    assert (z<2*3**m)==(x<2**(t+1))
    rev=seq[::-1]
    assert F(rev,x)[0]==z and odd_inverse(z,rev)==x
    assert weights[-1]**2==Q(3**m,z*z)*Q(3**m,4**t)
    for q in (0,6,-10):
        y=x+2**t*q
        assert F(rev,y)[0]==z+3**m*q
        assert odd_inverse(z+3**m*q,rev)==y
    defect=max(record_cost(seq[:j]) for j in range(m+1))
    assert defect <= (1/weights[-1])**15
    local=(defect==1) if not tail else record(tail) and record_cost(tail)*defect<1
    assert record(rev+tail)==local
    k=(weights[-1].denominator//weights[-1].numerator).bit_length()-1
    assert Q(1,2**(k+1))<weights[-1]<=Q(1,2**k)
    l=min(m,k//2)
    u,pre,_=lifted(x,l)
    assert seq[:l]==pre
    q=38
    mid=odd_inverse(z+3**m*q,rev[:m-l])
    assert mid==u+3**l*2**(t-sum(pre))*q
    assert odd_inverse(mid,pre[::-1])==x+2**t*q
    if local:
        kept=pre[::-1]+tail
        assert record(kept)
        n=len(kept)
        g=F(kept,0)[1]
        for j in range(n+1):
            # Since beta - gamma = gamma/15, the bound after taking power 15 is rational.
            assert (F(kept[:j],0)[1]/g)**15 <= 3**(n-j)
    return local


checks=((1,0,[]),(1,3,[1]),(5,1,[1,1]),(7,3,[1,1,1,1]),
        (27,9,[1,2,1]),(63,4,[1,1]),(5,7,[1]*14),
        (19,8,[2,1,2]),(13,11,[1]*21),(37,9,[]))
out=[check_record(*p) for p in checks]
assert any(out) and not all(out)
print('PS (9),(15) and UE (15)-(19): exact lifts, masses, record/deficit equivalence, both outcomes, shorter cut OK')

x=7
m=5
z,seq,w=lifted(x,m); t=sum(seq)
assert z<2*3**m
h=4
res=(-1-x)*pow(2**t,-1,3**h)%(3**h)
q=res+3**h*(6+res%2)
assert q%2==0 and (x+2**t*q+1)%3**h==0
v=odd_inverse(x+2**t*q,[1]*h)
gain=Q(3,2)**h
offset=gain-1
A=Q(v*z,3**m)
assert v==Q(x+2**t*q-offset,gain)
assert q==A*w[-1]*gain+Q(offset-x,2**t)
assert A*w[-1]==Q(v,2**t)
assert Q((z+1)**2,3**m)<=Q(3,4)**m*(x+1)**2
assert (q < q+Q(z,3**m) <= 2*q) and not (q/2 < q+Q(z,3**m)<=q)
for n,j in ((17,12),(19,13),(50,38)):
    p=Q(3**j,4**n);g=Q(3**j,2**n)
    assert Q(1,3**j)==p/g**2
    assert Q(3**m,z)*g*w[-1]==w[-1]**2*2**(n+t)*p
print('PS (19),(26),(38)-(41): change of measure, exact source endpoint, open/closed shell and rank shift OK')

assert 6*Q(3,4)**8<1
assert 3**3<2**5 and 3**3*2**2<5**5
assert 3**4>2**6 and 3**8<2**15
assert Q(1,27)<Q(5,133)
assert Q(4,3)-1==Q(1,3) and Q(4,3)*Q(1,3)==Q(4,9)
# Tilted geometric generating function 3x/(4-x), factorial moments at 1.
assert Q(12,3**2)==Q(4,3)
assert Q(24,3**3)+Q(4,3)-Q(4,3)**2==Q(4,9)
# Polynomial coefficients of the finite part in CE (7), tested via formal small-w cumulants.
# Formal v=2/9, sigma^2=3/7, D=4/3, D'=1/8.
v=Q(2,9);s2=Q(3,7);D=Q(4,3);Dp=Q(1,8)
for r in (1,2,3,7):
    # denominator factorial r! implicit, leading and next power of n in derivative r.
    main=D*v**r/(r+1)
    sec=Dp*v**(r-1)-D*v**r/2+D*(r-1)*s2*v**(r-2)/2
    assert main==D*v**(r+1)/v/(r+1)
    assert sec==Dp*v**r/v+D*s2*r*v**(r-1)/(2*v)-D*(s2+v*v)*v**r/(2*v*v)
print('CE (7),(13),(27): factorial cumulants, first finite correction, exponent margins OK')


def pos(x):
    return max(x,0)


def step(v,t):
    return t*(pos(sum(v)-t)-sum(pos(a-t) for a in v))


def check_vector(v):
    S=sum(v)
    I=S*S-sum(c*c for c in v)
    assert I==sum(a*b for j,a in enumerate(v) for k,b in enumerate(v) if j!=k)
    assert S*(S-max(v))<=I
    pts=sorted(set([Q(0),*v,S]))
    assert sum((b-a)*(step(v,(b+a)/2)/((b+a)/2)) for a,b in zip(pts,pts[1:]))==I/2
    for t in (Q(1,20),Q(1,2),Q(1),Q(3),Q(11,2),S):
        if t>0: assert 0<=step(v,t)<=I
        for scale in (Q(3,2),Q(1025,1024)):
            f=lambda t:t*pos(S-t)
            upper=(scale*f(t/scale)-f(t))/(1-1/scale)
            lower=(f(t)-f(t*scale)/scale)/(scale-1)
            assert lower<=t*t*(S>t)<=upper

for vector in ([Q(2),Q(1),Q(3,4)],[Q(3,2),Q(0),Q(3,2)],[Q(1)],[Q(0)]):
    check_vector(vector)
assert Q(1+4,3)-1==Q(2,3)
print('CE (17),(21),(25),(26): interaction inequality, exact integral D/2 and point-mass threshold test OK')
for name in ('period-scale-sources.md','critical-energy-profile.md','uniform-terminal-energy.md'):
    body=Path(name).read_bytes()
    s=body.decode()
    tags=[int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]
    assert tags==list(range(1,1+len(tags)))
    assert s.count('$$')%2==0
    assert all(chunk.count('{')==chunk.count('}') for chunk in s.split('$$')[1::2])
    for section in s.split('$$')[::2]:
        assert all(l.count('$')%2==0 for l in section.splitlines())
    print(name,len(body),sha256(body).hexdigest(),len(tags),'numbered displays')
