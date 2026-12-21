"""Prescribed examples and exact coefficients for inverse-clock-prefactors.

This does not test infinite or asymptotic assertions numerically.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from math import comb, factorial
import re


def data(w):
    j=c=0
    for i,b in enumerate(w):
        if b=="1":
            j+=1
            c=3*c+(1<<i)
    return j,c


def normalized(w):
    n=len(w)
    j,c=data(w)
    return Q(c,1<<n)


def check_pair(x,y,suffix):
    j,a=data(x)
    k,b=data(y)
    assert k==j and len(x)==len(y)
    delta=Q(a-b,3**j)
    assert delta.denominator==1 and delta>0
    d,e=data(x+suffix)
    f,g=data(y+suffix)
    assert d==f and Q(e-g,3**d)==delta
    for u in (1,2):
        m=3**(d+1)
        n=len(x+suffix)
        z=((e+3**d*u)*pow(2,-n,m))%m+m
        xs=((z<<n)-e)//3**d
        ys=((z<<n)-g)//3**d
        assert ys-xs==delta and xs%3==u and ys%3==(u+delta)%3
        for string,start in [(x+suffix,xs),(y+suffix,ys)]:
            v=start
            for digit in string:
                assert v%2==int(digit)
                v=(3*v+1)//2 if v%2 else v//2
            assert v==z


check_pair('001','100','0010001')
check_pair('00001','10000','1101')
check_pair('0000101','1000001','0100001')
print("Constant differences, common tails, unit marks and positive lifts OK")


def fall(n,j):
    return factorial(n)//factorial(n-j) if j<=n else 0


for t,d in [(7,5),(17,11),(43,27)]:
    p=Q(d,t)
    m=[Q(1),Q(0)]
    for j in range(1,7):
        m.append(-j*((1-2*p)*m[j]+p*(1-p)*m[j-1])/(t-j))
    for j,b in enumerate(m):
        assert b==sum(comb(j,i)*(-p)**(j-i)*Q(fall(d,i),fall(t,i))
                         for i in range(min(j,d)+1))
    for w in ('000','1010','11001'):
        a=w.count('1')
        z=len(w)-a
        rhs=sum(comb(z,i)*(-1)**i*
                sum(comb(a+i,l)*p**(a+i-l)*m[l] for l in range(a+i+1))
                for i in range(z+1))
        assert rhs==Q(fall(d,a)*fall(t-d,z),fall(t,len(w)))
print("Centered sampling moments and Taylor transformation (8), (13) OK")

for gaps in [(1,2,3,2),(2,1,1,4,3,2),(4,2,3,1,2)]:
    w=''.join('0'*(g-1)+'1' for g in gaps)
    d=len(gaps)-1
    t=len(w)-1
    assert w[-1]=='1' and w[:t].count('1')==d
    s=l=0
    for j,g in enumerate(gaps[:0:-1]):
        l+=g
        s+=Q(3**j,2**l)
    assert normalized(w[:t])==s
    for a in (2,3):
        p=Q(2**a-1,2**a)
        q=1-p
        assert (2**a-1)**d*q**t*p==p**(d+1)*q**(t-d)
        h=max(Q(0),max(s,Q(1,2))**(-a)-1)
        if s>=1: assert h==0
        elif s<=Q(1,2): assert h==2**a-1
        else: assert h==s**(-a)-1
print("Reverse real sums and the stopping transform (18)-(21) OK")

# Finite Taylor identity for exp(sum x^j/j) at a fixed order.
b=[Q(1)]
for n in range(1,10):
    b.append(sum(b)/n)
    assert b[-1]==1
# Even moments on the two sides of the duplication calculation.
for m in (0,1,2,5):
    assert Q(factorial(2*m)*4**m*factorial(m),2**m*factorial(2*m))==2**m*factorial(m)
print("Ladder coefficient and Rayleigh moment identities OK")

for x in ('01001011010','001000101101001','11010111100010'):
    d,c=data(x)
    j,a=data('1'+x)
    assert j==d+1 and a==3**d+2*c
    assert Q(a,3**j)-1==Q(2,3)*(Q(c,3**d)-1)
    pos=[i+1 for i,b in enumerate(x) if b=='1']
    l=d//2
    # Both ends in the real coordinate before matching a middle.
    V=Q(c,3**d)
    first=sum(Q(2**(pos[i]-1),3**(i+1)) for i in range(l))
    last=sum(Q(2**(pos[-1-i]-1),3**(d-i)) for i in range(l))
    assert (V==first+last)==(2*l==d)
print("Boundary splitting and head recurrence (33), (38) OK")

path=Path("inverse-clock-prefactors.md")
raw=path.read_bytes()
s=raw.decode()
assert [int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]==list(range(1,42))
assert s.count("$$")%2==0
assert all(b.count("{")==b.count("}") for b in s.split("$$")[1::2])
for sec in s.split("$$")[::2]:
    for line in sec.splitlines():
        assert line.count("$")%2==0,line
        for chunk in line.split("$")[1::2]:
            assert chunk.count("{")==chunk.count("}"),line
for link in re.findall(r'\]\(([^():#]+\.md)\)',s):
    assert Path(link).is_file(),link
print(path,len(raw),sha256(raw).hexdigest(),41,'numbered displays')
