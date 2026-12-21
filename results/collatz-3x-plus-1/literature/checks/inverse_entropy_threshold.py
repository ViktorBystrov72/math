"""Hand-picked arithmetic checks, with exact rational log enclosures.

No tree enumeration. The analytic parts are written proofs.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import re


def log_interval(x, terms=72):
    x = Q(x)
    z = (x-1)/(x+1)
    assert abs(z) <= Q(1,2)
    s = 2*sum(z**(2*j+1)/(2*j+1) for j in range(terms))
    error = 2*abs(z)**(2*terms+1)/((2*terms+1)*(1-z*z))
    return s-error, s+error


def verify_interval(name, interval, digits):
    width = Q(1, 10**len(digits.split(".")[1]))
    l = Q(digits)
    assert l < interval[0] <= interval[1] < l+width, name
    print(name, "in", digits, "+ (0,", float(width), ")")


l2,u2 = log_interval(2)
l3,u3 = log_interval(3)
p = Q("0.609089767923818676517278146865")
q = p+Q(1, 10**30)
for x, side in [(p,1),(q,-1)]:
    lx,ux = log_interval(x)
    ly,uy = log_interval(1-x)
    left = -x*ux-(1-x)*uy-x*u3
    right = -x*lx-(1-x)*ly-x*l3
    assert left*side>0 and right*side>0
assert 2*p>1 and q*u3<l2
verify_interval("p_star", (p,q), "0.60908976792381867651727814686")
a,b = l2-q*u3, u2-p*l3
verify_interval("shortcut", (1/b,1/a), "41.67764765565440278107")
verify_interval("ordinary", ((1+p)/b,(1+q)/a), "67.06307639384762850111")
c,d = l2/b,u2/a
verify_interval("c_star", (c,d), "28.88874396488766365461")
verify_interval("w_star", ((l2/u3-Q(1,2))*(c-1),(u2/l3-Q(1,2))*(d-1)),
                "3.65146637474021262514")
v = Q("0.95314584121402136497")
assert log_interval(v)[1]+2*u2 < 2*p*l3
assert log_interval(v+Q(1,10**20))[0]+2*l2 > 2*q*u3
print("Bellman", "0.95314584121402136497 + (0,1e-20)")
assert 3*Q("1.2637626158259733")**2-3*Q("1.2637626158259733") < 1
assert 3*Q("1.2637626158259734")**2-3*Q("1.2637626158259734") > 1
print("ordinary growth base in (1.2637626158259733, 1.2637626158259734)")


def word(w):
    L,c = 0,0
    for i,g in enumerate(w):
        L += g
        c = (c<<g)+3**i
    return L,c


def inverse(z,w):
    for g in w:
        z,b = divmod((z<<g)-1,3)
        assert b==0 and z>0 and z%2
    return z


def ternary_power_index(z,levels):
    # Recover the unique exponent of 4 one ternary digit at a time.
    assert z%3==1
    u=0
    for j in range(levels):
        m=3**(j+1)
        r = (z*pow(4,-u,3*m)-1)%(3*m)
        assert r%m==0 and pow(4,3**j,3*m)==1+m
        u += (r//m)*3**j
    assert 0<=u<3**levels and pow(4,u,3**(levels+1)) == z%3**(levels+1)
    return u


def repair(z,w,X):
    t,c = word(w)
    q,e=divmod(2**t*z-c-3**len(w),3**(len(w)+1))
    assert e==0
    d,M = len(X)+2,3**(len(X)+2)
    L,c0=word((2,2)+X)
    s=(2**L*q+(2**L-c0-M)//3)%M
    v=(1+3*s*pow(2,-sum(X)-2,3*M))%(3*M)
    u=(-ternary_power_index(v,d))%M
    P=(2+2*u,2+(2*M if u else 0)-2*u)+X
    l,c1=word(P)
    assert l==L+2*M*int(u!=0)
    assert (2**l*q+(2**l-c1-M)//3)%M==0
    assert (u==0)==(s==0)
    assert inverse(z,w+P)%3==1
    return w+P


for z,columns in [(1,((2,),(1,3))), (7,((3,1),(2,1))), (43,((3,2,1),(1,)))]:
    w=()
    for X in columns:
        w=repair(z,w,X)
    t,c=word(w)
    assert (2**t*z-c-3**len(w))%3**(len(w)+1)==0
    assert 0<c<2**t*3**len(w)
print("Reserved positions, repair and last unit digit (7)-(9) OK")


for z,h,cl in ((1,1,2),(5,2,0),(2,3,17),(13,4,1)):
    D=2*3**(h+1)+13
    m=3**(h+2)
    target=(pow(2,D,m)*z-3-9*cl)%m
    bit=int(target%3==2)
    l=bit+2*ternary_power_index((target*pow(2,-bit,m))%m,h+1)
    if l==0:
        l=2*3**(h+1)
    assert 0<l<D and pow(2,l,m)==target
    assert inverse(z,(D-l,l))%3**h==cl
print("Two-letter corrections (19), including a nonunit and an even target, OK")


for z,w in ((1,(4,3,2,1,1,4,2)),(2,(1,)),(5,(3,2)),(1,(2,2))):
    t,c0=word(w)
    x=inverse(z,w)
    assert Q(3**len(w)*x,2**t)+Q(c0,2**t)==z
    values=[x]
    d_pow=[Q(1)]
    count=0
    for i in range(t):
        y=values[-1]
        count+=y%2
        values.append((3*y+1 if y%2 else y)//2)
        d_pow.append(Q(2**(i+1),3**count))
        assert values[-1]*d_pow[-1]==x+sum(d_pow[j]/3 for j in range(i+1) if values[j]%2)
    assert values[-1]==z and count==len(w)
    assert max(d_pow)==d_pow[-1]*max(Q(3**j,2**sum(w[:j])) for j in range(len(w)+1))
    ordinary=[x]
    for i in range(t+count):
        y=ordinary[-1]
        ordinary.append(3*y+1 if y%2 else y//2)
    assert ordinary[-1]==z
    if z==1:
        assert (w[0]==2)==(1 in values[:-1])==(1 in ordinary[:-1])
print("Both forward clocks, cyclic exclusion, affine intercept and (39) OK")


path=Path("inverse-entropy-threshold.md")
raw=path.read_bytes()
s=raw.decode()
assert [int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]==list(range(1,50))
assert s.count("$$")%2==0
assert all(c.count("{")==c.count("}") for c in s.split("$$")[1::2])
for sec in s.split("$$")[::2]:
    for line in sec.splitlines():
        assert line.count("$")%2==0,line
        for chunk in line.split("$")[1::2]:
            assert chunk.count("{")==chunk.count("}"),line
print(path,len(raw),sha256(raw).hexdigest(),49,'numbered displays')
