"""Selected arithmetic checks for inverse-clock-spectrum.md.

Only prescribed words and algebraic identities are tested.
There is no search for orbits or inverse trees.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re


def log_bound(x, n=56):
    z=(x-1)/(x+1)
    assert abs(z) <= F(3,5)
    val=2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    err=2*abs(z)**(2*n+1)/((2*n+1)*(1-z*z))
    return val-err,val+err


def assert_digits(name, lo, hi, digits):
    delta=F(1,10**len(digits.split('.')[1]))
    assert F(digits)<lo<=hi<F(digits)+delta, name
    print(name,digits,"+ (0,",float(delta),")")


two=log_bound(F(2))
three=log_bound(F(3))
gl,gu=three[0]/two[1],three[1]/two[0]
pl=F('0.609089767923818676517278146865')
pu=pl+F(1,10**30)
for p,sign in [(pl,1),(pu,-1)]:
    l,u=log_bound(p)
    a,b=log_bound(1-p)
    assert (-p*l-(1-p)*a-p*three[0])*sign>0
    assert (-p*u-(1-p)*b-p*three[1])*sign>0
rl,ru=1/pu,1/pl
assert 1<gl<gu<rl<ru<2
assert_digits('r*',rl,ru,'1.64179412077248')
v=F('3.12053657397647')
assert log_bound(v)[1]<rl*two[0]<ru*two[1]<log_bound(v+F(1,10**14))[0]
print("R in (3.12053657397647,3.12053657397648)")
kl,ku=(rl-1)/(gu-1),(ru-1)/(gl-1)
assert_digits("kappa",kl,ku,"1.09715429618353")
assert_digits("clock",gl*kl,gu*ku,"1.73894841695601")
sl,su=-log_bound(1-pl)[1]/two[1],-log_bound(1-pu)[0]/two[0]
assert_digits("s*",sl,su,"1.35509074722007")
assert_digits("power in (10)",3/(2*su),3/(2*sl),"1.1069369361994")
zl,zu=-log_bound(1-1/gu)[1]/two[1],-log_bound(1-1/gl)[0]/two[0]
assert_digits("s0",zl,zu,"1.43803265928220")
g=F('1.5849625007211561814537389439')
assert g<gl<gu<g+F(1,10**28)
a=g*log_bound(g)[0]-(g-1)*log_bound(g-1)[1]
b=g*log_bound(g)[1]-(g-1)*log_bound(g-1)[0]+F(2,10**28)
# f' is between zero and two on this last short interval.
ul,uu=a/((gu-1)*two[1]),b/((gl-1)*two[0])
assert_digits("s1",ul,uu,"2.5739152271985")
assert su<zl<zu<ul and b<three[0]


def v2(x):
    return (x & -x).bit_length()-1


def restored(x,d):
    for _ in range(d):
        x=3*x+(1<<v2(x))
    return x


def constant(pos):
    a=0
    for i in pos:
        a=3*a+(1<<i)
    return a


def positions(c,d):
    out=[]
    for k in reversed(range(d)):
        i=v2(c)
        c-=(1<<i)*3**k
        out.append(i)
    assert not c
    return out


def lift(pos,extra=0):
    d=len(pos)
    a=constant(pos)
    assert positions(a,d)==pos
    t=pos[-1]+1+extra
    z=(a*pow(2,-t,3**d))%(3**d)+3**d
    x0=x=((z<<t)-a)//3**d
    assert x>0
    assert restored(x,d)==z<<t
    bits=[]
    for i in range(t):
        if x%2:
            bits.append(i)
            x=3*x+1
        x//=2
    assert x==z and pos==bits
    assert restored(x0<<7,d)==(z<<(t+7))
    V=sum((F(2**i,3**(j+1)) for j,i in enumerate(pos)),F(0))
    assert V==F(a,3**d)
    return a


for pos in [[0],[1],[0,1,3],[2,3,5,9],[1,4,8,11,12],
            [0,1,2,3,4,5,6,7,12],[0,3,9,12,13,14,21]]:
    a=lift(pos,5)
    d=len(pos)
    if pos[0]>0:
        assert a>=2*(3**d-2**d)
    for prefix in (1,9):
        head=list(range(prefix))+[prefix+j for j in pos]
        c=lift(head,0)
        assert c==3**d*(3**prefix-2**prefix)+(a<<prefix)
        assert F(c-3**(d+prefix),2**(d+prefix))==F(a-3**d,2**d)
print("Selected restorations, transfer, offset and head removal OK")

for d in (1,2,5,11,23):
    a=list(range(d))
    assert lift(a)==3**d-2**d
    a[-1]+=1
    assert lift(a)==3**d-2**(d-1)
    a[-1]+=1
    assert lift(a)>3**d
print("First two formal errors and the next delay OK")

for q,k in [(2,1),(9,3),(54,4),(81,5)]:
    assert q%3**(k-1)==0 and q%3**k
    P=2*3**(k-1)
    assert pow(2,P,3**(k+1))!=1
    assert pow(2,P,3**k)==1
print("Prescribed arithmetic progression indices OK")

path=Path("inverse-clock-spectrum.md")
raw=path.read_bytes()
s=raw.decode()
assert [int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]==list(range(1,41))
assert s.count("$$")%2==0
assert all(b.count("{")==b.count("}") for b in s.split("$$")[1::2])
for sec in s.split("$$")[::2]:
    for line in sec.splitlines():
        assert line.count("$")%2==0,line
        for chunk in line.split("$")[1::2]:
            assert chunk.count("{")==chunk.count("}"),line
for link in re.findall(r'\]\(([^():#]+\.md)\)',s):
    assert Path(link).is_file(),link
print(path,len(raw),sha256(raw).hexdigest(),40,'numbered displays')
