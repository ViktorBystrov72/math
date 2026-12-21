"""Exact identities for selected examples of exponential-terminal-tests.
Uses fixed words only. No search, cylinder enumeration or convergence experiment.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import re


def value(w,x):
    for g in reversed(w):
        x=Q(1+3*x,2**g)
    return x


def forward(x,m):
    a=x
    w=[]
    for _ in range(m):
        c=3*a+1
        t=(c & -c).bit_length()-1
        w.append(t)
        a=c//2**t
    return a,w[::-1]


for w in ([],[1],[3,2,1],[1,2,3,2,4]):
    for g in (3,4,5,17):
        short=w+[g];long=w+[g-2,2]
        assert value(short,-1)==value(long,-1)
        assert value(long,-1).denominator==2**(sum(long)-1)
        for b in (2,3,4,9):
            assert (b**(len(short)-1)+b**(len(long)-1))%(b+1)==0
print('Equal reduced values, total, denominator and pairing modulo b+1 OK')

for x,m in ((1,0),(1,3),(5,1),(7,3),(27,9),(63,4),(13,7),(101,1),(1501,0)):
    z,w=forward(x,m)
    t=sum(w)
    B=Q(z*2**t,3**m)
    assert x<=B and value(w,x)==z
    h=(B.numerator//B.denominator).bit_length()
    assert B<2**h<=2*B
    Y=z-Q(3**m*(2*x+1),2**(t+1))
    assert Y.denominator==2**(t+1) and value(w+ [2],-1)==Y
    assert value(w+ [2]+ [1]*(h-1),-1)==Y
    if m:
        v=w[:-1]+[w[-1]+2]
        assert value(v,-1)==Y and forward(4*x+1,m)==(z,v)
        assert value(v+[1]*h,-1)==Y
        for b in (2,3,4):
            assert Q(b)**(1+t-m)*Q(b)**(m+h-sum(v)-h)==Q(1,b)
    for b in (2,3,4):
        assert Q(b)**(1+t-m)*Q(b)**(m+h-sum(w)-2-(h-1))==1
# A false candidate with a nonzero integer contribution from a different time.
x,z,m,t=3,1,1,4
assert x<=Q(2**t*z,3**m) and forward(x,m)!=(z,[t])
assert forward(1,m)==(z,[2])
Y=z-Q(3**m*(2*x+1),2**(t+1))
assert Y==Q(11,32)==value([2,1,3],-1)==value([2,1,1,2],-1)
for b in (2,4):
    assert (b+b**2)%(b+1)==0
print('Shift, reference depth, multiple of three, outside the first period, true digit and k=2 echo OK')

# A second signed endpoint after reaching -1 at the cut cannot first return to -1.
assert value([1],-1)==-1 and value([2],-1)==Q(-1,2)
assert value([1],-5)==-7 and value([2],-7)==-5
assert Q(15,14)*Q(21,20)==Q(9,8)
assert Q(4,3)*Q(9,8)*Q(15,14)<2
assert Q(2,3)**2*Q(9,8)==Q(1,2)
assert Q(4)*Q(4,3)*4*Q(15,4)*2==160
assert Q(160,2**11)<Q(1,8)
assert Q(1,2)-Q(1,8)>Q(1,4)
for b in (2,3,4,8):
    low=Q(1,b*(b-1))
    high=1+Q(1,b-1)
    assert min(1-low,b+1-high)>=Q(1,2)
    assert Q(1,b**2)/(1-Q(1,b))==low
print('Signed pair growth, geometric remainder, explicit constant and two interval gaps OK')

name='exponential-terminal-tests.md'
body=Path(name).read_bytes()
s=body.decode()
assert [int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]==list(range(1,23))
assert s.count('$$')%2==0
assert all(chunk.count('{')==chunk.count('}') for chunk in s.split('$$')[1::2])
for section in s.split('$$')[::2]:
    for line in section.splitlines():
        assert line.count('$')%2==0, line
print(name,len(body),sha256(body).hexdigest(),22,'numbered displays')
