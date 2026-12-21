"""Finite algebraic audits for QG and PD. Run python3.13 -B checks/quadratic_and_source.py.
No trajectory census, no search. These checks are not a proof of the analytic estimates.
"""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from hashlib import sha256
import re


def ln(x):
    assert isinstance(x,F) and x>0
    if x<1:
        r,s=ln(1/x)
        return -s,-r
    if x>2:
        r,s=ln(x/2)
        u,v=ln(F(2))
        return r+u,s+v
    z=(x-1)/(x+1)
    s=sum((2*z**i/i for i in range(1,82,2)),F(0))
    return s,s+2*z**83/(83*(1-z*z))


l,L=ln(F(2)); m,M=ln(F(3))
g,G=m/L,M/l
a,A=F(3,4)*g,F(3,4)*G
assert F('1.18872')<a<=A<F('1.18873')
assert 1/F('28.6')>F(1,32) and 1/(2*(1+F('4.054323765')))>F(1,16)
p=F('0.609')
assert (-p*ln(p)[0]-(1-p)*ln(1-p)[0])/l<F('.96544186')
assert 1000**1000 < (1<<966)*609**609*391**391
assert p*G<F('.966') and F(2,5)*(1+2*(G-1))<1
assert (F(2,5)+F(1,16))*G+F(1,16)<F('.796')
assert 0<(1-F('.9374496'))/(1+F('.9374496'))<F('.033')<F(2,5)*min(a-1,g-F(4,3))
assert F(3,4)*F(3,2)+F(1,4)*F(1,2)==F(5,4)
assert F(3,4)/F(3,2)**2+F(1,4)/F(1,2)**2==F(4,3)
assert F(3,4)*F(2,3)+F(1,4)*2==1
print('QG parameters: classical and conditional exponents, all entropy and offset margins OK')


def words(bits):
    j=0
    u=F(0)
    for i,b in enumerate(bits):
        if b:
            j+=1
            u+=F(2**i,3**j)
    g=F(3**j,2**len(bits))
    return j,g,u


def residue(fr,mod):
    return (fr.numerator*pow(fr.denominator,-1,mod))%mod


def center(x,r):
    return (x+2**(r-1))%2**r-2**(r-1)


def phases(bits,h):
    n=len(bits)
    Z={}
    for i in range(0,n,2):
        Z[i]=center(residue(h/F(3**(1+sum(bits[:i]))),2**(n-i)),n-i)
    C={}
    for i in range(0,n-2,2):
        a=sum(bits[i:i+2]);r=n-i
        c=F(3**a*Z[i+2]-Z[i],2**(r-2))
        assert c.denominator==1 and abs(c)<=6
        if abs(Z[i])*14<=2**r and abs(Z[i+2])*14<=2**(r-2):
            assert c==0
        C[i]=int(c)
    return Z,C


for word,h in [('101101101100011100110',F(17,7)),('01111011101101101111101',F(-25,9)),('11000011010100111010011',F(45)),('10100100011',F(15,11))]:
    bits=tuple(map(int,word)); n=len(bits)
    j,g,v=words(bits)
    assert F(3**j,4**n)==F(3,4)**j*F(1,4)**(n-j)
    assert F(1,3**j)==F(3**j,4**n)/g**2
    x=residue(-v,2**n)
    z=x
    for b in bits:
        assert z%2==b
        z=(3*z+1)//2 if b else z//2
    assert z==g*(x+v) and 0<=g*v<=F(3,2)**n-1
    Z,C=phases(bits,h)
    for l in (0,2,4):
        t=2*((n-l-1)//2)
        assert 3**sum(bits[l:l+t])*Z[l+t]==Z[l]+sum(2**(n-i-2)*3**sum(bits[l:i])*C[i] for i in range(l,l+t,2))
    for i in range(0,n-2,2):
        if bits[i]!=bits[i+1]:
            _,_,v2=words(bits[:i]+bits[i:i+2][::-1]+bits[i+2:])
            assert abs(v-v2)==F(2**i,3**(1+sum(bits[:i])))
print('QG (12),(13), PD (1),(5),(9): exact checks on four prescribed words OK')

for gaps in [(1,4,2,5),(1,),(2,),(7,3,9,1,2)]:
    y=F(0); t=0
    for i,d in enumerate(gaps):
        t+=d; y+=F(3**i,2**t)
    m=len(gaps)
    a=residue(y,3**m)
    z=a+3**m*(a%2==0)
    assert z!=3**m and 0<z<2*3**m
    v=z; lift=z+8*3**m
    for d in gaps:
        assert (2**d*v-1)%3==0
        v=(2**d*v-1)//3
        lift=(2**d*lift-1)//3
        assert v>0 and v%2==1
    assert lift==v+8*2**t
    r=v;prod=F(1,v)
    for d in reversed(gaps):
        prod*=F(3*r,3*r+1)
        assert (3*r+1)%2**d==0 and ((3*r+1)//2**d)%2==1
        r=(3*r+1)//2**d
    assert r==z and prod==F(3**m,2**t*z)
    assert 3**m*F(1,4**t)==F(z*z,3**m)*prod**2
print('QG lift, least odd representative, gap probabilities, products and translated path OK')

# A synthetic collision on one window.  The difference 3^a cancels the
# denominator of the lift at its right edge, leaving identical carries.
bits=tuple(map(int,'111010110110011111101100010101101101001010111100101'))
i,w=6,10
b=1+sum(bits[:i+w]);r=len(bits)-i
d1,d2=F(7,5)+3**b,F(7,5)
Z1,C1=phases(bits,d1);Z2,C2=phases(bits,d2)
assert all(C1[j]==C2[j] for j in range(i,i+w,2))
assert Z1[i]-Z2[i]==3**sum(bits[i:i+w])*(Z1[i+w]-Z2[i+w])
assert (3**b*(Z1[i+w]-Z2[i+w])-int(d1-d2))%2**r==0
q=18
assert 1+F(2,q)<a
nu=F(1,20); eta=F(1,1024)
assert a*(1-nu)>1+F(1,q)+4*G*eta
assert F(9+4,14)<1 and 6*eta<F(3,8)
assert F(1,5)+F(1,20)-F(2,5)==-F(3,20)
assert F(3,16)+F(1,4)<F(1,2) and F(1,3)>F(1,4)
print('PD (13) cancellation, (16),(18) margins and forced-carry savings OK')

for name in ['quadratic-gain-tail.md','positive-drift-source-mixing.md']:
    f=Path(name); txt=f.read_text()
    tags=list(map(int,re.findall(r'\\tag\{([0-9]+)\}',txt)))
    assert tags==list(range(1,len(tags)+1)) and txt.count('$$')%2==0
    ineq=False
    for i,line in enumerate(txt.splitlines(),1):
        if line.strip()=='$$':
            ineq=not ineq
        if ineq:
            assert line.strip(),(name,i)
    print(name,len(f.read_bytes()),sha256(f.read_bytes()).hexdigest(),len(tags),'equations')
