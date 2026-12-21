"""Finite algebraic checks for AG and HC. No orbit search or enumeration.
Run python3.13 -B checks/affine_and_correlations.py from the working directory.
The estimates in probability require the proofs in the articles.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from math import gcd
import re


def word_data(w):
    n=len(w)
    j=w.count('1')
    A=sum((b=='1')*2**i*3**w[i+1:].count('1') for i,b in enumerate(w))
    return n,j,A,Q(3**j,2**n),Q(A,3**j)

def affine(w,x):
    n,j,A,g,V=word_data(w)
    return g*(x+V)

def path(X,N):
    cur=Q(X)
    bits=''
    for _ in range(N):
        assert cur.denominator%2
        bit=cur.numerator%2
        bits+=str(bit)
        cur=(3**bit*cur+bit)/2
    assert cur == affine(bits,X)
    return bits,cur

def val(u,p):
    assert u
    i=0
    while u%p==0:
        i+=1
        u//=p
    return i

def pair(X,a,b,b0,c0,N):
    Y=Q(a*3**b0*X+c0,b)
    Xbits,x=path(X,N)
    Ybits,y=path(Y,N)
    jx,jy=Xbits.count('1'),Ybits.count('1')
    d=b0+jy-jx
    m=max(0,-d); P=max(0,d)
    Cp=b*3**m*y-a*3**P*x
    assert Cp.denominator==1
    total=3**(m+jy)*c0
    vals=[[],[]]
    for i,(b1,b2) in enumerate(zip(Xbits,Ybits)):
        fy=m+Ybits[i+1:].count('1')
        fx=P+Xbits[i+1:].count('1')
        z=b*3**fy*int(b2)-a*3**fx*int(b1)
        total+=2**i*z
        if b1==b2=='1' and z:
            q=b0+Ybits[:i].count('1')-Xbits[:i].count('1')
            assert fy-fx==-q
            valuation=val(z,3)
            assert valuation==min(fy,fx)+(val(b-a,3) if not q else 0)
            vals[int(q!=0)].append(valuation)
    assert total==2**N*Cp
    assert all(all(f>g for f,g in zip(v,v[1:])) for v in vals)
    for h in (-3,7):
        xs,xx=path(X+2**N*h,N)
        ys,yy=path(Y+Q(a*3**b0*2**N*h,b),N)
        assert xs==Xbits and ys==Ybits and b*3**m*yy-a*3**P*xx==Cp
    return vals

checks=[(377,5,7,1,-19,38),(127,-7,5,2,27,40),(1,5,5,0,3,36),
        (27,1,1,0,4,43),(197,11,29,0,18,45)]
groups=[pair(*args) for args in checks]
assert all(any(g[i] for g in groups) for i in (0,1))
print('AG (11)-(16): rational inputs, high lifts, both valuation groups OK')

def trimmed(t1,t2,i,k,a,b,alpha,beta):
    # Manufacture an exact relation with known legal integer outputs.
    word1,Z1=path(t1[0],t1[1]);word2,Z2=path(t2[0],t2[1])
    A=2**i*3**alpha*a;B=2**k*3**beta*b
    C=B*Z2-A*Z1
    r=min(word1.count('1')+alpha,word2.count('1')+beta)
    def cut(word,tau,length,X):
        need=word.count('1')+tau-r
        j=0
        while need:
            need-=int(word[j]);j+=1
        start=path(X,j)[1]
        return word[j:len(word)-length],word[len(word)-length:],start
    w1,u,x=cut(word1,alpha,i,t1[0])
    w2,v,y=cut(word2,beta,k,t2[0])
    D1=alpha+u.count('1');D2=beta+v.count('1')
    d=D1-D2;R=r-min(D1,D2)
    Cp=(C+a*3**alpha*word_data(u)[2]-b*3**beta*word_data(v)[2])/3**min(D1,D2)
    assert Cp.denominator==1
    if len(w1)>len(w2):
        a,b=b,a
        w1,w2=w2,w1
        x,y=y,x
        d,Cp=-d,-Cp
    Delta=len(w2)-len(w1)
    D=a*2**Delta*word_data(w1)[4]-b*word_data(w2)[4]+Q(2**len(w2),3**R)*Cp
    assert D==b*y-a*2**Delta*x and D.denominator==1
    n,j,A0,_,_=word_data(w2[:Delta])
    c0=(3**j*D+b*A0)/2**n
    assert c0.denominator==1
    X=x+5*2**len(w1)
    Y0=(a*2**Delta*X+D)/b
    assert path(X,len(w1))[0]==w1 and path(Y0,len(w2))[0]==w2
    Y=path(Y0,Delta)[1]
    assert b*Y==a*3**j*X+c0
    assert j+w2[Delta:].count('1')-w1.count('1')==d
    assert b*3**max(0,-d)*affine(w2,Y0)-a*3**max(0,d)*affine(w1,X)==Cp

trimmed((27,17),(19,29),3,4,5,7,1,2)
trimmed((1,34),(743,13),5,2,-5,1,3,1)
trimmed((115,14),(431,24),2,0,1,1,0,0)
print('AG (19)-(23): both orderings, odd denominators, independent high lifts OK')

w='101111010111'
r=len(w);K=w.count('1')
shift=Q(2**r,3**(K+1)-2**(r+2))
assert gcd(shift.denominator,6)==1 and shift.denominator>1
for x in (Q(0),Q(1),Q(-5,7)):
    assert affine((w+'10')*3,x+shift)==affine((w+'01')*3,x)+shift
print('AG (26): exact threefold block relation with non-dyadic translation OK')

assert 5**40 < 2**39*3**24*2**16 and 3**24<2**39
assert Q(39,40)*(1+Q(11,1280))<Q(99,100)
assert 1+Q(1,10)-Q(128,100)==Q(-18,100)
for x,m in ((1,2),(3,3),(7,5),(27,6),(63,2)):
    z=x
    t=0
    prod=Q(1,x)
    for _ in range(m):
        prod*=Q(3*z,3*z+1)
        g=val(3*z+1,2)
        t+=g
        z=(3*z+1)//2**g
    assert path(x,t)[1]==z and prod==Q(3**m,2**t*z)
    q=31
    assert path(x+2**(t+1)*q,t)[1]==z+2*3**m*q
    assert 2**t<=4**m*x
    assert Q(3**m,4**t)*Q(3**m,z*z)==prod**2
    assert (Q(3,4)**m)/x<=prod<=Q(1,x)
print('HC (12)-(15),(19)-(21): exponents, physical lifts, exact tilted weights OK')

for name in ('affine-gain-separation.md','high-target-correlations.md'):
    body=Path(name).read_bytes()
    s=body.decode()
    tags=[int(i) for i in re.findall(r'\\tag\{(\d+)\}',s)]
    assert tags==list(range(1,1+len(tags)))
    assert s.count('$$')%2==0
    for text in s.split('$$')[::2]:
        assert all(line.count('$')%2==0 for line in text.splitlines()),[line for line in text.splitlines() if line.count('$')%2]
    print(name,len(body),sha256(body).hexdigest(),len(tags),'numbered displays')
