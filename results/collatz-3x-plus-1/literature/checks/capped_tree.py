"""Small rational checks for capped-tree-renewal and capped-tree-variance.
No tree or word enumeration. Run python3 -B checks/capped_tree.py.
These checks do not formalize the proofs.
"""
from fractions import Fraction as F
from pathlib import Path
from math import comb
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
    v=sum((2*z**i/i for i in range(1,78,2)), F(0))
    return v,v+2*z**79/(79*(1-z*z))


def enc(lo,hi,n=18):
    Q=10**n
    return F((lo*Q)//1,Q),F(-((-hi*Q)//1),Q)


l,L=ln(F(2))
m,M=ln(F(3))
g,G=enc(m/L,M/l)
p,P=enc(1/G,1/g)


def entropy(x):
    a,b=ln(1/x)
    c,d=ln(1/(1-x))
    return (x*a+(1-x)*c)/L, (x*b+(1-x)*d)/l


h,H=enc(entropy(P)[0],entropy(p)[1])
u,U=enc(ln(1/(1-p))[0]/L,ln(1/(1-P))[1]/l)
print('gamma',g,G,'p',p,P)
print('h0',h,H,'chi',u,U)
assert F('.0250222364058')<(1-H)/2<(1-h)/2<F('.0250222364059')
assert F('1.43803265928')<u<=U<F('1.43803265929')
assert F('.05')<1-H<1-h<F('.0502') and U<F('1.44')
assert F('.04')-F('.05')+(F('.0502')+F('1.44')-1)/50==F('-.000196')
assert F('.04')-1+H+(1-h+U-1)/50<F('-.000196')
assert g>F(4,3) and G<F(15,8)
assert F(1,40)<F(1,32)<1/F('28.6')
assert 2*F(1,32)==F(1,16)
assert 2*(F(1,2)+F(1,40))==1+F(1,20)
assert F(3,4)*F(2,3)+F(1,4)*2==1
assert 9*(F(1,8)/(1-F(1,8)))==F(9,7)
assert F(3,2)/(F(9,7)-1)==F(21,4)
# Two positive cuts in CR (13), plus the barrier cut just before (15).
e=F(1,40)
d=e/3
assert 2*d<e and 2*G*d<(16*g/15-G)*(1-2*d)
assert G*e<(16*g/15-G)*(1-e)
# Signed shifts in CV (6) and the local probability ratio CR (19).
def falling(x,t):
    v=1
    for i in range(t): v*=x-i
    return v
for j,l0 in ((-13,-7),(4,-15),(-5,6),(0,0),(2,7)):
    K=abs(j)+abs(l0)+1
    assert 0<=j+K<=l0+3*K and 0<=K<=3*K
    for jj,ll in ((j+K,l0+3*K),(K,3*K)):
        n,k=801,414
        assert F(comb(n-ll,k-jj)*2**ll,comb(n,k))==F(2**ll*falling(k,jj)*falling(n-k,ll-jj),falling(n,ll))
        assert 2*jj-2*(ll-jj)==4*jj-2*ll
# Prescribed inverse words, without search. The terminal integer is chosen.
for word,z0 in (((1,2,4,3),11),((3,1,2,1,5),37),((2,),1),((1,1,1),16)):
    W=F(1); B=F(0); i=0; D=0
    for r in word:
        D+=r; i+=1
        W*=F(3,2**r)
        B+=W/3
    z=B+W*z0
    w=z
    for r in word:
        w=(2**r*w-1)/3
    assert w==z0
    assert (z-B)/W==z0 and W==F(3**i,2**D)
    assert F(3**i,4**D)==W**2/3**i
    assert B<=F(3,2)**i-1
    x=int(2**D*B)
    for j in range(i-1,0,-1):
        x-=3**j
        r=(x&-x).bit_length()-1
        assert r==word[j]
        x//=2**r
    assert x==1 and D-sum(word[1:])==word[0]
    print('fixed inverse identity',word,z0,W,B)
for name,n in (('capped-tree-renewal',41),('capped-tree-variance',18)):
    file=Path(__file__).resolve().parent.parent/(name+'.md')
    s=file.read_text()
    assert list(map(int,re.findall(r'\\tag\{(\d+)\}',s)))==list(range(1,n+1))
    assert s.count('$$')%2==0 and not re.search('[А-Яа-яЁё]',s)
    print(name,'bytes',file.stat().st_size,'SHA256',sha256(file.read_bytes()).hexdigest())
print('ok')
