"""Selected exact tests for quantitative-inverse-cost.md, no orbit searches."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import re

def logbounds(x, n=42):
    # Rational lower and upper bounds by the atanh series at (x-1)/(x+1).
    x=Q(x)
    if x<1:
        lo,hi=logbounds(1/x,n)
        return -hi,-lo
    u=(x-1)/(x+1)
    a=2*sum((u**(2*j+1)/(2*j+1) for j in range(n)),Q(0))
    return a,a+2*u**(2*n+1)/(2*n+1)/(1-u*u)

L,H=logbounds(2)
l,h=logbounds(3)
p,q=map(Q,("0.60908976792381867","0.60908976792381868"))
al,ah=1/q,1/p
def f(a):
    return (a*logbounds(a)[0]-(a-1)*logbounds(a-1)[1],
            a*logbounds(a)[1]-(a-1)*logbounds(a-1)[0])

assert f(al)[1]<l<=h<f(ah)[0]
assert h/L<al<ah<2 and 2*L>h
assert f(8)[0]>2*h
gl,gh=l/H,h/L
tl,th=-logbounds(1-p)[1],-logbounds(1-q)[0]
nl,nh=tl*(al/gh-1),th*(ah/gl-1)
def bracket(name,lo,hi,s):
    assert Q(s)<lo<=hi<Q(s)+Q(1,10**len(s.split('.')[1]))
    print(name,s+'...')
bracket('shortcut',1/(H-p*l),1/(L-q*h),'41.67764765')
bracket('ordinary',(1+p)/(H-p*l),(1+q)/(L-q*h),'67.06307639')
bracket('contraction',1/(1-gl*p),1/(1-gh*q),'28.88874396')
bracket('tail rate',nl,nh,'0.03367944')
bracket('log shift',3/(2*nh),3/(2*nl),'44.53755517')
assert Q(1,200)>4*Q(1,2**17)
assert Q(1,50)>4*Q(1,2**17)
assert 2**6*3<3**5 and 2**12<3**8
assert Q(1,4)-8*Q(1,100)>Q(1,7)
assert Q(1,7)-24*Q(1,10**6)>Q(1,8)
assert Q(1,4)-Q(1,20)-Q(3,10**6)>Q(1,8)
assert h<2 and Q(1,2**17)*4<Q(1,200)
assert 2*h+2<5
print('scalar inequalities passed')

def data(word):
    L=c=0
    for j,g in enumerate(word):
        assert g>0
        c=(c<<g)+3**j
        L+=g
    return L,c
def mod_word(word,M,last):
    t,c=data(word)
    return (c+last*3**len(word))*pow(2,-t,M)%M
def path(word,x):
    y=x
    for g in word:
        assert y%3
        y,v=divmod((y<<g)-1,3)
        assert not v and y>0 and y%2
    return y
def invert(t,c,n):
    if n==1:
        assert c==1
        return (t,)
    a=c-3**(n-1)
    g=(a&-a).bit_length()-1
    return invert(t-g,a>>g,n-1)+(g,)

w=(2,1,4,1,2,1,1)
diff=(2,0,1,2,2,1,1)
M=3**(len(w)+1)
out=list(w)
for i,x in enumerate(diff,1):
    a=mod_word(out,M,1)
    u=(-x*(-1)**sum(out[:i]))%3
    out[i-1]+=2*u
    b=mod_word(out,M,1)
    assert (b-a)%(3**(i+1))==x*3**i
back=tuple(g-2*((-x*(-1)**sum(out[:i]))%3) for i,(g,x) in enumerate(zip(out,diff),1))
assert back==w
root=mod_word(out,M,1)
t,c=data(out)
assert invert(t,c,len(out))==tuple(out)
y=path(out,root)
assert y%3==1 and y*3**len(out)==(root<<t)-c
print('repair including last trit',w,tuple(out),root,y)

r=2
w,z=(2,19),(20,1)
m=3**(r+1)
x=mod_word(w,m,1)
assert x==mod_word(z,m,1) and x%3==1
B=(x-1)//3
values=[]
for word in (w,z):
    t,c=data(word)
    assert t==21<=12*r
    omega,rem=divmod((x<<t)-c-3**r,m)
    assert not rem
    Z=37
    assert path(word,1+3*(B+3**r*Z))==1+3*((Z<<t)+omega)
    values.append(omega%3**(8*r))
assert values[0]!=values[1]
print('conditional shifts at common total',values)

# Fixed witnesses for the two-letter tail adjustment.
for h0,v0,D in [(1,3,23),(3,37,190),(2,52,177)]:
    # A chosen preimage of a specified unit can also be read from right to left.
    c0=7
    root=((9*c0+3+2**v0)*pow(2,-D,3**(h0+2)))%3**(h0+2)
    assert v0<=2*3**(h0+1)<D
    assert path((D-v0,v0),root)%3**h0==c0%3**h0
    assert pow(2,v0,3**(h0+2))==(2**D*root-3-9*c0)%3**(h0+2)
print('two-letter adjustment passed')

# One concrete first crossing, with the initial integer allowed to be a nonunit.
def crossing(x,k):
    count=j=0
    loc=x
    digits=[]
    while 2**j<2**k*3**count:
        assert j<96
        if loc%2:
            count+=1
            digits.append(j)
            loc=(3*loc+1)//2
        else:
            loc//=2
        j+=1
    L=[j-i for i in reversed(digits)]
    assert all(2**v>3**i for i,v in enumerate(L,1))
    real=sum((Q(3**i,2**v) for i,v in enumerate(L)),Q(0))
    assert loc==Q(x*3**count,2**j)+real
    assert 2**k*3**count<=2**j<2**(k+1)*3**count
    return j,count,loc
print('first crossings at specified inputs',crossing(15,4),crossing(76,3))
s=Path(__file__).resolve().parent.parent.joinpath('quantitative-inverse-cost.md').read_bytes()
assert list(map(int,re.findall(rb'\\tag\{(\d+)\}',s)))==list(range(1,44))
print(len(s),sha256(s).hexdigest())
