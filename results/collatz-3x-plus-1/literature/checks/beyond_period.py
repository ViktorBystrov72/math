"""Scalar enclosures and prescribed cases for beyond-period-visitors.
No search over starts, words, parameters, or inverse trees.
"""
from fractions import Fraction as F
from math import factorial

def logq(x):
    if x<1:
        a,b=logq(1/x)
        return -b,-a
    if x>2:
        a,b=logq(x/2)
        c,d=logq(F(2))
        return a+c,b+d
    z=(x-1)/(x+1)
    a=sum(2*z**i/i for i in range(1,76,2))
    return a,a+2*z**77/(77*(1-z*z))

def expq(x):
    assert -1<x<0
    a=sum(x**i/factorial(i) for i in range(16))
    return a,a+x**16/factorial(16)

def encl(x,y,n):
    den=10**n
    return F((x*den)//1,den),F(-((-y*den)//1),den)

l,L=logq(F(2))
m,M=logq(F(3))
g,G=encl(m/L,M/l,22)
p,P=encl(1/G,1/g,21)
z,Z=encl(p/(1-p),P/(1-P),20)
def H(x):
    a,b=logq(1/x)
    c,d=logq(1/(1-x))
    return (x*a+(1-x)*c)/L,(x*b+(1-x)*d)/l
a,A=encl(H(P)[0],H(p)[1],19)
r,R=encl(expq((a-1)*L)[0],expq((A-1)*l)[1],18)
h,H1=encl(logq(z)[0]/M,logq(Z)[1]/m,18)
b,B=encl(expq(2*(a-1)*L/(1+h))[0],expq(2*(A-1)*l/(1+H1))[1],16)
assert F('.95444859')<b<B<F('.95444860')<r
assert F('.488077')<h<H1<F('.488078')
assert 0<1-a<h<H1<1 and F('.75')<a<A<1
assert G-1<F('.75') and g>1
assert F(3,2)**2<F(2)**2
assert F(110,100)*3*F(2,9)<1
for name,low,high in [('gamma',g,G),('p',p,P),('z',z,Z),('a',a,A),
                      ('rho',r,R),('theta',h,H1),('beta',b,B)]:
    print(name,low,high)

def shortcut(x):
    return (x//2 if x%2==0 else (3*x+1)//2)

def padded_check(x,t,A):
    mod=2**(t+1)
    inv=pow(3**A,-1,mod)
    pad_mod=mod*2**A
    q=x%3**A
    j=x//3**A
    pad=(2**A*inv*(x+1)-1)%pad_mod
    assert (F(pad,pad_mod) - F(j+inv*(q+1),mod) + F(1,pad_mod))%1==0
    y=pad
    for _ in range(A):
        assert y%2==1
        y=shortcut(y)
    assert (y-x)%mod==0
    n,d=0,0
    v=x
    for i in range(t):
        if v%2:
            d=3*d+2**i
            n+=1
        v=shortcut(v)
    assert v*2**t==3**n*x+d
    print('fixed padding and offset',x,t,A,'ok')
for args in [(1,1,4),(14,3,8),(255,7,4),(729,12,12),
             (3**19+2**41,36,20),(3**21*2**47-1,46,24)]:
    padded_check(*args)
for Q in (16,34,52):
    x=(2*Q-5)//9
    assert Q%9==7 and Q%2==0 and x%2==shortcut(x)%2==1
    assert shortcut(shortcut(x))==Q//2
    print('two odd steps before terminal half',Q,x)
