"""Rational checks for tilted-interior-windows.md, Section 7. No search over trajectories or parameters."""
from fractions import Fraction as F
from functools import lru_cache
def box(x):
    if isinstance(x, tuple):
        return x
    return F(x), F(x)
def add(*xs):
    return tuple(sum(t) for t in zip(*(box(x) for x in xs)))
def neg(x):
    a,b=box(x)
    return -b,-a
def mul(*xs):
    a=b=F(1)
    for x in xs:
        c,d=box(x)
        vals=(a*c,a*d,b*c,b*d)
        a,b=min(vals),max(vals)
    return a,b
def inv(x):
    a,b=box(x)
    assert a>0
    return 1/b,1/a
def div(x,y):
    return mul(x,inv(y))
@lru_cache(None)
def logbounds(x):
    if x<1:
        return neg(logbounds(1/x))
    z=(x-1)/(x+1)
    series=2*sum(z**i/i for i in range(1,129,2))
    return series,series+2*z**129/129/(1-z*z)
def ln(x):
    a,b=box(x)
    return logbounds(a)[0],logbounds(b)[1]
def check(name,lo,x,hi):
    a,b=box(x)
    assert F(lo)<a<=b<F(hi),name
    print(name,lo,'<',format(float(a),'.13g'),'<',hi)
def log2(x):
    return div(ln(x),ln(2))
def entropy(p):
    return add(mul(p,neg(log2(p))),mul(1-p,neg(log2(1-p))))
def der(p):
    return log2((1-p)/p)
g=('1.58496250072115','1.58496250072116')
check('gamma',g[0],log2(3),g[1])
g=tuple(map(F,g))
b=F('.012')
def left(t,p):
    q=2*p*(1-p)
    B=add(1,neg(div(b,add(1,neg(mul(g,t))))))
    return add(mul(b,entropy(p)),div(mul(2,B,(t-F('.5'))**2,q/(1-q)),ln(2)),-b)
def right(t,b,p):
    return add(entropy(t),neg(mul(b,entropy(p))),neg(mul(g,t,add(1,ln(div(1-b,mul(g,t)))))))
v,t,p,P=map(F,('.55','.557','.187','.215'))
check('b=0','.00137',right(v,0,p),'.00138')
check('margin (2)','.00001824',left(t,p),'.00001826')
check('margin (4)','.00007122',right(t,b,p),'.00007124')
check('beta at .55','.906',add(1,neg(div(b,add(1,neg(mul(g,v)))))),'.907')
check('slope 1','-.290',der(v),'-.289')
check('slope 2','.089',mul(4*b,der(P)),'.090')
check('slope 3','.101',mul(4*b,der(p)),'.102')
check('log bound','2.885',div(2,ln(2)),'2.886')
q=2*P*(1-P)
assert q/(1-q)<F('.510') and q*(1-q)<F('.224')
check('derivative term',0,mul('2.886','.907',2,'.057','.510',1-4*F('.05')*F('.57')/F('.224')),'.075')
check('coefficient','7.58019332',div(mul(2,add(1,mul('.057',g))),ln(F(4,3))),'7.58019333')
