"""Rational comparisons for tilted-interior-windows.md. No word sampling."""
from fractions import Fraction as F

def log_interval(x):
    x = F(x)
    if x < 1:
        l,u = log_interval(1/x)
        return -u,-l
    # binary splitting by elementary rational reduction
    if x>2:
        l,u = log_interval(x/2)
        l1,u1 = log_interval(F(2))
        return l+l1,u+u1
    z=(x-1)/(x+1)
    lo=2*sum(z**(2*j+1)/(2*j+1) for j in range(38))
    return lo,lo+2*z**77/(77*(1-z*z))

l,u = log_interval(2)
a,c = log_interval(3)
g0,g1=F('1.58496250072115'),F('1.58496250072116')
assert g0<a/u<c/l<g1
def entropy(p):
    q=1-p
    a,b=log_interval(1/p)
    c,d=log_interval(1/q)
    return (p*a+q*c)/u,(p*b+q*d)/l

b=F('.012')
for th in [F('.55'),F('.557')]:
    p=F('.187')+4*(F('.557')-th)
    q=2*p*(1-p)
    beta0,beta1=(1-b/(1-g*th) for g in [g1,g0])
    assert beta1<F('.907') and q*(1-q)<F('.224') and q/(1-q)<F('.510')
    assert 4*b*log_interval((1-p)/p)[1]/l<F('.102')
    assert 4*b*log_interval((1-p)/p)[0]/u>F('.089')
    assert log_interval((1-th)/th)[1]/u < -F('.289')
    hp0,hp1=entropy(p)
    ht0,ht1=entropy(th)
    val1=b*hp0+2*beta0*(th-F('.5'))**2*q/((1-q)*u)-b
    val2=b*hp1+2*beta1*(th-F('.5'))**2*q/((1-q)*l)-b
    val3=ht0-b*hp1-g1*th*(1+log_interval((1-b)/(g0*th))[1])
    val4=ht1-b*hp0-g0*th*(1+log_interval((1-b)/(g1*th))[0])
    if th==F('.557'):
        assert F('.00001824')<val1<val2<F('.00001826')
        assert F('.00007122')<val3<val4<F('.00007124')
    if th==F('.55'):
        assert ht0-g1*th*(1+log_interval(1/(g0*th))[1])>F('.00137')
    print(str(th),'margins',*(format(float(x),'.15g') for x in (val1,val2,val3,val4)))
der=F('2.886')*F('.907')*2*F('.057')*F('.510')*(1-4*F('.05')*F('.57')/F('.224'))
assert der<F('.075') and 2/l<F('2.886')
co0=2*(1+F('.057')*g0)/log_interval(F(4,3))[1]
co1=2*(1+F('.057')*g1)/log_interval(F(4,3))[0]
assert F("7.58019332")<co0<co1<F("7.58019333")
print('derivative',float(der),'coefficient',float(co0),float(co1))
