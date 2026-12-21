"""Точечные арифметические тождества и интервалы. Орбиты не перебираются."""
from fractions import Fraction as F
from math import prod
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING

# Точные интервалы для log2 из положительного ряда 2*atanh(t).
def natural(x):
    assert 1 <= x <= 3
    z = (x - 1) / (x + 1)
    m = 32
    lo = 2 * sum(z ** (2 * k + 1) / (2 * k + 1) for k in range(m))
    return lo, lo + 2 * z ** (2 * m + 1) / ((2 * m + 1) * (1 - z * z))

ln2 = natural(F(2))
def lg(x):
    if x < 1:
        l, r = lg(1/x)
        return -r, -l
    l, r = natural(x)
    return l / ln2[1], r / ln2[0]
def add(x,y): return x[0]+y[0], x[1]+y[1]
def scale(x,a): return (x[0]*a,x[1]*a) if a>0 else (x[1]*a,x[0]*a)
def times(x,y):
    assert x[0]>0 and y[0]>0
    return x[0]*y[0],x[1]*y[1]
def inv(x):
    assert x[0]>0
    return 1/x[1],1/x[0]
def display(name,x):
    def d(q,side):
        with localcontext() as ctx:
            ctx.prec = 11
            ctx.rounding = side
            return Decimal(q.numerator) / Decimal(q.denominator)
    print(name,'in',d(x[0],ROUND_FLOOR),'..',d(x[1],ROUND_CEILING))
def entropy(r):
    return add(scale(lg(r),-r),scale(lg(1-r),r-1))
def increasing(fn,x):
    return fn(x[0])[0],fn(x[1])[1]

gamma=lg(F(3))
theta=F('0.6090897678'),F('0.6090897681')
assert add(entropy(theta[0]),scale(gamma,-theta[0]))[0]>0
assert add(entropy(theta[1]),scale(gamma,-theta[1]))[1]<0
a=inv(gamma)
# Nudge outwards to keep all rational entropy input sizes small.
a1=F('0.63092975357'),F('0.63092975358')
assert a1[0]<a[0]<=a[1]<a1[1]
h=entropy(a1[1])[0],entropy(a1[0])[1]
s0=increasing(lambda r: scale(lg(1-r),-1),theta)
su=increasing(lambda r: scale(lg(1-r),-1),a1)
sig=times(theta,gamma)
d=increasing(lambda r: lg(r/(1-r)),theta)
lam=times(gamma,inv(add(gamma,d)))
t=times(increasing(lambda r: lg(r/(1-r)),a1),a)
b=add((F(1,2),F(1,2)),times(h,inv(add(h,t))))
for name,w in [('gamma',gamma),('theta',theta),('s*',s0),('sigma',sig),
               ('lambda*',lam),('p_c(2)',scale(sig,F(1,2))),
               ('h',h),('h/2',scale(h,F(1,2))),('t',t),('b*',b),
               ('-log2(1-1/gamma)',su)]:
    display(name,w)
assert F(7,10)<lam[0] and h[1]<sig[0]<sig[1]<1 and b[0]>1
assert su[1] < 1+t[0] and t[1]<F(1,2)
assert 18**18<11**11*7**7*3**11 and 3**3*7**7>11**7
assert 3**12>2**19 and 3**30>2**47 and 12**2<3*7**2 and 3**5<2**8

# Глубины 0 и 1. Обе массы используют U_0=1.
assert 3**0==2**0*1==1
q=F(1,4)
ps=lambda g: 3*q**g
assert ps(1)/(1-q)==1
mu11,mu12=ps(2)/(1-q*q),ps(1)/(1-q*q)
assert (mu11,mu12)==(F(1,5),F(4,5))
a11,a15=3*mu11,3*mu12/25
b11,b15=3*mu11/16,3*mu12/25
c=lambda y:F(3*y,3*y+1)
assert (a11,a15,b11,b15)==(F(3,5),F(12,125),F(3,80),F(12,125))
assert b11+c(1)**2==a11 and b15==a15
assert 3 % 3==0 and 2*3-1<2*3
print('n=1, a(1),a(5),b(1),b(5)',a11,a15,b11,b15)
# n=2, z=1, y=16. 2^g has order 6 mod 9. The other even
# class gives a zero continuation (its previous residue is 0 mod 3).
assert pow(2,6,9)==1 and pow(2,3,9)!=1 and pow(2,2,9)!=1
assert (4%9,16%9)==(1+3,1+3*2)
assert ((16*16)%9,(64*16)%9)==(1+3,1+3*2)
mu21=(ps(2)*mu11+ps(4)*mu12)/(1-q**6)
mu27=(ps(4)*mu11+ps(6)*mu12)/(1-q**6)
a21,b21=9*mu21,9*mu27/16**2
assert a21==b21+c(1)**2*a11+c(5)**2*a15
print('n=2, mu(1),mu(7),a(1),b(1)',mu21,mu27,a21,b21)
def gap(x):
    t=3*x+1
    return (t & -t).bit_length()-1
def S(x): return (3*x+1)>>gap(x)
assert S(113)==85 and S(1)==1 and 85%3==1 and S(85)==1
assert S(17)==13 and S(13)==5 and S(5)==1
assert gap(17)<4<=gap(17)+gap(13)
assert 3**3*F(1,2**(gap(17)+gap(13)+gap(5)))==prod(c(y) for y in (17,13,5))/17
assert S(S(17))!=1 and S(S(S(17)))==1
print('113 vs 1: equal mod 3 at 1, first meet 2. 17 vs 1: entrance 2, first meet 3.')
print('All exact checks passed.')
