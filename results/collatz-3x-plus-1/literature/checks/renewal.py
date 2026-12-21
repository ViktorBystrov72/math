"""Rational checks for subcritical-renewal.md, no trajectory enumeration."""
from fractions import Fraction as F

def moment(u, b):
    assert u * 2**b < 1
    return F(2,3)**b * (1-u)/(1-u*2**b)

q=F(1,4)
u=q*q
lam=(1-q)**2/(1-u)
assert lam==F(3,5)
m1,m2=moment(u,1), moment(u,2)
assert (m1,m2)==(F(5,7), F(5,9))
EV=F(1,3)/(1-m1)
EV2=(F(1,9)+F(2,3)*m1*EV)/(1-m2)
assert (EV, EV2)==(F(7,6), F(3,2))
cube=F(1,4)+F(3,4)*EV2
assert cube==F(11,8) and 4*cube==F(11,2)
print('q, u, lambda, M1, M2, E V, E V^2, cubic bound:',q,u,lam,m1,m2,EV,EV2,cube)
# n=1. Two parities at one trit, and one nonzero symbol for each.
u1=(1+q*q)/(1+q)**2 / lam
assert u1==1+2*u/(1-u)
assert F(2**2-1)**2/(2**4-1)==lam
print('U_1(q,2):',u1)
r=F(4,5)
B=F(48,25)
a0,a1,a2=r**3+r**4,r+r**2,1+r**5
assert a1>a2>a0
A=(a1+r**6*a2+r**12*a0)/(1+r**6+r**12)
L2=A*a1/(1-r**6)**2
assert L2==F(1531450250000,416219754321)<B**2
assert 3**200 < 2**317
assert F(5,4)**500 < 2**161
assert B**500<2**471
print('Two-step row bound:',L2,'<',B**2)
G=F(317,200)
x=F(161,500)
b=F(471,500)
beta=F(1,200)
xi=beta+(G-beta)*x+(b+(G-1)*x)/2
assert xi<F(1079,1000)<F(27,25)<F(8,3)-G-F(1,1024)
print('First crossing, upper exponent',xi,'<',F(1079,1000),'<',F(27,25),'< lower entropy',F(8,3)-G)
