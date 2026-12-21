"""Exact inequalities for tilted-cylinder-bounds.md. No orbit computation."""
from fractions import Fraction as F

r=F(7,10)
B=F(27,20)
a0,a1,a2=r**3+r**4,r+r**2,1+r**5
assert a1>a2>a0
assert a1/(1-r**6)==F(70000,51903)<B
print('One step:',a1/(1-r**6),'<',B)
X=F(2,3)**7*(B*F(3,2))**4
Y=F(6,5)**7/(2*r)**4
assert X==F(19683,20000)<1 and Y==F(279936,300125)<1
print('Seventh powers:',X,Y)
q=F(11,20)
x=(1-q**4)*F(2,3)**3
y=q**4*8
assert x+y>1
assert B*F(3,2)<F(1193,1000)**4 and 1/(2*r)<F(920,1000)**4
assert x*F(1193,1000)+y*F(920,1000)<F(995,1000)
print('B=27/20, p=4, q=11/20. b=0:',x+y,'> 1')
print('b=1/4, upper bound:',x*F(1193,1000)+y*F(920,1000),'< 199/200')
assert F(14,15)*F(20,21)==F(8,9)<F(20,21)**2
print('Signed pair factor:',F(8,9))
