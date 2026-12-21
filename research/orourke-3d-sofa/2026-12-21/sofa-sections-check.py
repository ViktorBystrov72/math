"""Точные коэффициенты и интегралы из sofa-sections.md. Требуется SymPy."""
from sympy import Rational as Q, Poly, symbols, binomial, diff, expand, cancel, integrate

t, a, z = symbols("t a z", real=True)
b = Q(7, 8)
s = (1-t)*(Q(1, 2)+t/32)
c = Q(3, 8)+t**2/4+3*t**4/16
d = 3+c*t*t
r = 4-s-d
w = 1+(1-2*t)/10
u = 2-b*t-s
v = b-Q(15, 32)-t/32+c*t/2


def coefficients(name, p, strict=False):
    f = Poly(p, t, domain="QQ")
    n = f.degree()
    beta = [sum(f.nth(i)*binomial(k, i)/binomial(n, i) for i in range(k+1))
            for k in range(n+1)]
    assert expand(f.as_expr()-sum(beta[k]*binomial(n, k)*t**k*(1-t)**(n-k)
                                   for k in range(n+1))) == 0
    assert min(beta) >= 0 and (not strict or min(beta) > 0)
    print(name, "degree", n, "min", min(beta))


# Если один из концов оказался за обеими стенками.
assert Q(1733, 1000)**2 > 3
assert 6+2*Q(1733, 1000) < 1+Q(50, 29)**2+Q(50, 21)**2
assert Q(62, 100)**2 > Q(3, 8)
assert Q(29, 50)*Q(162, 100)+Q(1, 20) < 1
assert 5+2*Q(1733, 1000) < 4*(Q(1414, 1000)+Q(1, 20))**2
assert Q(1414, 1000)**2 < 2
assert cancel(1/z**2+1/(1-z)**2-(1-2*z*(1-z))/(z*(1-z))**2) == 0

# Две семьи хорд, ни одного разбиения интервала.
assert expand(u-d/2+t*v) == 0
coefficients("angle", c*d**2-4*(d+1)*v**2, True)
coefficients("v", v, True)
coefficients("u", u, True)
coefficients("p <= 1/2", d-2*u)
coefficients("r >= s", r-s)
coefficients("left density lower bound", w*(d-u)+diff(s,t)*d, True)
coefficients("density", -Q(6, 5)*diff(s,t)*d-w*(d-u), True)
coefficients("right density lower bound", w*u-d*diff(r,t), True)
coefficients("concavity", -diff(r,t,2), True)
e = Q(12, 25)
tan = r.subs(t,e)+diff(r,t).subs(t,e)*(t-e)
assert max(tan.subs(t,0), tan.subs(t,1)) < Q(16,25)
assert min(r.subs(t,0),r.subs(t,1)) == Q(3,16)

# Три момента меры.
moment = integrate(expand(w*(s+(r-s)*u*(6-d)/9)), (t,0,1))
assert cancel(1/d-(6-d)/9-(d-3)**2/(9*d)) == 0
assert moment > Q(3,8)
h = Q(4,5)
assert Q(1,2) < r.subs(t,h) < Q(63,125) and diff(r,t).subs(t,h)<0
assert u.subs(t,h)/d.subs(t,h)<Q(9,25)
coefficients("decreasing u", -diff(u,t), True)
low = Q(9,25)*(1-h)*Q(5,16)/2
high = Q(11,20)*(integrate(r-Q(1,2),(t,0,h))+(1-h)/250)
assert low < Q(3,250) and high < Q(1,25)
print("moments", moment, low, high)

# Оценки двух положительных частей для каждого порога.
assert Q(3,5)+Q(9,2)*Q(3,250)<Q(2,3)
assert 1/(4*Q(3,16)*(Q(1,2)-Q(3,16))) < Q(9,2)
for p in [2*a*a/3-a+Q(3,8)+Q(2,7)*(a-Q(16,25)),
          2*a*a/3-(a-Q(9,25))/2, 2*a*a/3-a+Q(43,100)]:
    A, B, C = Poly(p, a).all_coeffs()
    assert A>0 and B*B<4*A*C
assert integrate(w,(t,0,1)) == 1
assert integrate(w*w,(t,0,1))/(2*b) == Q(43,75)

# Интеграл Лямбда из BRIDGE_LAYERS и итог для полярной биссектрисы.
m, y = Q(723,1000), Q(7,10)
cuts = [Q(3,20), Q(19,100), Q(9,25)]
lam = y*y-sum((y-x)**2 for x in cuts)/2
mean = (y**3/3-sum((y-x)**3 for x in cuts)/6+(m-y)*lam)/m
assert mean == Q(204719,2410000) and mean>Q(4,25)*m*m
assert 2*(1-Q(43,50)**2)<m*m
assert Q(16,25)*Q(93,50)-Q(193,75)*Q(29,70)>Q(3,25)
assert Q(99,70)**2>2 and Q(14142136,10000000)**2>2
assert Q(193,75)*2*Q(4142136,10000000)<Q(533,250)
print("C = 193/75, polar < 533/250")
