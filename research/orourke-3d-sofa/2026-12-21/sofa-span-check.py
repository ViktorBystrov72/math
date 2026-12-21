"""Проверка алгебры и рациональных границ в (6)–(10) sofa-span.md.
Никакой дискретизации по углам и никаких кандидатов на прохождение.
"""
import sympy as sp

r = sp.Rational
x, k, t, d, R, w, a, b, L = sp.symbols("x k t d R w a b L", real=True)
root = sp.sqrt(2)
low, high = map(r, ("1.4142135", "1.4142136"))
assert low**2 < 2 < high**2
count = 0


def check(expr):
    global count
    assert sp.cancel(sp.expand(expr)) == 0, expr
    count += 1


A, B = 1-t, d-t
tri = sp.integrate(1+2*R-2*t, (R, -A, d-1))
tri += sp.integrate(d+R-2*t, (R, d-1, 0))
tri += sp.integrate(d-R-2*t, (R, 0, B))
J = d**2/2 + d - r(1, 2) - (1+3*d)*t + 3*t**2
check(J-tri-B**2/2)
check(J-(1+d-2*t)**2/2+1-t*(1-d+t))
check(a*(1+d-2*t)+b*J - (a-b)*(1+d-2*t) - b*(A*A/2+2*A*B+B*B/2))
check(sp.integrate(J, (t, 0, d))+d*(1-d)/2)
check(sp.integrate(1+d-2*t, (t, 0, d))-d)
check(sp.integrate(L/w-2*t-w, (t, 0, (L/w-w)/2))-(L/w-w)**2/4)

D = L/w-1
F = (1+L/2)*root-1-(L-2)**2/8
G = w+D-k*D*(1-D)/2
G2 = G-(L/w-w)**2/4
check(F-G2.subs({k: 0, w: root}))
check(sp.diff(G-F, L, 2)-k/w**2-r(1, 4))
check(sp.diff(G2-F, L, 2)-k/w**2-r(1, 4)+1/(2*w**2))
check(w+L/w-root-L/root-(w**2-2)/(w+root)*(1-L/(root*w)))

# При L=2 отношение (w-r)/(w(w+r)) возрастает до sqrt(3).
check(sp.diff((w-root)/(w*(w+root)),w)*w**2*(w+root)**2+w**2-2*root*w-2)
assert -3+2*low**2+2>0 and r("1.732")**2 < 3
assert (1-low/r("1.733"))/(r("1.732")+low) < r(".059")
assert r("1.733")**2 > 3
assert 2/r("1.733")-1>r(".15") and 2/low-1<r(".42")
assert r(".15")*r(".85")/2>r(".063")
end=r(14,5)
assert end>r("1.733")*high
assert end/r("1.733")-1>r(".61")
assert r("1.67")**2<end and end/r("1.67")-1<r(".68")
assert r(".89")**2<r(4,5)
assert r(".89")*r(".68")*r(".32")/2>r(".09")>(end-2)**2/8
assert r(".9")**2>r(4,5) and r(".9")/(2*low)<r(".32")

W = root*(1+x*x)/(1-x*x)
K = 2*root*x/(1-x*x)
check(W**2-K**2-2)
check(K-x*(W+root))
P = 4*x*(L*(1-x**4)-2*(1+x*x)**2)*(1-x*x)
P += 2*(L*(1-x*x)-root*(1+x*x))*(2*root*(1+x*x)-L*(1-x*x))*(1-x*x)
P += 2*root*x*(2*(1+x*x)**2-L**2*(1-x*x)**2/2)
check(((F-G2)/k).subs({w: W, k: K}) * (4*W**2*(1-x*x)**3)-P)
poly=sp.Poly(sp.expand(P.subs(L,end)),x)
assert poly.degree()==7
bounds = list(map(r, (".07878", "-2.231", "15.28", "14.28", "-63", "-9", "0", "0")))
for deg, floor in enumerate(bounds):
    c=poly.nth(deg)
    assert min(c.xreplace({root: low}),c.xreplace({root: high}))>floor
def three(value):
    return bounds[3]+bounds[4]*value+bounds[5]*value**2
def quad(c, value):
    return bounds[0]+bounds[1]*value+c*value**2
c=bounds[2]
s,u,v,h=map(r, (".07",".09",".2",".32"))
assert three(u)>r("8.5")
bottom=bounds[0]-17*s**3-(bounds[1]+r("25.5")*s**2)**2/(4*c)
assert bottom>r(".00037")
assert three(v)>0 and quad(c,u)>0 and bounds[1]+2*c*u>0
assert three(h)>-7 and c-7*h>13
assert quad(13,v)>0 and bounds[1]+26*v>0
for span, target in (("2.138","1.924"), ("2.146","1.929463")):
    upper=F.subs(L,r(span)).xreplace({root:high})
    assert upper<r(target)
    print("L =",span,", F(L) <",upper,"<",target)
print(count,"точных тождеств, 8 коэффициентов, минимум по касательной",bottom)
