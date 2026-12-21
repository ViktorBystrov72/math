"""Точные скалярные проверки к «Глубина сечения и разные хорды».
Python 3.9+, SymPy. Все аргументы и знаки рациональны.
"""
from fractions import Fraction as Fr
from math import comb, isqrt
from functools import lru_cache
import sympy as sp

s,t,p = sp.symbols('s t p')
r = sp.Rational
d, lam, B, A = map(r,('5.32','1/3','1/5','1.153'))
x = d/2-s
eta = r('1/2')-x/20
tau = r('.1146')-r('.018')*x**2
R2 = r('1.436')-r('.74')*x**2+r('.018')*x**4
Rhi = r('1.2')-r('.29')*x**2
T0 = [('.78','1.81'),('.20','2'),('.19','2.3')]
T1 = [('.94','1.765'),('.15','1.98'),('.145','2.25')]
L, U = r('1.41421356'),r('1.41421357')
assert L**2<2<U**2
checks = 0

def cert(g, var, lo, hi, name):
    """Неотрицательность через коэффициенты в базисе Бернштейна."""
    global checks
    lo,hi = r(lo),r(hi)
    assert lo<hi
    f,den = sp.fraction(sp.cancel(g))
    assert den.is_number and den>0
    poly = sp.Poly(f.subs(var,lo+(hi-lo)*var),var)
    if poly.is_zero:
        return
    n = poly.degree()
    vals = [sum(poly.nth(i)*r(comb(j,i),comb(n,i)) for i in range(j+1))/den
            for j in range(n+1)]
    assert min(vals)>=0, (name,lo,hi,min(vals),vals.index(min(vals)))
    checks+=1

def disc():
    v=(eta**2-tau)*((1-eta)**2-tau)
    F=sp.cancel(v*(tau*(d**2-1-1/(eta**2-tau)-1/((1-eta)**2-tau))-(s-eta*d)**2-R2))
    Dmax=r('5.745')
    assert 33<Dmax**2
    assert (d-r('.7'))**2<d**2-r('.49')
    assert d**2-r('.49')>(r('10.59')-d)**2
    assert 1+r('.65')**2<r('1.436')
    assert r('1.7')/r('5.27')<r('.323')
    assert (r('5.5')-r('1.765'))**2+2<16
    assert Dmax/20<1-d/20
    for test in (F,Rhi**2-R2,R2-r('1.4')*Rhi*eta,
                 eta**2-tau-r('.09'),tau-r('.095'),
                 tau*(1-d**-2)*2*d-eta*(eta*(Dmax+d)-2*s)-r('.25')):
        cert(test,s,'1.68','2.66','диаметральный диск')
    for lo,inc in [('1.68',r(0)),('1.765',r('.044'))]:
        cert((5*eta-1)**2-(Dmax*eta-s)**2-R2-inc,s,lo,'2.66','высокий конец')
    cert(R2-(r('.954')-r('.8')*(r('1.81')-s))**2,s,'1.62','1.81','радиус')
    assert R2.subs(s,r('1.81'))>r('.954')**2
    assert tau.subs(s,r('1.765'))*(1-(r('.14')*d)**2)>r('.044')
    assert r('.25')+d*r('.14')<1

def affine(l,h):
    l,h=r(l),r(h)
    w=1/h-(l*h-1)/(2*l*h+l+h)
    z=-1/h**2-(l+1)**2/(2*l*h+l+h)**2
    return 1-s*s-l*l+l*(w-z*h),l*(2*(s-1)+z)

def G(u,tab):
    val = A+sum(r(f)*(s-r(v)) for f,v in tab if r(v)<=u)
    return val if u<d/2 else val.subs(s,d/2)+r('4/3')*(s-d/2)

def mixed():
    for lo,hi,l,h in [('1.153','1.24','.91','4.07'),('1.24','1.27','.965','4.07'),
                      ('1.27','1.32','1','4.07'),('1.32','1.65','1.3','3.7'),
                      ('1.65','1.71','1.5','2.95')]:
        a,e=affine(l,h)
        assert e.subs(s,r(lo))>0
        if e.subs(s,r(hi))*B<=lam:
            cert(A-s+B*(a+e*(d-s)),s,lo,hi,'короткие, первая формула')
        else:
            assert e.subs(s,r(lo))*B>=lam
            cert((A-(1+lam)*s+lam*d)*e+lam*a,s,lo,hi,'короткие, вторая формула')
    for a0,b0,l,k in [('1.71','1.84','1.72','2.36'),('1.84','2.05','1.9','2.10'),
                      ('2.05','2.3','2.12','1.91'),('2.3','2.66','2.45','1.72'),
                      ('2.66','2.873','2.45','1.72')]:
        a,e=affine(l,k)
        assert e.subs(s,r(a0))*B>=lam
        breaks=[r(a0)]+sorted(r(v) for _,v in T0+T1 if r(a0)<r(v)<r(b0))+[r(b0)]
        for lo,hi in zip(breaks,breaks[1:]):
            cert(G(lo,T1)-G(lo,T0),s,lo,hi,'порядок G')
            for i,tab in enumerate((T0,T1)):
                n=R2-i*r('1.4')*Rhi*eta
                if lo>=d/2:
                    n=n.subs(s,d/2)
                f=(G(lo,tab)-(1+lam)*s+lam*d)*e+lam*a+(B*e-lam)*n
                cert(f,s,lo,hi,'длинные '+str(i))

def tall():
    # s в этой проверке обозначает зазор H между дальним концом и b.
    C=r('5.745')
    cert(s/2-(s*s-16)/r('9.6')-d+3*A,s,4,'4.36','высокая хорда')
    cert((s+(s*s-16)/r('2.4'))/4-(C-s),s,'4.36','4.46','стационарная точка')
    cert(r('.6')*(4*C-5*s)**2-(2*C-3*s+d-3*A)*(s*s-16),s,'4.36','4.46','высокая хорда')
    assert 4*C-5*r('4.46')>0
    assert 2*C-3*r('4.46')+d-3*A<0

def sides():
    for q,w,y in [('.323','1.1','.31'),('.105','1.77','.01')]:
        g2=(1+r(q)**2)/(1-r(q)**2)
        cert(2*A+s**2/(10*g2)-r('2/3')*(s+r(w))-r(y),s,0,'2.917','край')
    for q,b,w,y in [('.323','.491','0','.22'),('.105','.354','.49','.451')]:
        k=r('.9463') if q=='.323' else r('.9944')
        assert k**2<=1-r(q)**2
        assert (r('1/9')+r(q)**2)<r(b)**2*k**2
        assert (4*U/k-d)/3+r('2/3')*r(w)<r(y)
    # t = p^2, для последней строки подставлены верхние границы при k<=1-t/2.
    for b,w in [(r('.491'),r('.22')),(r('.354'),r('.451')),
                (2*(1-t/2)/(3*(2+t)),2*(4*U*(1-t/2)-(1-t)*(d-r('1.1')))/(3*(2+t)))]:
        for z in [2*A-r('1.68')-b*b/r('.8')-w,
                  2*A-r('1.81')-b*b/r('.8')-w+B*(r('.954')-r('.458')*b/r('.4'))**2/r('.506')]:
            cert(z*(2+t)**2,t,0,'.105','одна сторона')
    assert r('.323')**2<r('.105')
    assert r('.448')**2+r('.552')**2<r('.506')
    assert r('.954')-r('.5')*r('.491')/r('.4')>0
    assert 2*B*r('.8')/r('.506')<1
    assert 2*B*r('.05')*r('.491')/r('.4')/r('.506')<r('.56')

def walls():
    c=r('.55')
    for a,u in [('.506','.105'),('.544','.323')]:
        cert((1+p*p*r(a))**2*(1-p*p)-1,p,0,u,'верх обратной проекции')
    cert(1-p*p-(1-r('.515')*p*p)**2,p,0,'.323','низ проекции')
    cert(1+p*p-(1+r('.48')*p*p)**2,p,0,'.323','низ нормы')
    # Случай p>=.105. До .19 берём середину слоя, выше берём дальний край.
    for lo,hi,scale in [('.105','.19',1),('.19','.323',2)]:
        num=r('.828')*(r('.98')*p*p+p*(3*L-scale*c))
        den=1+p*p/2
        cert((r('4.089')-3*U*(1+r('.544')*p*p))*den+c*num,p,lo,hi,'первая полоса')
        cert(den-num,p,lo,hi,'отсечка первой полосы')
    # q>.14, p<=.105. Здесь p в проверке есть q.
    v=r('.49')
    assert 1+r('.105')**2<r('1.013')**2*(1-r('.105')**2)
    num=r('.828')*(-r('.515')*p*p+p*(3*L-r('.105')-v))
    den=1+r('1.013')*p
    cert((r('4.089')-3*U*(1+r('.506')*r('.105')**2))*den+v*num,p,'.14','.323','другая полоса')
    cert(den-r('.828')*p*3*U,p,'.14','.323','отсечка другой полосы')
    # Малая наклонность. Касательные при x+y, x-y и z.
    X=r('.4142')+p*p/2
    Y=r('3.6926')*p
    cert(X-Y,p,0,'.105','знаки касательных')
    for lo,hi,Z in [(0,'.05',r('.4142')-r('4.243')*p),('.05','.095',r('.4142')-r('4.243')*p),('.095','.105',r(0))]:
        a=2*c*(X+p*Y)+r('.67')*Z
        b=2*c*X+r('.67')*Z
        bound=3*U*(1+r('.506')*p**2)-c*(X**2+Y**2)-r('.335')*Z**2
        cert(r('.8')-a,p,lo,hi,'положительный знаменатель')
        cert((r('4.124')-bound)*L*(1-a)-b*b*p*p,p,lo,hi,'тесная полоса')

if __name__=='__main__':
    disc()
    mixed()
    tall()
    sides()
    walls()
    print('Скалярные проверки выполнены',checks)

# Округление в безопасную сторону. Вычисляем интеграл сечения круга
# через atan, тождество половинного угла и знакопеременный ряд.
def root_bounds(y):
    assert y>=0
    scale=10**13
    a=isqrt((scale**2*y.numerator)//y.denominator)
    return Fr(a,scale),Fr(a+1,scale)

def alt(z,n):
    assert 0<=z<=Fr('0.415')
    return sum((-1)**i*z**(2*i+1)/(2*i+1) for i in range(n))

def atan_unit(y):
    assert 0<=y<=1
    a,b=root_bounds(1+y*y)
    return 2*alt(y/(1+b),18),2*alt(y/(1+a),19)

pi4a,pi4b=atan_unit(Fr(1))

def angles(y):
    if y<=1:
        return atan_unit(y)
    a,b=atan_unit(1/y)
    return 2*pi4a-b,2*pi4b-a

@lru_cache(None)
def area(u,w):
    u,w=Fr(u),Fr(w)
    assert 0<u<=2
    z,zhi=root_bounds(max(Fr(0),u-1))
    def strip(a):
        if u>=1+a*a:
            return a
        if u<=a*a:
            term=0
            angle=2*pi4a
        else:
            v,V=root_bounds(u-a*a)
            term=a*v
            angle=angles(a/V)[0]
        return (z+term+u*(angle-angles(zhi)[1]))/2
    ex=1-strip(w)-strip(1-w)
    assert 0<=ex<=1
    return r(-((-ex.numerator*10**5)//ex.denominator),10**5)

def cutpoints():
    return sorted([r(w) for w in ('1.865','1.92','2.075','2.15','2.42','2.54','2.66')]
                  +[r(w) for _,w in T0+T1])

def integral(gain):
    cuts=cutpoints()
    def rec(v):
        u=R2.subs(s,v)+r(gain)
        arr=[area(y,w) for w in (r(0),r('.35')) for y in (u,u-r('.084')*(d/2-v))]
        return arr,arr[0]*(1-t)**2+(arr[1]+arr[2])*t*(1-t)+arr[3]*t**2
    Q=A
    for lo,hi in zip(cuts,cuts[1:]):
        F=(1-t)*G(lo,T0)+t*G(lo,T1)
        Q+=sp.diff(F,s)*(hi-lo)*(rec(lo)[1]+rec(hi)[1])/2
    assert max(rec(d/2)[0])<=r('.05')
    print('Добавка',gain,'интеграл в степенном базисе',sp.expand(Q))
    return Q

if __name__=='__main__':
    Q=integral('0')
    Q1=integral('.043')
    def needed(V):
        delta=(r('.7')*t)**2/r('10.59')
        P=2*V+B*(r('4/3')-r('.7')*t+r('.49')*t**2)+(1+lam)*delta
        return d+(r('1.924')-P)/(1-lam)
    base=needed(Q)
    inc=needed(Q1+(Q-Q1)*r('2.8')*t)
    print('Требуется W не меньше',sp.expand(base).evalf(7),sp.expand(inc).evalf(7))
    cert(base-r('4.09'),t,0,1,'общий интеграл')
    cert(inc-r('4.125'),t,0,'5/14','улучшенный интеграл')
    cert(base-r('4.125'),t,'5/14',1,'интеграл вдали от угла')
    print('Все проверки выполнены',checks)
