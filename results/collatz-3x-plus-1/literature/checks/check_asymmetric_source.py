"""Exact comparisons for asymmetric-source-moments.md, at fixed parameters only."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import sys

BASE = Path(__file__).resolve().parent.parent
TE = BASE.parent
sys.path.insert(0, str(TE))
from verify_tilted_energy import log2_bounds, root_upper, price, ceiling

DELTA = F(1, 100000)
ETA = F(1, 1000000)
def lo(x):
    return log2_bounds(F(x))[0]

def hi(x):
    return log2_bounds(F(x))[1]

def rlo(x):
    return lo(x)/hi(3)

def rhi(x):
    return hi(x)/lo(3)

def root(x, d):
    if d == 1:
        return x
    unit = 10**19
    low, high = 0, unit
    while high**d*x.denominator < unit**d*x.numerator:
        high *= 2
    while high-low>1:
        mid = (high+low)//2
        if mid**d*x.denominator < unit**d*x.numerator:
            low = mid
        else:
            high = mid
    assert F(high,unit)**d >= x > F(high-1,unit)**d
    return F(high,unit)

def lp(x,p):
    x,p=F(x),F(p)
    d=p.denominator
    X=root((1+x)**p.numerator,d)
    Y=root(abs(1-x)**p.numerator,d)
    return hi((X+Y)/2)/p

def under(label,x,y):
    y=F(y)
    print(f'{label}: upper {ceiling(x,12)} < {y}')
    assert x<y,label

# The previously certified rows are used as inputs, with their displayed
# outward roundings. Read the relevant strings to catch a changed table.
te_text=(TE/'tilted-energy.md').read_text()
assert '| 1.0617463266 | 1.3117455215 | 0.3582655497 |' in te_text
assert '| 1.0691381248 | 1.3035131165 | 0.3660554014 |' in te_text
z=F('1.4823')
M4=F('1.3117463266')
assert max(hi(1+z),F('1.0617463266')+F(1,4),F('1.3117455215'))<=M4
assert rlo(z)>=F('0.3582655497')
p4=F(4,3)*(M4-F(1,4)-rlo(z))+DELTA*(F(1,4)+rhi(z))
under('4/3 final',p4,'0.93798046')
assert p4+ETA<F('0.93799')
z=F('1.6264')
t=F(1,11)
M11=max(hi(1+z),lp(z,11)+t,lp(z*root_upper(t),11))
under('M11',M11,'1.393086674')
p11=F(11,10)*(M11-rlo(z)-t)+DELTA*(rhi(z)+t)
under('11/10 final',p11,'0.94541735')
assert p11+ETA<F('0.94543')
z=F('1.555')
p3=F(3,2)*(lp(z,3)-rlo(z))+DELTA*(2+rhi(z))
under('3/2 corridor',p3,'0.93459231')
assert p3+ETA<F('0.9346')
assert F(4,3)*(hi(3)-1)<F(79,100)
assert F(49,32)*(hi(3)-1)<1-DELTA/2
assert hi(3)/3<F(17,32)
assert hi(3)**2*ETA<DELTA
z,u,w=F(4672,3125),F('1.6'),F('1.8509')
t=F(15,64)
M=F('1.3035131248')
assert max(F('1.0691381248')+t,F('1.3035131165'))<=M
assert rlo(z)>=F('0.3660554014')
Pu=(lp(u,4)+lp(u,6))/2+rhi(w/u)
under('first, before cut',Pu,'1.303301')
cert=price(w,12)
print('fixed block energy (upward-rounded coefficients)',cert.energy)
under('TE block at w',cert.log_upper,'1.262073141')
Pw=(cert.log_upper+lp(w,6))/2
under('first, after cut',Pw,'1.303497')
assert max(Pu,Pw)<M
P4=lp(z,F(24,7))
under('last',P4,'1.029036334')
assert rlo(w)>F('0.5604088117')
slope=P4-rlo(w)-2*t
under('coefficient of q',slope,'-0.000122477')
under('exterior',hi(1+u),'1.379')
exponent=(1-DELTA)*(M-rlo(z)+slope/3)+DELTA*hi(1+u)
under('coefficient of k',exponent,'0.93742132')
assert exponent+ETA<F('0.937425')
assert F(6,5)-F('1.38')/5<F('0.937425')
for f in (TE/'tilted-energy.md',TE/'verify_tilted_energy.py',BASE/'asymmetric-source-moments.md'):
    print(f.name,sha256(f.read_bytes()).hexdigest())
print('All exact comparisons passed.')
