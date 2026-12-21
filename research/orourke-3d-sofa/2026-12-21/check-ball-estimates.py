"""Independent rational intervals for the trigonometric comparisons in ASTRA_TWO_BALLS, §§7–10."""
from fractions import Fraction as F
import math

def num(x):
    return F(str(x))

def tr(x,sine):
    x=num(x)
    S=sum((-1)**k*x**(sine+2*k)/math.factorial(sine+2*k) for k in range(8))
    T=S+x**(sine+16)/math.factorial(sine+16)
    return S,T

def sin(x):
    return tr(x,1)[0]
def cos(x):
    return tr(x,0)[0]
def Sin(x):
    return tr(x,1)[1]
def Cos(x):
    return tr(x,0)[1]

w=num(.707106)
H=num(.15)
def loss(H,X,Y):
    return num(.975)*(2*H**2*X-4*H**3*Y/3-H**4/(3*(w-H)))
for g,a,c,d,m in [(.32,.12,.2348,1.350,.00406),(.34,.02,.2189,1.181,.00411),(.38,.02,.1659,.904,.003),(.43,.02,.1162,.64,.00198)]:
    x=(2*w*cos(a)-Cos(g)-Sin(g))/(2*Cos(g)*Sin(g))
    y=1/(cos(g)*sin(g))-2
    assert x>num(c) and y<num(d)
    assert loss(H,num(c),num(d))>num(m)
    print("42",g,float(x),float(y),float(loss(H,num(c),num(d))))
assert (cos(.12)+cos(.82))/2>num(.8375)
assert (2*w*cos(.32)*num(.8375)-1)/Sin(.32)>num(.395)
assert 2*Cos(.32)*num(.8375)/sin(.32)-2<num(3.055)
assert loss(num(.125),num(.395),num(3.055))>num(.0041)

tau=Sin(.28)/cos(.28)
def M(x):
    return (cos(x)+sin(x))/8-tau*(Cos(x)**3+Sin(x)**3)/(4*num(.56))
nodes=list(map(num,[.32,.54,.705]))
for i in range(3):
    left=nodes[i]
    if i<2:
        right=nodes[i+1]
        lower=(M(left)+M(right))*(right-left)/2
    else:
        lower=M(left)*(num(3.141592)/2-2*left)
    print("49",float(lower))
    assert lower>num(.01288)
for a,b,c,d,z in [(.32,.54,.32,.32,.592),(.32,.705,.54,.54,.495),(.54,.866,.6225,.785399,.481),(.32,.705,.34,.43,.658),(.32,.705,.43,.54,.559),(.32,.705,.54,.6225,.498),(.32,.54,.54,.6225,.449)]:
    a,b,c,d=map(num,(a,b,c,d))
    maxab=F(1,2) if b>num(.785398) else Cos(b)*Sin(b)
    q0=maxab*max(1/cos(x)+1/sin(x) for x in (c,d))/4
    q1=max(Cos(x)**2/cos(y)+Sin(x)**2/sin(y) for x in (a,b) for y in (c,d))
    s=max(1/cos(y)**4+1/sin(y)**4 for y in (c,d))
    r=F(math.isqrt((s.numerator*10**18)//s.denominator)+1,10**9)
    upper=q0+tau/4*(q1+max((a-d)**2,(b-c)**2)*r/4)
    print("48",float(upper))
    assert upper<num(z)
widths=list(map(num,[.22,.165,.161,.165,.22]))
for j,l,r,q,Q,tot,peak,improvement in [(1,-.20,-.16,.67,.67,.01028,.00493,.003),(1,-.16,-.11,.67,.67,.00871,.00377,.00198),(1,-.11,0,.57,.57,.00695,.00224,0),(1,0,.0825,.51,.455,.00725,.00313,0),(2,-.0825,.081,.50,.50,.00667,.00196,0)]:
    l,r,q,Q,tot,peak,improvement=map(num,(l,r,q,Q,tot,peak,improvement))
    for z in (l,r):
        P=[]
        for i,h in enumerate(widths):
            lo=q*((h-z)**3+z**3) if i==j else (num(.6) if i==0 else num(.5))*h**3
            hi=q*((h+z)**3-z**3) if i+1==j else (num(.6) if i==4 else num(.5))*h**3
            P.append((lo+hi)/6)
        assert sum(P)<tot
        if q!=Q:
            P[j-1]-=(q-Q)*((widths[j-1]+z)**3-z**3)/6
        assert max(P)<peak
    total=min(num(.01288)*num(.56)-peak,num(.01288)*num(.9)-tot)+improvement
    print("41",float(total))
    assert total>num(.00395)
