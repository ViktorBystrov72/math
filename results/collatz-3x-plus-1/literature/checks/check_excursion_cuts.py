"""Exact arithmetic for excursion-cuts.md, including the linear bounds on g."""
from fractions import Fraction as Q
from pathlib import Path
import re, hashlib

def log_interval(j):
    r=Q(j-1,j+1)
    l=sum(2*r**(2*i+1)/(2*i+1) for i in range(64))
    return l,l+2*r**129/(129*(1-r*r))

L,H=log_interval(2)
lo,hi=log_interval(3)
rho=Q("2.7095")
rh=Q("2.7096")
a=1+rho
ah=1+rh
assert (rho-1)*hi<rho*L and (rh-1)*lo>rh*H
print("rho",float(rho),float(rh))
def bits(n):
    if n&(n-1)==0:return Q(n.bit_length()-1)
    if n in (6,12):return bits(3)+bits(n//3)
    c=Q({3:"1.584963",5:"2.321929",7:"2.807355"}[n])
    assert c*L>log_interval(n)[1]
    return c
nodes=[1,2,3,4,5,6,7,8,12,16,32,64]
eps=Q("1e-5")

def parts():
    for i,j in zip(nodes,nodes[1:]):
        u,v=1-Q(1,i),1-Q(1,j)
        b=(bits(j)-bits(i))/(v-u)
        yield u,v,b,bits(i)-u*b
def k(r):
    for l,h,b,c in parts():
        if 0<=r<=h:return b*r+c
    raise ValueError(str(r))
def g(t):
    t=Q(t)+eps
    if t>Q(63,64):return Q(0)
    return 1/k(t)
def support(jslope,intercept,lower,upper,margin=eps):
    # g(t+margin)>=intercept-jslope*t
    j,b,l,h=map(Q,[jslope,intercept,lower,upper])
    b+=j*margin
    l+=margin
    h+=margin
    if h>Q(63,64): assert b<=j*Q(63,64)
    values=[]
    for u,v,p,q in parts():
        m=max(l,u)
        n=min(h,v)
        if m>n:continue
        peak=(p*b-q*j)/(2*p*j)
        for r in [m,n,min(n,max(m,peak))]:
            values.append((b-j*r)*(p*r+q))
    print("linear bound",float(j),float(intercept),"slack",float(1-max(values)))
    assert max(values)<=1

assert 2/(a+rho*Q(".70"))+eps<Q(5,14)
assert Q(".5849")/Q("1.7")>Q(".34")
assert Q(".34")*(2*Q("1e-6")*eps-Q(1,2**49))>Q(1,2**40)
assert Q(1,2**40)-Q(16,2**60)-Q(1,2**65)>Q(1,2**41)
def W(d):return a+rho*Q(d)
def first_two(d):return g(2/W(d))+g((2+d)/W(d))
d=Q(".45")
assert first_two(d)+g((3+d)/W(d))>Q("2.808")
for l,h in [(".20",".25"),(".25",".30"),(".30",".40"),(".40",".70")]:
    l,h=map(Q,(l,h))
    val=first_two(l)+g((2+2*h)/W(h))
    assert val>Q("2.807")
    print("three rows",float(l),float(h),float(val))
for l,h in [("0",".08"),(".08",".16"),(".16",".20")]:
    l,h=map(Q,(l,h))
    val=first_two(l)+g(2/a+6*h/W(h))+g(2/a+4*h/W(h))
    assert val>Q("2.89")
    print("split CD",float(l),float(h),float(val))
d=Q(".20")
assert first_two(0)+g(2/a+3*d/W(d))+g(2/rho)>Q("2.87")
assert Q("2.0011")/rho<Q(".7387")
assert Q("2.000003")/(a-rh*Q(".001001"))<Q(".5397")
assert first_two(Q("-1e-10"))+g(".7387")+g(".5397")>3
support("1.125","1.29","0",".9169")
support("2.25","2.085","0","1")
support(3,"2.449","0","1")
support("1.6","1.690","0",".976")
support("2.4","2.169","0","1")
d=Q(".31")
assert (2+2*d)/W(d)<Q(".576")
assert 2/a+6*d/W(d)<Q(".949")
assert Q("3.375")-Q("1.125")*(3*Q(".576")+3*eps)>Q("1.43")
assert (3*Q(".576")-Q(".9169"))/2<Q(".406")
assert g(".949")>Q(1,5) and g(".406")+Q(1,5)>Q("1.4")
assert (2+d)/W(d)<Q(".508") and Q("6.619")-Q("7.5")*(Q(".508")+eps)>Q("2.808")
d=Q(".7")
assert (2+2*d)/W(d)<Q(".6065")
assert Q("3.859")-Q("1.6")*Q("2.5")*(Q(".6065")+eps)>Q("1.43")
assert (Q("2.5")*Q(".6065")-Q(".976"))/Q("1.5")<Q(".361")
assert g(".983")>Q(1,6) and g(".361")+Q(1,6)>Q("1.4")
assert (Q("2.5")*Q(".6065")-Q(".983"))/Q("1.5")<Q(".356")
assert g(".356")>Q("1.4")
s0=2/rho
r0=2/a
assert g(s0)>Q(".5151")
assert r0+Q("2.8")*(2-2*rho/a)*d/W(d)<Q(".7277")
assert Q("3.859")-Q("2.4")*(r0+eps)-Q("1.6")*(Q(".7277")+eps)>Q("1.4005")
assert ah/Q("1.8")<Q("2.061")
print("whole rows and simple partitions passed")

# Equation (11). Use the worse denominator a or rho in the argument of g.
support(Q(".736")*a,Q(".8790")+2*Q(".736"),r0,1)
support("1.31",Q(".5151")+Q("1.31")*s0,"0",s0)
assert Q("1.31")*2/rh>Q(".965")
p1,p2,p3=map(Q,["2.061","1.70","1.48"])
assert Q(".0059")/(Q(".965")+2*(Q("1.31")-Q(".736")*p1))<Q(".0108")
assert Q("1.4")-Q(".778")*Q(".5151")<1
for p,Z in [(p2,Q(".0108")),(p3,Q(".0062"))]:
    assert a/2+(Q(".111")-2*Z)*p>2+eps*(a+p)
assert Q("1.31")>Q(".736")*p2
assert Q(".0059")/Q(".965")<Q(".0062")
assert Q(".0059")/(Q(".965")/2+Q("1.31")-Q(".736")*p3)<Q(".0085")
Z=Q(".0062")
C=Q(".0085")
assert Z*p3<Q(".0092") and C*p3<Q(".0126")
assert (1-ah*Z)/rh>Q(".36")
assert Q(".8")*(1-ah*Z)>Q(".78")
assert Q(".78")*rho*Q("1e-6")>Q("2e-6")

# Prefix, (14) and (15).
assert Q(".2")*Q(".36")>Z
assert Q(2,3)<2/rh and s0+Z/Q(".78")+eps<Q(".75")
support(Q("1.72")*Q(".78"),Q(".5151")+Q("1.72")*Q(".78")*s0,
        s0,s0+Z/Q(".78"))
Y=Q(".046")
assert (Q(7,8)-2/rh)*(Q(".2")+rh*Z)+C+Z<Y
assert Q(2,3)<2/rh-Y
assert k(s0+eps)<Q("1.9411") and k(s0-Y+eps)<Q("1.9411")-Q("4.98")*Y
assert (1+Q("1.0589")*Q(".5151"))/3>Q(".5150")
assert Q("4.98")*Q(".5151")/3>Q(".85")
assert (Q("1.0589")+Q("4.98")*Y)*Q("1.72")/3<Q(".75")
assert Q(7,8)*rho-2>Q(".3708") and Q(".85")*Q(".3708")>Q(".31")
assert Q(".85")*(Q(".3708")+2/rh)-Q(".75")>Q(".18")
assert Q(".736")*p3-Q(".85")<Q(".24")
assert (Q(".006")+Q(".24")*C)/Q(".31")<Q(".026")
assert Q(".026")*p3<Q(".039")
print("large interval and prefix passed")

# Equations (16) and (17).
b=Q("3.5098")
assert 6*(bits(3)-1)<b
def rayx(w,a):return (Q("1.73001")+w)/(Q(".72999")*a)+eps
def rayy(c,a):return (2+c-Q(".5")*Q(".72999")*a)/(Q(".26999")*a)+Q(".0001")
assert min(rayx(0,ah),rayy(0,ah))>Q(".5")
assert max(rayx(Q(".0482"),a),rayy(Q(".0126"),a))<Q(2,3)
def x(w):return 1+b*(rayx(w,a)-Q(".5"))
def y(c):return 1+b*(rayy(c,a)-Q(".5"))
x0,x1=x(0),x(Q(".0482"))
y0,y1=y(0),y(Q(".0126"))
base=1/y0+(1-1/y0)/x0
dx=(1-1/y1)*(x(1)-x0)/x0**2
dy=(1-1/x1)*(y(1)-y0)/y0**2
print("base",float(base),"slopes",float(dx),float(dy))
assert base>Q(".8892") and dx<Q(".22") and dy<Q(".56")
assert Q(".85")/p3>Q(".56")
assert Q("1.4042")+(Q(".31")/p3-Q(".22"))*Q(".039")+(Q(".18")/p3-Q(".22"))*Q(".0092")>Q("1.402")

# Section 6.
assert Q(".27")/2**32<Q("1e-8")
assert Q("1.460004") + Q(".001001")+Q(".27")+Q(".000003")+Q(".000501")<Q("1.7316")
xp=k(Q("1.7316")/(Q(".72949")*a)+eps)
yp=k((2-Q(".5")*Q(".72949")*a)/(Q(".26949")*a)+Q(".0001"))
assert yp>1
val=g(Q("2.0021")/rho)+1/yp+(1-1/yp)/xp
print("small drift",float(val))
assert val>Q("1.401")
assert Q(5,14)*8==Q(20,7) and Q(5,14)*3==Q(15,14)
root=Path(__file__).resolve().parent.parent
s=(root/"excursion-cuts.md").read_text()
tags=list(map(int,re.findall(r"\\tag\{(\d+)\}",s)))
assert tags==list(range(1,18))
assert not re.search(r'[а-яА-Я]',s)
eqn=re.findall(r"(?ms)^ *\$\$ *\n(.*?)\n *\$\$ *$",s)
assert len(eqn)*2==s.count("$$")
inline=re.findall(r"(?<!\$)\$([^$\n]+?)\$(?!\$)",s)
assert 2*len(inline)+4*len(eqn)==s.count("$")
for eq in eqn+inline:
    assert eq.count("{")==eq.count("}"),eq
    assert re.findall(r"\\begin\{(.*?)\}",eq)==re.findall(r"\\end\{(.*?)\}",eq)
    assert eq.count(r"\left")==eq.count(r"\right"),eq
for link in re.findall(r"\]\(([^)]+)\)",s):
    if not link.startswith(('https://', 'http://', '#')):
        path = root / link.split('#', 1)[0]
        assert path.exists(), path
print(len(tags),"equation numbers,",len(eqn),"displays,",len(inline),"inline")
print(hashlib.sha256(s.encode()).hexdigest())
