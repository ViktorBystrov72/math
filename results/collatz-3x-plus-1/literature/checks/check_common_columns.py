"""Rational checks of numerical inequalities in common-column-cuts.md."""
from fractions import Fraction as Q

def log_interval(j):
    x=Q(j-1,j+1)
    lo=sum(2*x**(2*l+1)/(2*l+1) for l in range(64))
    return lo,lo+2*x**129/(129*(1-x*x))
h=[None,0,1,Q('1.584963'),2,Q('2.321929'),Q('2.584963'),Q('2.807355')]
for j in [3,5,6,7]:
    assert log_interval(j)[1]/log_interval(2)[0] < h[j]
assert log_interval(3)[0]/log_interval(2)[1]>Q('1.5849')
alpha=Q('1.5849')
beta=Q('.585')
rho=Q('2.709')
a=rho+1
ep=Q('.00001')
assert Q('1.585')/beta>rho and alpha/(alpha-1)<Q('2.710')
print("logarithms and rho OK")
def kappa_bound(x):
    j=int(1/(1-x))
    return h[j]+(h[j+1]-h[j])*j*(j+1)*(x-1+Q(1,j))
def g(x):
    return 1/kappa_bound(Q(x)+ep)
for t,s,lo in [('1.732','1.66',0),('1.428','1.25',0),('2.334','2.7','.48')]:
    t,s,lo=map(Q,[t,s,lo])
    test=[]
    for j in range(1,7):
        l=max(lo,1-Q(1,j))
        r=min(Q('.835'),1-Q(1,j+1))
        b=(h[j+1]-h[j])*j*(j+1)
        c=h[j]-b*(1-Q(1,j))
        v=(b*t-s*c)/(2*s*b)
        for x in [l,r,min(r,max(l,v))]:
            test.append((t-s*x)*(b*x+c))
    assert max(test)<1
    print(f"(10) {float(t)}  minimum slack on quadratic test {float(1-max(test)):.10f}")
assert 2*Q('1.732')-Q('1.66')*(Q('1.33')+2*ep)>Q('1.25')
assert Q('1.428')+Q('2.334')-Q('1.25')*(Q('.834')+ep)-Q('2.7')*(Q('.54')+ep)>Q('1.261')
assert g(Q(2,3))+g('.668')>Q('1.259')
print("(11) slack, last line",float(g(Q(2,3))+g('.668')-Q(5,4)))
assert 2*Q('.39')/(alpha+Q('.39'))+ep < Q('.4')
assert 2/(rho*Q('1.48')+1)<Q('.3994')
assert (beta+Q('.414'))/(alpha+Q('.414'))<Q('.5')
assert 2*beta/(alpha+Q('.39'))<Q('.5926')
assert g('.5')+2*g('.5926')>Q('2.508')
assert (alpha-1+Q('.414'))/(Q('1.585')+Q('.414'))>Q('.48')
assert 2*Q('1.732')+Q('2.334')-(Q('3.32')*Q('1.17')+Q('2.7')*(beta+Q('.414')))/(alpha+Q('.414'))-Q('6.02')*ep>Q('2.505')
print("(12) OK")
eta=Q(1,2**70)
assert Q('.39')*(ep*Q('.0001')-2**11*eta)>Q(1,2**40)
assert Q('.041')/(Q('.02')*rho)<Q('.757')
assert 2/(rho*(Q('.98')-eta)+1)<Q('.55')
assert 2/a < Q('.54')
assert Q('2.25')/rho <Q('.831')
assert Q('2.5')/(rho+Q('.3')) <Q('.831')
assert rho-Q('.3')-Q('2.4')>0
print("(14) OK")
assert 3/a<Q('.81')
assert Q('1.45')<2*rho/a
assert (2+1/Q('1.45'))*Q('2.710')<2*Q('3.710')
assert 2/a+2/rho<Q('1.28')
assert 2*Q('1.48')/a<Q('.81')
assert Q('1.8')/(Q('.4')*a+Q('.25')*rho)<Q('.834')
assert 2/a+Q('.788')<Q('1.328')
b0=Q('.788')*a-2
b1=Q('.788')*rho
assert (1-b1/4)/b0<Q('.51')
assert (1-Q('.4')*b0)/b1<Q('.30')
assert (a*(1/Q('.48')-Q('.51'))+Q('.7')*rho)/(Q('.51')*Q('3.710')+Q('.30')*Q('2.710'))>Q('2.2')
assert Q('2.2')>Q('2.7')/Q('1.25')
print("(15) and (16) OK")
assert Q('1.8')/rho<Q(2,3)
assert 2/(a*Q('.808'))<Q('.668')
print("(18) OK")
