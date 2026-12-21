"""Exact arithmetic for the pair and inverse survival papers, without a search."""
from fractions import Fraction as Q
from contextlib import redirect_stdout
from io import StringIO
import runpy
from pathlib import Path

with redirect_stdout(StringIO()):
    data=runpy.run_path(str(Path(__file__).with_name("invariants.py")))
lg,add,scale,times,inv,show=[data[x] for x in ('lg','add','scale','times','inv','display')]
g,h=data['gamma'],data['h']
def single(x):return Q(x),Q(x)
one=single(1)
assert 3**12>2**19 and 8**6>2*7**6 and 3**7>2**11
assert Q(4,3)<Q(11,7)<g[0]<g[1]<Q(26,15)
assert Q(11,12)<h[0]<h[1]<1
def diff(x,y):return add(x,scale(y,-1))
a0=single(Q('0.9374496'))
r=times(lg(Q(4672,3125)),inv(g))
T=data['t']
tau=Q(15,64); B0=Q('1.0691381248'); M0=Q('1.3035131248')
assert Q('1.5849625007')<g[0]<=g[1]<Q('1.5849625008')
assert Q('0.949955')<h[0]<=h[1]<Q('0.949956')
assert Q('0.36605540')<r[0]<=r[1]<Q('0.36605541')
assert Q('0.48807713')<T[0]<=T[1]<Q('0.48807714')
assert M0-r[0]<h[0] and B0-r[0]-3*tau<0 and r[1]<T[0]
assert h[1]-3*tau-Q(1,4)<0 and T[0]>1-h[0]
assert 3*tau*Q('0.00001')*10 < Q('0.000071')
def threshold(m,p,L):
    b=diff(g,single(m))
    cost=scale(lg(p),-1)
    B=times(cost,inv(diff(one,h)))
    Bplus=times(cost,inv(diff(one,a0)))
    assert Q('3.07')<Bplus[0]<=Bplus[1]<B[0]<=B[1]<10
    assert inv(B)[0] > Q('0.12057' if L==2 else '0.25977')
    assert inv(Bplus)[0] > Q('0.15070' if L==2 else '0.32468')
    gain=times(cost,times(diff(h,a0),inv(diff(one,a0))))
    small=diff(times(g,T),cost)
    restricted=diff(times(g,r),scale(cost,Q(3,4)))
    assert small[0]>0 and restricted[0]>0
    chi=diff(add(T,h),add(one,scale(small,1/m)))
    psi=diff(add(r,h),add(one,scale(restricted,1/m)))
    assert gain[1] < Q('0.08300' if L==2 else '0.03852')
    assert chi[0]>Q('0.1691' if L==2 else '0.0683')
    assert psi[0]>Q('0.1143' if L==2 else '0.03874')
    assert psi[0] > gain[1]+Q('0.000071') and chi[0]>gain[1]+Q('0.01')
    for key,val in (('beta',b),('B',B),('B+',Bplus),('1/B',inv(B)),('1/B+',inv(Bplus)),('G',gain),('chi',chi),('psi',psi)):
        show(key+'_'+str(L),val)
threshold(Q(4,3),Q(3,4),2)
threshold(Q(11,7),Q(7,8),3)

# First crossings and two simultaneous seed classes.
beta=1+6*Q(2,3)**11
assert beta<Q(13,12)
loss0=Q(3,16)+Q(3,4)*beta
assert loss0<1
assert (2*7+1)%3==0 and (4*7+1)%9==2 and (4*7+3)%9==4
assert ((4*7-1)//3)%3==0
assert ((2*2-1)//3)%3==1
odd=Q(1,4)/(1-Q(1,16))
even=Q(1,16)/(1-Q(1,16))
assert 27*odd==Q(36,5) and 27*even==Q(9,5)
assert 27*(even-Q(1,16))==Q(9,80)
assert 27*(odd-Q(1,4))==Q(9,20)
assert Q(3,4)*Q(3,2)**2==Q(27,16)
assert Q(9,4**3)/(1-Q(1,4))==Q(3,16)
loss7=Q(9,80)+(Q(27,16)+Q(9,20)+Q(9,5))/16+Q(3,8)*beta+Q(3,16)
assert loss7 < Q(9,80)+(Q(27,16)+Q(9,20)+Q(9,5))/16+Q(13,32)+Q(3,16) == Q(1219,1280)<1
print('survival > or =',1-loss0,'on 0 mod 3,',1-loss7,'on 7 mod 9')

# The explicit pair (2,1) versus (1,3) from paper 164, with both alignments.
# Take X=9: 9 ->7->11, 19 ->29->11.  For the alignment,
# T(19)=29=3*9+2, matched time 3, odd counts 2 and 1.
def T(x):return x//2 if x%2==0 else (3*x+1)//2
assert T(9)==14 and T(14)==7 and T(7)==11 and T(19)==29 and T(29)==44
assert T(44)==22 and T(22)==11 and T(19)==3*9+2
# Common one at i=0 with j=1. Final signed equation (15).
assert 3*2+(1-3)-2**2==0
# Reversing ordered roles changes the sign of the terminal equation.
assert -3*2+(3-1)+2**2==0
assert Q(2)*(Q(1,3)+Q(2**2,9))-(Q(1,3)+Q(2,9))==1
print('explicit affine alignment and terminal congruence OK')
