"""Точные проверки численных переходов §2 и §4, без перебора слов."""
from fractions import Fraction as Q
delta=Q(1,10**5)
F0=Q(7797,3125)
z=Q(4672,3125)
tau=Q(15,64)
B=Q('1.0691381248')
M=max(B+tau,Q('1.3035131165'))
rlo,rhi=Q('0.3660554014'),Q(37,100)
assert F0**25<2**33
assert z**100<3**37
assert M==Q('1.3035131248')
qcoeff=B-rlo-3*tau
assert qcoeff==Q('-0.0000422766')
kcoeff=M-rlo+qcoeff*(1-2*delta)/3+delta*(rhi+3*tau/4+2*(Q(1,4)-tau))
assert kcoeff<Q('0.93744941')
assert kcoeff+Q(1,10**7)<Q('0.9374496')
assert 3**500<2**793
assert Q(793,500)/3+delta/4+Q(5,2**40)<Q(529,1000)<Q(17,32)
assert Q(49,32)+Q(1,5)<Q(7,4)
assert 240+32*42<Q(2**40,10**7)
assert 3**5<2**8 and Q(49,32)*Q(3,5)<1-delta/2
assert Q(6,5)*(1-Q(33,25))+Q(33,25)==Q('.936')<Q('.9374496')
assert 400000*delta/2>=Q(49,32)+Q(1,2**40)
assert 2*42+1<Q('.9374496')*delta*(2**40)/2
assert 8*8*10**5<2**24+1
print('q coefficient bound',qcoeff)
print('k coefficient bound',kcoeff)
print('gap left after 1e-7 rounding',Q('.9374496')-kcoeff-Q(1,10**7))
