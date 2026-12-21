"""Точные локальные проверки по заданным параметрам, без перебора орбит."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from hashlib import sha256


def log_bounds(x, n=40):
    u=(x-Q(1))/(x+Q(1))
    part=2*sum(u**(2*i+1)/(2*i+1) for i in range(n))
    tail=2*abs(u)**(2*n+1)/(2*n+1)/(1-u*u)
    return part-tail,part+tail


a,b=Q(63092,100000),Q(63094,100000)
l2,h2=log_bounds(2)
l3,h3=log_bounds(3)
assert a<l2/h3 and h2/l3<b
assert 1+sum(x*log_bounds(x)[0] for x in [a,1-a])/l2>Q(5003,100000)>Q(1,20)
assert 1+sum(x*log_bounds(x)[1] for x in [b,1-b])/h2<Q(5006,100000)<Q(1,19)
assert 4*63**3>100**3 and 3**63<2**100
print('Пороги p₃ < α и R_*^19 < 2 < R_*^20 проверены рационально.')


def parity(x,n):
    out=[]
    for _ in range(n):
        out.append(x%2)
        x=(3*x+1)//2 if x%2 else x//2
    return out,x


def v2(d):
    return (d&-d).bit_length()-1


def shell(d,w,a0,u,l,k):
    r=1 if d%2 else 2+v2(d)
    n=w+d*l
    x=2**w*a0*(2**l*u)**d-1
    forced,after=parity(x,n)
    assert forced==[1]*n and after==3**n*a0*u**d-1
    fixed,_=parity(3**w*a0-1,r)
    assert fixed==parity(after,r)[0]
    assert (sum(fixed)==0)==(3**w*a0%2**r==1)
    if (d,w,a0)==(4,1,1): assert fixed==[0,1,0,1]
    # Линейное первое различие двух заданных подъёмов единицы.
    u2=u+2**7
    assert v2((3**n*a0*u2**d-1)-after)==7+v2(d)
    L=n+r;J=n+sum(fixed)
    assert k>L>0 and 3**J>2**L
    assert all(3**sum((forced+fixed)[:i])>2**i for i in range(1,L+1))
    # Сравнение двух барьеров на одном сроке. Прямая динамика считает
    # неупорядоченные итоги с кратностями, обратная независимо от неё.
    b=0
    while 3**(b+1)<2**k: b+=1
    def propagate(dist,cond):
        out={}
        for j,count in dist.items():
            for u in (j,j+1):
                if cond(u): out[u]=out.get(u,0)+count
        return out
    forward={J:1}
    backward={0:1}
    for i in range(1,k-L+1):
        t=L+i
        forward=propagate(forward,lambda j: (3**j>2**t)==(t<k))
        backward=propagate(backward,lambda j: j<=b and 3**(b-j)>2**(k-i))
    assert sum(forward.values())==forward.get(b,0)==backward.get(b-J,0)
    assert sum(forward.values())>0
    # Проверка (12) с ненулевым остатком и полной длиной.
    l0=l-1
    L0=w+d*l0+r
    J0=w+d*l0+sum(fixed)
    m,A=divmod(k-L0,d)
    j=m-1
    assert k-L==A+d*j and d*j-(b-J)==J0+d*m-b
    # Мономы X^j(2−X)^h при X=2p и X^d=2.
    def coeff(c,j,h):
        out=[Q(0)]*d
        for i in range(h+1):
            t,u=divmod(j+i,d)
            out[u]+=c*comb(h,i)*(-1)**i*2**(t+h-i)
        return out
    assert coeff(Q(1,2**(l+1)),J,L-J)==coeff(Q(1,2),w+sum(fixed),r-sum(fixed))
    print('Степень',d,'ν₂(a)',w,'a₀',a0,'блок',''.join(map(str,fixed)),
          'дата',k,'кратность',sum(forward.values()))


shell(3,0,1,7,3,46)
shell(4,1,1,9,4,65)
shell(6,0,5,3,2,46)
shell(8,2,9,5,3,65)
shell(12,3,3,9,2,65)
shell(20,1,11,11,2,149)

# Формальная тождественность (7) до заданного порядка.
surv={0:1}
S=[Q(1)]
Qk=[Q(0)]
for k in range(1,43):
    surv={i:surv.get(i-1,0)+surv.get(i,0)
          for i in range(k+1) if 3**i>2**k}
    S.append(Q(sum(surv.values()),2**k))
    Qk.append(Q(sum(comb(k,i) for i in surv),2**k))
    assert k*S[k]==sum(Qk[i]*S[k-i] for i in range(1,k+1))
print('Тождество (7) проверено через точную рекурсию формальных рядов.')
m=Path('polynomial-stopping-series.md').read_bytes()
print('Размер',len(m),'SHA256',sha256(m).hexdigest())
