"""Локальная проверка формул при совместном подсчёте, без поиска циклов."""
from fractions import Fraction as F
from pathlib import Path
import hashlib, re, math
root=Path(__file__).resolve().parent.parent
s=(root/'adjacent-resonances.md').read_text()
assert not re.search('£|[а-яА-Я]',s)
tags=re.findall(r'\\tag\{(\d+)\}',s)
assert list(map(int,tags))==list(range(1,22))
eqn=re.findall(r'(?ms)^ *\$\$ *\n(.*?)\n *\$\$ *$',s)
assert len(eqn)*2==s.count('$$')
inline=re.findall(r'(?<!\$)\$([^$\n]+?)\$(?!\$)',s)
assert 2*len(inline)+4*len(eqn)==s.count('$')
for eq in eqn+inline:
    assert eq.count('{')==eq.count('}'),eq
    assert re.findall(r'\\begin\{(.*?)\}',eq)==re.findall(r'\\end\{(.*?)\}',eq)
    assert eq.count(r'\left')==eq.count(r'\right'),eq
print(len(tags),'меток,',len(eqn),'вынесенных формул,',len(inline),'внутристрочных формул')
urls=re.findall(r'\]\(([^)]+)\)',s)
local_links = [url.split('#', 1)[0] for url in urls if not url.startswith(('https://', 'http://', '#'))]
for url in local_links:
    assert (root / url).exists(), url
print(len(local_links), 'relative links checked')
# ln(4/3) ≥ 2*((4/3)−1)/((4/3)+1) = 2/7 > 1/4.
# Короткие арифметические проверки. 3^32 < 2^51 => gamma > 13/32.
assert 3**32<2**51 and F(13,32)-F(1,32)==F(3,8)
for d,V in [(2,2),(5,37),(13,100),(410,4096)]:
    R=2**26*d*d*V
    M=2**8*d*R**2
    assert M==2**60*d**5*V**2
    assert 2**50*d**2*M**2+2**10*d*(1+2**10*V)<2**171*d**12*V**4
    assert 2**171*d**12*V**4+20*d*d+10<2**185*d**12*V**4
    assert 4**d*(d+1)**2*2+2 <= 2**(6*d)
    assert (2*d+1)*6*d<=20*d**2
for s0 in [0,1,2,101]:
    assert max(F(16+12*s0,64*(s0+1)),F(20+8*s0,64*(s0+1)))<=F(5,16)
print('Проверены параметры (6)–(11)')
def vals(w,n):
    q=[w]; p=[0]; e=[]
    for i in range(n):
        v=3*q[-1]+1
        r=(v & -v).bit_length()-1
        q.append(v>>r); e.append(r); p.append(p[-1]+r)
    return q,p,e
def order3(w):
    if w==0: return None
    v=0
    while w%3==0:
        v+=1
        w//=3
    return v
def sample(w,n,i,a,b):
    x,p,e=vals(w,n)
    y,q,f=vals(x[-1],n)
    E=p[n]-n
    R=F(3**n,2**p[n])
    D=[q[j]-p[j] for j in range(n+1)]
    P=sum(ff-1 for ee,ff in zip(e,f) if ee!=ff)
    sigma=F(2)**D[i]
    eta=F(2)**q[i]*(a*y[i]-b*x[i])/3**i-x[0]*(a*R-b*sigma)
    assert abs(eta)<=2**E*(a*R+(a+b)*sigma)
    assert max(D[i:])-D[i]<=P
    for h in {0,i,n}:
        assert max(D[h:])-D[h]<=P
        for k in (2,4,5):
            C=2**(5*p[n])
            z,zp=2,7
            X=3**(k*n-h)*2**((5-k)*p[n]+p[h]+z)*x[h]
            Y=3**(k*n-h)*2**((5-k)*p[n]+q[h]+zp)*y[h]
            lhs=a*Y-b*F(2)**(D[h]+zp-z)*X
            rhs=C*2**zp*R**k*F(2**q[h],3**h)*(a*y[h]-b*x[h])
            assert lhs==rhs
            if h==n:
                assert X==3**((k-1)*n)*2**((5-(k-1))*p[n]+z)*y[0]
    v=order3(a*y[i]-b*x[i])
    if v is None: return
    # Точная версия неравенства о плохом конце.
    bad=[h for h in range(n+1) if F(2)**(4*(D[h]-P)-n)>max(sigma,R)**4]
    assert all(h<i for h in bad)
    theta=max(0,min(v-i,n-max(bad)) if bad else v-i)
    for j,k in [(3,2),(5,3),(4,4),(3,5)]:
        for end in {0,n,i,max(bad,default=0)}:
            if k*n+theta>j*n-end and k*n<j*n:
                assert j>k and end not in bad
    print('Старт', w,'n,i',n,i,'D_i',D[i],'v_i',v,'плохих концов',len(bad))
sample(3,2,0,1,1)
sample(31,4,3,2,3)
sample(27,6,6,1,1)
sample(3**8*2**10-1,5,0,1,1)
sample(3**13*2**10-1,5,3,1,1)
sample(3**15*2**10-1,5,5,4,3)
sample((2**28-1)//3,4,1,1,1)
sample((2**28-1)//3,4,4,1,2)
def coeff(A,C,a,b,di,df,R):
    sigma,tau=F(2)**di,F(2)**df
    j=len(A)
    poly=[F(0)]*(j+2)
    for k,u in enumerate(A):
        poly[k]-=b*sigma*u; poly[k+1]+=a*u
    poly[j]-=tau*C; poly[j+1]+=C
    M=max(abs(x)*R**l for l,x in enumerate(poly))
    assert M>0
    U=max(a*R,b*sigma)*sum(abs(x)*R**l for l,x in enumerate(A))+abs(C)*R**j*max(R,tau)
    assert U<=((j+2)**2*M*(1+tau/R if a*R>b*sigma and C and any(A) else 1))
    assert sum(x*R**l for l,x in enumerate(poly))==(a*R-b*sigma)*sum(x*R**l for l,x in enumerate(A))+C*R**j*(R-tau)
    print('Полином степени до',j+1,'R',R,'направление','прямое' if a*R<=b*sigma else 'обратное','U/M',float(U/M))
coeff([0,0,2**73],1,1,1,0,73,F(3,2))
coeff([0,0,2**73],1,1,1,-66,73,F(3,2**33))
coeff([0,0,2**73,2**40,2**7],1,1,1,33,7,F(3,2**33))
coeff([0,0,1,3,9],9,3,1,0,1,F(3,2))
coeff([0,0,1,-1,17],0,1,1,-2,71,F(2,5))
coeff([0,0,0,0],3,1,2,0,100,F(3,1))
print('SHA256',hashlib.sha256(s.encode()).hexdigest())
