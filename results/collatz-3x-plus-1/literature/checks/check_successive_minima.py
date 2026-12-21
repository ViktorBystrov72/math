"""Локальная проверка оценок минимумов соседних компонент, без поиска циклов."""
from fractions import Fraction as F
from pathlib import Path
import hashlib, re, math
root=Path(__file__).resolve().parent.parent
s=(root/'successive-common-minima.md').read_text()
assert not re.search('£|[а-яА-Я]',s)
tags=re.findall(r'\\tag\{(\d+)\}',s)
assert list(map(int,tags))==list(range(1,21))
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
assert 2**15849<3**10000<2**15850
L=2048
assert 3*(F(1,L)+F(3,2**14))-F(1,100)<-F(7,1000)
assert F(4,2**10)<F(7,1000)
assert F(989-586,1000)>F(40,100)
assert F(989,1000)-F(4,3)*F(586,1000)>F(20,100)
assert (L+1)*4+1<2**16
assert 4*(L+2)+2**14+3<2**24
assert F(3*(L+1)+6,2**40)+F(1,2**10)+F(1,2**32)<F(1,2**8)
assert -F(L,2**10)+F(1,2**8)<-F(1,2**20)
print('Проверены численные границы (5), (7), (12), (20)')
for S,k in [(2,1),(3,2),(7,1),(16,4),(123,46),(1001,501)]:
    a=math.comb(S-1,k-1)
    nx=math.comb(S,k-1)
    ny=math.comb(S,k)
    assert nx+ny==math.comb(S+1,k)<=F(4*a*S,k)
    assert a*S==nx*(S-k+1)==ny*k
    assert F(2**(k-1)*k,S)*4*S/k==2**(k+1)
    print('Два слоя, S =',S,'k =',k,'число бит U =',(nx+ny).bit_length())
def B(w):
    return F(2**sum(w),3**len(w))
def prefix_max(w):
    v=[B(w[:i]) for i in range(len(w)+1)]
    return max(v),v.index(max(v))
def test(left,gap,right):
    Dl,tl=prefix_max(left)
    Dr,tr=prefix_max(right)
    U=Dl/B(left)
    delta=B(gap)
    full=left[tl:]+gap+right[:tr]
    assert B(full)==Dr*delta/U
    assert prefix_max(full)[0]<=max(F(1),Dr*delta/U)*F(3,2)**len(gap)
    assert prefix_max(left[tl:])[0]==1
    assert prefix_max(right[:tr])[0]==Dr
    assert F(1)<=min(Dr,max(F(1),Dr*delta/U))<=Dr
    assert 2**sum(right[tr:])<=3**(len(right)-tr)
    print('Длина звена', len(full),'промежуток',len(gap),'разрезы',tl,tr)
test([1]*6,[2],[1]*4)
test([90],[1],[75])
test([2,3,1,1],[2000,1,1],[2,3,1])
test([7,1,1,1],[1,1,1,16,1,1],[2,3,1,3,1,1])
test([1],[1],[1])
test([2],[1,1],[1,2,1,6,1,1,1,3])
def row(z,n):
    x=[z]; p=[0]
    for _ in range(n):
        v=3*x[-1]+1
        r=(v & -v).bit_length()-1
        x.append(v>>r); p.append(p[-1]+r)
    return x,p
def actual(z1,z2,n):
    x,p=row(z1,n); y,b=row(z2,n)
    assert p==b
    factors=[F(2**p[t],3**t) for t in range(n+1)]
    t=factors.index(max(factors))
    assert (y[t]-x[t])%(3**t*2**(p[n]-p[t]))==0
    assert factors[t]*x[t]-x[0]==factors[t]*y[t]-y[0]
    assert 2**(p[n]-p[t])<=3**(n-t)
    for xi in [-13,0,19]:
        X=2**(p[t]+max(0,-xi))*x[t]
        Y=2**(p[t]+max(0,xi))*y[t]
        r=Y-F(2)**xi*X
        assert r==2**(p[t]+max(0,xi))*(y[t]-x[t])!=0
    print('Общий участок',z1,z2,'длина',n,'разрез',t,'выигрыш в 2',p[n]-p[t])
actual(31,63,4)
actual(10581,10581+2**20,5)
actual(5,37,1)
actual(13,13+2**20,4)
actual(1,1+2**74,36)
actual(27,27+2**30,12)
actual(19,19+2**30,12)
actual(2**18-1,2**20-1,15)
print('SHA256',hashlib.sha256(s.encode()).hexdigest())
