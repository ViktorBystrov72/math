"""Локальная проверка оценок общих подъёмов и падений, без поиска циклов."""
from fractions import Fraction as F
from pathlib import Path
import hashlib, re, math
root=Path(__file__).resolve().parent.parent
s=(root/'common-height-excursions.md').read_text()
assert not re.search('£|[а-яА-Я]',s)
tags=re.findall(r'\\tag\{(\d+)\}',s)
assert list(map(int,tags))==list(range(1,16))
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
assert 2**15849<3**10000<2**15850
L=2048; alpha=F(15849,10000)
assert F(99,100)*alpha/4>F(39,100)
assert F(1-0,2)*(1-F(3,2**14))-F(495,1000)*(1+F(1,L))>F(4,1000)
assert -F(4,1000)*alpha+F(5,2**32)+F(1,512*L)<-F(1,2**20)
assert F(39,100)-F(4,2**32)>F(1,3)
assert F(1,3)-F(3,32)>F(1,5)
assert (4*(L+1)+2**14+3)<2**24
assert 4*(L+1)<2**16
print('Сверены (1), (5), (7), (15) и извлечение непересекающихся отрезков')
def row(z,n):
    x=[z]; p=[0]
    for _ in range(n):
        v=3*x[-1]+1
        r=(v & -v).bit_length()-1
        x.append(v>>r); p.append(p[-1]+r)
    return x,p
def sample(z1,z2,n):
    x,p=row(z1,n)
    y,q=row(z2,n)
    assert p==q
    factors=[F(2**p[t],3**t) for t in range(n+1)]
    t=factors.index(max(factors))
    trueinc=factors[n]*x[n]-x[0]
    assert 0<trueinc==factors[n]*y[n]-y[0]
    assert trueinc<=max(factors)*n/3
    assert all(factors[j]*x[j]-x[0]<=trueinc for j in {0,1,t,n})
    left=min(F(x[0],x[t]),F(y[0],y[t]))
    right=min(F(x[n],x[t]),F(y[n],y[t]))
    assert right>=factors[t]/factors[n]>=1
    assert left<=factors[t]
    print('Пара',z1,z2,'шагов',n,'место разреза',t,'избыток',p[n]-n)
sample(31,63,4)
sample(10581,10581+2**20,5)
sample(5,37,1)
sample(13,13+2**20,4)
sample(1,1+2**74,36)
sample(27,27+2**30,12)
sample(19,19+2**30,12)
sample(2**18-1,2**20-1,15)
print('SHA256',hashlib.sha256(s.encode()).hexdigest())
