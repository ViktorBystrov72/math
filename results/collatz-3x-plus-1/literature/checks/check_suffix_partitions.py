"""Finite rational inequalities and selected consistency checks, without a cycle search."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib, re

def interval(j):
    x=Q(j-1,j+1)
    lo=sum(2*x**(2*l+1)/(2*l+1) for l in range(64))
    return lo,lo+2*x**129/(129*(1-x*x))
lo2,hi2=interval(2)
def upper(j):
    if j&(j-1)==0: return Q(j.bit_length()-1)
    if j==12:return upper(3)+2
    if j==6:return upper(3)+1
    return Q({3:'1.584963',5:'2.321929',7:'2.807355'}[j])
for j in (3,5,7): assert interval(j)[1]<upper(j)*lo2
assert interval(3)[0]>Q('1.5849')*hi2
nodes=[1,2,3,4,5,6,7,8,12,16,32,64]
def pt(j):return 1-Q(1,j)
def segments():
    for i,j in zip(nodes,nodes[1:]):
        b=(upper(j)-upper(i))/(pt(j)-pt(i))
        c=upper(i)-b*pt(i)
        yield pt(i),pt(j),b,c
ep=Q('0.00001')
def g(r):
    x=Q(r)+ep
    for l,h,b,c in segments():
        if x<=h:
            return 1/(b*x+c)
    return Q(0)
def support(t,s,l='0',h='100'):
    t,s,l,h=map(Q,[t,s,l,h])
    fail=[]
    for a0,b0,b,c in segments():
        a1=max(a0,l)
        b1=min(b0,h)
        if a1>b1:continue
        q0=(b*t-c*s)/(2*b*s)
        for r in (a1,b1,max(a1,min(q0,b1))):fail.append((t-s*r)*(b*r+c))
    if h>pt(64): assert s*pt(64)>=t
    print('support', float(t),float(s), 'slack',float(1-max(fail)))
    assert max(fail)<1
support('1.73','1.76')
support('1.29','1.125','0','.917')
support('2.085','2.25')
support('2.449','3')
support('1.68','1.6','0','.977')
support('2.16','2.4')
support('2.169','2.4')
support('1.690','1.6','0','.977')
support('2.334','2.7','.48','1')
support('1.620','1.5','0','.739')
rho=Q('2.709');a=1+rho
assert Q('1.585')/Q('.585')>rho and Q('1.5849')/Q('.5849')<Q('2.710')
def W(d):return a+rho*Q(d)
def cycle(names,L,H):
    L,H=map(Q,[L,H])
    coeff={'AB':(2,0),'BC':(2,1),'CD':(2,2),'AC':(3,1),'AD':(3,2),
           'BD':(2,2),'BE':(2,3),'CE':(2,4)}
    rr=[max((t+s*d)/W(d) for d in (L,H)) for t,s in (coeff[key] for key in names.split())]
    result=sum(map(g,rr))
    print(names,float(L),float(H), float(result))
    assert result>Q('2.78')
cycle('AB BC AC','.45','.683')
cycle('AB BC CD AD','0','.45')
cycle('AD BD BE CE AC','0','.25')
cycle('AD BD BE CE AC','.25','.35')
cycle('AD BD BE CE AC','.35','.45')
for L,H in [('.16','.20'),('.20','.28'),('.28','.40'),('.40','.683')]:
    cycle('AB BC CD',L,H)
print('whole comparisons done')
assert 2/W('.683')+ep<Q('.36')
assert Q('.5849')/Q('1.683')>Q('.34')
assert Q('2.001')/rho<Q('.7387') and 2/(a-Q('2.711')/1000)<Q('.5397')
assert g('.7387')+g('.5397')>Q('1.391')
assert Q('.34')*(2*Q('1e-6')*ep-Q(1,2**54))>Q(1,2**40)
assert Q(1,2**40)-Q(16,2**60)-Q(1,2**65)>Q(1,2**41)
print('initial comparisons done')
k=2*rho/a
d=Q('.16')
s3=12/a+(27+Q('1.5')*(3-3*k))*d/W(d)
s3b=12/a+(9-3*k)*d/(Q('.12')*a+d*rho)+3*d/(Q('.6')*a)
print('order 3, sums',float(s3),float(s3b))
assert s3<Q('4.20') and s3b<Q('4.30')
assert 6*Q('1.73')-Q('1.76')*(Q('4.30')+6*ep)>Q('2.81')
for L,H,Bnd in [('0','.024','2.796'),('.024','.04','2.801'),('.04','.12','2.82')]:
    l,h=Q(L),Q(H)
    ww=a*(1-h)
    rates=[(2-2*h+2*d)/ww,2/ww,(2+d)/ww,(2*l+2*d)/(a*l+rho*d)]
    if l>=Q('.04'):rates.append((2*l+3*d)/(a*l+rho*d))
    print('order 3, large interval',L,H,float(sum(map(g,rates))))
    assert sum(map(g,rates))>Q(Bnd)
d=Q('.28')
assert 2/a+6*d/W(d)<Q('.916')
assert (2+2*d)/W(d)<Q('.574')
assert Q('1.29')+Q('2.085')-Q('1.125')*(3*Q('.574')+3*ep)>Q('1.43')
h=Q('.683')
assert (2+2*h)/W(h)<Q('.6055')
assert Q('1.68')+Q('2.16')-Q('1.6')*Q('2.5')*(Q('.6055')+ep)>Q('1.417')
assert (Q('.6055')-Q('.4')*Q('.976'))/Q('.6')<Q('.359')
assert g('.359')>Q('1.392')
assert (2+d)/W(d)<Q('.511')
assert Q('2.085')*2+Q('2.449')-Q('3.75')*(2*Q('.511')+2*ep)>Q('2.785')
print('balanced splits done')
assert 2/a+2*h/(Q('.6')*W(h))<Q('.95')
assert 2/a+Q('2.8')*(2-k)*h/W(h)<Q('.725')
assert 2/rho<Q('.7384') and 2/a<Q('.5393')
assert Q('2.169')+Q('1.690')-Q('2.4')*(Q('.5393')+ep)-Q('1.6')*(Q('.725')+ep)>Q('1.40')
assert Q('2.334')+Q('1.620')-Q('2.7')*(Q('.5393')+ep)-Q('1.5')*(Q('.7384')+ep)>Q('1.39')
print('large interval done')
def test_offsets(p0,p1):
    d=(p0+p1)//2
    f=lambda k:(11-k)*d+d
    g=lambda k:(11-k)*d+p0
    for k in [2,5,11]:
        assert f(k)+p0==g(k-1)
        assert g(k)+p1==f(k-1)+(p0+p1)%2
        assert g(k)-f(k)==p0-d
for pair in [(10,23),(10003,1719),(27,27),(1,80)]:
    test_offsets(*pair)
def profile(letters):
    f=[Q(1)]
    for e in letters:f.append(f[-1]*Q(3,2**e))
    cuts=[i for i,t in enumerate(f) if t==min(f[i:])]
    assert cuts[-1]==len(letters)
    for i,j in zip(cuts,cuts[1:]):
        assert f[i]<=f[j]<=f[i]*Q(3,2)
        assert f[j]==min(f[i+1:])
    return cuts
for v in [[1]*8+[2,2,2,2,2,2,2], [1,2,1,2,1,2], [1,1,1,3,1,1,1,1,2], [101,1,1,1], [1,1,1,1]]:
    print('suffix minima in an example',profile(v))
def cycle_test(R,c):
    t=pow(c,-1,R)
    if 2*t>R:t=R-t
    if 3*t<R: inds=[0,1,2,3]
    elif 3*t>R:inds=[0,3,1,4,2]
    else:assert R==3;return
    assert sorted(i*t%R for i in inds)==[i*t%R for i in inds]
for pair in [(3,1),(4,3),(5,2),(7,5),(13,9),(23,7),(523,2),(523,282)]: cycle_test(*pair)
print('offsets and cyclic order OK')
root=Path(__file__).resolve().parent.parent
s=(root/'suffix-minimum-partitions.md').read_text()
assert not re.search('£|[а-яА-Я]',s)
tags=re.findall(r'\\tag\{(\d+)\}',s)
assert list(map(int,tags))==list(range(1,23))
eqn=re.findall(r'(?ms)^ *\$\$ *\n(.*?)\n *\$\$ *$',s)
assert len(eqn)*2==s.count('$$')
inline=re.findall(r'(?<!\$)\$([^$\n]+?)\$(?!\$)',s)
assert 2*len(inline)+4*len(eqn)==s.count('$')
for eq in eqn+inline:
    assert eq.count('{')==eq.count('}'),eq
    assert re.findall(r'\\begin\{(.*?)\}',eq)==re.findall(r'\\end\{(.*?)\}',eq)
    assert eq.count(r'\left')==eq.count(r'\right'),eq
print(len(tags),'equation numbers,',len(eqn),'displayed equations,',len(inline),'inline')
for link in re.findall(r'\]\(([^)]+)\)',s):
    if not link.startswith(('https://', 'http://', '#')):
        path = root / link.split('#', 1)[0]
        assert path.exists(), path
print('SHA256',hashlib.sha256(s.encode()).hexdigest())
