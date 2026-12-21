"""Локальные проверки тождеств двух рукописей на отдельных параметрах.

Полного обхода графа или поиска целочисленных траекторий здесь нет.
"""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from hashlib import sha256
import re

def centered(a, m):
    return (a + m // 2) % m - m // 2

def phase(f, d, q, b, B, r, E):
    assert min(r, E) > 0
    mod = q * b**r
    z = F(centered(f * pow(d * B**E, -1, mod), mod), q)
    assert (q*d * B**E * z - f) % b**r == 0
    return z / b**r, z

def check_word(word, fixed_first, fixed_last, f, s, Q, ternary=False, h=None):
    n = len(word)
    a, t = fixed_first, fixed_last
    N = n-a-t
    assert N > 0 and N % 2 == 0
    b, B = (3,2) if ternary else (2,3)
    j0 = sum(word[:a])
    j = sum(word[a:a+N])
    forward = word[a:a+N]
    P = Q * (3**h if ternary else 2**n)
    assert gcd(s,P)==gcd(Q,B)==1
    def source(w):
        total = 0
        count = 0
        for i, bit in enumerate(w):
            if bit:
                if ternary: total += 3**count * pow(2,-1-i,P)
                else: total -= 2**i * pow(3,-1-count,P)
                count += 1
        return total % P
    for reverse in (False,True):
        seq = forward[::-1] if reverse else forward
        b1,B1,q,d = (B,b,s,Q) if reverse else (b,B,Q,s)
        prev = None
        for i in range(0, N, 2):
            u = sum(seq[:i])
            if not reverse and ternary: r,E = h-j0-u,a+i+2
            if not reverse and not ternary: r,E = n-a-i,1+j0+u
            if reverse and ternary: r,E = a+N-i,h-j0-j+1+u
            if reverse and not ternary: r,E = j0+j-u,t+2+i
            x,z = phase(f,d,q,b1,B1,r,E)
            if prev:
                r0,E0,x0,z0 = prev
                c = (B1**(E-E0)*z-z0)/b1**r
                assert c.denominator == 1 and abs(c)<=6
                assert B1**(E-E0)*x == b1**(r0-r)*x0+c
                assert not c or max(abs(x0),abs(x))>F(1,14)
            prev = r,E,x,z
            if sum(seq[i:i+2])!=1: continue
            pos=a+(N-i-2 if reverse else i)
            hi=word[:pos]+[1,0]+word[pos+2:]
            lo=word[:pos]+[0,1]+word[pos+2:]
            actual=F((source(hi)-source(lo))*pow(s,-1,P)*f,P)
            approx=F(f,s*Q*b1**r*B1**E)-x if reverse else x
            assert (actual-approx).denominator==1
    if not ternary:
        target=314159%Q
        v=(source(word)+2**n*pow(3,-sum(word),Q)*target)%P+P
        for bit in word:
            assert v%2==bit
            v=(3*v+1)//2 if bit else v//2
        assert v%Q==target

sample=[int(c) for c in '10011100101101000110111101010100101011001100010110011110']
check_word(sample,5,3,23,9,32*5)
check_word(sample,1,7,-11,45,2**10*7)
check_word(sample,5,3,19,16,3**3*5,True,35)
check_word(sample,7,3,-23,112,27*11,True,47)
print('Прямые и обратные фазы, (8)–(12), знак и выходное сравнение (35) проверены.')

def ceildiv(a,b): return -(-a//b)

def force(p,q,M):
    assert gcd(p,q)==1 and q<p<2*q and M>p
    delta=p-q
    Fmax=(M*(p-1)-q)//delta
    D=[1];d=[0]
    while True:
        D.append(gcd(M,q**len(D)))
        d.append(D[-1]//D[-2])
        if d[-1]<=delta:break
    T=len(D)-1
    m=q//d[-2] if T>1 else 1
    A=max(1,ceildiv((m-1)*M,delta))
    B=min(Fmax,(p-m)*M//delta)
    assert B-A+1>=2*M-2 and delta*(A-1)<=(m-1)*M
    Ym=q*(A-1)+(q-1)*M
    Yp=q*B+delta*M
    assert p*(A-1+M)<=Yp and p*(B-M)>=Ym
    y0=(Ym+Yp)//(2*p)
    assert Ym<p*y0<=Yp
    C=y0
    corrections=[]
    for i in range(T):
        k=(-p*(C//D[i])*pow(q**i//D[i],-1,d[i+1]))%d[i+1]
        C=p*C+q**i*k
        assert C%D[i+1]==0
        corrections.append(k)
    R=q**T//D[-1]
    z=(C//D[-1]*pow(M//D[-1],-1,R))%R
    y=y0;S=0
    for i in range(T):
        G=gcd(R,q**i)
        H=gcd(R,q**(i+1))//G
        assert H==q//d[T-i] and (z-S)%G==0
        coef=p**(T-1-i)*q**i
        least=max(0,ceildiv(p*y-q*B,M))
        last=min(p-1,(p*y-q*(A-1)-1)//M)
        assert last-least+1 >= (q if i==0 else m) >= H
        b=least+(((z-S)//G*pow(coef//G,-1,H))-least)%H
        S+=coef*b
        child=ceildiv(p*y-M*b,q)
        assert A<=child<=B and q*child-p*y+M*b==corrections[i]
        y=child
    assert corrections[-1]<delta and (M*S-C)%q**T==0
    print('Основание',p,q,'бит M',M.bit_length(),'длина',T,'m',m,'остаток',corrections[-1])
for params in [(4,3,85),(7,6,2**7*3**4*11),(11,9,3**7*13),(13,12,2**13*3**11*17),
               (101,96,2**81*3**47*5),(7,4,4**17*9),(21,20,2**35*5**18*11)]:
    force(*params)

for filename, tags in [('critical-source-precision.md',46),('rational-carry-reachability.md',12)]:
    p=Path(__file__).resolve().parent.parent.joinpath(filename)
    s=p.read_text()
    assert list(map(int,re.findall(r'\\tag\{(\d+)\}',s)))==list(range(1,tags+1))
    assert all(line.count('$')%2==0 for line in s.splitlines())
    print(filename,len(p.read_bytes()),sha256(p.read_bytes()).hexdigest())
