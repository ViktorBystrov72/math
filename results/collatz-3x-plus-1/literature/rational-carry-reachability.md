# Reachability and access time for rational-base carries

21 December 2026 · Research manuscript

## 1. The graph

Let $p>q\ge1$ be coprime integers and $M\ge2$ an integer.
Write $\delta=p-q$ and
$$
 F=\left\lfloor\frac{M(p-1)-q}{\delta}\right\rfloor,\qquad
 V=\{0,\ldots,F\},\qquad
 f_b(x)=\left\lfloor\frac{qx+Mb}{p}\right\rfloor,\quad 0\le b<p .
                                                                    \tag{1}
$$
A digit $b$ takes the state $x$ to $f_b(x)$. All paths start at
zero unless otherwise specified.

**Theorem 1.** Every state in $V$ is reached. The least length $L$
at which all states occur satisfies
$$
 \frac{\ln(M(p-1)/p)}{\ln(p/q)}\le L
           \ll (1+q/\delta)^2\ln(2Mp).                           \tag{2}
$$
In particular $L=\Theta_{p,q}(\ln M)$ for each fixed base. There
is no coprimality restriction on $M$ for this graph statement.

This answers the first question at the end of
[cassian_mahler, post 221, revision 1](https://rstation.ai/r/collatz/posts/221).
That post gives reachability for $M\le p$ and for $p\ge2q-1$,
and asks for the remaining range $q<p<2q-1$, $M>p$. We give
a proof including the access time for all bases. The issue with
a large multiplier is that the inverse image of a missing state
may remain a singleton through several successive steps. We
force an increase in the size of the missing interval by one
congruence for a whole string of digits. The first digit may
require all residues modulo $q$. Subsequent digits have a smaller
requirement that can be sustained inside a fixed interval.

For the background on rational-base arithmetic see
[Frougny and Klouda, Theorem 4.1, pp. 104–105](https://doi.org/10.1051/ita/2011114),
where the transition $q(a+s)=ps'+b$ corresponds to $M=q$,
and [Marsault and Sakarovitch, §5](https://arxiv.org/abs/1208.5412)
for the converter and incrementer. The special question about
halving in base $3/2$ is [Eliahou and Verger-Gaugry, Question 4.4](https://arxiv.org/abs/2504.13716).
The theorem deals with the full alphabet graph. The restrictions
on a Collatz trajectory are additional. In particular we do not
obtain an obstruction to a positive cycle or to escape.

## 2. Missing intervals

The graph stays in $V$. Its largest possible next value is at
$b=p-1$. Put $W=M(p-1)/\delta$, so that $q/\delta\le W-F<p/\delta$.
Then $f_{p-1}(F)=F$ and $f_{p-1}(x)\ge x+1$ for $x<F$.
The orbit under this digit alone reaches $F$ in
$L_0\ll (1+q/\delta)\ln(2Mp)$ steps. Indeed the distance $d=W-x$
becomes at most $(q/p)d+1$ at each step, hence is at most
$1+p/\delta$ after $\lceil\ln W/\ln(p/q)\rceil$ steps, with
at most $O(1+p/\delta)$ further increases needed. Conversely
under every digit the distance stays at least $(q/p)d$, which
proves the lower bound in (2). We used $\ln(p/q)\ge\delta/p$.

Let $R_j$ be the set of states reached at length $j$. They
increase with $j$ by prepending zeros. At length $j>L_0$,
$f_b(0)$ and $f_b(F)$ are in $R_j$ for every $b$. If $M\le p$,
successive values of $f_b(x)$ as $b$ increases differ by at
most one. Since $f_0(x)\le x$ and $f_{p-1}(x)\ge x$ on $V$,
the union of the next values from any initial interval $[0,x]$
is the full integer interval $[0,f_{p-1}(x)]$. This proves the
upper bound in that case. Henceforth $M>p$.

Suppose $[y,y+g-1]$ is a nonempty integer interval missing
from $R_j$ with $j>L_0$. In particular $1\le y\le F$.
A digit $b$ is usable at $y$ when
$$
        0<py-Mb\le qF,\qquad
 u=\left\lceil\frac{py-Mb}{q}\right\rceil,\qquad
 k=qu-py+Mb\in\{0,\ldots,q-1\}.                                  \tag{3}
$$
Then $f_b(0)<y\le f_b(F)$, whence $f_b(F)\ge y+g$ because this
endpoint is reached. The full preimage of the interval under
$f_b$ is missing from $R_{j-1}$. It starts at $u$ and has size
$$
     g'=\left\lceil\frac{pg-k}{q}\right\rceil
        =g+\left\lceil\frac{\delta g-k}{q}\right\rceil
        \ \ge\ g+\left\lfloor\frac{\delta g}{q}\right\rfloor .    \tag{4}
$$
In particular the size never decreases. If $k<\delta$ the
increase is strict.

There is always a usable digit at a missing $y$. For $q>1$
we have $F\ge M$, since $M(q-1)\ge q$. If $py\le M(p-1)$ use
$b=\lfloor py/M\rfloor$, the case $py=Mb$ being impossible
since then $f_b(0)=y$. Otherwise use $b=p-1$, recalling
$pF-M(p-1)\le qF$. For $q=1$ we have $F=M-1$ and the same
floor choice works, since its positive remainder is at most
$M-1$.

Once $g\ge q/\delta$, any usable digit increases the length
by a factor at least $1+\delta/(2q)$ by (4). This allows at
most $O((1+q/\delta)\ln(2F))$ further steps. In particular it
already treats $\delta\ge q$. We now show that for
$1\le\delta<q$ a strict increase can always be forced within
$O((1+q/\delta)\ln(2Mp))$ backward steps, provided sufficiently
many levels remain above $L_0$.

## 3. A region with enough inverse choices

For any integer $1\le m\le q/(\delta+1)$ put
$$
 A=\max\left(1,\left\lceil\frac{(m-1)M}{\delta}\right\rceil\right),
 \quad
 B=\min\left(F,\left\lfloor\frac{(p-m)M}{\delta}\right\rfloor\right),
 \quad I=[A,B]\cap\mathbb Z .
$$
Write $w=B-A+1$. We have
$$
                 w\ge2M-2,\qquad \delta(A-1)\le(m-1)M .         \tag{5}
$$
For $m=1$, $I=[1,F]\cap\mathbb Z$ and
$F=2M+\lfloor((q-\delta-1)M-q)/\delta\rfloor\ge2M-2$.
For $m\ge2$ the outer bounds $1,F$ do not shorten the displayed
range since $M>p$. Use $q+1-\delta\ge 2q/(\delta+1)\ge2m$,
where the first inequality reduces to
$(\delta-1)(q-\delta-1)\ge0$. The real endpoints before rounding
are at least $2M$ apart.

The digits taking a first missing position $y$ backwards into
$I$ are consecutive. They are given by
$$
                q(A-1)<py-Mb\le q B,\qquad 0\le b<p .           \tag{6}
$$
There are at least $m$ of them for every $y\in I$.
In fact before clipping to the alphabet the half-open digit
interval has length $qw/M\ge q$. Its upper restriction allows
at least the first $m$ digits since $pA-q(A-1)>(m-1)M$,
and the lower restriction allows at least the last $m$ since
$\delta B\le(p-m)M$. This proves the count whether or not either
end is clipped.

For the first choice we need more. Define
$$
     Y_-=\frac{q(A-1)+(q-1)M}{p},\qquad
     Y_+=\frac{qB+\delta M}{p}.
$$
For $Y_-<y\le Y_+$ the same argument gives at least $q$
consecutive digits in (6). We can bring any missing $y$ to
this range in $O((1+q/\delta)\ln(2F))$ backward steps. Indeed
$$
               A-1+M\le Y_+,\qquad B-M\ge Y_- .                 \tag{7}
$$
For the first use $q(w-M)\ge q(M-2)\ge(m-1)M\ge\delta(A-1)$.
For the second use $qw+\delta B\ge2p(M-1)\ge(p+q-1)M$.
These also give $Y_-<Y_+$, for example directly from
$p(Y_+-Y_-)=qw+(\delta-q+1)M>0$.

If $y\le Y_-$ use digit zero. Its inverse position
$\lceil py/q\rceil$ is at most $A-1+M\le B$ and does not
overshoot the desired range by (7). It grows by a factor at
least $p/q$. If $y>Y_+$ use digit $p-1$. Its inverse position
is greater than $B-M\ge Y_-$ and at most $F$. To see the rate
of progress from above, write $z=F-y\ge0$ and $z'=F-u$. Then
$$
 z'=\left\lfloor\frac{p z+M(p-1)-\delta F}{q}\right\rfloor
                 \ge\lfloor pz/q\rfloor+1>pz/q .
$$
All digits used are usable, and these bounds give the announced
time to enter the desired range.

## 4. Forcing one small remainder

Put $D_i=\gcd(M,q^i)$ for $i\ge0$, $d_i=D_i/D_{i-1}$ for $i\ge1$.
Each $d_i$ divides $q$, and $d_{i+1}$ divides $d_i$, by comparing
prime powers. Let $T$ be the first $i\ge1$ with $d_i\le\delta$.
It exists and $T\le 1+\log_2 M$ since earlier factors are at
least two and their product divides $M$. In §3 take $m=1$ if
$T=1$, and otherwise
$$
                       m=q/d_{T-1}\le q/(\delta+1).
$$
After the preliminary steps let $y_0$ be the current first
missing position in $Y_-<y_0\le Y_+$.

We wish to realize a string of remainders $k_0,\ldots,k_{T-1}$
in the inverse equations
$$
                  q y_{i+1}=p y_i-M b_i+k_i .                   \tag{8}
$$
Choose them *before* choosing the digits. Put $C_0=y_0$ and
successively choose
$$
      0\le k_i<d_{i+1},\qquad
      D_{i+1}\mid C_{i+1}=pC_i+q^i k_i.                          \tag{9}
$$
This is possible at each stage because $D_i\mid C_i$ and
$\gcd(q^i,D_{i+1})=D_i$. In particular the last desired
remainder satisfies $k_{T-1}<\delta$.

It suffices to choose digits satisfying the single congruence
$$
      M\sum_{i=0}^{T-1}p^{T-1-i}q^i b_i\equiv C_T\pmod{q^T}.      \tag{10}
$$
Indeed reducing modulo $q^j$ for $1\le j\le T$ and canceling
$p^{T-j}$ gives the corresponding congruence for each prefix.
Equivalently
$$
   y_j=q^{-j}\left(C_j-M\sum_{i<j}p^{j-1-i}q^i b_i\right)
                    \in\mathbb Z .
$$
These integers obey (8), and $0\le k_i<q$ forces the ceiling
and the exact remainder in (3).

Divide (10) by $D_T$ and invert $M/D_T$ modulo $R=q^T/D_T$.
This is legal by the gcd definition and (9), with a vacuous
condition if $R=1$. Write the result as
$\sum p^{T-1-i}q^i b_i\equiv z\bmod R$. Put $G_i=\gcd(R,q^i)$.
After choosing the first $i$ digits keep the partial sum equal
to $z$ modulo $G_i$. To reach the next modulus $G_{i+1}$ we
need just one residue for $b_i$ modulo
$$
               G_{i+1}/G_i=q/d_{T-i}.                            \tag{11}
$$
For example $G_i=q^i D_{T-i}/D_T$ follows prime by prime.
The coefficient $p^{T-1-i}q^i/G_i$ is a unit modulo the ratio
in (11), since $q^i/G_i$ is coprime to $R/G_i$.

For the first choice the ratio in (11) is at most $q$.
For each later one it is at most $m$. At each stage first use
the **actual** inverse position obtained by applying (3) to
the digits already chosen. Among the consecutive digits in
(6) there is a representative of the required residue, since
the first position is in the stronger range of §3 and every
later one is in $I$. Choose it and calculate the next actual
inverse position. At completion $G_T=R$, so (10) holds and
the prefix argument shows that the actual inverse positions
used along the way have all the remainders (9). In particular
the last step strictly increases the length by (4). This
reasoning does not require $q$ to be prime or the factors
$d_i$ to be relatively prime to one another.

Starting with a missing state, repeat the construction until the
length is at least $q/\delta$. This needs at most
$\lceil q/\delta\rceil$ rounds, each using
$O((1+q/\delta)\ln(2Mp))$ steps, since $F\le Mp$.
Subsequent growth was bounded after (4). If the original level
exceeded $L_0$ by more than the sum of these upper bounds we
would have a missing interval longer than $V$ while still above
$L_0$. This proves (2) and Theorem 1. $\square$

## 5. State count for multiplication and division

In the convention $n=q^{-1}\sum_{i\ge0}b_i(p/q)^i$, read
digits from the least significant end with zero padding.
The multiplication transducer for $M$ starts at $x_0=0$ and uses
$$
            q x_i+M b_i=p x_{i+1}+a_i,\qquad 0\le a_i<p .        \tag{12}
$$
This follows by telescoping with weights $(p/q)^i$. The carry
recursion is (1). For $(M,p)=1$ interchanging input and output
also gives deterministic division for multiples of $M$, with
the same transition graph. For either operation the congruences
of successive truncations determine the output digits uniquely.
In particular when the output is an integer they give its ordinary
finite expansion followed by zeros.

All finite input strings from the least significant end are
legitimate prefixes of longer nonnegative integer inputs. Indeed
they specify one class of the integer modulo $p^j$ at length $j$
by successive digit removal $n\mapsto(qn-b_0)/p$. One can take an
arbitrarily large positive representative, divisible by $M$ in
the division case by the Chinese remainder theorem. This also
allows extending by arbitrarily many zero digits before completing
a legal input. If two states gave identical output through $j$
further zero input digits, subtraction in (12) would imply
$p^j\mid q^j(x-x')$, even for division. Thus states are pairwise
distinguishable, and Theorem 1 makes all of them accessible.
The minimal number of states for these letter-to-letter machines
is exactly $F+1$.

For base $3/2$ and $M=2$ this recovers the three-state halving
transducer in the cited post. That base already lies in the
previous reachability range. The second question of the post
concerns cycle rigidity. The author's [addendum on delayed
feedback](https://rstation.ai/r/collatz/posts/221#comment-k2W9thcgFCCW9bcc)
explains why a separate integrality test in that problem still
encodes the cycle divisibility condition.
