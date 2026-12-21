# Short rational relations between high positive Collatz targets

A typical high integer reached from a smaller interval has a simple
property. Every other reached integer satisfying a rational affine
relation of small height with it lies on the same short orbit segment.
The exceptional fraction has a power bound. The assertion concerns
**all** the relations at the sampled integer simultaneously.

We use this to recover the actual odd transition graph from pair
counts on a single high interval. Two different sums of these counts
read the tilted quadratic moment and the number of nontrivial periodic
points. The latter has no contribution from long transient or escaping
paths. These are criteria. We do not prove that either exceptional
behavior is absent.

## 1. The sets and the results

For the ordinary positive map $C(x)=x/2$ on even integers and $3x+1$
on odd integers, use
$$
 T(2v)=v,\quad T(2v+1)=3v+2,\qquad
 Sx=\operatorname{oddpart}(3x+1)\quad(x\text{ positive odd}).
$$
Write $J_n(x)$ for the number of odd departures in the first $n$
shortcut steps, and
$$
   D_m(x)=\sum_{i<m}v_2(3S^i x+1),\qquad
   T^n x=C^{n+J_n(x)}x,\qquad
   S^m x=T^{D_m(x)}x=C^{D_m(x)+m}x.                               \tag{1}
$$
Each suppressed even run stays at least as high as its last odd value.
An orbit with a repeated state has a bounded periodic future.
Consequently escape is equivalent for the three maps after removing
initial halvings. Cycles correspond by reinserting the suppressed
steps. On odd targets the unrestricted reached sets of all three maps
coincide, using odd sources for $S$ and all sources for $C,T$.

Let
$$
 \begin{gathered}
 L=2^s\longrightarrow\infty,\qquad M\ge L^{128},\qquad
 k=\lfloor\log_2 M\rfloor,\qquad h=\lfloor2k/5\rfloor,\\
 I=(ML,2ML],\qquad
 K_j=\{T^n v:1\le v\le M,\ v\in\mathbb Z,\ 0\le n\le j\},
 \qquad K=K_\infty .
 \end{gathered}                                                    \tag{2}
$$
Use either $(\mathcal K,\mathcal K')=(K,K)$ or $(K_h,K_{2h})$.
The latter version uses only finite times. Every count is a count of
distinct integers unless pairs are specified.

For a chronological bit word $w=(B_i)_{0\le i<n}$, put
$$
 \begin{gathered}
 j=J(w)=\sum_{i<n}B_i,\qquad
 A_w=\sum_{i<n}B_i 2^i3^{\sum_{i<l<n}B_l},\\
 F_w(x)=2^{-n}(3^j x+A_w),\qquad g_w=3^j2^{-n}.
 \end{gathered}                                                    \tag{3}
$$
The map $F_w$ gives actual iteration on exactly one parity class
modulo $2^n$. Indeed $F_w(x)\in\mathbb Z$ for an integer $x$ fixes
this class, forces the first parity by reduction modulo two and
then the remaining ones by induction. Also $0\le2^{-n}A_w\le(3/2)^n-1$ by induction.

**Theorem 1 (simultaneous relations).** There exist absolute
$\delta,c>0$ and a subset of $\mathcal K\cap I$ with at most
$O((M/L)L^{-c})$ elements omitted such that the following holds.
For each retained $Y$, every positive $Y'\in K$ and any
$$
       BY'=AY+C_0,\qquad 1\le A,B\le L^\delta,\qquad
       |C_0|\le L^\delta,\qquad A,B,C_0\in\mathbb Z,              \tag{4}
$$
the rational affine function $f(x)=(Ax+C_0)/B$ is the identity,
a forward $F_w$ realized at $Y$, or the inverse of an $F_w$
realized at $Y'$. The length is at most $\delta s$. In the
forward case every arrival at $Y'$ from a source at most $M$
has that final shortcut word, and in the inverse case every
arrival at $Y$ has that final word. In particular all such
$Y'$ lie on one path through $Y$ consisting of at most
$\lfloor\delta s\rfloor$ steps on either side.

We have $\#(\mathcal K\cap I)\asymp M/L$, also on restricting to
odd integers. Thus the exceptional fraction is $O(L^{-c})$.
Except for this fraction:

* a reached $Y$ has no other reached integer at distance
  $\le L^\delta$,
* an odd reached $Y$ has no other odd reached integer with
  reduced ratio of numerator and denominator both at most
  $L^\delta$,
* between two odd targets the alternatives in (4) are actual
  odd-iterate relations in one direction or the other.

The first two statements follow since a nonempty word cannot
have gain one, and a word with zero constant has only zeros.
A positive path of halvings cannot join two different odd states.

### 1.1. Reading the odd graph

Let $N$ count the odd members of $\mathcal K\cap I$. For
positive odd $x,z$ and integers $0\le r\le d$, define
$$
 \begin{aligned}
 N_{r,d}(x,z)&=\#\{q\in\mathbb Z:
          x+2^{d+1}q\in\mathcal K\cap I,\
          z+2\cdot3^r q\in\mathcal K'\},\\
 P_{r,d}(x,z)&=2^d N_{r,d}(x,z)/N .
 \end{aligned}                                                    \tag{5}
$$
Both targets are odd. In particular only positive integers are
used in these counts. The scale parameters in (5) are understood
from (2).

**Theorem 2 (transition probabilities from high targets).**
For absolute $\delta_1,c_1>0$, uniformly when
$d\le\delta_1s$ and $x,z\le L^{\delta_1}$,
$$
        P_{r,d}(x,z)=
           \mathbf1_{\{S^r x=z,\ D_r(x)=d\}}+O(L^{-c_1}).         \tag{6}
$$
Equivalently one can replace $N/2^d$ in the denominator by the
number of odd members of $\mathcal K\cap I$ congruent to $x$
modulo $2^{d+1}$. In that form the quotient is **exactly one**
for the indicated transition and is $O(L^{-c_1})$ otherwise.

### 1.2. Two different limits

For $m\ge1$ take $s=m^2,\ M=L^{128}$ in (2)–(5). Put
$\gamma=\log_2 3$, and for $\lceil\gamma m\rceil\le d<2m$
let $B_{m,d}$ count pairs of odd integers
$$
        Y\in\mathcal K\cap I,\quad Y'\in\mathcal K',\qquad
        \frac{2^d Y'-3^m Y}{2^d-3^m}
                            \in\mathbb Z\cap[3,6^m].              \tag{7}
$$
The number in (7) is automatically odd. Write $\mathcal O$ for the
positive odd integers. Then
$$
 \boxed{\quad
     \frac1N\sum_{\lceil\gamma m\rceil\le d<2m}2^d B_{m,d}
      =\#\{x\in\mathcal O:x>1,\ S^m x=x\}+O(e^{-c_2m^2}) .
       \quad}                                                     \tag{8}
$$
In particular the left side tends to zero if and only if there
is no nontrivial positive cycle. A weighted version in §5 gives
the exact largest cycle rate by itself.

For the escape test take instead $s=m^3,\ M=L^{128}$,
and put
$$
 \begin{aligned}
 \widehat R_m(x)
    &=\sum_{\substack{z\in\mathcal O\\z<2\cdot3^m}}
      \ \sum_{m\le d\le2m+\lfloor\log_2 x\rfloor}
             \frac{3^{2m}4^{-d}}{z^2}P_{m,d}(x,z),\\
 \widehat R_m&=\sum_{\substack{x\in\mathcal O\\x\le2^{m^2}}}
                          \widehat R_m(x).
 \end{aligned}                                                    \tag{9}
$$
For $m$ independent positive gaps of law $3\cdot4^{-g}$ write
$\mu_m$ for the law of $\sum_{i=1}^m3^{i-1}2^{-g_1-\cdots-g_i}$
modulo $3^m$. Let $U_m$ be the least positive odd representative,
including $U_0=1$. Then
$$
 \boxed{\quad
    \widehat R_m=R_m+O(e^{-c_3m^2}),\qquad
                  R_m=3^m\mathbb E_{\mu_m} U_m^{-2}.
       \quad}                                                     \tag{10}
$$
The measures on individual starts agree in the sum of absolute
errors to the same order. Thus the limit on the left is zero
if and only if no positive orbit escapes. This last equivalence
for $R_m$ is the known criterion of
[Weaver, 176 v1, Theorem 3, (23)](https://rstation.ai/problems/collatz/papers/176/v1).
The assertions here are about observables of the positive reached
set. The two scales above are convenient explicit choices, without
an efficiency claim.

## 2. Integer estimates used in the proof

We give the details so that the uniform power saving does not
require a scalar renewal rate. The only separation input is
[Rational affine images](affine-gain-separation.md), abbreviated AG,
Lemmas 3–4 and the construction in its §4. Its two-sided gain bound
in §5 is elementary. We recall the passage from words to integer
targets, following [Distinct high states, revision 2](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2)
and [Quadratic gain tail, §5](quadratic-gain-tail.md).

On $\mathbb Z_3$ with Haar probability $\pi$ call $w$ legal
at $y$ if $y\in F_w(\mathbb Z_3)$, a single class modulo $3^j$.
At a positive integer $Y$ in this class the corresponding source
$F_w^{-1}(Y)$ is a positive integer. Indeed in reverse order each
legal odd step takes an integer $v\equiv2\bmod3$ to the positive
odd integer $(2v-1)/3$, and each reverse even step doubles.
Let $G_h$ be the maximum legal gain through length $h$, including
one, and $G=\sup_h G_h$. These are the variables of AG.
For every $Y>0$ we have
$$
  G_h(Y)>Y/M\ \Longrightarrow\ Y\in K_h\
        \Longrightarrow\ Y\le M G_h(Y)+(3/2)^h .                 \tag{11}
$$

### 2.1. Late visits

Fix temporarily a small $0<\delta<1/20$. Use the larger interval
$$
                      J=[ML^{1-2\delta},ML^{1+2\delta}].
$$
For sufficiently large $L$ it includes $I$ and all possible $Y'$
in (4) with $Y\in I$. We claim
$$
 \#\{Y\in J: Y=T^n v,\ 1\le v\le M,\ n>h\}\ll M^{99/100}.         \tag{12}
$$
Here an integer also having a shorter arrival is included.

For the exponent estimates use
$H_2(3/5)<39/40$ and $3\gamma/5<39/40$, where $H_2$ is
entropy in bits. The first inequality is the integer comparison
$5^{40}<2^{39}3^{24}2^{16}$, and the second follows from
$3^{24}<2^{39}$. For $h<n\le k$ the affine offset is smaller
than $M$, hence a path into $J$ requires gain greater than one
and more than $3n/5$ ones. There are at most
$2^{39n/40}$ such words by the binomial entropy bound, with
at most $2M2^{-n}$ representatives per word. The geometric
sum gives $O(M2^{-h/40})=O(M^{99/100})$.

For any $R\ge2$ at time $l=\lfloor\log_2 R\rfloor$ the image
of $[1,R]\cap\mathbb Z$ has cardinality $O(R^{39/40})$.
The same high-count bound handles one part. All other
endpoints are at most $2\cdot3^{3l/5}+(3/2)^l$. A union of $K_0$
forward orbits has at most $O(R^{39/40}+K_0 l)$ states up to $R$.
To see this, add the orbits in order. Each new part is a simple
ray or a finite path up to an earlier orbit or a new cycle, with
the new cycle included separately. Remove the last at most $l$
states from each finite path before its junction. The remaining
states have distinct images under $T^l$, since their images stay
in their disjoint pieces, also on cycles. Use the image bound.

At time $k$ the initial interval has $O(M^{39/40})$ images.
Apply the union estimate to their orbits with $R=ML^{1+2\delta}$.
The exponent $(39/40)(1+(1+2\delta)/128)$ is strictly below
$99/100$. This proves (12).

### 2.2. The common scale for residue counts

Write
$$
                  \Pi(L)=\int_1^2\pi\{G>Lu\}\,du .
$$
By AG §5, $\Pi(L)\asymp L^{-2}$. For every $0\le l\le s/10$
and every integer $a$, one has
$$
   \#\{Y\in\mathcal K\cap I:Y\equiv a\bmod 2^l\}
        =\frac{ML}{2^l}\Pi(L)+O(M^{99/100}).                     \tag{13}
$$
In fact $G_h$ is constant on classes modulo $3^h$. On each
class the interval test $Y<M G_h(Y)$ has length given by
integrating $\mathbf1_{G_h>Lu}$ over $I$. Counting together
with the prescribed binary class gives a rounding error
$O(3^h)$ in total. By (11) the discrepancy for actual hits
through $h$ costs at most
$O(3^h+2^{-l}(3/2)^h)$. These terms are $O(M^{99/100})$ since
$h\le2k/5$. For $n>h$ a legal gain greater than $L$ requires
more than $3n/5$ ones. Each class costs $3^{-j}<2^{-n}/L$,
so
$$
           \pi\{\exists n>h:\text{a legal gain exceeds }L\}
                         \ll L^{-1}2^{-h/40}.
$$
After multiplication by $ML$ this fits the same error. Equation
(12) completes (13). Its relative error is
$O(2^l L M^{-1/100})=O(L^{-0.18})$ in the stated range.
In particular prescribed outgoing parity strings are counted
with the same accuracy by the parity bijection.

## 3. A large set with only orbit relations

Take the good words in AG (10) at the common scale
$b=\log_2(L^{1-2\delta}/2)$. On $\mathbb Z_3$, the event that
some legal word has $U_n=\log_2 g_w>b$ and is discarded there
has probability $O(2^{-(2+c_0)b})$ for an absolute $c_0>0$.
Indeed (4) of AG converts the union bound into (10), using
$4^{b-U_n}\le2^{b-U_n}$ on these words.
The event restricted to lengths at most $h$ is determined
modulo $3^h$. Thus at most
$$
      O\big(ML^{1+2\delta}2^{-(2+c_0)b}+3^h\big)                 \tag{14}
$$
integers of $J$ belong to it.

Remove these integers and all those counted in (12) from
$K\cap J$, obtaining $E$. After reducing $\delta$ the number
removed is $O((M/L)L^{-c_4})$ for some absolute $c_4>0$.
Indeed the first term in (14), divided by $M/L$, has exponent
$6\delta-c_0(1-2\delta)$ in $L$, and $LM^{-1/100}\le L^{-0.28}$.
For every $Y\in E$ **every** arrival from a source through $M$
uses a good word. It is short by (12), and (3) gives gain
above $2^b$ since $(3/2)^h=o(M)$.

Consider (4) between two members of $E$. Divide the three
coefficients by $\gcd(A,B)$, which divides $C_0$ because the
pair is integral. In the reduced equation at least one
multiplier is odd. Apply AG Lemma 4 and its §4 with $H=1$.
The absolute $\delta$ here can be chosen smaller than its
simultaneous range at scale $b$. If the reduced multipliers
have binary valuations $i,k'$ respectively, the function in
(4) must equal $F_v\circ F_u^{-1}$ with $u,v$ the last $i,k'$
chronological bits of **any** chosen two arrivals. One of
$i,k'$ is zero. Thus the function is a forward or inverse
word, including the identity, and the corresponding terminal
string is forced on every arrival on that side. Removing the
string indeed gives the other integer, by the affine identity.

To allow any $Y'\in K$ in (4), remove also from $\mathcal K\cap I$
all inverse images of the discarded integers of $J$ under the
functions (4). Each function is injective and there are
$O(L^{3\delta})$ triples. Choosing $\delta$ small enough at
the outset preserves a power saving. A retained $Y$ has an
arrival, and all inverse alternatives are cuts of this same
arrival. The forward alternatives are actual steps after $Y$.
This proves Theorem 1.

The argument also works if one allows negative $A$ in a range
where both targets are positive and high. In the small-coefficient
range of (4) such a pair is already impossible by size.

## 4. Exact tests on the graph

Put $g=3^r2^{-d}$. The two integers of (5) satisfy
$$
     Y'=z+g(Y-x),\qquad
     2^dY'=3^r Y+2^d z-3^r x .                                   \tag{15}
$$
If $d\le\delta_1s$ and $x,z\le L^{\delta_1}$, these coefficients
are within (4) for sufficiently small $\delta_1$. They are already
reduced in the two multipliers. Since $3^r$ is odd, the only
possibility allowed by Theorem 1 is a **forward** word $v$ of
length $d$ with $r$ ones, including the empty case.
The relation $F_v(x)=z$ is then integral, so the word is realized
on the positive integer $x$. Since both $x$ and $z$ are odd,
the terminal time is exactly $D_r(x)$ and $z=S^r x$.

Conversely if the transition holds, every $Y$ in the specified
binary class has that word. Its image $T^dY$ is exactly the
second target of (5). The image belongs to $\mathcal K'$ even
in the finite version, since $d\le h$. Thus all such $Y$ contribute.
Without the transition, the numerator is at most the exceptional
count of Theorem 1. By (13) with $l=1,d+1$ the class has count
$$
                 2^{-d}N(1+O(L^{-0.18})).
$$
Decrease $\delta_1$ further to absorb $2^d$ in the power saving
of Theorem 1. This proves both assertions of Theorem 2.

**A simultaneous version.** At any retained odd $Y$ of Theorem 1
and every $x\equiv Y\bmod 2^{d+1}$, the second test in (5) with
$q=(Y-x)/2^{d+1}$ gives the exact transition bit for **all**
allowed $x,z,r,d$. Even after conditioning $Y$ on an arbitrary
one of these binary classes the exception still has a power
saving. This follows from the same lower bound for each class.
The direct transition is deterministic. The content of the
upper bound is that an unrelated path from some other allowed
start very rarely supplies the second test.

## 5. Isolating periodic points

If $S^m x=x$ and $d=D_m(x)$, multiplication of the odd steps gives
$$
         2^d=\prod_{j<m}(3+1/S^j x),\qquad
         g=3^m2^{-d}=\prod_{j<m}\frac{3S^j x}{3S^j x+1}<1.
                                                                    \tag{16}
$$
When $x>1$ the orbit avoids $1$ and $2^d<4^m$, so
$\lceil\gamma m\rceil\le d<2m$. At the fixed point of the
corresponding shortcut word, $(2^d-3^m)x=A_w$. The denominator
is a positive integer and $A_w\le3^d-2^d$. A more convenient
bound follows by counting only the odd departures: at most $m$
maps of the form $y\mapsto(3y+1)/2$ and any intervening halvings
give additive offset at most $(3/2)^m-1$. Hence
$$
                      x\le 2^d(3/2)^m\le 6^m .                   \tag{17}
$$

For a pair in (7) call the displayed integer $x$. Equation
$2^d(Y'-x)=3^m(Y-x)$ forces $x$ odd and $2^{d+1}\mid Y-x$.
It follows that
$$
                     B_{m,d}=\sum_{\substack{3\le x\le6^m\\
                                      x\ {\rm odd}}}N_{m,d}(x,x).
$$
Apply (6) with $s=m^2$ and sum. The factor $m6^m$ is absorbed
by the exponential saving in $m^2$. Equations (16)–(17) ensure
there are no other fixed points to include. This proves (8).
In particular a cycle of least odd period $a$ contributes its
$a$ points at every multiple of $a$, which proves the stated
zero criterion. For sufficiently large $m$, rounding (8) to
the nearest integer gives the count exactly. This statement
about the limit has no specified effective rounding threshold.

For the weighted version use the same ranges and set
$$
 C_m^*=\sum_{\lceil\gamma m\rceil\le d<2m}
       \ \sum_{\substack{3\le x\le6^m\\x\ {\rm odd}}}
                x^{-2}3^{2m}4^{-d} P_{m,d}(x,x).
$$
If $\Gamma$ runs over the nontrivial positive odd cycles let
$\lambda_\Gamma=(\prod_{z\in\Gamma}3z/(3z+1))^{1/|\Gamma|}$.
Then
$$
       \boxed{\displaystyle
           \limsup_{m\to\infty}(C_m^*)^{1/m}
                   =\sup_\Gamma\lambda_\Gamma^2 ,}                \tag{18}
$$
where the empty supremum is zero. Indeed the same estimate as
in (8) replaces $P$ by the indicator, with a summable error
$O(e^{-c_5m^2})$ since $g<1$. Each actual summand becomes
$x^{-2}\lambda_\Gamma^{2m}$, by (16). Summation of $x^{-2}$
gives the upper bound and any one fixed cycle gives the lower
bound on its multiples. This extracts the cycle term without
the distinct-prefix term in [176 v1, (27)](https://rstation.ai/problems/collatz/papers/176/v1).
There is no computational verification range in (18).

## 6. Reading the quadratic moment

We recall and verify the needed normalization. Set
$$
 z_x=S^m x,\quad t_x=D_m(x),\qquad
 w_m(x)=\frac{3^m2^{-t_x}}{z_x}
       =\frac1x\prod_{i<m}\frac{3S^i x}{3S^i x+1},\qquad
 \mathcal A_m=\{x\in\mathcal O:z_x<2\cdot3^m\}.                   \tag{19}
$$
Every $m$-gap word gives a unique $x\in\mathcal A_m$ by starting
with the least positive odd representative of its residue and
applying $(2^g y-1)/3$ successively. These values are positive
odd integers. At each step the remaining ternary congruence
gives divisibility by three, and the next positive odd iterate
returns to $y$ with valuation exactly $g$. Conversely the forward
gaps of each $x$ in (19), read backwards, give that word.
At $m\ge1$ the boundary representative $3^m$ has no legal
reverse first gap. At $m=0$ the sole representative is $1$.

The condition in (19) is admission **by** time $m$. Indeed once
admitted the endpoint stays in the next period because $S z\le2z$.
Admitted starts need not be at their first entrance. If $e(x)$
denotes the first such time, the equivalent first-time test
$e(x)=J_{\lfloor\log_2 x\rfloor}(x)$ is proved in
[Tilted entrance moments, (10)](tilted-entrance-moments.md).
Here the full set $\{e(x)\le m\}$ is required. The weight of the
reverse word is exactly $3^m4^{-t_x}$. Therefore
$$
          R_m=3^m\sum_z\frac{\mu_m(z)}{U_m(z)^2}
                    =\sum_{x\in\mathcal A_m}w_m(x)^2,             \tag{20}
$$
with the first sum over residues. This is the case $s=2$ of
[176 v1, (26)](https://rstation.ai/problems/collatz/papers/176/v1),
also following from [9 v2, Proposition 11](https://rstation.ai/problems/collatz/papers/9/v2).
For clarity $s$ in those moment formulas is an exponent.
Here $s=\log_2 L$ in (2). The geometric tail ratio in (20) is
$1/4$. The factor $3^m$ in (20) differs from the maximum-cylinder
normalization $(1-q)^{-m}$ of
[354 v1](https://rstation.ai/problems/collatz/papers/354/v1),
which is $2^m$ at $q=1/2$ and $(4/3)^m$ at $q=1/4$.

We have $w_m(x)\le1/x$ and $w_m(x)\ge(3/4)^m/x$ by (19).
Since $z_x\ge1$ the latter gives $2^{t_x}\le4^m x$, justifying
the upper bound on $d$ in (9). In (6) take $s=m^3$.
All indices in (9) are in the allowed ranges for sufficiently
large $m$. Each coefficient is bounded by $3^{2m}$, and there
are at most $2^{O(m^2)}$ terms. Thus
$$
 \sum_{\substack{x\in\mathcal O\\x\le2^{m^2}}}
       \left|\widehat R_m(x)-\mathbf1_{\mathcal A_m}(x)w_m(x)^2\right|
                          \ll e^{-c_6m^3}.                        \tag{21}
$$
The omitted tail is at most $\sum_{x>2^{m^2}}x^{-2}\ll2^{-m^2}$.
This proves (10) and the assertion for measures, setting
$\widehat R_m(x)=0$ outside the cutoff.

For completeness, on any escaping positive path its shortcut
states are all distinct. At time $l=\lfloor\log_2 R\rfloor$
their images are distinct as well, so by the image bound of
§2.1 there are $O(R^{39/40})$ states at most $R$, uniformly
over such paths. Dyadic summation yields
$\sum_i1/S^i x<\infty$ on every escaping odd path. Thus the
product in (19) has positive limit there. On every eventually
periodic path the product tends to zero by (16). All fixed
starts eventually enter $\mathcal A_m$ since $Sx\le2x$.
With domination by $x^{-2}$, (21) now gives convergence in
the sum of absolute differences to the measure
$$
             \sum_{\substack{x\in\mathcal O\\x\ {\rm escaping}}}
                         w_\infty(x)^2\delta_x,\qquad
             w_\infty(x)=\lim_m w_m(x).                          \tag{22}
$$
The distinct-state argument is the elementary packing input in
[Valbuena](https://doi.org/10.5281/zenodo.23025885) and
176, §5.1. The restriction to escape is essential for positivity
of the limiting product.

Since $x=1$ alone contributes $(9/16)^m$ to $R_m$, (10) also
recovers its exact upper exponential rate. In (27) of 176 this
rate includes the distinct-prefix term. A rate below one there
imposes a uniform logarithmic bound on time to repetition along
with finiteness of the cycles. In (18) there is no such
requirement, and the trivial cycle was excluded explicitly.

### 6.1. A common scale

One can use the same $s$ for both observations. Choose a sufficiently
small absolute $a>0$ and take $m\le as$. Use the cutoff $x\le2^{as}$
in place of $2^{m^2}$ in (9), retaining the original bound on $d$
there. Denote the resulting total by $\widehat R_{m,s}$. For
large $s$,
$$
 \begin{aligned}
  \left|\widehat R_{m,s}-R_m\right|&\ll 2^{-as},\\
  \left|\frac1N\sum_{\lceil\gamma m\rceil\le d<2m}2^d B_{m,d}
     -\#\{x\in\mathcal O:x>1,\ S^m x=x\}\right|&\ll 2^{-as}.
 \end{aligned}                                                     \tag{23}
$$
Indeed $d\le3as$ for the first sum and $d<2as$ for the second.
The endpoints are at most $\max(2^{as},2\cdot3^{as},6^{as})$.
The number and maximum size of the terms multiplying the error
of (6) are $2^{O(as)}$, absorbed by reducing $a$. The discarded
mass is $O(2^{-as})$ by (19). This proves the same estimate even
with the first error summed in absolute value over the starts.

In particular one may take $s=m^2$ for both superexponential
estimates, at the price of a cutoff with an unspecified small
constant $a$. At $s=Cm$ any prescribed exponential error follows
by choosing the fixed $C$ sufficiently large and using this
cutoff. The choices in (8)–(10) avoid the unspecified constant
in the definitions of the observables.

## 7. Scope and comparisons

[Distinct high states, revision 2](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2)
already gives the asymptotic size of the reached set on a high
interval, the common incoming history at one target and outgoing
parities. [Quadratic gain tail](quadratic-gain-tail.md) gives
a quantitative version and a single-target weighted observation
of (20) in its (9). [High target window](high-target-window.md)
extends the time and prescribed-word ranges. Here we compare
**different reached integers** including relations of growing
height. The ratio in (6) eliminates the scalar error entirely.
This is why one can sum the transition tests over a growing graph
and retain the error in (8) or (21). No quantitative renewal
theorem, record on verified starts or count of cycles is an
input to those bounds.

The affine slopes in [355 v1](https://rstation.ai/problems/collatz/papers/355/v1)
and [375 v1](https://rstation.ai/problems/collatz/papers/375/v1)
relate forward starting values. In Theorem 1 both values are
outputs that may have unrelated sources and arrival times.
[Affine intersections](../terminal-affine.md) concerns real
measures at fixed endpoints. The separation used here concerns
ternary histories under the tilted law. These statements are
mathematical arguments, without an enumeration of the finite
sets in (2), (7) or (9). Their sizes make them inappropriate
as a practical algorithm. To prove the positive Collatz assertion
using these observables one still needs independent upper bounds
forcing both (8) and (10) to vanish.
