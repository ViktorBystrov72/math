# A finite square after a gain-dependent correction in capped Collatz trees

21 December 2026 · Research manuscript

In the capped inverse model the difference between the scaled
size and a constant times the exit mass has infinite second
moment at **every** position, even with the correct limiting
constant. The proof uses pairs of admissible tilted words whose
odd counts differ by a continued-fraction denominator. Replacing
the constant by the scalar mean at a position divided by the
maximum legal gain makes the second moment finite and gives a
power saving in the logarithm of the position.

## 1. Definitions and results

We use the model in
[Pointwise renewal and the exact tail of capped Collatz trees](capped-tree-renewal.md),
abbreviated CR. At position $0<y\le1$ take a ternary root
$z\in\mathbb Z_3$ with additive Haar law $\pi$. The inverse
children of $(u,x)$ are $(2u,2x)$ and, when $x\equiv2\bmod3$,
$(2u/3,(2x-1)/3)$. A word is legal if all ternary tests pass.
It is kept if in addition all positions stay at most one.
These are the multiplicative positions for the positive shortcut
map $T(2m)=m,\ T(2m+1)=3m+2$. The ordinary odd step is followed
by the halving inside its shortcut. The inverse model omits the
$-1/3$ in the real odd inverse position and retains it in the
ternary coordinate. Its results concern a distribution on roots.

Let $M(y,z)$ count kept vertices, including the root, and put
$\Phi_y=yM(y,z)$. A word with $j$ odd inverses and $l$ total
bits has gain $g=3^j2^{-l}$. Let $G$ be the supremum of legal
gains, including one, **without** the cap. Compress $r-1$ even
inverses followed by an odd inverse to a letter $r\ge1$.
For $i$ letters set $D_i=\sum_{j\le i} r_j$,
$W_i=3^i2^{-D_i}$ and $B_i=\sum_{j\le i}W_j/3$.
Start at $W_0=1$. Then $R_y$ is the sum of $W_i$ over all legal
compressed words with $W_j\ge3y/2$ for $1\le j<i$ and
$W_i<3y/2$. This is a first-exit condition.

Write
$$
 \gamma=\log_2 3,\quad \ell=\gamma-1,\quad
 d_0=2-\gamma,\quad d_*=\gamma-4/3,\quad t=\log_2(1/y).
$$
Define $h(v)=\int\Phi_{2^{-v}}\,d\pi$ for $v\ge0$ and
$c_*=\lim_{v\to\infty}h(v)>0$. In
[308 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/308/v1)
the constant is $\mathbb E[2^{-\max_{n\ge0}(\gamma J_n-n)}]/((1-\gamma/2)\ln2)$ for $J_n$ counting ones in $n$ fair bits.

**Theorem.** For every $0<y\le1$ we have
$$
       \int|\Phi_y-h(t+\log_2 G)R_y|^2\,d\pi
                       \ll (1+t)^{-1/20}.                         \tag{1}
$$
For $Z_y=\Phi_y+R_y$, every fixed $y$ and $T$ sufficiently large
in terms of $y$,
$$
    \ln\ln T\ \ll\!
       \int_{Z_y\le T}|\Phi_y-c_*R_y|^2\,d\pi
                     \ll (1+\ln T)^{15/16}.                      \tag{2}
$$
The lower bound holds for **any** fixed real constant in place
of $c_*$. In particular the ordinary square always diverges,
although the square divided by $R_y$ on the units tends to
zero as $y\downarrow0$ by CR (4). A related upper bound is
$$
             \pi\{|\Phi_y-c_*R_y|>s\}
                      \ll \frac{1}{s^2(1+t+\ln s)^{1/16}},
                            \qquad s\ge1 .                        \tag{3}
$$

The question and the discussion of a possible second-moment
argument are in
[post 156](https://rstation.ai/r/collatz/posts/156#comment-MDvZf22yj8hYnFOY),
[the variance comment](https://rstation.ai/r/collatz/posts/156#comment-LbaBTrJkInNQBerZ)
and [its correction](https://rstation.ai/r/collatz/posts/156#comment-hniJDMXBVsiza_0g).
The almost-every-position divergence in CR §8 uses variation
as the position changes. For a single position the issue is
whether a renewal oscillation survives sampling at the legal
gains. The upper proof below also identifies the oscillation
to within a square-integrable error.

## 2. Uniform estimates and an alignment lemma

We list the precise inputs from CR. For $s\ge1$,
$$
                   \pi\{Z_y>s\}\ll s^{-2}                        \tag{4}
$$
uniformly in $y$, by CR (11), (14), (21) and the weak square
bound of [146 v1, (1)](https://rstation.ai/problems/collatz/papers/146/v1).
If we retain only the terms in $\Phi_y,R_y$ whose proper
compressed prefixes have gain at most $B\ge1$, their sum
$Z_{y,\le B}$ satisfies
$$
                  \pi\{Z_{y,\le B}>s\}\ll B s^{-3}.              \tag{5}
$$
This follows from CR (22) and 146, (3). In particular this
applies to the sum outside all subtrees rooted at kept first
crossings of $B$. Throughout, these tests of gain use strict
crossing and weak survival. At a unit, for all large $t$,
$R_y$ is bounded below by a positive absolute constant by
the empty record prefix in CR (21).

For $\tau=1/32$, CR (16) gives $h(v)=c_*+O((1+v)^{-\tau})$
and for every fixed $C$, large $v$, and arbitrary integers
$|j|+|l|\le C\ln v$,
$$
     |h(v+\gamma j-l)-h(v)|
                   \ll_C (1+\ln v)^2 v^{-1/2-\tau}.               \tag{6}
$$
For signed shifts write $(j,l)$ as
$(j+K,l+3K)-(K,3K)$ where $K=\lceil C\ln v\rceil+1$,
and apply CR (16) twice from the common base
$v-\gamma K+3K$. Both shifts then satisfy the stated ordering
in that result.

For each prescribed $A>0$ and large $v$, $\widetilde y=2^{-v}$,
we have a pointwise bound with a nonnegative remainder:
$$
 \begin{aligned}
 |\Phi_{\widetilde y}-h(v)R_{\widetilde y}|
   &\le C_A v^{-1/2-1/40} R_{\widetilde y} +D_{A,v},\\
                    \int D_{A,v}\,d\pi&\ll_A v^{-A}.             \tag{7}
 \end{aligned}
$$
Indeed cut the record sum CR (21) at $d\le H_A\ln v$.
The integral of the remaining weight is $O_A(v^{-A})$ by the
exponential bound in the proof of CR (24). The root reward
$2^{-v}(1+\lfloor v\rfloor)$ is also absorbed. For each retained
term CR §5.2 bounds the difference of its two coefficients, with
the second multiplied by $h(v)$, by $C(1+d)^2v^{-1/2-\tau}$.
The exit coefficient is bounded below there, so we can sum using
the actual exit mass. The two logarithms are absorbed since
$1/40<\tau$.

We will use that words of gain above the same high threshold
have a small spread in length at most roots which admit them.
Specifically for $B\ge1$,
$$
 \pi\{\operatorname{diam}\{l:\text{some legal word of length }l
                          \text{ has gain }>B\}\ge r\}
                   \ll B^{-2}e^{-c r}\qquad(r\ge1).              \tag{8}
$$
The diameter of an empty set is zero. This is
[post 94, attachment revision 2, §8 (20)](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2)
with infinite deadline. Here and below the first-crossing
probability under the independent law $\Pr_*$ giving a one
probability $3/4$ and a zero probability $1/4$ is denoted by
$p_w$ for the particular word $w$. Its gain $g_w$ lies in
$(B,3B/2]$. Its legal cylinder has Haar mass $p_w/g_w^2$ and
its endpoint is conditionally Haar. In particular
$\pi(G>B)\le B^{-2}$. Almost surely $G$ is attained: the Haar
probability of any word of length $l$ with gain at least one
is bounded by the fair probability of at least $l/\gamma$
ones, since $3^{-j}\le2^{-l}$ on such words. These probabilities
are exponentially small.

For reference, an alternative derivation of (8) uses 146, §5.
Summing that paper's (12) over the earlier first-crossing
depth $n$ with fixed delay $k$, then using (8) there at cutoff
$K=k+1$, gives
$$
 \sum_n\Pr_*\{\tau_B=n+k,\ B_{\tau_B}\in S_n^B\}
                                  \ll e^{-c k},
$$
where $\tau_B$ is the crossing depth in letters and $S_n^B$
is the union of depth-$n$ first-crossing cylinders. Weighting
each later word by $g_w^{-2}$ and summing $k$ bounds the spread
of first-crossing depths. Total bit lengths differ by $\gamma$
times the depth difference up to an additive constant, because
the gains lie in $(B,3B/2]$. A continuation from any first
crossing still ending above $B$ needs relative gain $>2/3$.
The same fair binomial bound on the Haar endpoint costs
$O(e^{-c r})$ for any such continuation of length at least $r$.
Sum over the first-crossing cylinders. This proves (8).

**Alignment lemma.** Let $s=2^k$, $k\ge0$, $v=2+t+k$.
For each $A>0$, outside a set of Haar measure
$O_A(s^{-2}v^{-A})$ one has
$$
 \begin{aligned}
 |\Phi_y-h(t+\log_2 G)R_y|
                      &\ll_A v^{-1/2-1/40}(s+R_y),\\
 |\Phi_y-c_* R_y|     &\ll_A v^{-\tau}(s+R_y).                   \tag{9}
 \end{aligned}
$$
The constants apply uniformly in $t\ge0$.

**Proof.** We may take $v$ large. Write $a_0=1/2+1/40$,
choose $D>A+3a_0+2$, and put $B=s v^{-D}$.
First suppose $B\ge1$. In (5) cut the outside sum at
$s v^{-a_0}$, losing $O(s^{-2}v^{3a_0-D})$. If there is no
kept crossing the stated bounds follow by boundedness of $h$.
Every kept first crossing has shifted height
$v_w=t+\log_2 g_w=v+O_D(\ln v)$, comparable to $v$.
Apply (7) in its subtree, multiplying by $g_w$.
The sum of the resulting remainders has integral at most
$$
          \sum_w (p_w/g_w^2)g_w\,O_{A'}(v^{-A'})
                          \ll_{A'} B^{-1}v^{-A'}
$$
for any fixed $A'$, by the conditional Haar property and
$\sum_w p_w=1$. Thus we can bound it by $s v^{-a_0}$ off
an exceptional set of the required measure, taking
$A'>A+D+a_0+2$.

We can further impose $G\le Bv^J$ with $J$ sufficiently large,
by the bound $\pi(G>x)\le x^{-2}$, and diameter at most
$J'\ln v$ in (8) by taking $J'$ large. Thus the total lengths
of a maximizer and any first crossing differ by $O_A(\ln v)$.
Their log gains also differ by $O_A(\ln v)$, hence so do their
odd counts. Apply (6) to replace $h(v_w)$ by $h(t+\log_2 G)$
with cost $O_A(v^{-a_0})$ times the subtree exit mass.
The full sum of these scaled exit masses is bounded by $R_y$.
This proves the first line of (9). The second follows since
$t+\log_2 G\gg v$ when a crossing exists.

If $B<1$, then $s<v^D$, $k=O_A(\ln v)$ and $t\asymp v$.
Apply (7) directly, discarding $D_{A',t}>s v^{-a_0}$ as before.
Outside another set of probability $O_A(s^{-2}v^{-A})$ every
word with gain at least one has length $O_A(\ln v)$ by the
fair binomial bound. The empty word covers $G=1$.
Use (6) and boundedness of the scalar error at $t$. This proves
(9). $\square$

## 3. The upper estimates

Apply (9) with $A=4$ on each band $2^k<Z_y\le2^{k+1}$
and with $k=0$ also below one. There the exceptional contribution
to the first square in (9) is $O(v^{-4})$, by boundedness of
$h$. Otherwise (4) bounds the integral on the band by
$O(v^{-1-1/20})$. Summing proves (1).
The second line gives the upper bound of (2) by summing
$O(v^{-2\tau})$ through $k\le\log_2 T$.
For (3), apply (9) at the requested $s$, without restricting
$Z_y$. For large $v$, exceeding $s$ off the exceptional set
requires $R_y\gg sv^\tau$, so (4) applies. Bounded $v$ is
absorbed by the constant.

## 4. Two nearby positions in the scalar mean

The lower bound uses genuine jumps of the averaged tree size.
Let $u_-<u_+$ be positive with $d=u_+-u_-\le1$. Then
$$
 0\le h(u_+)-2^{-d}h(u_-)
  \le C\sum_{\substack{n\ge i\ge0\\u_-<n-\gamma i\le u_+}}
                              2^{-n}\binom ni .                 \tag{10}
$$
For the lower bound shrink the root, keeping the old tree.
Every newly kept vertex descends from some prefix whose gain
has passed the admission threshold, including that prefix
itself. At $2^{-u_+}$ the position of such a prefix is between
$1/2$ and one, hence its expected descendant size conditional
only on legality is $O(1)$ by boundedness of $h$. A word of $n$
bits with $i$ ones costs $3^{-i}$ on Haar roots and
$2^{-u_+}3^{-i}\le2^{-n}$ on the indicated window. Counting
even nonminimal crossing prefixes can only raise the bound.
This proves (10), with the lower endpoint excluded for the
inclusive cap.

Fix $t\ge0$. We will sample $h$ at $t+k+\theta_j$, where
$k$ is a positive integer and $\theta_j=\{\gamma j\}$.
Fix a small absolute constant $\epsilon>0$, to be chosen.
Let $q<Q$ be consecutive continued-fraction denominators
of $\gamma$, with numerator $p$ at $q$. Use integers $N$
in the range
$$
          (\epsilon/2)qQ\ \le N\le\epsilon Q^2.                  \tag{11}
$$
Write $m=\lceil Q\sqrt{\epsilon/N}\rceil$, $r=mq$,
$\delta=m(q\gamma-p)$. The elementary continued-fraction bounds
$1/(2Q)<|q\gamma-p|<1/Q$ and best approximation give
$$
 \frac{\sqrt\epsilon}{2\sqrt N}<|\delta|
              \le\frac{2\sqrt\epsilon}{\sqrt N},\qquad
       r\le 4\sqrt{N/\epsilon},\qquad
 \|j\gamma\|_{\mathbb R/\mathbb Z}\ge |q\gamma-p|
                                     \quad(1\le j<Q).            \tag{12}
$$
The first two assertions use $Q\sqrt{\epsilon/N}\ge1$.
Consequently in any block of $O(N)$ integers $b$ the number with
$\|t+\gamma b\|_{\mathbb R/\mathbb Z}\le|\delta|$ is
$O(N|\delta|)$, with absolute constants for a fixed length
factor, once $q$ is large in terms of $\epsilon$. Indeed each
block of $Q$ contributes $O(1+Q|\delta|)$ by separation,
$Q|\delta|\ge1/2$ and $N\ge Q$ eventually.

**Sampling lemma.** There are absolute constants $c,C>0$ and
a fixed $\epsilon>0$ such that for all large $q$ in terms of
$t$, and every $N$ in (11), at least $c N$ integers
$N\le k<2N$ have at least $c\sqrt N$ indices $j$ satisfying
$$
 \begin{gathered}
 |d_*j-k|\le C\sqrt k,\qquad
       \ell/8\le\theta_j\le 3\ell/4,\\
        |h(t+k+\theta_j)-c'|\ge c/\sqrt N                         \tag{13}
 \end{gathered}
$$
for any specified constant $c'$. The selected indices may
depend on $c'$.

**Proof.** Start with all pairs in the indicated range of $k$
and $|d_*j-k|\le\sqrt N$, with
$\ell/4\le\theta_j\le\ell/2$. There are $\gg N^{3/2}$
such pairs by uniform equidistribution of the irrational
rotation on growing consecutive blocks. Their number per $k$
is $O(\sqrt N)$. Pair the two positions at $j,j+r$.
By (12), $\theta_{j+r}=\theta_j+\delta$ for large $N$.
Let $u_-,u_+$ be the ordered heights $t+k+\theta_j$ and
$t+k+\theta_{j+r}$.

A term in (10) requires
$$
     \|t+\gamma(j+i)\|_{\mathbb R/\mathbb Z}\le|\delta|,
              \qquad n=\gamma i+k+t+O(1).                       \tag{14}
$$
First consider $|d_0i-k|\le H\sqrt N$ with $H$ a large constant.
Here $b=j+i$ lies within $C(1+H)\sqrt N$ of
$(d_*^{-1}+d_0^{-1})k$. By (12) there are $O(N|\delta|)$
candidate values of $b$ in the entire range. Each permits
$O((1+H)\sqrt N)$ choices of $k$. Discarding **all** the
corresponding pairs costs $O((1+H)\sqrt\epsilon\,N^{3/2})$.

For $|d_0 i-k|>H\sqrt N$ and $i\le C_0N$ with $C_0$ a large
absolute constant, split into strips
$$
                a\sqrt N\le |d_0 i-k|<(a+1)\sqrt N
$$
for integers $a\ge\lfloor H\rfloor$, taking the two signs
separately. For fixed $a$, $j+i$ lies in a range of length
$O(N)$, and each possible $b=j+i$ now permits $O(\sqrt N)$
choices of $k$ since the strip has **width** $\sqrt N$.
There are $O(\sqrt N)$ choices of $j$ for such $b,k$, with
$i$ then fixed and at most one $n$. The binomial mass in (10)
is $O(N^{-1/2}e^{-c_0a^2})$ by (14) and Stirling's bound
when $N$ is sufficiently large in terms of $t$.
For $i>C_0N$ the sum at each pair is exponentially small in $N$.
Thus the total of the noncentral terms on the right of (10),
summed over pairs, is at most
$$
       C_1 N^{3/2}|\delta|\sum_{a\ge\lfloor H\rfloor} e^{-c_0 a^2}
                      +O(N^{3/2}e^{-c_1N}).                    \tag{15}
$$
All constants in the first term can be taken independent of
$\epsilon$.

For large $N$ we have $h(u_-)\ge c_*/2$. Choose $H$ so large
that (15) permits deletion of fewer than a quarter of the
initial pairs to make the right side of (10) from those strips
at most $c_*|\delta|/8$. Then choose $\epsilon$ small enough
that the central deletion also removes fewer than a quarter.
On each remaining pair
$$
      h(u_-)-h(u_+)\ge(1-2^{-|\delta|})h(u_-)-c_*|\delta|/8
                              \ge c_*|\delta|/8 .
$$
One of the two values thus differs from $c'$ by at least
$c_*|\delta|/16$. The selected $j$ or $j+r$ obeys the first
line of (13) by (12) with an absolute constant after fixing
$\epsilon$. Each is selected at most twice. The count of pairs
and the per-$k$ upper bound now give the lemma. $\square$

## 5. Realizing the sampled phases on large trees

Fix a good $k$ from (13) and set $s=2^k$. We show that the
set of roots admitting a **kept** first crossing of $s$ with
odd count in the selected list and terminal ternary state a
unit has Haar measure $\gg s^{-2}$. The constants can be
small, but do not depend on $k$, $y$ or $c'$.

### 5.1. The tilted walk

Under $\Pr_*$ the compressed letters are independent with law
$3\cdot4^{-r}$. Put $S_i^*=\gamma i-D_i$, with mean $d_* i$.
For the selected $j$ fix
$$
           l_j=\lfloor\gamma j\rfloor-k,\qquad
                 \gamma j-l_j=k+\theta_j .
$$
We claim
$$
 \Pr_*\{D_j=l_j,\ \ell\le S_i^*\le k\ (1\le i<j)\}
                                     \gg j^{-1/2}.               \tag{16}
$$
This event ensures passage of every real cap $y\le1$ up to
the crossing, since the gain immediately before an odd inverse
has log $S_i^*-\ell$. The gain after the last inverse exceeds
$s$, and no doubling creates an earlier crossing.

To prove (16), force the first and last $m_0$ letters to be
one, with $m_0$ a fixed large integer. For the middle
$j-2m_0$ letters prescribe total $l_j-2m_0$. The probability
of this total is at least $c_C/\sqrt j$ for all sufficiently
large $j$ in terms of $m_0,C$, by the negative binomial local
bound in $|l_j-4j/3|\le C'\sqrt j$. The constant $c_C$ may
be chosen independently of $m_0$ by enlarging that central
band by one standard scale. At any length $b$ the maximum
atom is $O((1+b)^{-1/2})$. Both statements follow from
$\Pr_*(D_b=l)=\binom{l-1}{b-1}3^b4^{-l}$ and Stirling's formula.

A lower-barrier failure in the first half of the middle block
requires a partial sum of the fresh walk below
$-(m_0-1)\ell$. Its probability with the total prescribed
is $O(e^{-c m_0}/\sqrt j)$, by the negative exponential moment
of the positive-drift increments and the free maximum atom
on the other half. A failure in the later half costs $O(e^{-c j})$
even without the total. For the upper barrier reverse the
last increments from $S_j^*=k+\theta_j$. The condition is that
every nonempty suffix up to length $j-1$ has sum at least
$\theta_j$. This is true on the forced end and has the same
failure bounds in the middle since $\theta_j<\ell$.
Near the opposite forced end the corresponding test is automatic
from the total and $k\gg m_0$. Choose $m_0$ large in terms of $C$
and pay the fixed cost $(3/4)^{2m_0}$. This proves (16).
Summing over the selected $j$ gives positive total probability
bounded away from zero, because first-crossing words at different
depths are disjoint in word space.

### 5.2. The legal cylinders

Retain from (16) those words with $B_j/W_j\le K$ for a large
constant $K$. The removed mass is $O(e^{-c K})$ uniformly in
$s$, by [146, (7)](https://rstation.ai/problems/collatz/papers/146/v1).
It suffices here even to use the bounded first moment: the
one-letter mean gain is $9/7$ under $\Pr_*$, so telescoping
the expected gain up to the bounded stopping time
$\tau_s\wedge n$ and using its upper bound $3s/2$ gives
$\mathbb E_*\sum_{i<\tau_s}W_i\le21s/4$ on taking limits.
Consequently the retained mass is bounded below for $K$ large.

Let $X$ count retained words legal at $z$ with terminal state
a unit. Then $\int X\,d\pi\gg s^{-2}$ by the conditional
unit probability $2/3$. We include the second-moment argument
from post 94, §2 to justify the same order for their union.
Order pairs of intersecting cylinders by depths $j\le j'$.
The second word through its $j$th letter has bit length
$l_j+e$ for some $e\ge0$. At equal depths $e=0$ because
the overshoot ratio is below two, and at larger depth $e>0$
since this prefix has not crossed. For the prefix $v$,
$$
                  B_v/W_v\le(3/2)2^e K .
$$
For fixed first word and $e$ the possible $B_v/W_v$ lie in
one class modulo the ordinary integers by legality, and are
distinct by the fixed-total injection in CR §2. Thus there are
$O_K(2^e)$ choices. Each has tilted probability $4^{-e}$
times that of the first word. Its continuations to first
crossing have total probability no greater than this prefix
probability. Each intersection has Haar mass at most $s^{-2}$
times the tilted probability of the second word, by cylinder
nesting, even with the unit tests dropped. Summing $2^{-e}$
and the first words in both orders gives
$\int X^2\,d\pi\ll_K s^{-2}$. Cauchy–Schwarz proves the
desired union bound from below.

### 5.3. A whole block contributes to the square

On this union the kept crossing subtree has unit root, shifted
height $t+k+\theta_j$, and hence exit mass in the original
normalization at least $c_1 s$ by §2. By (4) we may also
require $Z_y\le C_1s$ for a fixed large $C_1$ while retaining
measure $\gg s^{-2}$. The maximizer can be required to satisfy
$G\le C_2 s$ by its upper tail. By (8) the two lengths, of the
selected crossing and of the maximizer, differ by $O(\ln k)$
outside $o(s^{-2})$ mass. Their odd counts therefore differ by
$O(\ln k)$. By (6) and (13), for all sufficiently large $k$,
$$
               |h(t+\log_2 G)-c'|\gg k^{-1/2}.                  \tag{17}
$$
All bounds allow the initially fixed $y$. It follows that
$$
 \int_{c_1 2^k\le Z_y\le C_1 2^k}
       |(h(t+\log_2 G)-c')R_y|^2\,d\pi\gg 1/k                   \tag{18}
$$
for every selected $k$. These bands have bounded overlap.
By (1) a divergent lower bound for the sum in (18) gives
the same order for the square with $\Phi_y$ in place of
$h(t+\log_2 G)R_y$, up to an additive constant, using
$|a+b|^2\ge |a|^2/2-|b|^2$.

## 6. Counting the scales

For each dyadic $N$ satisfying (11) with large enough $q$,
the distinct integer range $[N,2N)$ supplies a positive
constant to the sum by (13) and (18). Let $Q_*$ be the largest
continued-fraction denominator with
$2\epsilon Q_*^2\le\log_2(T/C_1)$. For each consecutive
pair $q<Q\le Q_*$ consider the interval
$$
        [\log_2(\epsilon qQ),\,\log_2(\epsilon Q^2)] .
$$
These intervals have disjoint interiors, total length
$\log_2 Q_*-O_y(1)$ after omitting finitely many pairs.
Taking integer parts of their members gives at least that
many distinct integers, each yielding $N$ by raising two
to that power. They satisfy (11), and all their selected
bands lie below $T$.

Finally $Q_{\rm next}\ll Q_*^{13.3}$ for the next denominator.
Indeed
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24)
gives $|1/\gamma-u/v|\gg v^{-14.3}$. Taking the reciprocal
of a convergent to $\gamma$ gives the same exponent there,
since its numerator and denominator are comparable. Apply the
continued-fraction upper bound $1/(Q_*Q_{\rm next})$.
By maximality of $Q_*$ this implies $\ln Q_*\gg\ln\ln T$.
This proves the lower bound of (2). In particular it uses
only a bounded number of overlaps at each size, without any
assumption of independence of the different branches.

The compensated second moment (1) concerns the full maximum
over legal words at a Haar root. It is distinct from the
positive-representative moment in
[176 v1, §5](https://rstation.ai/problems/collatz/papers/176/v1).
Neither its finiteness nor (2) decides the existence of an
escaping positive orbit or a nontrivial positive cycle.
