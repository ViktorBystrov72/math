# Phase visits before and after the first Syracuse repetition

21 December 2026 · Research manuscript

A fixed phase can be visited at most $O(\sqrt L)$ times in
$L$ consecutive distinct odd states, with an improvement at
scales set by rational approximations to $\log_2 3$ from below.
A visit here means that the small **additive correction** in an
odd step crosses that phase. This controls the largest mass of
a sharp stopping date up to the first repetition. Repeated
visits give a separate statistic whose scaled maximum tends
to infinity precisely for infinitely many positive cycles.
Unusually large peaks would require cycles with many phase
gaps sharing one rational slope. We do not exclude escape or
any additional cycle.

The starting point is the deterministic threshold in
[Sharp loss clocks](sharp-loss-clocks.md)
(SC). We use its inverse-word estimate and its local law at
one fixed target. The random stopping rule, the harmonic losses
and the positive-start trace are from
[Weaver, 176 v1](https://rstation.ai/problems/collatz/papers/176/v1),
[Everywhere trace](../ternary-envelope.md)
and [Rational traces](../ternary-rationals.md).
The lower floor on cycles is due to
[stgoa, Periodic sites](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/periodic-sites-have-a-uniform-normalized-trace-gap/README.md).
The close-slope argument in [192 v2](https://rstation.ai/problems/collatz/papers/192/v2)
concerns blocks from one valley to the next under a hypothesis
on total valley gain. Our gaps run between visits to the same
phase, with a positive correction at both ends of the comparison.

## 1. Two finite counts

Use binary logarithms denoted by $\log$. On the positive odds put
$$
 g(x)=v_2(3x+1),\qquad Sx=(3x+1)2^{-g(x)},\qquad
 T_j(x)=\sum_{i<j}g(S^i x),\qquad
 f_j(x)=\prod_{i<j}\frac{3S^i x}{3S^i x+1},\qquad
 \Phi_j(x)=\frac{x}{f_j(x)}=\frac{2^{T_j(x)}}{3^j}S^j x .
$$
Indices start at zero. Inserting the divisions by two gives
the usual positive Collatz problem, with the fixed point 1
of $S$ representing the cycle through 1. Set
$$
 \gamma=\log 3,\qquad d=2-\gamma,\qquad
 \alpha_z=\log(1+1/(3z)),\qquad
 J_z=[\log z,\log(z+1/3))\pmod 1,
$$
$$
 b_z(v)=2^{-\{v-\log z\}}{\bf1}_{J_z}(v).
$$
The fractional part lies in $[0,1)$. For $t\ge1$ use the counts
$$
 B_n(t,z)=2^{-t}\#\{x\text{ odd positive}: S^n x=z,\
                         \Phi_n(x)\le2^t<\Phi_{n+1}(x)\}.
                                                               \tag{1}
$$
Write $B_n^0(t,z)$ for the part with $x,Sx,\ldots,S^n x$
all different and $B_n^+(t,z)$ for the rest. Suppress $z$
to sum over targets, and put
$$
 P(t)=\sup_{n\ge0}B_n(t),\quad
 P_0(t)=\sup_{n\ge0}B_n^0(t),\quad P_+(t)=\sup_{n\ge0}B_n^+(t).
$$
Each fixed-date test is finite and uses only the given forward
segment and its last site. The probability for a uniform odd
start up to $2^t$ is the mass times $2+O(2^{-t})$. Statements
about all dates jointly need not give a finite stopping rule.

Our quantitative input on packing is the following inequality
for every finite segment of distinct odd states,
$$
 \#\{i:z_i\le Y\}\ll Y^a,\qquad Y\ge1,\quad a<1.                \tag{2}
$$
The same estimate holds over the entire union of cyclic sites.
One may take $a=0.937425$ by
[Asymmetric source moments, (3)](asymmetric-source-moments.md)
(ASM). Indeed, apply that estimate for $k=\max(1,\lceil\log Y\rceil)$
and $l=400000k$. Discard at most $l$ terminal positions. Equal labels
imply equality at the same odd depth after completing the last set
of divisions by two. Thus distinct positions give different labels.
On the union of cycles the odd step is injective so there are no
terminal positions to discard. The earlier
[Weighted minima, (8) and §5](weighted-floor-compression.md)
gives $a=0.9374496$ in the same way.
The elementary option is any $H_2(1/\gamma)<a<1$ by SC §5.1.
The quantitative part of that section and (2) do not assume
a termination conjecture.

**Theorem 1.** For every positive integer $q$ write
$\epsilon_q=q\gamma-\lfloor q\gamma\rfloor$.
Uniformly for $t\ge1$ one has
$$
 \begin{aligned}
 P_0(t)&\ll \min\left\{t^{-1/4},\
                      \inf_{q\ge1}\left(q^a t^{-1/2}+\epsilon_q\right)\right\},\\
 P(t)&\ll\inf_{q\ge1}\left(q t^{-1/2}+\epsilon_q\right),
       \qquad \liminf_{t\to\infty} t^{1/4}P(t)=0 .
 \end{aligned}                                                   \tag{3}
$$
The last liminf also holds through integer $t$. At the
denominators of convergents **below** $\gamma$, on the scale
$t=q^{2(1+a)}$ the first estimate gives
$$
 P_0(t)\ll t^{-1/(2+2a)} .
                                                               \tag{4}
$$
In particular the exponent here exceeds $0.258074$ with the
indicated packing input. Rounding $t$ to a nearest integer is
allowed. If there are only finitely many positive cycles, the
entire first estimate holds for $P(t)$ as well, even if there
are escapes. For comparison, SC (7)–(8) uses approximations
from above to bound $P(t)$ at all scales.

For a primitive positive cycle $C$ of $S$ put
$$
 r_C=|C|,\quad A_C=\sum_{z\in C}\alpha_z=T_{r_C}(z)-r_C\gamma,\quad
 \lambda_C=2^{-A_C},\quad
 m_C=\max_{v\in\mathbb R/\mathbb Z}\#\{z\in C:v\in J_z\}.
$$
Write $E(z)$ for the ordinary ternary trace in SC (3). Let
$$
 K_+(v)=\sum_C\lambda_C\sum_{z\in C}\frac{E(z)}{z}b_z(v).
$$

**Theorem 2.** For the repeated part there is an exact limit
$$
 \lim_{t\to\infty}\sqrt t\,P_+(t)
       =\sqrt{d/(4\pi)}\,\sup_v K_+(v).                          \tag{5}
$$
This limit is infinite if and only if there are infinitely many
positive cycles. The same limit holds for the maximum on
$|n-t/d|\le c\sqrt t$ at any fixed $c>0$. For the part before
repetition, one escape implies
$$
      \sqrt t\max_{|n-t/d|\le c\sqrt t} B_n^0(t)\gg\log^*t        \tag{6}
$$
for all sufficiently large $t$. Here $\log^*$ denotes the
number of binary logs needed to reach at most one. In the other
direction, if all orbits eventually repeat and for some fixed
$\eta>0$ their first repetition dates satisfy
$$
       J_{\rm rep}(x)\ll x^{\,2(1-a)-\eta},                     \tag{7}
$$
then $P_0(t)\ll t^{-1/2}$ even if there are infinitely many cycles.
In (7) the first repetition is the least $j>0$ such that $S^j x$
has occurred earlier.

**Theorem 3.** Suppose along some sequence
$$
                      t^{1/4}P_+(t)\ge c>0.                    \tag{8}
$$
There are then distinct positive cycles for which
$$
                      \frac{m_C^2}{r_C A_C}\longrightarrow\infty .
                                                                    \tag{9}
$$
The same conclusion follows if $t^{1/4}P(t)$ is unbounded.
At a phase realizing $m_C$ let $\ell_i$ be the $m_C$ successive
time gaps around the cycle, including the return. On the cycles
in (9) all but $o(m_C)$ of the ratios
$\lceil\ell_i\gamma\rceil/\ell_i$ equal a single rational
$p/q>\gamma$ in lowest terms, with $q\to\infty$ and
$q^2(p/q-\gamma)\to0$. In particular it is an upper convergent.
When $m_C$ stays bounded this applies to every gap eventually
and to the total slope of the cycle.

## 2. A phase can only be revisited after a rise

Let $z_j=S^j u$. Write $\Delta_l=\lceil l\gamma\rceil-l\gamma>0$.
For $i<j$ with $v\in J_{z_i}\cap J_{z_j}$ put
$\delta_k=\{v-\log z_k\}$ at the two endpoints. Then
$$
 (j-i)\gamma+\sum_{h=i}^{j-1}\alpha_{z_h}+\delta_j-\delta_i
                    \in\mathbb Z .
$$
As in SC (19), the correction is strictly positive since
$\delta_i<\alpha_{z_i}$. Thus
$$
             \Delta_{j-i}\le\sum_{h=i}^{j}\alpha_{z_h}.           \tag{10}
$$
There is also an upper bound on the terminal value in terms of
the gap $l=j-i$. Since $Sy+1\le(3/2)(y+1)$,
$$
 \Delta_l\le \frac1{3\ln2}\sum_{h=i}^j\frac1{z_h}
     \le\frac{2(3/2)^l}{(z_j+1)\ln2},\qquad
 \log(z_j+1)\le(\gamma-1)l+\log(1/\Delta_l)+O(1).                \tag{11}
$$
The elementary integer inequality $2^{\lceil l\gamma\rceil}-3^l\ge1$
already gives $\log(1/\Delta_l)\le\gamma l+O(1)$. With any
finite irrationality bound, for instance
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24)
applied to the reciprocal, it is $O(\log(l+1))$.

Take an interval of length $L\ge1$ of consecutive odd dates
on which the states are distinct. Write $N$ for its number of
visits to $v$. In a given octave $[2^h,2^{h+1})$ at most one
odd $z$ can have $v\in J_z$, since the intervals
$[z,z+1/3)$ are disjoint and do not straddle octave boundaries.
In fact, omit the last state of the segment. Two remaining visits
$z<z'$ in octaves differing by $h$ obey
$$
                   0\le z'-2^h z<2^h/3.
$$
Indeed, both intervals contain the same normalized mantissa. The
lower bound follows by integrality, since the difference exceeds
$-1/3$. It is odd, so $h=1$ is impossible. For $h=2$ we would have
$z'=4z+1$ and $3z'+1=4(3z+1)$, hence $Sz'=Sz$. This is impossible
as both successors belong to the simple segment. On a cycle one
may retain the last state by injectivity. This three-octave spacing
was pointed out during review by the author of [SC](sharp-loss-clocks.md).
Thus the sum of the log heights after the first visit is at least
$3(N-2)(N-3)/2$ for $N\ge3$. Summing (11) gives
$$
 N\ll\sqrt L,\qquad
 N\le\sqrt{2(\gamma-1)L/3}+O(\log(L+2)) .                        \tag{12}
$$
Only the second assertion uses the finite irrationality bound.
It follows by bounding the log error by $O(N\log(L+2))$.

For any $q$ as in Theorem 1, a gap $l\le1/(2\epsilon_q)$
has $\Delta_l\ge1/(2q)$. Indeed $l\gamma$ is at most $1/(2q)$
above a rational with denominator dividing $q$, including
the case of a starting integer. There are at most $2L\epsilon_q$
longer gaps. Among the short gaps at most $O(q^a)$ meet a site
of height at most $q$, by (2) and overlap at most two.
On the remaining gaps (2) summed by octaves gives a combined
right side in (10) of order at most $q^{a-1}$. This proves
$$
       N\ll q^a+L\epsilon_q.                                    \tag{13}
$$

For an arbitrary orbit, allowing repetitions, the weighted version
for each fixed $\nu>0$ is
$$
 \sum_{\substack{j\in I\\ v\in J_{z_j}}} f_j(u)^\nu
                   \ll_\nu q+L\epsilon_q .                      \tag{14}
$$
Indeed for each short gap charge its later index by (10), as
$f_h$ decreases and $\sum_h f_h^\nu\alpha_{z_h}\ll_\nu1$ by
telescoping. The first visit and the long gaps need no weight
saving. In (12)–(14) any interval of length $L$ is allowed,
with any endpoint conventions.

## 3. From one segment to the sharp count

We spell out the use of SC to specify how the simplicity
restriction enters. Fix $\beta=\gamma/(1-\sigma)<2$ with
$\sigma>0$ rational sufficiently small. For $n\ge1$ choose
the unique maximizer $k$ of $T_i(x)-\beta i$ over $1\le i\le n$
and put $u=S^k x$, $j=n-k$, $v=t+n\gamma$. Then
$$
 3\nmid u,\quad T_i(u)<\beta i\quad(1\le i\le j),\qquad
                        v\in J_{S^ju}.                           \tag{15}
$$
At a fixed $v$ let $\mathcal U_v$ be the union over $j\ge0$
of the eligible $u$ in (15). For any fixed $0<\delta<1-a$
we may take $\sigma$ sufficiently small that
$$
          \sup_v\sum_{u\in\mathcal U_v}u^{-1+\delta}<\infty        \tag{16}
$$
by SC (14). For the improved exponent use ASM (2) at $b=0$
in place of Weighted minima (4) in the proof of SC (14).
The horizon and the prefix tolerance there are unchanged. This input
restricts the initial site at the cut, without summing over all
its possible later dates.

Put $X=\sqrt t$ and $W(u)=(1+\log u)^8/u$. The contribution for
given $(n,k,u)$ to $B_n(t)$ is at most
$$
    \frac{C}{X}\left(1+\frac{|k-t/d|}{X}\right)^{-4}
                         W(u) f_j(u)^{1/2}.                      \tag{17}
$$
Indeed SC (12) gives $b_{S^ju}(v)f_j(u)/u$ times the
record-restricted inverse count
$F_{k,\lfloor t+k\gamma-\log\Phi_j(u)\rfloor}(u)$, whose last
gap is free. Apply SC (16) with exponent four. The Gaussian
is bounded by a constant times the decaying factor divided by
$X$, and the error has an extra $1/X$. Use
$f_j(1+\log\Phi_j)^8\ll f_j^{1/2}(1+\log u)^8$.
The majorant applies to every restriction of these starts.

Partition $k$ into intervals of length $X$ relative to $t/d$.
The intervals at distance $b X$ cost $O((1+b)^{-4})$, summable
over integer $b\ge0$. On each block $j=n-k$ is in an interval
of length $X$. For the simple count we may restrict to $j$
before the first repetition starting at $u$, then drop every
restriction other than the phase. Thus (12)–(13) bound the
sum over $j$ on a block by $O(\min(\sqrt X,q^a+X\epsilon_q))$.
For the full count use (14) with $\nu=1/2$. Finally sum $W$
on $\mathcal U_v$ by (16). The case $n=0$ costs at most
$2^{-t}$ since the threshold must lie in $[x,x+1/3)$.
This proves both big-oh bounds of (3). Substitution of
$\epsilon_q<1/q$ gives (4).

To prove the liminf assertion choose lower convergents $p/q$
and take $X=\varepsilon q^2$ for any fixed $0<\varepsilon<1$.
The part before repetition is, after multiplication by $\sqrt X$,
at most $O_\varepsilon(q^{a-1})+O(\sqrt\varepsilon)$.
For the repeated part a contributing $u$ is necessarily
eventually periodic. For each fixed such $u$,
$\sum_{j\ge0} f_j(u)^{1/2}<\infty$ by geometric loss per lap.
Thus the contribution from $u\le Y$ to $\sqrt X P_+(t)$ tends
to zero for every fixed $Y$. Above $Y$, (14), (16) and (17)
give a bound
$$
   O\left(\varepsilon^{-1/2}
                 \sup_v\sum_{\substack{u\in\mathcal U_v\\u>Y}}W(u)\right)
                         =O(\varepsilon^{-1/2}Y^{-\delta/2}).
$$
First take $q\to\infty$, then $Y\to\infty$, and finally let
$\varepsilon$ decrease. Rounding $t=X^2$ changes none of these
estimates. This proves (3).

The same proof gives a further bound under (7). Use (12) on
the entire simple prefix from $u$, at cost
$O(1+\sqrt{J_{\rm rep}(u)})$ in (17). In (16) choose $\delta$
strictly between $\max(0,1-a-\eta/2)$ and $1-a$. The weights,
including the logarithm, are summable uniformly in the phase.
This proves the assertion after (7).

## 4. The repeated part alone

A repeated state before or at date $n$ is equivalent to a
previous visit to $z=S^n x$. Such a $z$ lies on a cycle $C$.
If $n\ge r_C$, a previous visit is equivalent to
$S^{n-r_C}x=z$. On that event the last lap multiplies $\Phi$
by $2^{A_C}$. With (1) extended by zero at negative $t$ or
negative date, and by its counting formula at $0\le t<1$,
we have the exact identity
$$
                B_n^+(t,z)=\lambda_C B_{n-r_C}(t-A_C,z).
                                                                    \tag{18}
$$
There is no change of phase, since $A_C+r_C\gamma$ is an integer.

For a fixed target $z$ the following estimate is uniform over
$n\ge0$,
$$
 B_n(t,z)=G_t(n)\frac{E(z)}z b_z(t+n\gamma)+o_z(t^{-1/2}),
 \qquad G_t(n)=\sqrt{\frac d{4\pi t}}
             \exp\left(-\frac{d^3(n-t/d)^2}{4t}\right).            \tag{19}
$$
For clarity, SC (21) states the estimate in a central window.
For uniformity use SC (15) on the same sum over delays
$0\le j<n$. For fixed $z$ the nonnegative coefficients of
$G_t(n-j)b_z(t+n\gamma)$ have sum $E(z)/z$ over all $j$
by SC (11)–(12). Truncate at a fixed $J$, paying the tail
times $O(1/\sqrt t)$. For $n>J$ shift by each $j\le J$ using
$\sup_x|G_t'(x)|=O(t^{-1})$, and for $n\le J$ the Gaussian
terms are exponentially small. Use SC (15) with any finite
admissible Diophantine exponent, then let $J\to\infty$.
The initial date was bounded in §3.

If there are finitely many cycles, (18) and (19) give
$$
              B_n^+(t)=G_t(n)K_+(t+n\gamma)+o(t^{-1/2})
$$
uniformly, since each fixed shift of $n,t$ in the Gaussian
costs $O(t^{-1})$. This gives the upper bound of (5) and
the finite-cycle assertion of Theorem 1. For the lower bound
retain any finite set of cyclic sites. Its phase sum is
right continuous, hence arbitrarily close to its supremum
on some interval of positive length. In every central window
of width $\varepsilon\sqrt t$, the phases meet that interval
for all large $t$ by irrational rotation, uniformly in the
initial phase. Let $\varepsilon\downarrow0$ and then exhaust
the cyclic sites.

In case of infinitely many cycles, (2) summed by octaves over
the full periodic set gives $\inf_C\lambda_C>0$. Every cyclic
site has $E(z)/z\gg1$ by the cycle floor cited above or the
argument at SC (27). The phases of the cyclic sites are dense
even after dropping any finite set. Indeed cycle lengths must
be unbounded as each fixed length gives $A_C\ge\Delta_{r_C}>0$
and the sum of all $A_C$ is finite. Along new cycles the
correction to a rotation through one lap is at most $A_C\to0$.
Consecutive long blocks of a fixed irrational rotation hit
every fixed open interval. Thus the interiors of the arcs
cover a dense open set after any finite deletion. One can
nest arbitrarily many such arcs, giving $\sup K_+=\infty$.
This proves (5). In the escape argument SC (29)–(30) all the
chosen terminal sites are nonperiodic. Every contributing path
to one of them is simple through that date. This proves (6).

## 5. Cycles accounting for a large peak

For $X\ge1$ put
$$
 \mathcal M(X)=\sup_C m_C\min\{X/r_C,1/A_C\}.
$$
This is finite since $m_C\le r_C$. With $J$ any interval of
length $X$, one has for every $u,v$
$$
 \sum_{\substack{j\in J,\ j\ge0\\v\in J_{S^j u}}}f_j(u)^{1/2}
                                  \ll\sqrt X+\mathcal M(X).       \tag{20}
$$
Use (12) before the first cyclic site. In the periodic part,
a segment shorter than one lap also uses (12). If $X\ge r_C$,
each complete lap has at most $m_C$ visits, and summing the
geometric loss costs $O(\min(X/r_C,1/A_C))$ including any
partial laps. Here $A_C$ is bounded by (2). This proves (20).

Only eventually periodic $u$ are needed for $B_n^+$. The
finitely many $u\le Y$ cost $O_Y(X^{-1})$ by (17), while
(20), (16) and (17) on $u>Y$ give
$$
          X P_+(t)\le C_Y+C'Y^{-\delta/2}(\sqrt X+\mathcal M(X)).
$$
The constant $C'$ is independent of $Y$ for fixed tilt.
Consequently
$$
          X P_+(t)=o(\sqrt X+\mathcal M(X)).                     \tag{21}
$$
Under (8) we must have $\mathcal M(X)/\sqrt X\to\infty$ on that
sequence. This proves (9) since
$\min(X/r,1/A)/\sqrt X\le1/\sqrt{rA}$ and any fixed cycle
has finite parameters. If $t^{1/4}P(t)$ is unbounded use
Theorem 1 to obtain (8) on a subsequence.

Fix a cycle realizing this large ratio and use a maximizing
phase for its $m=m_C$ visits. Count the successive gaps
cyclically starting at any one visit. Their lengths satisfy
$\sum_i\ell_i=r_C$. The corrections
$$
  e_i=\sum_{j\ \text{in gap }i}\alpha_{z_j}
                       +\delta_{\rm next}-\delta_{\rm current}
$$
are positive as in (10), with half-open gaps, and sum to
$A_C$. Thus $p_i=\ell_i\gamma+e_i$ is an integer, and on all
sufficiently late cycles in (9) we have $A_C<1$, so
$p_i=\lceil\ell_i\gamma\rceil$. Now
$$
 \#\{i<j:p_i/\ell_i\ne p_j/\ell_j\}
   \le\sum_{i<j}|p_i\ell_j-p_j\ell_i|
   \le\sum_{i<j}(e_i\ell_j+e_j\ell_i)\le r_C A_C.                \tag{22}
$$
If the largest multiplicity is $m_*$, the first count is at
least $m(m-m_*)/2$. It follows that $m_*=m-o(m)$, including
the assertion for bounded $m$. For the common slope $p/q$,
the terms with this slope give $m_*q\le r_C$ and
$m_*(p-q\gamma)\le A_C$. Hence $0<q(p-q\gamma)\le r_CA_C/m_*^2\to0$.
Irrationality forces $q\to\infty$, and the standard continued
fraction criterion $|p/q-\gamma|<1/(2q^2)$ gives the claim.
If all gaps share that slope, it equals $(r_C\gamma+A_C)/r_C$.

These are necessary conditions. In particular the small
subsequence in (3) is compatible with (6) and with infinitely
many cycles. No bounded subsequence on the stronger $\sqrt t$
scale in (5) has been established.
