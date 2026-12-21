# Concentration of a sharp Syracuse clock and a consequence of escape

21 December 2026 · Research manuscript

For each odd positive integer $x$ define the increasing heights
$$
            \Phi_j(x)=2^{t_j(x)}3^{-j}S^j x,\qquad \Phi_0(x)=x ,
$$
where $S$ goes from odd to odd and $t_j$ counts the divisions by
two. Sample $x$ uniformly among the odd integers up to $2^t$.
We count the first crossing $\Phi_n(x)\le2^t<\Phi_{n+1}(x)$,
allowing no crossing. This is the sharp threshold version of
the loss in the reciprocal moments of
[Weaver, 176 v1](https://rstation.ai/problems/collatz/papers/176/v1).

One escaping positive trajectory would force the following at
**every** sufficiently large $t$. In any fixed central window of
width proportional to $\sqrt t$, the probability of one date
is at least a constant times
$$
                            \frac{\log^* t}{\sqrt t},
$$
where $\log^*$ counts iterated binary logarithms. Infinitely many
positive cycles would also force the maximum on this scale to
exceed every constant times $1/\sqrt t$. We give an exact formula
for the limit of the scaled maximum, finite or infinite. There
is nevertheless an unconditional power upper bound, uniform
in the date. A second observation, using one third of each
record interval on the reciprocal scale, separates escape from
extra cycles by the arithmetic of the jumps of a bounded
function. We do not prove a bounded scaled maximum or exclude
a single additional cycle.

## 1. Statements

Write $\mathcal O$ for the positive odd integers. Use
$$
 \begin{gathered}
 g(x)=v_2(3x+1),\qquad Sx=(3x+1)/2^{g(x)},\qquad
 t_j(x)=\sum_{i=0}^{j-1}g(S^i x),\\
 f_j(x)=\prod_{i=0}^{j-1}\frac{3S^ix}{3S^ix+1},\qquad
 \Phi_j(x)=x/f_j(x),\qquad f_\infty(x)=\lim_j f_j(x),\\
 \gamma=\log_2 3,\qquad d=2-\gamma,\qquad D=d\ln2.
 \end{gathered}                                                     \tag{1}
$$
The equality of the two formulas for $\Phi_j$ follows by
telescoping. Let $T$ be the shortcut map sending an odd number
to $(3x+1)/2$ and halving even numbers. The ordinary map $C$
sends an odd number to $3x+1$ and halves even numbers. Then
$S^j x=T^{t_j(x)}x=C^{j+t_j(x)}x$. The intervening states
are at least the next odd point, and every even initial run
is finite. Repetition forces eventual periodicity. Thus a
positive orbit is unbounded exactly when it escapes to infinity,
on any of the three maps. Cycles correspond by inserting the
skipped steps. The fixed point 1 of $S$ gives the ordinary
cycle through $1,4,2$.

Use the following masses for $t\ge1$ and integers $n\ge0$,
$$
 \begin{aligned}
 B_n(t,z)&=2^{-t}\#\{x\in\mathcal O:S^n x=z,\
                           \Phi_n(x)\le 2^t<\Phi_{n+1}(x)\},\\
 B_n(t)&=\sum_{z\in\mathcal O}B_n(t,z).
 \end{aligned}                                                     \tag{2}
$$
The probability of date $n$ is $(2+O(2^{-t}))B_n(t)$.
The masses sum to at most $1/2+O(2^{-t})$ by strict increase.
In particular a threshold equal to a finite limiting height
is never crossed.

Let $E(z)$ be the ordinary ternary trace
$$
 E(z)=\lim_{m\to\infty} 3^m\Pr\left\{
    \sum_{j=1}^m 3^{j-1}2^{-(G_1+\cdots+G_j)}
                                  \equiv z\bmod 3^m\right\},       \tag{3}
$$
where the gaps are independent with $\Pr(G_i=l)=2^{-l}$
for $l\ge1$. This is finite at all positive odd integers,
positive on units and zero at multiples of three.
For a circle variable $v\in\mathbb R/\mathbb Z$ put
$$
 \begin{gathered}
 \alpha_z=\log_2(1+1/(3z)),\qquad
 b_z(v)=2^{-\{v-\log_2 z\}}\,
                   {\bf1}_{\{v-\log_2 z\}<\alpha_z},\\
 K(v)=\sum_{z\in\mathcal O}\frac{E(z)}{z}b_z(v),\qquad
 G_t(k)=\sqrt{\frac{d}{4\pi t}}\,
                  \exp\left(-\frac{d^3(k-t/d)^2}{4t}\right).
 \end{gathered}                                                     \tag{4}
$$
Fractional parts are in $[0,1)$. In particular the arc $J_z$
of positivity of $b_z$ is the projection of
$[\log_2 z,\log_2(z+1/3))$. Write $\|K\|_\infty$ for the
essential supremum. It equals the pointwise supremum, possibly
infinite, by positivity and right continuity of the finite sums.
By 176 (4) and integration of (4) here,
$$
 \int_0^1 K(v)\,dv=\frac1{\ln2}\sum_z\frac{E(z)}{z(3z+1)}
                         =\frac d2(1-b),\qquad
 b=\lim_{X\to\infty}\frac2{\ln X}
                          \sum_{\substack{x\le X\\x\in\mathcal O}}
                                      \frac{f_\infty(x)}x .        \tag{5}
$$
Section 4 gives another proof of the mass identity using a
height count. The ordinary mean is positive since $E(1)>0$.

**Theorem 1.** For fixed real $a<b'$ with $a\le0$,
$$
 \begin{aligned}
 \lim_{t\to\infty}\sqrt t\,
   \max_{a\le(n-t/d)/\sqrt t\le b'} B_n(t)
     &=\sqrt{\frac d{4\pi}}
          \max_{a\le v\le b'} e^{-d^3v^2/4}\ \|K\|_\infty,\\
 \lim_{t\to\infty}\sqrt t\,\sup_{n\ge0}B_n(t)
     &=\sqrt{\frac d{4\pi}}\ \|K\|_\infty .
 \end{aligned}                                                     \tag{6}
$$
When $a>0$ the first right side is a lower bound for the
liminf. Equality holds there too if $\|K\|_\infty=\infty$ or
if the series for the phase converges uniformly. A large delay
can move a central date into a window to its right.

Suppose $\rho\ge1$ and for some $c>0$,
$$
                 \lceil l\gamma\rceil-l\gamma\ge c l^{-\rho}
                                           \qquad(l\ge1).          \tag{7}
$$
Then in all cases
$$
              \sup_{n\ge0} B_n(t)=o(t^{-1/(2+2\rho)}).            \tag{8}
$$
It suffices to use any $\rho>\mu_+-1$, where $\mu_+$ is the
supremum of $\nu$ for which $0<p/q-\gamma<q^{-\nu}$ infinitely
often. A finite bound follows for instance from
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24).
For nearest $p$ use $|q\gamma-p|=\gamma|p/\gamma-q|$ with
$p\asymp q$. No estimate for the opposite side of (7) is
needed in (8).

**Theorem 2.** If a positive trajectory escapes then for every
fixed $a<b'$ and all sufficiently large $t$,
$$
       \sqrt t\ \max_{a\le(n-t/d)/\sqrt t\le b'} B_n(t)
                                      \gg_{a,b',\,{\rm orbit}}\log^* t.
                                                                    \tag{9}
$$
In this case, or if there are infinitely many positive cycles,
$K=+\infty$ on a dense $G_\delta$ of measure zero. In particular
any bounded subsequence of the scaled global maximum forces
every positive trajectory into a cycle and only finitely many
cycles in total.

There is a partial converse. Suppose there are only finitely
many cycles, no escape and, for some $\epsilon>0$,
$$
    \log_2\sup_{j\ge0} S^j x
                       \ll x^{1-0.9374496-\epsilon}
                              \qquad(x\in\mathcal O).             \tag{10}
$$
Then $\|K\|_\infty<\infty$. One can replace $0.9374496$ by
the binary entropy of $1/\gamma$ in a version without a numerical
compression estimate. In particular any uniform polynomial bound
on the maximum height suffices under the finite-cycle hypothesis.

### 1.1. Comparison and inputs

The independent stopping rule of 176, Theorem 2, stops at $z$
with conditional probability $1/(3z+1)$ at each visit. For one
fixed start it is realized by a uniform random survival threshold,
as the chance of surviving the first $j$ tests is $f_j(x)$.
In (2) the threshold is $x/2^t$ and is determined by that start.
Both clocks use the same losses. The phase in (4) comes from
retaining the threshold before integration. The normalized
trace lower bound on cyclic sites has the prior proof
[Periodic sites, stgoa](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/periodic-sites-have-a-uniform-normalized-trace-gap/README.md).
We give the short deduction we need in §5.

Our inputs on inverse words are
[Everywhere trace, (4), (6)–(11), Theorem 2](../ternary-envelope.md)
(ET) and [Rational traces, Theorem 1](../ternary-rationals.md)
for finiteness in (3). The first uses
[Tao, Proposition 7.3](https://arxiv.org/abs/1909.03562v7).
See also [Integer clocks](../integer-clocks.md). We use the
division-count version of the record expansion. Its projection
onto delay and target after integration is the positive measure
in [The harmonic remainder, (9)–(12)](harmonic-delay.md).
The record restriction on escaping starts is related to
[The sparse carrier, §5](../tilted-carrier.md). The optional
exponent $0.9374496$ uses
[Weighted minima, (4)](weighted-floor-compression.md).
[All dates](../all-dates.md) concerns first visits to the
minimum, allowing subsequent clock shifts. Here the stop can
occur at any site and after arbitrarily many complete laps.
The corrected heights and their count on escape are treated
in [Corrected heights](corrected-height-resonances.md), CH.

## 2. Keeping both parts of the date

Take $\beta=\gamma/(1-\sigma)$ for rational
$0<\sigma<1-\gamma/2$. In particular $\gamma<\beta<2$ and
there are no ties. Set
$$
  \mathcal D_j=\{u\in\mathcal O:3\nmid u,\
                    t_i(u)<\beta i\ (1\le i\le j)\},\qquad j\ge0 .
$$
For a legal inverse word $g_1,\ldots,g_k$ read at $u$ the
predecessors are obtained by $u'\mapsto(2^{g_i}u'-1)/3$ at
each step. We require integrality, which is equivalent to the
congruence in (3) for this word. All predecessors stay positive
and odd. For $k\ge1$ write $F_{k,s}(u)$ for the sum of $3^k2^{-s}$
over the legal words of total $s$ with
$$
                  g_1+\cdots+g_i>\beta i\qquad(1\le i<k).
$$
The last letter is free. Take $F_{0,s}=0$. Put
$\pi_k(s)=\Pr(G_1+\cdots+G_k=s)$ with $\pi_0$ unit mass at zero.
The estimates from ET can be written as
$$
 \begin{aligned}
 a_{k,s}(u)&=F_{k,s}(u)-(\pi_1*F_{k-1,\cdot}(u))_s,\\
 \sum_{k\ge1,s\ge0}(1+k+s)^A\sup_u |a_{k,s}(u)|&<\infty\qquad(A>0),\\
 h(u)&=\sum_{k\ge1,s} a_{k,s}(u)\asymp1\qquad(3\nmid u),\\
 \frac{E(z)}z&=\sum_{j\ge0}
          \sum_{\substack{u\in\mathcal D_j\\ S^ju=z}}
                                    \frac{h(u) f_j(u)}u .
 \end{aligned}                                                     \tag{11}
$$
The convolution is in the division total. The second line is
also [Harmonic weights, (6)](harmonic-meeting-layers.md).
Freeing the last letter in ET (4) costs every inverse power
by ET (6), supported on $s\le\beta k$, so putting the supremum
inside the sum is allowed. The last line is the positive series
ET (11) in forward order, using (1).

For a contribution to (2) at $n\ge1$ let $k$ maximize
$t_i(x)-\beta i$ over $1\le i\le n$ and put
$j=n-k,\ u=S^k x$. Then $u\in\mathcal D_j$. Resolve (2) by
these indices, writing $B_{k,j,z}^{*}(t)$ for its mass.
Put $v=t+(k+j)\gamma$ and define
$$
 \begin{aligned}
 K_{j,z}(v)&=b_z(v)\sum_{\substack{u\in\mathcal D_j\\S^j u=z}}
                                      \frac{h(u)f_j(u)}u ,\\
 B^{*}_{k,j,z}(t)&=
 b_z(v)\sum_{\substack{u\in\mathcal D_j\\S^j u=z}}
           \frac{f_j(u)}u\,F_{k,\lfloor t+k\gamma-\log_2\Phi_j(u)\rfloor}(u).
 \end{aligned}                                                     \tag{12}
$$
In particular $\sum_{j,z}K_{j,z}(v)=K(v)$. To check the second
identity, the maximizing condition before $k$ is precisely the
restriction in $F$, read in reverse. The conditions after $k$
give $\mathcal D_j$, and $u$ is a unit since $k\ge1$. Conversely
these tests force that same maximum. For $s=t_k(x)$ the crossing
condition in (2) becomes
$$
         \log_2\Phi_j(u)\le t+k\gamma-s<\log_2\Phi_{j+1}(u).
                                                                    \tag{13}
$$
This interval has length $\alpha_z<1$ and
$\log_2\Phi_j(u)=\log_2 z+t_j(u)-j\gamma$. It therefore gives
the total in (12) and the arc condition of $b_z$. Where it holds,
$2^{-t}2^s3^{-k}=b_z(v) f_j(u)/u$. This proves (12), including
the endpoint choices.

### 2.1. Sparsity at a prescribed phase

**Lemma 3.** For arbitrary circle points $v_j$, one at each
$j\ge0$, let
$$
 \mathcal U=\{u:\exists j\ge0,\ u\in\mathcal D_j,\
                                       v_j\in J_{S^j u}\}.
$$
For some $\delta>0$ independent of the points,
$$
                   \sum_{u\in\mathcal U}u^{-1+\delta}\ll1 .        \tag{14}
$$
For $\sigma$ sufficiently small one may take any
$\delta<1-0.9374496$, with $\sigma$ chosen for this range.
An elementary variant allows any $\delta<1-H_2(1/\gamma)$,
where $H_2$ denotes binary entropy in bits.

**Proof.** In the octave $2^l\le u<2^{l+1}$ first consider
$t_j(u)<L$, with $L=O(l)$ to be chosen. Then $j<L$ and
$z=S^j u<2^{l+1+j}$ since $Sx\le2x$. In each octave at most
one odd $z$ qualifies for the given $v_j$, by the disjoint arcs
in (4) at that scale. For fixed $z,j,t_j$ use
$$
      u=2^{t_j}3^{-j}z-\tfrac13\sum_{i<j}2^{t_i}3^{-i}.
$$
The sum with its factor lies between zero and
$O((1+L)2^{(\beta-\gamma)L})$. This bounds the number of
integers $u$ with these data, up to adding one. All the
choices of $z,j,t_j$ together cost only a polynomial in $1+l$.

Otherwise for $i\le L$ shortcuts the odd count $J_i(u)$
satisfies $i-\gamma J_i(u)\le\sigma i$. Indeed when $J_i>0$
use $i\le t_{J_i}<\beta J_i$. With $L=l$ the number of such
starts is at most $2^{lH_2(1/\beta)}$ by the parity bijection.
For the bijection, adding $2^a$ preserves $a$ parities and
changes the new state by a power of three, toggling the
next bit. Thus both counts save a positive power, since
$\beta-\gamma<1$ and $1/\beta>1/2$. Choosing $\sigma$ small
gives the stated binary entropy variant by dyadic summation.

For the stronger assertion take $L=\lceil49l/32\rceil$ and
$\sigma$ small enough that $\sigma L\le10^{-5}l$ for large $l$
and $(\beta-\gamma)L<0.9l$. Then Weighted minima (4) gives
$O(2^{0.9374496 l})$ in the second case, as in
[Harmonic weights, (8)](harmonic-meeting-layers.md). This
proves (14). $\square$

## 3. A uniform estimate for the whole array

Write
$$
 \begin{aligned}
 e_{k,j,z}(t)&=B^*_{k,j,z}(t)
                  -G_t(k)K_{j,z}(t+(k+j)\gamma),\\
 P_n(t)&=\sum_{0\le j<n}G_t(n-j)K_j(t+n\gamma),\qquad
                        K_j(v)=\sum_z K_{j,z}(v).
 \end{aligned}
$$
Summing along a fixed initial clock and along a fixed date gives
$$
 \begin{aligned}
 \sum_{j,z}|e_{k,j,z}(t)|
   &\ll_A t^{-1}\left(1+\frac{|k-t/d|}{\sqrt t}\right)^{-A}
                                      &&(k\ge1,\ A>0),\\
 \sum_{k\ge1,j,z}|e_{k,j,z}(t)|&\ll t^{-1/2},\\
 \sup_{n\ge1}\sum_{j<n,z}|e_{n-j,j,z}(t)|
   &\ll_\rho t^{-1/2-1/(2+2\rho)}
                                     &&\text{under (7)}.
 \end{aligned}                                                     \tag{15}
$$
The last bound compares $B_n(t)$ to $P_n(t)$ to smaller order
than one central Gaussian mass. The first two estimates require
no Diophantine hypothesis. We prove them next.

### 3.1. A local approximation with a shift

Uniformly for $k\ge1$, $y\ge0$ and $t\ge1$,
$$
 \left|F_{k,\lfloor t+k\gamma-y\rfloor}(u)-G_t(k)h(u)\right|
     \ll_A t^{-1}(1+y)^{A+4}
              \left(1+\frac{|k-t/d|}{\sqrt t}\right)^{-A}.        \tag{16}
$$
Only units $u$ are needed. To see this let
$N_k(s)=(4\pi k)^{-1/2}\exp(-(s-2k)^2/(4k))$. First
$$
 |F_{k,s}(u)-h(u)N_k(s)|\ll_A
          k^{-1}(1+|s-2k|/\sqrt k)^{-A}.                         \tag{17}
$$
For $\pi_k(s)=2^{-s}\binom{s-1}{k-1}$ on $s\ge k$ and zero
otherwise the same estimate with $h=1$ follows by Stirling
and exponential tails, as in CH (17). More explicitly, at
$w=(s-2k)/\sqrt k$ with $|w|\le c\sqrt k$ the exponent is
$-w^2/4+O(|w|^3/\sqrt k)$ and the relative prefactor error is
$O((1+|w|)/\sqrt k)$. Use small $c$ and the mean value bound.
Off this range both terms are $O(e^{-c'(k+|s-2k|)})$ by the
geometric exponential moment.

Now convolve $a_{i,l}$ in (11) against $\pi_{k-i}(s-l)$ for
$i\le k$, and compare to $N_k(s)\sum_{i,l}a_{i,l}$. For $i<k/2$
the absolute error per coefficient is bounded by the right side
of (17) times $O_A((1+i+l)^{A+2})$. This uses the estimate for
$\pi$ just proved, then differentiation of the Gaussian in its
center and variance, with the shift in the center at most $2i+l$.
For $i\ge k/2$ one may pay $O_A((1+i+l)^{A+3})$ times the same
bound. Indeed $\pi_{k-i}(s-l)\le1$, and for
$|s-2k|>10(k+l+1)$ one can also use the exponential tail, or
zero when $i=k$ and $s\ne l$. This covers omitted indices $i>k$
in the Gaussian term as well. Summation gives (17).

For $t/(2d)\le k\le2t/d$ put $s=\lfloor t+k\gamma-y\rfloor$
in (17). Move the Gaussian argument to $t+k\gamma$, then
replace $k$ by $t/d$ in its prefactor and variance denominator,
leaving $t-dk$ unchanged. The changes cost at most the right side
of (16), since the argument shift is at most $1+y$ and the
relative variance change is $O(|k-t/d|/t)$. Outside this range
$|s-2k|\gg t+k$ for large $t+k$ unless $k<t/(2d)$ and $y>t/4$.
Use (17) with extra powers, or boundedness in this last case.
This proves (16).

For fixed $k$ the relevant phases in (12) have the form
$v_j=w+j\gamma$ with $w=t+k\gamma$. Each contributing $j$
at a given $u$ uses a point $w+l$ with integer $l$ in
$[\log_2\Phi_j(u),\log_2\Phi_{j+1}(u))$. The intervals are
disjoint, and then $f_j(u)b_{S^ju}(v_j)=u2^{-w-l}$. Thus
for every $A>0$,
$$
 \sum_j f_j(u)b_{S^ju}(v_j)(1+\log_2\Phi_j(u))^A
      \le\sum_{l:\,w+l\ge\log_2u}u2^{-w-l}(1+w+l)^A
      \ll_A(1+\log_2 u)^A.                                      \tag{18}
$$
Use (16) in (12), then (18) and (14). This gives the first
line of (15), and the second follows by summation.

### 3.2. When the phase is fixed

For a fixed date $n$, every delay $j$ has the same phase
$v=t+n\gamma$. The disjointness in (18) is no longer available.
Instead, for any interval $I$ of length $L\ge1$ of nonnegative
times, any $u$ and any $\eta>0$,
$$
 \sum_{\substack{j\in I\\v\in J_{S^j u}}} f_j(u)^\eta
                           \ll_{\eta,\rho} L^{\rho/(1+\rho)}     \tag{19}
$$
under (7). For fixed $u$ the bound is little-oh of this power
as $L\to\infty$, uniformly in $I,v$.

Indeed let $z_i=S^i u$. If $i<j$ are successive qualifying
indices, put $\delta_h=\{v-\log_2 z_h\}$ at $h=i,j$. Then
$$
       (j-i)\gamma+\sum_{h=i}^{j-1}\alpha_{z_h}
                             +\delta_j-\delta_i\in\mathbb Z .
$$
The correction is strictly positive since $\delta_i<\alpha_{z_i}$.
Consequently
$$
 \lceil(j-i)\gamma\rceil-(j-i)\gamma
                         \le\sum_{h=i}^j\alpha_{z_h}.
$$
Charge the later index $j$ with weight $f_j^\eta$.
For gaps at most $R\ge1$ this costs in total
$$
  \ll_{\rho} R^\rho\sum_{h\ge0} f_h^\eta\alpha_{z_h}
                              \ll_{\eta,\rho}R^\rho.              \tag{20}
$$
Here the intervals overlap at most twice, $f_h$ decreases and
$f_h^\eta(1-2^{-\eta\alpha_{z_h}})=f_h^\eta-f_{h+1}^\eta$
telescopes. The remaining cost is at most $1+L/R$. Choose
$R=L^{1/(1+\rho)}$. For the little-oh bound take
$R=M L^{1/(1+\rho)}$ with large fixed $M$, discard finitely
many initial indices and make the remaining sum in (20) as
small as desired for the fixed $u$. Then increase $M$.

To obtain the last line of (15), use
$$
 f_j(u)(1+\log_2\Phi_j(u))^A
            \ll_A f_j(u)^{1/2}(1+\log_2 u)^A .
$$
Group $k=n-j$ into consecutive blocks of length $\sqrt t$
relative to $t/d$. For a given $u$ the sum of $f_j^{1/2}$
on relevant indices of any block costs $O(t^{\rho/(2+2\rho)})$
by (19). Sum the decaying block factors in (16), and use
(14) with $v_j=v$ for the sum on $u$. This proves (15).

The same proof with $G_t(k)$ in place of the error gives
$P_n(t)\ll t^{-1/(2+2\rho)}$ uniformly. For $u$ above a fixed
bound the constant is arbitrarily small by (14), and for
finitely many remaining $u$ use the little-oh in (19).
Since $B_0(t)\le2^{-t}$, this proves (8).

## 4. Limit laws and the maximum

For each fixed $z$, uniformly for $|n-t/d|\le C\sqrt t$,
$$
      B_n(t,z)=G_t(n)\frac{E(z)}z b_z(t+n\gamma)
                                      +o_{C,z}(t^{-1/2}).         \tag{21}
$$
Indeed first restrict the sum for this $z$ in (12) to $j\le J$
and replace $G_t(n-j)$ by $G_t(n)$. The loss is $O_{z,J}(t^{-1})$
by differentiation. The remaining coefficients before $b_z$
have arbitrarily small sum as $J\to\infty$ by (11).
Use the last estimate of (15).

For fixed $a<b'$ and any fixed circle interval of positive
length, some $n$ in the indicated central window has $t+n\gamma$
in that interval for all large $t$. More generally consecutive
blocks of indices of length tending to infinity give uniform
distribution there, uniformly in the initial phase, by the
geometric sum for every fixed nonzero integer frequency.
For the lower bound in (6) take a finite set of targets with
phase sum arbitrarily close to the supremum, or exceeding
any given constant in the infinite case. One can use a whole
small interval by right continuity. In the scaled real window
use a subinterval where the Gaussian factor is as close as
desired to its maximum. Apply (21) on these two intervals.
For the upper bound use
$$
 B_n(t)\le\max_{0\le k\le n}G_t(k)\,\|K\|_\infty+o(t^{-1/2})
                                             \qquad(n\ge1).      \tag{22}
$$
This follows from (15) and positivity, and suffices for (6)
when $a\le0$, and for the global maximum. If the series over
$z$ in (4) converges uniformly, one may restrict to finitely
many $z$ at arbitrarily small scaled cost, so (21) proves the
remaining equality claimed for $a>0$.

For completeness the measures on scaled date, phase and target
satisfy
$$
 \sum_{n,z} B_n(t,z)
     \delta_{((n-t/d)/\sqrt t,\,\{t+n\gamma\},\,z)}
   \ \Longrightarrow\
 \sqrt{\frac{d}{4\pi}}e^{-d^3 y^2/4}\,dy\
       \sum_z\frac{E(z)}z b_z(v)\,dv\,\delta_z .                 \tag{23}
$$
We use the ordinary topology on the circle and the discrete
one on the targets. For a finite set of targets and bounded
real window this follows from (21) and uniform distribution,
using Riemann sums in the real variable. The total mass on the
left tends to $(1-b)/2$ by CH (5) and the counting identity
after (2). Indeed one subtracts the count of escaping starts
with limiting height at most $2^t$ from the count of positive
odds to that height. On eventually periodic orbits
$f_\infty=0$ from the repeated loss. On a simple path the
reciprocal sum is finite by the packing argument in CH §1.1,
so the limiting height is finite. The right side has the same
mass by (5), proving tightness. In particular the Gaussian
marginal after conditioning on a crossing coexists with
the possible unbounded local factor in (6).

Here is an alternative derivation of (5) and tightness,
using (15). Write
$$
                J(w)=\sum_{j,z} K_{j,z}(w+j\gamma).               \tag{24}
$$
This function is bounded by (14),(18). Contributions with
$u>Y$ are $O(Y^{-\delta})$ uniformly in $w$. For fixed $u$
let $r(u)$ be the first $i\ge1$ with $t_i(u)>\beta i$, taking
infinity if none exists. Use $\Phi_\infty(u)=+\infty$ if
$f_\infty(u)=0$. The exact formula from (18) is
$$
 J(w)=\sum_{\substack{u\in\mathcal O\\3\nmid u}}
       h(u)\sum_{\substack{l\in\mathbb Z\\
                 u\le2^{w+l}<\Phi_{r(u)}(u)}} 2^{-w-l}.           \tag{25}
$$
Each fixed $u$ gives a regulated function, meaning a uniform
limit of step functions. Hence so is $J$. The second estimate
of (15) shows that the total mass on the left of (23) is
$$
             \sum_{k\ge1}G_t(k)J(t+k\gamma)+O(t^{-1/2}).
$$
As before this tends to $d^{-1}\int_0^1 J$. By positivity
$\int J=\int K$ and by CH the mass tends to $(1-b)/2$.
This proves (5) without using 176 (4) and justifies (23)
by the same comparison. More precisely, retaining $k$ in
(2) and summing out the delay and target gives
$$
        \sum_{j,z}B^*_{k,j,z}(t)
                =G_t(k)J(t+k\gamma)+O(t^{-1})                    \tag{26}
$$
uniformly by (15). This clock has a bounded profile in all
cases.

## 5. Large values on small phase sets

### 5.1. Many large coefficients

We recall a uniform elementary packing fact. For $1/2<b_0<1/\gamma$
let $a_0=H_2(b_0)<1$. On any simple odd segment, or in the
entire set of cyclic odd sites, the number of states below $X$
is $O_{b_0}(X^{a_0})$. For a simple segment use the same
argument as in [Valbuena](https://doi.org/10.5281/zenodo.23025885)
and 176 §5.1. Insert the shortcut states, preserving simplicity
since a repeated even state gives a repeated next odd one. With
$l=\lfloor\log_2 X\rfloor$, at most $O(2^{a_0 l})$ starts up
to $X$ have $J_l>b_0l$. The other images under $T^l$ are at
most $3X^{\gamma b_0}$ by the affine formula, using the bound
$(3/2)^{J_l}-1$ on its additive term. Their occurrences are
distinct apart from at most $l$ terminal positions. Thus for
the count on the entire shortcut segment
$$
          N(X)\le N(3X^{\gamma b_0})+O(X^{a_0}+\log X).
$$
Induction proves the claim. On the union of cycles there are
no terminal positions and the shortcut map is injective.
In particular $\sum_i\alpha_{z_i}\ll1$ on any simple segment
$z_i$. We may replace $a_0$ in the counting assertion by
$0.9374496$ using Weighted minima (8) at $400000\lceil\log_2 X\rceil$
shortcuts, counting the terminal positions separately.

Write $a(z)=E(z)/z$. The ordinary density recurrence and
positivity give
$$
           a(z)\ \ge\ \sum_{Sy=z}a(y)\frac{3y}{3y+1}.             \tag{27}
$$
Indeed use the first inverse gap, take a finite subsum, and
then exhaust the gaps. Thus along the orbit $z_j=S^j z_0$
of any escaping unit $z_0$,
$$
                       a(z_j)\ge a(z_0)f_j(z_0)\gg_{z_0}1.
$$
An escaping nonunit leads to a unit after one step.

On cyclic sites $a(z)\gg1$ absolutely. To see this, among
$g=1,\ldots,6$ there are three legal gaps from a unit and two
with the predecessor a unit, by the powers of 2 modulo 9.
At most one of these is the cyclic predecessor. The other
gives $y\ll z$, with $E(y)\gg1$ by (11). This supplies an
extra $c/z$ on the right of (27) besides the cyclic term.
Over a lap of length $r$ with gain
$\lambda=\prod_{i<r}3z_i/(3z_i+1)$ we get
$$
        (1-\lambda)a(z_0)\gg\lambda\sum_{i<r}1/z_i .
$$
Now $\lambda\gg1$ by packing, and $1-\lambda\le\sum_{i<r}1/(3z_i)$.
This proves the assertion.

On any simple segment we have
$$
      \log_2 z_i\equiv\log_2 z_0+i\gamma+
                                 \sum_{h<i}\alpha_{z_h}\pmod1 .  \tag{28}
$$
On a ray the last term converges, so every tail of the phases
is dense. On arbitrarily long cycles there are arbitrarily long
consecutive parts on which the variation of that term is
arbitrarily small. More generally, among $M$ disjoint blocks
in a simple segment one has variation at most $C/M$. Long
blocks of the irrational rotation meet every fixed interval,
uniformly in the initial phase. Infinitely many cycles have
unbounded lengths, since $\lceil r\gamma\rceil-r\gamma>0$
for each fixed $r$ while $\sum_{i<r}\alpha_{z_i}$ tends to
zero at fixed $r$ if the minimum tends to infinity.
Different cycles are disjoint. Thus in either case there are
distinct targets with $a(z)\gg1$ whose phases remain dense
after removing any finite set. The limsup of the interiors of
their arcs is a dense $G_\delta$ by Baire. On it $K=+\infty$,
which by (5) is a null condition.

### 5.2. A quantitative nested family from one orbit

Fix an escaping unit $z_0$. We use an absolute $P>1$ such that
every block of $O(\epsilon^{-P})$ consecutive multiples of
$\gamma$ is an $\epsilon$-net on the circle, with a sufficiently
large implied constant. This follows directly from a finite
Diophantine bound $\|l\gamma\|\gg l^{-\rho_0}$. Dirichlet
approximation gives $1\le l\ll1/\epsilon$ with
$0<\|l\gamma\|\le\epsilon/2$ and then at most $O(\epsilon^{-\rho_0})$
successive steps of size $\|l\gamma\|$ suffice. We may take
$P=\rho_0+1$.

There are increasing indices $i_j$, $j\ge1$, with
$Z_j=z_{i_j}$, such that
$$
 \begin{gathered}
   Z_{j+1}\ge4 Z_j,\qquad
   J_{Z_{j+1}}\subset {\rm int}(J_{Z_j}),\\
   i_{j+1}-i_j\ll Z_j^{C},\qquad Z_{j+1}\le 2^{Z_j^{C'}}
 \end{gathered}                                                     \tag{29}
$$
for fixed constants and $Z_1$ sufficiently large. Indeed
$\alpha_Z\asymp1/Z$. Take a small fixed multiple of this
length for $\epsilon$ and use $O(Z)$ consecutive blocks
of length $O(\epsilon^{-P})$ after the current index, with
a sufficiently large constant in the number of blocks.
At most $4Z$ blocks contain any site smaller than $4Z$, by
simplicity, and at most $O(1/\epsilon)$ have variation in
(28) greater than $\epsilon$. In one remaining block put
the next left endpoint in the middle third of $J_Z$ using
the net. Its arc fits inside since
$\alpha_{4Z}/\alpha_Z<1/3$ for large $Z$. Use $z_{i+1}\le2z_i$
for the final bound.

Choose a small fixed $\xi>0$ with $\xi P<1/2$ and $\xi C<1/2$,
increasing $C$ if necessary. Retain all $Z_j\le t^\xi$.
There are $\gg\log^*t$ such indices for large $t$.
In fact (29) increases the iterated logarithm by at most
a bounded amount at a time, and the first omitted value
exceeds $t^\xi$. Here $\log^*x$ is the least number of binary
logarithms needed to reach at most one. The retained $i_j$
are $o(\sqrt t)$ by the gap bound and geometric growth.
The shortest retained arc has length $\gg t^{-\xi}$.
There is an integer $n$ in the window in (9) with
$t+n\gamma$ in this arc, and hence in all retained arcs,
by the net property.

The target in (21) would now be moving. Instead we use just
one fixed target. For each retained $i=i_j$ set
$$
       s_i=\lfloor t+n\gamma-\log_2 z_i\rfloor-t_i(z_0),
                       \qquad m_i=n-i .
$$
The identity $\log_2 z_i=\log_2\Phi_i(z_0)+i\gamma-t_i(z_0)$
gives $s_i=t+m_i\gamma+O_{z_0}(1)$ since
$\Phi_i(z_0)\asymp z_0$ by packing. Thus
$|s_i-2m_i|=O_{a,b',z_0}(\sqrt{m_i})$ uniformly. ET Theorem 2
at $z_0$ with no extra modulus gives
$$
 \#\{x\in\mathcal O:S^{m_i}x=z_0,\ t_{m_i}(x)=s_i\}
           \gg_{a,b',z_0} 2^{s_i}3^{-m_i}/\sqrt {m_i}
           \gg_{a,b',z_0} 2^t/\sqrt t .                         \tag{30}
$$
Append the $i$ actual steps to $z_i$. Each start in (30)
now has the required total for (2) at $z_i$, and qualifies
by the arc choice. Earlier crossing is impossible by strict
increase. Different $i$ give disjoint starts since the final
targets are distinct. This proves (9).

### 5.3. An upper bound on the exceptional phases

Let $K_{\rm tr}$ be the sum in (4) over nonperiodic targets.
For an absolute $c>0$,
$$
         \int_0^1 \exp(c K_{\rm tr}(v))\,dv<\infty,\qquad
      \dim_{\rm H}\{v:K(v)=\infty\}\le H_2(1/\gamma).             \tag{31}
$$
The dimension bound improves to $0.9374496$ with the counting
input in §5.1. If there are finitely many cycles, the exponential
integrability holds for all of $K$, with a constant multiplier
in the integral bound allowed to depend on those cycles.

Indeed for fixed $u$ count by $N_u(v)$ the indices $j$ with
$S^j u$ nonperiodic and $v\in J_{S^j u}$, without any record
condition. These sites form a simple segment, possibly infinite.
There is at most one such index per octave. If $N_u(v)>m$
one of the relevant sites must lie in an octave $l\ge\lfloor m\rfloor$.
The arcs in octave $l$ have lengths $O(2^{-l})$, and there are
$O(2^{a_0l})$ by packing. Thus
$\Pr_{\rm Haar}(N_u>m)\ll 2^{-(1-a_0)m}$.
By (11) and (14) at $v_j=v$,
$$
             K_{\rm tr}(v)\ll \sup_{u\in\mathcal O} u^{-\delta} N_u(v).
$$
Summing the exponential bounds at $m$ proportional to
$M u^\delta$ over all $u$ proves the first part of (31).
For the dimension assertion take $s>a_0$. Cover the phases
with some $N_u(v)>M u^\delta$ by the closed arcs at the
required octaves. The sum of their $s$-th length powers is
$$
                 \ll_s\sum_{u\ge1}2^{-(s-a_0)M u^\delta}
                                          \longrightarrow0 .
$$
For an infinite cyclic contribution infinitely many distinct
cyclic targets are required, as (3) is finite. The same octave
cover applies to their union by §5.1. This proves (31)
by letting $a_0$ approach its elementary endpoint, or using
the stronger bound there.

Finally assume (10), no escape and finitely many cycles.
Choose $\delta$ in (14) strictly larger than the exponent
in (10), and positive. In (12) a given $u$ has at most
$1+\log_2\sup_j S^ju$ contributing nonperiodic sites at
any fixed phase, and all the periodic targets together are
a fixed finite set. Thus the contribution to $K_{\rm tr}$
with $u>Y$ tends to zero uniformly by (14). The remaining
finitely many starts give only finitely many sites since
there is no escape. This proves uniform convergence of (4)
and the partial converse in Theorem 2. The elementary variant
uses the corresponding choice in (14).

## 6. A record statistic separating escape and extra cycles

The count in (26) sums over all possible delays. We now
keep just the first third of each record interval in the
**reciprocal** height coordinate. The resulting bounded profile
has a jump test for each obstruction. This section uses
$\beta=8\gamma/7$ throughout, so
$$
        \log_2(10/3)<\beta<2,\qquad 2^\beta>7/2 .                \tag{32}
$$
The last inequality follows by taking seventh powers, and
implies the first lower bound as well.

For a positive odd start $x$ use strict upper records $k\ge1$
of $t_i(x)-\beta i$ among $i\ge1$, including $k=1$. Let $k'$
be the next such record or infinity. For $m\ge1$ set
$l=\min(k',k+m)$ and count at record $k$ when
$$
  \Phi_k(x)\le2^t<
     \frac3{2/\Phi_k(x)+1/\Phi_l(x)} .                            \tag{33}
$$
Use $m=\infty$ for the full test, with $1/\infty=0$ for a
height equal to infinity. Each start qualifies at most once
since the upper threshold is at most $\Phi_{k'}(x)$.
Testing at finite $m,k$ takes only finitely many steps on
$x\le2^t$. Write $U_{k,m}(t)$ for $2^{-t}$ times the count.
The next record is determined by $r(u)$ in (25) at $u=S^k x$,
with $k'=k+r(u)$. Put
$$
 \begin{aligned}
 H_m(u)&=\frac{3u}{2+f_{\min(m,r(u))}(u)},\qquad H(u)=H_\infty(u),\\
 J_m^\dagger(w)&=\sum_{\substack{u\in\mathcal O\\3\nmid u}}
       h(u)\sum_{p\in\mathbb Z}
         2^{-w-p}{\bf1}_{u\le2^{w+p}<H_m(u)},\qquad
                         J^\dagger=J_\infty^\dagger .
 \end{aligned}                                                     \tag{34}
$$
The functions are right continuous and regulated. In fact for
every $A>0$, uniformly in $m$ including infinity,
$$
  U_{k,m}(t)=G_t(k)J_m^\dagger(t+k\gamma)
       +O_A\left(t^{-1}(1+|k-t/d|/\sqrt t)^{-A}\right).           \tag{35}
$$
Consequently the full profile can be read pointwise using
only finite tests, by letting $k\to\infty$ with
$t=dk+w$ for $0\le w<1$, then $m\to\infty$. The order of
limits or the type of convergence matters here.

To check these assertions, a path counted at $k$ and $u$
has a free last letter in the reverse restriction, as in (12).
For total $s$ its condition is
$u\le2^{t+k\gamma-s}<H_m(u)$. The mass is the sum of
$2^{-t-k\gamma+s}F_{k,s}(u)$ on this condition. To replace
$F_{k,s}$ by $G_t(k)h(u)$ use (16) with $y=t+k\gamma-s$.
The required uniform tail bound in $u$ follows already from
(14),(18), since
$$
                H_m(u)\le H(u)\le\Phi_{r(u)}(u).
$$
Thus (35) follows. The tail of (34) for $u>Y$ is
$O(Y^{-\delta})$ uniformly in $w,m$. Each fixed $u$ gives
piecewise smooth right-continuous functions with one-sided
limits. This proves the regularity statements. At fixed $w$,
$J_m^\dagger(w)\uparrow J^\dagger(w)$ by the strict upper
endpoint. The selected $t$ has $t+k\gamma=2k+w$ and
$G_t(k)\asymp t^{-1/2}$, proving the readout.

For a phase $w$ take $R(w)=(2/3)2^w$, considered up to
multiplication by an integral power of two. Rationality,
the valuation $v_3$ of a nonzero rational, and membership
in $\mathbb Z[1/2]$ are independent of this choice of lift.
A downward jump means $J^\dagger(w-) > J^\dagger(w)$.

**Theorem 4.** The following statements hold for the
single profile from (33)–(35).

1. A positive escape exists if and only if there is a downward
   jump with $R(w)$ irrational or with $R(w)$ rational and
   $v_3(R(w))>0$.
2. If there is no escape, for each positive odd unit $u$ the
   downward jump size at $w=\{\log_2(3u/2)\}$ is
   $2h(u)/(3u)$ if $r(u)=\infty$, and zero otherwise. Some
   such jump exists if and only if there is a positive cycle
   other than the one through 1.
3. Hence every positive start reaches 1 if and only if **every**
   downward jump has $R(w)$ rational of valuation zero at
   three and $R(w)\notin\mathbb Z[1/2]$. Equivalently
   $J_m^\dagger\to J^\dagger$ uniformly. In the absence of
   universal arrival even
   $\inf_{m\ge1}\|J_{m+1}^\dagger-J_m^\dagger\|_\infty>0$.

These are tests involving a limit. We do not know how to
restrict the jumps to the indicated arithmetic set or prove
uniform convergence.

**Proof.** The uniform tail bound in (34) permits passage to
the jumps. A left endpoint $u$ has $v_3(R(w))=-1$. A right
endpoint $H(u)$ has normalized representative
$$
                     \frac{2u}{2+f_{r(u)}(u)} .
$$
For $r=r(u)<\infty$ put $z=S^r u,\ e=t_r(u)$. The last
representative is
$$
                   \frac{2^{e+1}u z}{2^{e+1}z+3^r u}.            \tag{36}
$$
It has valuation zero at three because $u,z$ are units.
We claim that after reduction its denominator still has an
odd factor greater than one. In fact $g_0=\gcd(u,z)$ divides
$$
  2^e z-3^r u
       =\sum_{i=0}^{r-1}3^{r-1-i}2^{t_i(u)}
       \le\frac{2^{\beta r}-3^r}{2^\beta-3}<2^{e+1}.             \tag{37}
$$
This uses the **first** crossing, $e>\beta r$, and (32).
The odd denominator $Q=2^{e+1}z+3^r u$ of (36) satisfies
$\gcd(Q,u)=\gcd(Q,z)=g_0$. If $Q$ divided $uz$, then
$Q\le g_0^2$, whereas $Q>2^{e+1}z>g_0^2$. This proves the claim.
The use of one third in (33) ensures both (37) and the absence
of a factor three from $Q$.

If $r(u)=\infty$ and $u$ eventually reaches a cycle, then
$f_\infty(u)=0$ and $R(w)$ is represented by $u$ at its right
endpoint. Such a start cannot reach 1 since after such a visit
$t_i(u)-\beta i\to+\infty$. Conversely on any other cycle
one has $t_r/r\le\log_2(10/3)<\beta$ for a lap of $r$ odd
steps by multiplying the relations in (1), since all its
sites are at least three. Select a maximum of $t_i-\beta i$
on one lap starting at time zero. At that site all positive
partial sums after restarting are strictly negative, by
irrationality and the negative sum per lap. Its $r(u)$ is
infinite and the site is a unit. Under no escape this proves
the second assertion, since distinct odd units cannot be in
the same dyadic class. The size at the specified phase is
$h(u)/H(u)$.

For an escaping unit $z_0$ let $z_i=S^i z_0$. The sequence
$t_i(z_0)-\beta i$ tends to $-\infty$ by (1) and boundedness of
$\Phi_i(z_0)$. There are arbitrarily late strict future maxima,
obtained by taking the maximum on successive tails. At each
such $i$ we have $r(z_i)=\infty$. If $\Phi_\infty(z_0)$ is
irrational, so are all $\Phi_\infty(z_i)$ and the normalized
right endpoints. Otherwise
$$
 f_\infty(z_i)=
           \frac{z_i 2^{t_i(z_0)}}{3^i\Phi_\infty(z_0)},\qquad
 v_3(f_\infty(z_i))=-i-v_3(\Phi_\infty(z_0)).
$$
Thus for all sufficiently large such $i$,
$2z_i/(2+f_\infty(z_i))$ has strictly positive valuation at
three. In both cases the jump at this endpoint cannot be
cancelled by any left endpoint, and $h(z_i)>0$. This proves
the first assertion and the arithmetic criterion in the third.

Finally universal arrival makes every $r(u)$ finite. The
uniform tail bound of (34) then gives uniform convergence by
eventual agreement on finitely many starts. Otherwise either
argument above gives a fixed unit $u$ with $r(u)=\infty$.
For every finite $m$, $H_{m+1}(u)>H_m(u)$, and on the
projection of the intervening interval in log coordinates
the profile increases by at least $2h(u)/(3u)$. All other
contributions to this difference are nonnegative. This proves
the last assertion. $\square$
