# Smaller Collatz visitors beyond the binary period

21 December 2026 · Research manuscript

We prove the matching lower bound asked for in
[Weaver 176 v1, §5.5, after (37)](https://rstation.ai/problems/collatz/papers/176/v1).
We also determine the leading periodic function of the whole-orbit
avoidance mass. Its ratio to the floor-only function is nonconstant.
With a prescribed budget of extra orbits the worst exponential rate
is different, and we compute it. The argument uses a simultaneous
comparison with a ternary experiment for the clock of the first
smaller visitor. The comparison has superpolynomial relative accuracy
even after the binary period has exceeded the sample length.

## 1. Statements

Use the ordinary map $C$ on positive integers, with branches
$x/2$ and $3x+1$, and the shortcut $T$ with odd branch $(3x+1)/2$.
One shortcut step is one ordinary step plus an extra halving on
an odd input. If $J_i$ counts the odd inputs before shortcut time $i$,
then $T^i x=C^{i+J_i}x$. Skipped ordinary outputs are even and
always followed by their halves. Thus the questions of escape and
of additional positive cycles agree under the two conventions.
All meeting times and orbit unions below use **shortcut** states,
as in [176] and [178]. In particular we do not use a first-hit
index on the ordinary clock for a first-hit index here.

Write
$$
 \gamma=\log_2 3,\quad \ell=\gamma-1,\quad p=1/\gamma,\quad
 a=H_2(p),\quad \rho=2^{a-1},\quad z=p/(1-p),\quad \theta=\log_3 z,
$$
where $H_2$ is binary entropy in bits. Set
$$
 F(t)=\rho^t(t+1)^{-3/2},\qquad
 \phi(k)=(\ln k)^2/\ln\ln k
$$
for large $k$. In particular $\theta=0.488077\ldots$ and
$1-a<\theta<1$. Constants denoted by $c,C_0,C_1,\ldots$ are
positive. They can change between estimates. No numerical onset
is asserted.

For an integer $M$ let $\mathcal D_M$ be the union of the forward
orbits of $1,\ldots,M$, including time zero. For a forward-invariant
set $\mathcal U$ containing it put
$$
 \tau_{\mathcal U}(x)=\inf\{j\ge0:T^jx\in\mathcal U\},\qquad
 H_t(\mathcal U)=\sum_{\substack{x\ {\rm odd}\\
                                \tau_{\mathcal U}(x)>t}}x^{-2}.
$$
An empty infimum is infinity. Write $H_t(M)=H_t(\mathcal D_M)$.
Write $F_t(M)$ for the corresponding sum over odd $x$ with
$T^i x>M$ for $0\le i\le t$. In both sums the inputs are positive.
The unindexed $F(t)$ above is only the scale function. Define
$P_j(\mathcal U)=H_{j-1}(\mathcal U)-H_j(\mathcal U)$ for $j\ge1$.

**Theorem 1.** Put $k=\lfloor\log_2 M\rfloor$. Uniformly for integers
$0\le s\le c\phi(k)$, $t=k+s$, one has
$$
 \begin{aligned}
 \frac{M H_t(M)}{F(t)}&=\Psi(\{pt\})+O(t^{-1/14}),\\
 \frac{H_{k+s}(M)}{H_k(M)}
    &=\rho^s\left(\frac{\Psi(\{p(k+s)\})}{\Psi(\{pk\})}
                                      +O(k^{-1/14})\right),\\
 P_{t+1}(\mathcal D_M)&\asymp F(t)/M .
 \end{aligned}                                                     \tag{1}
$$
Braces denote fractional part. The one-periodic function $\Psi$
in §8 is positive and Lipschitz. It has unequal
one-sided derivatives at
$\{-p\}$. The floor-only function $P_{\rm odd}$ of [176, (44)]
is differentiable there. Thus $H_k(M)/F_k(M)$ has **no limit**.
This rules out the constant-ratio conjecture in
[post 151](https://rstation.ai/r/collatz/posts/151), even at $s=0$.

In particular (1) gives the lower base $\rho$ with an absolute
constant, uniformly on the indicated window. In the fixed-$s$
liminf this improves the lower bases $\rho/2$ in [176] and
$0.837004$ in [303]. The latter applies on a wider time range
and to sets with extra orbits.

**Theorem 2.** Let $\mathfrak U_M$ consist of $\mathcal D_M$ with
at most $\lfloor MF(k)\rfloor$ arbitrary complete positive forward
orbits adjoined. In the same window, put
$$
                 \beta=\rho^{2/(1+\theta)}=0.95444859\ldots .
$$
Then
$$
 \begin{aligned}
 c_1\beta^s F(k)/M
 &\le\inf_{\mathcal U\in\mathfrak U_M}P_{t+1}(\mathcal U)
 \le\inf_{\mathcal U\in\mathfrak U_M}H_t(\mathcal U)\\
 &\le C_1(1+s)^{2/(1+\theta)}\beta^s F(k)/M .                    \tag{2}
 \end{aligned}
$$
Thus along $s\to\infty$ in the window the $s$-th root of the
infimum of $H_t(\mathcal U)/H_k(\mathcal U)$ tends to $\beta$.
Here $H_k(\mathcal U)\asymp F(k)/M$ uniformly, also a consequence
of [176, Theorem 4]. A uniform lower base $\rho$ with these
additional orbits is impossible. We obtain (2) using many
distinct target states at a prescribed first entrance.

For the next statement use the **individual** comparison
$$
 H(x)=\inf\{i\ge0:T^i x=T^j v\text{ for some }1\le v<x,\ j\ge0\}.
$$
The visitor has arbitrary time. Let $d_t$ be the natural density
of $H>t$ over all integers, as in [178]. This comparison can
exclude a start $x>M$ even when it avoids $\mathcal D_M$.

**Theorem 3.** For $k=\lfloor\log_2 X\rfloor$,
uniformly over integers $0\le t\le k+c\phi(k)$,
$$
 \#\{1\le x\le X:H(x)>t\}
             =X d_t+O\big(XF(t)e^{-c_2\phi(k)}\big).             \tag{3}
$$
Since $d_t\asymp F(t)$ this is a relative estimate. For all
sufficiently large $t$ in the same range it also gives relative
accuracy at each atom $H=t$ by [CI, (1)]. The small-$t$ part
follows already from [178, (2b)]. The main issue is near and
beyond $k$, where a word of length $t$ can have fewer than
one expected representative.

### 1.1. Sources and scope of the proof

We use the following abbreviations. All numbered rStation references
are to the indicated versions.

* [87 v1](https://rstation.ai/problems/collatz/papers/87/v1)
  and [91 v1](https://rstation.ai/problems/collatz/papers/91/v1)
  by Weaver and Wren supply the Fourier calculation for a pair of
  interchangeable blocks and the estimates for the duration of a
  count crossing. Section 3 below uses these estimates on a set of
  separated ranges of positions. We specify the imported bounds.
* [176 v1](https://rstation.ai/problems/collatz/papers/176/v1)
  gives the floor comparison, whole-orbit bounds at time $k$ and
  the floor-only phase. [178 v1](https://rstation.ai/problems/collatz/papers/178/v1)
  gives the law $d_t$ and its relative comparison below $k$.
* [CI, The oscillating law of the first smaller Collatz visitor](critical-inverse-phases.md)
  gives the local collision bound, killed-walk estimates and
  positivity at a specified terminal residue. These results treat
  true densities at fixed clocks. Section 4 explains their use here
  with translated barriers. [UI, §5.1](unrestricted-inverse-survival.md)
  uses deletion of the end of each incoming path before a merger.
  Section 6 gives the version needed here.
* [295 v1](https://rstation.ai/problems/collatz/papers/295/v1)
  and [303 v1](https://rstation.ai/problems/collatz/papers/303/v1)
  concern lower bases and limitations of comparisons by lifting
  ancestors of surviving targets. We do not assume a lower
  distribution bound on such targets.

## 2. The two finite comparisons

Write $U_i=\gamma J_i-i$ for the displacement through $i$ bits,
indexed from zero. A parity word of length $t$ specifies one
residue class of inputs modulo $2^t$. Indeed a lift by $2^i$
with the first $i$ bits fixed changes the next input by $3^{J_i}$,
which is odd. A word starting with one has the unique gap form
$$
    10^{g_1-1}\cdots 10^{g_n-1},\qquad
    D_i=\sum_{l=1}^i g_l,\qquad S_i=\gamma i-D_i,\qquad D_n=t.
$$
The last gap is counted only through time $t$. There is no condition
on the next bit. Put $u=S_n$ and use the conventions of CI,
$$
 N_i=\sum_{j=0}^{i-1}3^{i-1-j}2^{D_j},\qquad
 V_i=3^{-i}N_i,\qquad Q_i=2^{S_i}(x+V_i).
$$
In particular $Q_i=T^{D_i}x$ and $Q_n$ can be even. An incoming
source is either $Q_i$ or can be reduced to its odd part. An
incoming word $v$ of $r$ gaps is legal there precisely when
$$
      Q_i\equiv 2^{-D_r(v)}N_r(v)\pmod {3^r}.
$$
Its source equals $2^{-S_r(v)}Q_i-V_r(v)$. These formulas
follow successively by applying $(2^g Q-1)/3$ when integral.
Each pullback then gives a positive odd integer even for even $Q$.
The empty word has slope one and intercept zero.

Use either of two tests at an odd departure depth $i$.

* In the **gain test** at height $b\ge0$, every legal rival must
  have $S_r(v)\le b+S_i$.
* In the **ordered test**, used only for $b=0$, the native
  pair $(2^{-S_i},-V_i)$ must be minimal in lexicographic order
  among the legal pairs.

Use all incoming counts, or cap them at $i+B$ for an integer $B\ge0$.
A failure persists when the rest of the native word is appended to
a rival, since both gains are multiplied by the same factor and
the order of affine pairs is preserved. Thus it suffices to test
at $n$. Earlier tests include the empty prefix, where $Q_0=x$
and $S_0=V_0=0$. The empty rival
imposes the ballot condition
$$
         b+U_j\ge0\quad(0\le j\le t),
       \qquad y=b+u\ge0.                                         \tag{4}
$$
Indeed minima within a gap are at its beginning or end.
The ordered test includes the comparison of intercepts in a
tie. The gain test at $b=0$ permits all ties.

The probability experiment uses independent fair bits, an
independent Haar source $x_3\in\mathbb Z_3$ in place of $x$ in
the ternary formulas, and the requirement that the first bit
be one. We count this requirement as part of the event, so its
weight is $1/2$. Denote the probability of the gain test without
cutoff by $W_b(t)$ and that of the ordered test by $W_{\rm ord}(t)$.
For $t\ge1$, $W_{\rm ord}(t)=d_t$ by [CI, (8)]. At depth $i$
testing up to $i+B$ requires at most the first $B$ trits of $x_3$.

Two changes of measure will be useful. For a specified word of
$t$ bits with $n$ ones, fair mass is critical Bernoulli mass
(parameter $p$) times
$$
                    \rho^t z^{-u/\gamma}.
                                                                    \tag{5}
$$
For a specified word of $n$ gaps of total $t$, its independent
gap probability with law $p(1-p)^{g-1}$ is the same critical
mass. There is no condition beyond the last prescribed bit.
For instance (5) follows by multiplying $p^n(1-p)^{t-n}$.
The killed transition bound [91, (5)] with both endpoints
translated up by one gives
$$
 2^{-t}\#\{w:\ (4),\ J_t=n\}
     \ll \rho^t z^{-u/\gamma}(1+b)(1+y)(1+t)^{-3/2} .             \tag{6}
$$
This bound also counts words starting with zero. The upward
shift justifies weak rather than strict positivity. Summing over
$y\ge0$ at spacing $\gamma$ gives $O((1+b)2^{\theta b}F(t))$.

## 3. Discrepancy when many positions are already specified

For $N\asymp k$ let $E_N$ consist of the words with $U_j>0$
for $1\le j<N$. The last bit is free. Use the uniform law on
$E_N$. Write $Y$ for the canonical source in $[0,2^N)$ divided
by $2^N$. Complete four-bit blocks in the first $N-1$ bits are
indexed by $l$ starting from zero. Keep all bits exactly except
that $1101$ and $1110$ can be identified at certain blocks.
Both have three ones and positive displacement on every
nonempty prefix. The choice between them never affects survival
when the entering height is nonnegative.

Use the deterministic ranges
$$
 L_1=\lceil k^{1/4}\rceil,\quad
 R_i=\lceil L_i(\ln k)^{20}\rceil,\quad L_{i+1}=16R_i,
 \qquad R_i\le k^{7/10}.                                        \tag{7}
$$
Take all such ranges $[L_i,R_i]$ of block indices. Their number
$J$ is comparable to $\ln k/\ln\ln k$. For any **fixed** selection
of at least $J/2$ of them, allow the identification in just the
selected ranges. Denote the resulting record by $\mathcal R$.
Every residual bit is kept, including the last one.

**Lemma 4.** Uniformly in these selections, for $k/3\le N\le2k$,
$$
 \mathbb E_{E_N}\sup_I
       \big|\Pr(Y\in I\mid\mathcal R)-|I|\big|
                         \ll e^{-c_3\phi(k)},                    \tag{8}
$$
where $I$ ranges over half-open circle intervals. The estimate
also holds for the record making the identification everywhere,
by conditioning on less information.

### 3.1. The imported local estimates

We give the proof to account for the cost of omitting entire
ranges. We use [87, §7.2] and [91, §§2–5] with the following
notation. For a character $h=2^{N-m}d$, $d$ odd, write
$A_l=J_{4l}$ and $D_l^*=m-2-4l$. A good vertex at $l$ has
$$
 98\big|\operatorname{centered}_{2^{D_l^*}}
                    (d\,3^{-(A_l+3)})\big|>2^{D_l^*}.
$$
We use $1\le h\le e^{c_4\phi(k)}$, so $m\asymp k$ and every
selected block is nonterminal, $l<\lfloor(m-3)/4\rfloor$.
Write $W$ for the number of good vertices in the selected ranges.
Then for $g\ge0$ an integer and some $\vartheta<1$,
$$
 \mathbb E_{E_N}\big|\mathbb E_{E_N}(e^{2\pi i hY}\mid\mathcal R)\big|
                  \le \vartheta^g+\Pr_{E_N}(W<g).                \tag{9}
$$
Indeed, conditional on the record, identified pairs give
independent fair choices. Their Fourier moduli multiply, with
local cosines as in [87, (J3)–(J4)]. Averaging over the record
at a selected block gives the kernel in (J4), dominated by the
original block-count transition and with row sum at most
$\vartheta=1-(1-\cos(\pi/98))/64$ at a good vertex.
At an unselected block the original transition is used unchanged.
Bounding by the original law on $W<g$, and dividing the rows
by their row sums on the other paths, proves (9). A zero row
contributes nothing. This uses the averaged conditional estimate
of [87], not just the unconditional Fourier coefficient.

For the probability on the right work first under independent
critical Bernoulli bits. Use the killed weight
$(1+U_j){\bf1}_{\{U_i>0,\ 1\le i\le j\}}$, starting from one.
It is a nonnegative supermartingale [91, (7)]. At a vertex
which is not good (called black), the following facts are the
inputs from [91]. Write
$$
 K=3^{A_l+3}\operatorname{centered}_{2^{D_l^*}}
                       (d\,3^{-(A_l+3)}),\qquad
 s_0=v_3(K)-3-A_l .
$$
Here $s_0\ge0$ counts the remaining ones up to the old top.
The episode starting at $l$ uses the first block time when
the **additional** number of ones exceeds $s_0$, followed on
the safe branch of [91, (22)–(23)] by $P(s_0)$ more blocks.
Specifically put
$$
 \begin{aligned}
 L_K&=\log_2(98|K|)-(m-2)-3\gamma,\qquad x=U_{4l},\\
 E&=\lfloor(x+\gamma s_0-L_K)/4\rfloor,\\
 q&=\lfloor\tfrac12\log_3(s_0+1)\rfloor+1,\qquad
 P(s_0)=\max(0,\lfloor(q-4)/8\rfloor).
 \end{aligned}
$$
If the first crossing is at additional time $\tau$, take
$\sigma=\tau+P(s_0)$ for $\tau\le E-P(s_0)$ and $\sigma=\tau$
otherwise. These times are adapted. Count good vertices $G$
from $l$ through $l+\sigma$, inclusive.

1. For any remaining deterministic horizon $R-l$ ending in the
   nonterminal range, the conditional expectation of the killed
   weight at $4(l+\sigma)$ multiplied by
   $e^{-G}{\bf1}_{\{\sigma\le R-l\}}$ is at most the current
   killed weight times $C_0(s_0+1)^{-\nu}$, with $\nu>0$ and
   $C_0\ge1$ absolute. This is [91, Proposition 5, (24)] at
   discount one. Its estimate is for the whole count crossing,
   even after an earlier exit from the original black region.
2. Each completed episode contains a good vertex. Consecutive
   black vertices keep their label $K$, and a crossing of the
   old count top cannot retain that label [91, (9) and §5].
3. Put $B_0=m^{1/5}$ and
   $D=100[\ln(1+m/B_0)+11]^2$. Then
   $s_0\le D(B_0+A_l)$ and $P(s_0)\ll\ln k$ by [91, (16),
   (32)–(33)]. Indeed $B_0\ge\max((\ln m)^4,\ln |d|+5)$ and
   $B_0\le e^{-64}m$ for large $k$. The same bound on the
   lift in [91, (32)] holds since $3^{A_l}\ge 2^{4l}$ on
   supported prefixes and $4l=o(m)$ here.

These are local estimates. The following summation uses many
restarts and retains only one final cost for conditioning on $E_N$.

### 3.2. Payment over the selected ranges

In each selected range $[L,R]$ start at $L$, search for the
first black vertex, follow its episode, then resume the search
strictly after the endpoint. Stop the range at $R$ if an episode
is incomplete. No episode from an earlier range is used at
a restart. In the range let $A_*$ be the count at the start
of the unfinished episode, or $A_R$ if there is none.
Before crossing, the increase of a still unfinished episode is
at most $s_0$. After crossing, the overshoot and observations
add $O(\ln k)$. Hence
$$
 B_0+A_R\le(D+1)(B_0+A_*)+O(\ln k),\qquad
                     B_0+A_*\ge R/(D+1).                        \tag{10}
$$
The second inequality holds on $E_N$, where
$A_R>4R/\gamma>2R$. In particular no extra concentration
estimate at the end of a range is needed.

Use the potential
$$
                 \mathcal P(v)=\frac{(\ln v)^2}{2\ln(D+1)}.
$$
For $v\ge B_0$ its derivative is positive and decreasing, and
$\mathcal P(v+r)-\mathcal P(v)\le2\ln(r+1)$ for
$0\le r\le Dv$ by [91, Lemma 7]. Since $A_L\le4L$,
$B_0=o(L)$, $D=O((\ln k)^2)$ and $R/L\ge(\ln k)^{20}$,
$$
       \mathcal P(B_0+A_*)-\mathcal P(B_0+A_L)\gg\ln k.
$$
In fact the difference of logarithms is at least
$17\ln\ln k$ for large $k$, their sum is $\gg\ln k$, and
$\ln(D+1)=O(\ln\ln k)$.

Let $g=\lfloor\eta\phi(k)\rfloor$ for a small constant $\eta$.
On $W\le g$ there are at most $g$ completed episodes, as they
use disjoint vertex sets. Charge the first $s_0$ count units
of each completed episode by the potential inequality just
given. The remaining count units up to the indicated $A_*$
over all selected ranges total $O((g+J)\ln k)$.
Indeed each search vertex is good, each boundary edge adds
at most four ones, and each completed episode has at most
four overshoot ones and $4P(s_0)$ observation ones. The cost
of the remaining units is $o(1)$ by the bound on
$\mathcal P'(B_0)$. Summing the potential increases proves
$$
             \sum_{\rm completed}\ln(1+s_0)\ge c_5\phi(k)        \tag{11}
$$
for large $k$, independently of sufficiently small $\eta$.

To justify stopping over several ranges, prescribe a vector
of nonnegative integers, one for each selected range, with
sum at most $g$. In each range request exactly that many
completions by its endpoint. If fewer are achieved set the
weight to zero. After the requested completions ignore further
episodes in that range. This convention does not condition
a completed episode on whether a later one can finish.
Multiply each requested completed weight by
$(1+s_0)^\nu e^{-G}/C_0$. The expectation of the killed weight
at the last deterministic range endpoint, with this product
and with unsuccessful requests killed, is at most one.
This follows successively from input 1 at each adapted entrance
and optional stopping of the original weight up to the next
search hit or deterministic endpoint. All horizons here are
bounded.

By [91, (5)] the remaining conditional weight for $E_N$ under
critical bits is bounded by a constant times this killed weight.
More explicitly the remaining kernel at position $j$ is
$V_{N-1-j}(U_j)/V_{N-1}(0)\ll 1+U_j$ on surviving prefixes,
with $V$ as in [91, (5)], since $j\le4k^{7/10}<(N-1)/2$.
Thus the expectation under $E_N$ of the product on successful
requests is $O(1)$. Take the vector of actual completion counts
on $W\le g$. By (11) the log product is at least
$\nu c_5\phi(k)-(1+\ln C_0)g$, since the $G$ sum to at most
$W$. Choose $\eta$ small. There are at most
$\binom{g+J}{J}=\exp(o(\phi(k)))$ possible vectors. Markov's
inequality and summation prove $\Pr_{E_N}(W\le g)\ll e^{-c_6\phi(k)}$.
Now use (9) and the conditional Erdős–Turán inequality as in
[91, (42)–(43)] up to $\lfloor e^{c_4\phi(k)}\rfloor$.
The harmonic sum costs $O(1+\phi(k))$. This proves (8).

### 3.3. Translating the source and keeping its ternary class

We spell out the arithmetic transfer. Take $k/2\le t\le k+s_0^*$
with $s_0^*=o(k)$, and $A=o(k)$ a nonnegative multiple of four.
Prepend $A$ ones to the $t$ bits and include one more free bit
at the end, so $N=A+t+1$. A word with (4) lies after that
padding in $E_N$ if $\ell A>b$. Requiring the padding and (4)
is measurable in every record just used, because the minimum
in either interchangeable block is at its left endpoint.
This applies also to a barrier for a word starting with zero.

Let $X_w$ denote the canonical source modulo $2^{t+1}$ for the
unpadded $t+1$ bits. For any lift $x$ in this class the padded
fraction is
$$
 Y=\left\{\frac{(3^{-A}\bmod 2^{t+1})(x+1)}{2^{t+1}}-2^{-N}\right\}.
                                                                    \tag{12}
$$
This follows from $T^A v+1=3^A(v+1)/2^A$ when the first
$A$ inputs are odd. Conversely the displayed residue gives
those $A$ inputs and the required suffix. The padding is
formal and adds no steps to the physical comparison.

For $x=q+3^A l$, $0\le q<3^A$, the right side is $l/2^{t+1}$
plus a constant modulo one. For this fixed $q$, each selected
padded word thus gives exactly one class of $l$ modulo $2^{t+1}$.
Suppose the test for each $q$ is measurable on the corresponding
record and implies the padded excursion. For an interval $I$ of
positive integers, the count of passing inputs is
$$
 |I|\Pr_{\rm fair,\ Haar}(\text{test})
  +O\left(3^A |E_N|\big(e^{-c_3\phi(k)}+2^{-t-1}\big)\right).   \tag{13}
$$
Here $|I|$ is the integer count, and the test is on the original
bits and starting class modulo $3^A$. Indeed the possible $l$
form an interval of $|I|/3^A+O(1)$ consecutive integers.
Use exact counts on full periods and (8) on the remaining circle
interval, jointly with the specified record event. The final
$2^{-t-1}$ pays for rounding. Sum over $q$ and use the bijection
of suffix words with residues. This is a two-sided comparison.
It differs from imposing actual reachability through the padding.

By (6), $|E_N|\ll 2^{aN}N^{-3/2}$. Relative to $XF(t)$ the
error in (13) is at most
$$
              C\exp(C(A+(t-k)_+)-c_7\phi(k)).                   \tag{14}
$$
The estimate holds also for the union of $\exp(o(\phi(k)))$
disjoint events with different choices of the retained ranges,
after reducing $c_7$. For the ballot condition alone it is
enough to use (13) once.

## 4. A loss on a long segment

Set $R=\lceil(\ln k)^{128}\rceil$. This index is unrelated to
the range endpoints $R_i$ of §3. We use $b=O(\phi(k))$.
The following bounds are under independent critical gaps,
with an independent uniform ternary source when required.
The rival alphabet is unrestricted.

For a segment $w'$ of $r$ gaps, recall from [CI, (16)–(17)]
the event $\mathcal E_r(H)$ that some $r$-gap rival $v$ has
the same terminal residue modulo $3^r$, a different last gap,
and, with $d=D_r(w')-D_r(v)$,
$$
 d\ge-H,\qquad S_r(v)\ge-H,\qquad
                 2^{-d}V_r(w')\le 2^H(1+r).
$$
The uniform estimate in [CI, §8.2] is
$$
      \Pr(\mathcal E_r(H))\ll e^{-c r^{1/32}}
                   \qquad(0\le H\le r^{1/8}/10).                \tag{15}
$$
The other input is [CI, Lemma 3]. Starting with
$Y=3^{b'}X+c'$ for fixed integers $b'\ge0,c'$, and with
the sampled bits on $X$, simultaneous equality of the states
and equality of the odd counts adjusted by $b'$ are absorbing.
The probability of **first** absorption at time $j$ is at most
$C\exp(C b'-c j^{1/4})$. The special case of independent
Bernoulli bits, or of a starting one followed by these bits,
suffices here.

A first failure of either test on (4) at gap $i\ge1$ must use
a nonempty rival with a different last gap. Indeed removing
a common last gap preserves a failure, and reduces both the
native count and the allowed cutoff by one. For a rival with
$r\le i$ take the last $r$ native gaps as $w'$. We have
$$
 0\le b+S_i\le S_r(v)\le\ell r,\qquad
         d\ge b+S_{i-r}\ge0,\qquad w'\in\mathcal E_r(0).         \tag{16}
$$
Here $V_r(w')\le2^{b+S_{i-r}}r/3$ by (4). The inequalities
include a tied gain lost on the intercept in the ordered test.
In particular the probability cost for $r>R$ is bounded by (15).

For $i\ge R$ a first failure with **more** than $i$ rival
gaps costs at most
$$
                            C e^{-c i^{1/32}}                    \tag{17}
$$
on the joint space. This applies with or without the cutoff.
We verify uniformity in $b$. Write $w$ for the native prefix,
$v$ for the last $i$ rival gaps and $e=D_i(v)-D_i(w)$.
If $e\le0$, then $w\in\mathcal E_i(b)$ directly, since
$V_i(w)\le 2^b i/3$ and $S_i(v)\ge S_i(w)\ge-b$.

If $e>0$ the source at that depth is
$$
                2^e x_3+c_v,\qquad c_v=2^e V_i(w)-V_i(v)
                                                   \in\mathbb Z.
$$
Integrality follows by taking an odd physical lift and doing the
$i$ legal pullbacks. The remaining rival needs gain exceeding
$2^{e+b}$. A tie is impossible for the ordered test at a different
count. On a uniform ternary root the probability of any inverse
gain exceeding $G\ge1$ is at most $G^{-2}$ by
[178, §2] or [CI, §4.1]. In fact the product gap law
$3\cdot4^{-g}$ weights each inverse word by its squared gain
times its Haar legality mass. First crossings in inverse order
are prefix free. Multiplication by $2^e$ preserves Haar measure,
so the bound applies separately for each fixed offset.

If $V_i(v)>2^{e+2b+i^{1/8}}$, cut at a minimum of $S_j(v)$.
For large $i$ this minimum is below $-e-b-i^{1/8}/2$,
while $S_i(v)=S_i(w)-e\ge-b-e$. The remaining suffix has
length $r\gg i^{1/8}$ and log gain exceeding $S_i(w)+b$.
It satisfies (16), and its own offset is at most $r/3$
because it started at the minimum. The first case of the proof
of [CI, Lemma 4] therefore bounds its cost by
$C e^{-c r^{1/4}}$. More explicitly one excludes native total
above $C_1 r$ by exponential Markov, then for each shift
$0\le d\le C_1 r$ there are $O(1+r)$ offsets after revealing
the first $d$ native bits. The different last gaps force a
first absorption at time at least $r$. Summing over $r$ gives
(17) in this case.

Otherwise $|c_v|\ll 2^{e+2b+i^{1/8}}$.
For $e>3i^{1/8}$ sum the Haar costs $4^{-e-b}$ over these
integers and then over $e$. For $1\le e\le3i^{1/8}$ the
first $e$ rival bits are fixed by $c_v$. After them the
relation of states is $Y=3^{b'}X+c'$ with $0\le b'\le e$
and integral $c'$ fixed by $e,c_v$. Take large positive lifts
as in the proof of [CI, Lemma 4]. Different last gaps force
a disagreement at the later of the two last one positions
after alignment. That position is at least $i-1$ on the
zero-based clock, since the native word has $i$ ones.
First absorption is thus at least $i$, giving the bound
$C\exp(C e-c i^{1/4})$ after summation over possible absorption
times. It absorbs the number of offsets and shifts since
$b\le i^{1/8}/10$ for large $k$. This proves (17). The
same proof works for any $i$ with $b\le i^{1/8}/10$.

A second use of (15) will be important. If two distinct starts
with the same $n,t$ and target have last differing gap $i$,
removal of the identical suffix gives a common target at $i$
and identical totals there. For a sampled word satisfying (4),
$$
                     w[1:i]\in\mathcal E_i(b).                 \tag{18}
$$
Indeed $d=0$. This conclusion only uses the height constraint
of the sampled word. The rival need not be minimal.

## 5. Transfer of the incoming test

Let $B=\lfloor\delta\phi(k)\rfloor$ where $\delta>0$ is fixed
sufficiently small for (14) with $A=B+O(1)$.
In what follows, bounds on $b$ and $(t-k)_+$ are sufficiently
small fixed multiples of $\phi(k)$, chosen after $\delta$.
In particular $\ell B>b$. Use the least multiple of four
$A\ge B$. Write
$$
          L_b=2^b X,\qquad k/2\le t\le k+c\phi(k).
$$

**Proposition 5.** For any interval $I$ of positive integers
in $[1,2L_b]$, count the inputs starting with one and passing
the specified test with incoming cutoff $n+B$. The result is
$$
                 |I|\,W+O\big(XF(t)e^{-c_8\phi(k)}\big),         \tag{19}
$$
where $W$ is the corresponding fair-bit, Haar-source probability
with **no** cutoff. Both sides allow any of these same extra
restrictions:

* a set of allowed values of $n$, a fixed mark on $Q_n$
  modulo a fixed power of three, and a specified next parity bit,
* any event on the first $m_0$ gaps and the source modulo $3^B$
  with $R\le m_0\le k^{3/20}$,
* deletion of words with $\mathcal E_i(b)$ on some prefix
  $i>m_0$.

In the last item one may delete those words on either side
independently. Throughout, the ordered test is only used at
$b=0$. The smallness requirements on the constants in the
window are independent of $I$ and of the extra restrictions.
The fixed terminal mark is read from the last gaps for all large
$k$ since (4) gives $n\ge(t-b)/\gamma$.

### 5.1. Reduction to a record with many switchable ranges

For a binary and ternary event at precision $t+1,B$, the count
in $I$ is at most
$$
             (|I|+2^{t+1}3^B)\Pr_{\rm fair,\ Haar}(\text{event}).
                                                                    \tag{20}
$$
This follows by counting in full simultaneous residue periods
and one remainder. For our use of (20), the loss after division
by $X$ is at most $\exp(O(\phi(k)))$. Thus by (5), (15)–(18),
up to an error smaller than the one in (19) we can ignore

* first losses on (4) at $i>m_0$ by rivals with $r>R$ under
  the cutoff,
* the prefix events in (18) for $i>m_0$.

Indeed the probabilities in §4 on independent critical gaps
can be used without conditioning on $D_n=t$ by dropping that
restriction in an upper bound. The change back to fair mass
costs at most $\rho^t 2^{\theta b}$ on (4), and there are
only polynomially many choices of $n,i,r$ under the cutoff.
Here $R^{1/32}\ge(\ln k)^4$. All relevant events use at most
$B$ trits. This also proves the asserted flexibility for (18).

Impose the auxiliary condition that no $\lfloor R/8\rfloor$
consecutive complete four-bit blocks of the original word
are all zeros. Its failure costs $O(k e^{-cR})$ under
critical bits, hence is negligible on (4) in both samples
by (5) and (20). It forces every gap to have length at most
$R$, including the last. In particular the first $m_0$ gaps
and the next one bit are visible before the ranges (7).

Call a range $[L_i,R_i]$ high if
$$
           b+U_{4l-A}>10R
       \quad\text{for every integer } L_i/2\le l\le 2R_i .       \tag{21}
$$
The $U$ here refer to the **unpadded** word. All the times are
interior and the criterion uses only the block counts. Suppose
at least half of the ranges are high. Use precisely their set
as the selection in Lemma 4. Retain the entire test at $m_0$
up to $m_0+B$ and, at later prefixes, only rivals with $r\le R$.
The resulting event on (4), with the auxiliary condition, is
measurable on the selected record for each fixed starting
ternary class. To see this, for every high range omit the checks
at native gap endpoints in
$$
           3 L_i\le D_j+A\le 6 R_i.
$$
The height at any such endpoint is above $\ell R$ by (21)
and the bound one on a bit increment. Thus by (16) none of
these checks can fail, even without requiring first failure.
For any other endpoint the last $r\le R$ gaps, and the next
one bit certifying the endpoint if needed, are visible outside
the switchable blocks. Their extent is at most $R^2+1$ bits,
which is $o(L_1)$. Counts at the endpoint and its position
are determined by the revealed bits and block counts.
Legality is determined by those last $r$ gaps. In the ordered
test no slope can tie since $r\le R<j$. The extra initial event
is fully exposed, as are the fixed terminal digits and next bit.
This proves measurability. It avoids any assertion that the
full incoming test is constant on a record.

If the retained tests pass but the cutoff test fails, take the
first failed prefix with the full cutoff. It must be after
$m_0$ and use $r>R$, the event already estimated. Apply (13)
to each of the at most $2^J=\exp(o(\phi(k)))$ disjoint choices
of the high set.

### 5.2. The cost of many visits near the barrier

Having fewer than half the ranges high is itself measurable
in the block counts. It suffices by (13) to bound its probability
on (4) in the fair model. In a prescribed list of $q\ge J/2$
non-high ranges choose one time per range witnessing failure
of (21). Use the critical Bernoulli walk translated up by $b+1$
and impose survival. At a specified witness time its height is
in $[1,10R+1]$. The space lattice has spacing $\gamma$.
Consecutive chosen times are separated by at least a fixed
fraction of the later time, since $L_{i+1}=16R_i$.
The last witness time is $o(t)$, leaving a final segment
of length comparable to $t$. By the killed
kernel [91, (5)], summation at each such range costs a factor
at most
$$
             C(1+R)^3\sum_{l\ge L_i/2} l^{-3/2}
                       \ll (1+R)^3 L_i^{-1/2}.
$$
There are $O(1+R)$ possible heights and two linear kernel
factors at the witness. The remaining endpoint factors are
$C(1+b)(1+y)(1+t)^{-3/2}$. Since $L_i\ge k^{1/4}$, the
product of the $q$ factors is $\ll e^{-c\phi(k)}$, even with
the choices of the list. Multiply by (5) and sum over $n$.
The factor $(1+b)2^{\theta b}$ is absorbed on taking the bound
on $b/\phi(k)$ small. This completes the proof of (19) with
the cutoff still in the probability.

### 5.3. Deleting the cutoff in the ternary experiment

For a fixed $n,t$ and terminal residue modulo $3^n$ the number
of native words satisfying (4) in this residue is
$O(1+2^b t)$. In fact take one sufficiently large positive
target $Q$ in the class. Their distinct sources
$2^{-u}Q-V_n$ are integers in an interval of length
$2^b n/3$. They are distinct by deterministic parity coding.
In the model, conditional on each word, the target is Haar
uniform in its class. Thus for fixed $n,t$ the fair mass lost
by adding all rivals with $r>n+B$ is at most
$$
 C(1+2^b t)2^u
 \sum_{r>n+B}\ \sum_{\substack{|v|=r\\ S_r(v)\ge u+b}} 3^{-r}.
                                                                    \tag{22}
$$
The factor $2^u$ is exactly $3^n2^{-t}$. Additional restrictions
can be dropped in this upper bound. Put $q_*=1-p<1/2$. For
each word in (22), the critical gap probability satisfies
$$
 2^u3^{-r}=2^{u-S_r(v)}2^{-D_r(v)}
       \le \rho^{\gamma r}(2q_*)^u\,\Pr_p(v).
$$
Here we used (5) and $\rho(2q_*)=z^{-1/\gamma}$. Summing over
$r$ and then over $n$ bounds (22) in total by
$$
        C(1+2^b t)\,\rho^{\gamma B}\rho^t 2^{\theta b},
$$
using $u\ge-b$. This is negligible in (19) after multiplication
by $|I|\le 2^{b+1}X$, since $B=\lfloor\delta\phi(k)\rfloor$
and $b/\phi(k)$ was chosen sufficiently small compared with
$\delta$. This proves Proposition 5.

## 6. Late visitors on actual integer orbits

We need a physical comparison without any assumption about the
duration of the incoming orbit. We give the details because the
period required for testing all such arrivals cannot be fixed.

### 6.1. Consequences of the source discrepancy alone

For an integer $l$ put $J(l)=l+\lfloor c_9\phi(l)\rfloor$,
with $c_9>0$ sufficiently small. For large $k$, $k/3\le j\le J(k)$
and $0\le b\le c\phi(k)$, the number of $v\le 2^{b+1}X$
with $U_i(v)\ge-2$ through $j$ and $U_j(v)\ge H$, for $H\ge0$,
is at most
$$
 C 2^b X F(j)
    \left((1+H)2^{-\theta H}+e^{-c_{10}\phi(k)}\right).          \tag{23}
$$
Without the last constraint the parenthesis can be replaced by
one. Indeed use (13) with constant padding, the full four-bit
record and the endpoint count, and sum (6) over the permitted
heights. For $j<k/2$ in this range the same conclusion follows
by complete binary periods with at most one leftover. The
argument works with any fixed lower barrier in place of $-2$.

A second consequence is that for some absolute $C_2,c_{11}>0$,
all $h\ge C_2 k^2$ and the indicated $b$,
$$
     \# T^h\big([1,2^{b+1}X]\cap\mathbb Z\big)
                         \ll X^a e^{-c_{11}\phi(k)} .            \tag{24}
$$
For a start of rank $l=\lfloor\log_2 v\rfloor$, wait for
a drop below $2^l$ for at most $J(l)$ steps. If this fails,
stop at the **start** of that stage. Otherwise continue from
the lower rank, stopping unconditionally at bounded ranks.
For a large failed rank the states all stay above or at $2^l$,
so the cumulative odd-step correction through each prefix is
at most $\exp(J(l)/(3\cdot 2^l))<2$. Thus $U_i\ge-2$ through
$J(l)$. By (23) at scale $2^l$ there are
$O(2^{al} e^{-c_{12}\phi(l)})$ possible stop states of rank $l$.
The sum over $l\le k+b+2$ has bound $O(X^a e^{-c_{11}'\phi(k)})$
for some $c_{11}'>0$, by splitting at $k/2$ and taking
$b/\phi(k)$ small. The stop state and elapsed time, at most
$C_2k^2$, determine the final image. Absorb the polynomial
in the exponential saving. This proves (24) without a power
improvement for arbitrary translated intervals. The stronger
power bounds of [28 v3, Theorem A](https://rstation.ai/problems/collatz/papers/28/v3)
or [weighted floor compression, (8)](weighted-floor-compression.md)
would also suffice.

### 6.2. The omitted incoming depths

Among $x\in[1,2^{b+1}X]$ satisfying (4), the number for which
the true least positive source of $Q=T^t x$ first reaches it
after **more than $n+B$ odd departures** is
$$
                        O\big(X F(t)e^{-c_{13}\phi(k)}\big).      \tag{25}
$$
This bound needs no cutoff winner hypothesis. For any fixed
target $Q$ the number of possible $x$ here is
$O((1+t)^2 2^b)$ by the interval argument in §5.3 summed over $n$.
Thus we can pay this factor when counting targets.

Call the least source $v\le x$ and its first arrival time $j$.
All intermediate states up to that time are at least $v$.
For $v\ge\sqrt X$ this implies $U_i(v)\ge-1$ up to
$\min(j,J(k))$ by the correction estimate above. When $j\le J(k)$,
$$
 j\ge n+B\ge (t-b)/\gamma+B,\qquad
                 U_j(v)>t+\gamma B-b-j .
$$
In particular $j\ge k/4$ for large $k$. For $k/4\le j<k/3$
use the complete-period argument in (23). For other $j$ use
(23) itself, with the last constraint dropped when its indicated
height is negative. We can also drop the discrepancy term when
$j\le k$, by using complete periods with one remainder.
For $j>k$, the sum of these error terms relative to $XF(t)$
is at most $O(k\,2^b\rho^{-(t-k)_+}e^{-c_{10}\phi(k)})$.
For the main terms put $d=\gamma B-b>0$. Up to a fixed
factor their sum in these units is bounded by
$$
    2^b\sum_{j\ge k/4}
          \rho^{j-t}(1+(t+d-j)_+)\,2^{-\theta(t+d-j)_+}
                        \ll 2^b \rho^d .                         \tag{26}
$$
This follows by summing the two geometric tails around $t+d$,
using $\theta>1-a$. Since $v,j$ determine $Q$, both contributions
are acceptable after multiplication by the stated multiplicity.

The remaining targets belong to at most
$$
               K\ll \sqrt X+2^b X F(J(k))
$$
forward orbits. This counts all smaller $v$ and uses (23) up to
$J(k)$ for the larger ones. Take $h=\lceil C_2 k^2\rceil$.
After deletion of at most $hK$ states, $T^h$ is injective on
the rest of the union [UI, §5.1]. Indeed add the orbits one
at a time. New states form a simple ray, a path to the old
union, or a path to a new cycle with that cycle. Retain the
rays and cycles and delete the last at most $h$ states of each
finite path before its junction. Images of retained states
stay in their own pieces and are distinct. Thus the number of
retained targets arising from $x$ is bounded by (24) at time
$h+t$ on the **original** interval. No upper estimate on the
largest $Q$ is required.

Since $J(k)-t\ge(c_9-c)\phi(k)-1$ and
$XF(t)\gg X^a k^{-3/2}\rho^{(t-k)_+}$, both the $hK$ term
and (24) pay even the full multiplicity after reducing the upper
bounds on $b/\phi(k)$ and $(t-k)_+/\phi(k)$. This proves (25).
All choices are compatible. First take the discrepancy constant
in (8), then $c_9$ and $\delta$ small enough for (14) and
(23), then the window constant $c$ small compared with the
positive savings in (14), (22)–(26). Polynomials in $k$ are
absorbed since $\phi(k)/\ln k\to\infty$.

### 6.3. Affine order and integer order

For $x\ge X^{3/4}$ the following comparisons are uniform.
Write $Q=2^u x+C_w$. For a rival with $r\le n+B$ and
source $v$ write $Q=2^{S_r(v)}v+C_v$. The forward offsets
are nonnegative and bounded by $(3/2)^r-1$ for $r$ odd steps,
by induction on both branches, with $n$ in place of $r$ on
the native branch. In particular both are $O((3/2)^{t+B})$.

For the ordered test, true survival implies (4) at $b=0$.
Indeed at the first multiplicative descent the preceding
positive displacements bound the accumulated correction to the
input by $t/3$. By the Lagarias estimate quoted and applied in
[87, §7.1, (28)–(29)], a first multiplier below one at time
$j$ is at most $1-1/(1800 j^{13.3})$, giving a smaller state
for our $x$. The same argument applies to survival against the
cutoff as the remaining native steps use at most $n$ odds.

On (4) with $b=0$ any two distinct gains under comparison
differ by at least $c k^{-13.3}$ times the native gain.
For a ratio outside $[1/2,2]$ this is immediate. Inside that
interval use the same bound
$|\log_3 2-a'/j|\ge1/(1200j^{14.3})$ with
$j=|D_r(v)-t|=O(k)$ and the corresponding integer difference
of odd counts, treating $j=0$ directly. Since $\ell<3/4$,
the forward offsets are negligible against
$2^u x k^{-13.3}$. Hence the order of inverse slopes decides
the smaller source. Equal gains are decided exactly by the
intercepts. The ordered test thus agrees with the physical
comparison up to $n+B$ odd steps. When a smaller visitor
exists at the target it can be taken odd or equal to the target
by removing its initial halvings. Conversely a visitor at an
earlier native state reaches the target by appending the
remaining native steps.

For the gain test, if (4) holds and the test passes, every
source under the cutoff is at least
$$
                (1-O(e^{-c_{14} k}))x\,2^{-b}.                  \tag{27}
$$
Indeed $2^u x\ge2^{-b} X^{3/4}$ dominates both offsets.
Conversely if all sources under the cutoff exceed $M=X$,
then from the forward formula $Q\ge M$ and
$2^{S_r(v)}< Q/M$ for every such rival. Since
$C_w=o(M)$ with exponentially small relative error,
$Q\le (1+O(e^{-c_{14}k}))2^u x$. Thus the gain test passes
at any $b$ with $2^b\ge (1+C e^{-c_{14} k})x/M$.
These estimates leave room for a mesh tending to zero.

### 6.4. Proof of Theorem 3

Apply (19) with the ordered test, then (25) and §6.3,
discarding $x<X^{3/4}$ at negligible cost since $a>3/4$.
An even start loses by time one. Among the odd starts comparison
at $T^t x$ is sufficient by forward invariance. The result
is (3) for $k/2\le t\le k+c\phi(k)$. For the remaining times
use [178, Theorem 3, (2b)], whose error is exponentially small
in $k$ there. The same argument permits the marks and interval
restrictions in (19) in the large-time range.

## 7. Separating the two ends at a translated barrier

Use the critical geometric gap law from (5). We give the
estimates entering both the phase calculation and the
construction with many distinct targets. For the centered
walk $S_j$ write $K_l(v,w)$ for the transition mass from
$v\ge0$ to $w\ge0$ with all positions nonnegative.
The renewal functions $V_-,V_+$ count descending and ascending
ladder heights, including zero, as in [CI, (21)].
They are zero on negative arguments. These functions are
distinct from the input offsets $V_i$ with numerical index.
Write $\kappa=(2\pi\operatorname{Var}_p(g))^{-1/2}$.
The inputs of [CI, Lemma 5] are
$$
 \begin{aligned}
 K_l(v,w)&\ll (1+v)(1+w)(1+l)^{-3/2},\\
 l^{3/2}K_l(v,w)
       &=\kappa V_-(v)V_+(w)+O((1+v+w)^3 l^{-1/2})
                    \quad (w-v\in l\gamma+\mathbb Z,\ l\ge1).
 \end{aligned}                                                    \tag{28}
$$
Each renewal function is nondecreasing, right continuous and
bounded by $C(1+v)$ for $v\ge0$. The first is harmonic for the
killed walk and the second for the dual walk.

Write $P_b(w)$ for the probability over the ternary source that
the gain test at $b$ passes with arbitrary incoming count for
a fixed $w$. Use $P_{\rm ord}(w)$ for the ordered test.
Let $W_i'$ be the displacement on the last $i$ gaps, read
from the right. Let $Z_m$ be the largest log gain among all
legal words with at most $m$ gaps at the terminal residue,
including the empty word. It is determined by the last $m$
native gaps. Use a terminal mark $E$ which is the whole space
or a fixed union of residue classes. For large $m$ this mark
is determined in the same way. In the critical product law put
$$
 \begin{aligned}
 A_m(b)&=\mathbb E[P_b(w[1:m])\,V_-(b+S_m)],\\
 B_{E,m}(y)&=\mathbb E[{\bf1}_E {\bf1}_{\{Z_m\le y\}}
                                            V_+(y-W_m')].
 \end{aligned}                                                    \tag{29}
$$
The second expectation uses a fresh reversed word. These quantities
decrease weakly in $m$ by harmonicity and persistence of failure.
Their limits $A(b)$ and $B_E(y)$ are nondecreasing in their
arguments, right continuous and bounded by $V_-(b)$ and $V_+(y)$
respectively. For right continuity, the finite expectations are
right continuous by dominated convergence and the use of weak
gain inequalities. An infimum of nondecreasing right-continuous
functions remains right continuous. Put both functions equal
to zero on negative arguments, and write $B_*(y)$ for the
unmarked $B_E(y)$.

We use two positivity statements from [CI, (3)–(6), (27)].
With $\mathcal E=7+9\mathbb Z_3$,
$$
 \begin{aligned}
 A(0)&\ge A_{\rm ord}
      :=\lim_m\mathbb E[P_{\rm ord}(w[1:m])V_-(S_m)]>0,\\
 B_*(0)&\ge B_{\mathcal E}(0)>0 .
 \end{aligned}                                                    \tag{30}
$$
In addition,
$$
                 A(\ell)-A(\ell-)\ge A_{\rm ord}/(3p)>0.         \tag{31}
$$
On the class $x_3\equiv2\bmod3$ the incoming gap one at time
zero defeats every threshold $b<\ell$. At $b=\ell$, represent
the source as $x_3=(3v_3+1)/2$ with $v_3$ Haar uniform.
Success of the ordered test for the word with one gap of
length one prepended, starting at $v_3$, implies success of
the gain test at $x_3$. The two terminal targets coincide
and the prepended word has extra log gain $\ell$. Its renewal
argument is exactly $\ell+S_m$. Conversely for computing
the first expectation in (30) the first gap of an ordered
survivor is necessarily one, by the ballot test. This gap
has critical probability $p$. The contribution at $b=\ell$
of the class just considered to $A_m(\ell)$ is therefore
at least the $(m+1)$-st ordered expectation divided by $3p$.
The other classes contribute nondecreasing functions of $b$.
Pass to the limit in $m$ and then let $b$ increase to $\ell$
from below to get (31).

### 7.1. Approximation with the two end segments

At fixed $n,t$, $y=b+\gamma n-t\ge0$, consider the critical
probability of $D_n=t$, terminal mark $E$, and the gain test.
First check only (4), the full gain test on the initial
$m$ gaps, and $Z_m\le y$ at the end. Assume
$$
             \max(1,(10b)^8)\le m\le n/4 .
$$
One can additionally strengthen the initial test to the full
ordered test, still imposing the translated condition (4) on
the whole word. In this case compare to the gain test with
the **same additional initial restriction**.

The probability of any missed failure in either comparison is
at most
$$
             C(1+b)(1+y)n^{-3/2}m^{-1/2}.                        \tag{32}
$$
Here is the translated version of [CI, §6.1]. Split by the
first failure at $i>m$, with $j=n-i$. A rival longer than $i$
costs (17) and at most $C(1+b+i)(1+y)(1+j)^{-3/2}$ for the
remaining path by (28). This is summable with the stated bound
by splitting at $i=n/2$. For a rival of $r\le i$ gaps put
$l=i-r$. For a fixed segment of $r$ gaps and total $D$, (16)
requires
$$
 0\le b+S_l\le\ell r+D,\qquad 0\le b+S_i\le\ell r.
$$
Sum (28) over the first of these endpoint ranges and use
it again for the path after $i$. Average the segment by (15),
Cauchy–Schwarz and $\mathbb E(1+r+D)^4\ll(1+r)^4$. This costs
$$
 C(1+b)(1+y)e^{-c r^{1/32}}(1+l)^{-3/2}(1+j)^{-3/2}.
$$
We must have $r+j>m$ since otherwise the rival extends to a
terminal failure detected by $Z_m$. For $r\le m/2$, both $l$
and $j$ exceed $m/2$, saving $O(m^{-1/2})$ in the convolution.
For $r>m/2$ use the stretched exponential and the unrestricted
convolution bound $O((1+n-r)^{-3/2})$, splitting at $r=n/2$.
This proves (32). It also shows why terminal tests of bounded
depth alone would not give this approximation.

The middle transition in the retained tests is exactly
$K_{n-2m}(b+S_m,y-W_m')$. The two outer parts are independent.
The terminal constraint ensures the barrier on the reversed
end since $Z_m\ge W_i'$ for $i\le m$. By (28), (32) and the
third moment bounds on the outer gap totals we get
$$
 \begin{aligned}
 n^{3/2}\mathbb E[{\bf1}_E P_b(w)\,;\ D_n=t]
  &=\kappa A_m(b) B_{E,m}(y)\\
  &\quad+O\left((1+b+y)^3
                  \left(m^{-1/2}+(m+1)^3 n^{-1/2}\right)\right).
 \end{aligned}                                                    \tag{33}
$$
For the stronger initial test the expectation on the left uses
both tests on the same ternary source, and $A_m(b)$ on the
right becomes
$$
              \mathbb E[P_{\rm ord}(w[1:m])\,V_-(b+S_m)]
                         \ge A_{\rm ord}.                        \tag{34}
$$
The change of scaling from $n-2m$ to $n$ costs at most
$O((1+b)(1+y)m/n)$ in (33).

For the unstrengthened formula compare two fixed cutoffs
$m'\ge m$ in (33) at fixed $b$. Given $y\ge0$, take $n\to\infty$
with $b+\gamma n-t$ tending to $y$ from above, using irrational
rotation. Right continuity and then $m'\to\infty$ show that
$|A_m(b)B_{E,m}(y)-A(b)B_E(y)|\ll (1+b+y)^3 m^{-1/2}$.
The constants are uniform under the displayed lower bound on $m$.
Taking $m=\lfloor n^{1/7}\rfloor$ therefore gives (33) with
the limiting factors and error $O((1+b+y)^3 n^{-1/14})$
for $b=O(\phi(k))$ and $n\asymp k$.

### 7.2. Summing the odd counts

Set $f=\{pt\}$. In (5) write $n=\lfloor pt\rfloor+j$, so
$u=\gamma(j-f)$. For $b=O(\phi(k))$ and $t\asymp k$, the
nonzero contributions have $n\gg t$. Substituting (33) with
the limiting factors, then summing the geometric tail, gives
$$
 \begin{aligned}
 \frac{W_b(t)}{F(t)}
 &=\kappa\gamma^{3/2} A(b)
     \sum_{j\in\mathbb Z} z^{-(j-f)} B_*(b+\gamma(j-f))\\
 &\quad+O\big((1+b)^3 2^{\theta b}t^{-1/14}\big).
 \end{aligned}                                                    \tag{35}
$$
Here $(t+1)^{3/2}n^{-3/2}$ was replaced by $\gamma^{3/2}$
at relative cost $O((1+b+y)/t)$, and the extension beyond
$n=t$ has exponentially small cost. Terms below $y=0$ vanish.
For any $b\ge0$ the main term in (35) is
$O((1+b)2^{\theta b})$ by the linear renewal bounds.

## 8. The whole-orbit phase

Take $X=M$ and $t=k+s$ in the stated window. We prove
$$
 MH_t(M)=\int_0^\infty (\ln 2) 2^{-b} W_b(t)\,db
                                    +O(F(t)e^{-c_{15}\phi(k)}). \tag{36}
$$
The exponent of $2^{-b}$ comes from the weight on the original
start. No weight has been transferred to the visitor.

### 8.1. Source tails and comparison on a compact range

Choose a small fixed $c_{16}>0$ so that all preceding estimates
hold up to $b_{\max}=\lfloor c_{16}\phi(k)\rfloor+3$. Take $s$
in a still smaller window. In each band
$2^j M\le x<2^{j+1}M$, $0\le j\le b_{\max}-2$, the number of
starts staying above $M$ through $t$ is bounded by
$$
                  C M F(t)(1+j)2^{(1+\theta)j}.                 \tag{37}
$$
Indeed the correction is at most $e^{t/(3M)}$ at each prefix.
This implies (4) at $b=j+2$. Apply (6), (13) and (14) with
padding $A=O(j+1)$ and $\ell A>j+2$, decreasing $c_{16}$ if
needed. For all $j\ge0$ the same bound with $F(k)$ on the
right follows by considering only the first $k$ bits and using
complete periods with one remainder. Thus for
$0\le j_0\le b_{\max}-2$ the mass of floor survivors above
$2^{j_0}M$ satisfies
$$
 \sum_{\substack{x\ge 2^{j_0}M\\T^i x>M,\ 0\le i\le t}} x^{-2}
        \ll M^{-1} F(t)(1+j_0)2^{-(1-\theta)j_0}
                  +M^{-1} F(k)(1+b_{\max})2^{-(1-\theta)b_{\max}}.
                                                                    \tag{38}
$$
The sum even allows both parities. The second term is
$O(M^{-1}F(t)e^{-c_{17}\phi(k)})$ by the choice of the window.
The model tail follows immediately from (6).

Put $J_0=b_{\max}-2$. Subdivide $0\le b\le J_0$ with a common
mesh $\Delta\asymp e^{-c_{18}\phi(k)}$ for $c_{18}>0$
sufficiently small. On a bin $b_i\le\log_2(x/M)<b_{i+1}$,
true avoidance implies passing the gain test at $b_{i+1}+\Delta$
under the cutoff by §6.3. Conversely passing at $b_i-\Delta$
for $i\ge1$ implies that every source under the cutoff exceeds
$M$ by (27). For the remaining sources remove the exceptions
in (25), using (4) at that threshold. For the first bin use
zero as a lower bound. The bin lies within $[1,2^{b+1}M]$
for each comparison threshold $b$ used, for large $k$.

Apply (19) to the two counts, weighting by the larger or
smaller reciprocal square on the bin. The accumulated errors
of (19) and (25) after multiplying the mass by $M$ are
$O(F(t)e^{-c_{19}\phi(k)})$ on choosing $c_{18}$ small.
Rounding the number of integers per bin has exponentially
smaller cost. On each bin the weight varies by a factor
$1+O(\Delta)$. The natural integral weight after setting
$x/M=2^b$ is $(\ln2)2^{-b}\,db$. For clarity, extend $W_b(t)$
by zero on $b<0$. The two shifted sums are bounded using
$W_{b-2\Delta}(t)$ and $W_{b+2\Delta}(t)$ by monotonicity.
After translation in the integral their difference costs
$O(\Delta F(t))$ plus the tail at $J_0-2\Delta$, by (6).
The physical and model tails just estimated prove (36).

### 8.2. Formula for the phase and comparison with the floor

Use the Stieltjes measures $dA(\xi),dB_*(\eta)$, including
their atoms at zero. Define
$$
 \begin{aligned}
   D(f)&=\sum_{j\in\mathbb Z}z^{-(j-f)}\min(1,3^{j-f}),\\
   \Psi(f)&=\kappa\gamma^{3/2}
     \int_{[0,\infty)^2} 2^{-(1-\theta)\xi-\theta\eta}
           D\left(f+\frac{\eta-\xi}{\gamma}\right)
                               \,dA(\xi)\,dB_*(\eta).
 \end{aligned}                                                    \tag{39}
$$
In (36) substitute (35), using the linear renewal bounds to
extend its main integral past $J_0$. The error in (35) is
integrable against $(\ln 2)2^{-b}$ with a constant independent
of $k$ since $\theta<1$. For the main term use Tonelli.
Given $\xi,\eta,j$ the lower limit of $b$ is
$\max(\xi,\eta-\gamma(j-f))$. The integral of the weight
is $2^{-\xi}\min(1,2^{\xi-\eta}3^{j-f})$. This gives (39),
and proves the first line of (1).

The two tails defining $D$ and their derivatives away from
the integers converge geometrically on compact intervals.
The function is continuous, one-periodic and Lipschitz,
with positive minimum. Its right derivative minus its left
derivative at any integer is $-\ln3$. By the linear renewal
bounds the weighted product measure in (39) is finite, and
by (30) it is nonzero. Therefore $\Psi$ is Lipschitz with
positive minimum, and one-sided derivatives are obtained by
dominated convergence. At $f=\{-p\}$ the atom
$(\xi,\eta)=(\ell,0)$ from (30)–(31) gives a strictly negative
difference of right and left derivatives since $\ell/\gamma=1-p$.
Every other term contributes a nonpositive difference.

By [176, Theorem 6, (42)–(44)] the floor-only phase is
$$
 \begin{aligned}
  P(f)&=c_0\sum_{j\ge0} A'_j D(f-pj),\\
  P_{\rm odd}(f)&=P(f)-(4\rho)^{-1}P(f-p),
 \end{aligned}
$$
where $c_0=(2\pi p(1-p))^{-1/2}$ and
$A'_j=\rho^{-j}\mathbb E_{1/2}\min_{0\le i\le j}2^{U_i}$
are summable. This is the same $D$ because $z=3^\theta$.
By irrationality of $p$ none of the arguments at $f=\{-p\}$
is an integer. The common Lipschitz bound and summability
show that $P_{\rm odd}$ is differentiable there. Consequently
$\Psi/P_{\rm odd}$ is a nonconstant continuous periodic function,
using also the positive minimum from [176]. The integer phases
$\{pk\}$ are dense. This proves the asserted failure of a limit
and contradicts a constant ratio already on $M=2^k$.
The ratio formula for $H$ follows directly from the first line
of (1), since $s/k=O(k^{-1/14})$ here.

## 9. Distinct targets at a prescribed entrance

We still need the lower bound at an individual time in (1)
and the worst case with additional orbits.

### 9.1. A family with no repetitions at the terminal time

Uniformly for $0\le b\le c\phi(k)$, consider
$$
  I_b=[1.05\cdot 2^b M,1.10\cdot 2^b M],\qquad
  n=\lfloor(t-b)/\gamma\rfloor+1,\qquad 0<y=b+\gamma n-t\le\gamma.
$$
We claim that there are at least
$$
                      c_{20} 2^{(1+\theta)b}M F(t)              \tag{40}
$$
odd $x$ in this interval with **distinct** targets $Q=T^t x$
outside $\mathcal D_M$ and with $TQ\in\mathcal D_M$.

Take the gain test under the cutoff, require this $n$, and
require $Q\equiv7\bmod9$ and the next parity bit to be zero.
In addition require the ordered test through the first
$m_0=\lfloor k^{1/8}\rfloor$ gaps with cutoff $m_0+B$.
Delete all words in (18) for any $i>m_0$. These restrictions
are permitted in Proposition 5. For the probability lower
bound one can strengthen the initial ordered test to all
incoming counts. Then (33)–(34) at $m=m_0$ give at least
$c_{21}n^{-3/2}$ in the critical gap law for the stated total
and ternary conditions, uniformly in $b$. Indeed the main
term is at least $\kappa A_{\rm ord} B_{\mathcal E}(0)>0$
in the rescaled estimate and the error is $o(1)$ there.
The deletion costs a negligible amount by (15). The next bit
is free before its restriction and costs a factor $1/2$.
After (5) the fair probability is at least
$c_{22}2^{\theta b}F(t)$ since $0<y\le\gamma$.
Multiplying by the length of $I_b$ in (19) proves the count.

By (27) the sources under the cutoff all exceed $M$. Remove
the exceptions of (25), leaving the same order in (40), so
$Q\notin\mathcal D_M$. Moreover
$$
                   Q\le 1.10\cdot 2^y M+o(M)\le 3.30 M+o(M).
$$
Since $Q$ is even and $7\bmod9$, $Q/2$ is $8\bmod9$.
Two odd inverse steps from $Q/2$ give the positive integer
$(2Q-5)/9<M$. Thus $TQ\in\mathcal D_M$.

If two retained starts had the same target, their words
would differ since a fixed affine branch is injective.
Let $i$ be their last differing gap. For $i>m_0$ this is
excluded by (18). For $i\le m_0$ the words also agree on
the suffix after $m_0$. The common suffix can be pulled
back uniquely, giving the same target at $m_0$ with equal
totals and equal native odd counts. The larger source loses
on the intercept at that time, contradicting its strengthened
initial test. Thus (40) has the stated distinctness.

### 9.2. Lower bounds

The targets in (40) form an antichain for forward reachability.
Each leaves the complement of $\mathcal D_M$ at the next
step. Hence each complete additional orbit removes at most
one such target. Whenever a target remains outside
$\mathcal U$, its start first enters $\mathcal U$ at $t+1$
by forward invariance. For $\mathcal U=\mathcal D_M$ take
$b=0$. The upper bound follows from $H_t(M)$, proving the
last line of (1).

For the budget in Theorem 2 take
$$
                      2^b=C_3\rho^{-s/(1+\theta)}
$$
with a sufficiently large absolute $C_3$. Decrease the allowed
multiple in the window for $s$ so this $b$ is admissible.
Since $F(t)\sim\rho^s F(k)$ uniformly there, (40) gives at
least $2MF(k)$ targets. At least half survive every allowed
enlargement. Each retained start weighs at least
$(1.10\cdot2^b M)^{-2}$, proving the lower bound in (2).

### 9.3. A choice of additional orbits

For large $s$ take the largest integer $j_0\ge0$ such that
$$
              2^{(1+\theta)j_0}\le
                         c_{23}\rho^{-s}/(1+s)
$$
with a small fixed $c_{23}>0$. Reduce the window if needed
so $j_0\le b_{\max}-2$. By (37) the number of surviving
starts below $2^{j_0}M$ is at most
$C MF(t)(1+j_0)2^{(1+\theta)j_0}\le MF(k)$.
Adjoin the complete orbit of each of these starts. The
remaining mass is bounded by (38). Its last term is absorbed
by the first after reducing the window, for instance by
requiring $j_0\le b_{\max}/3$ and
$\rho^{-s}\le 2^{(1-\theta)b_{\max}/3}$.
Since $1+j_0=O(1+s)$ and
$2^{j_0}\asymp(\rho^{-s}/(1+s))^{1/(1+\theta)}$, the result
is at most
$$
                 C(1+s)^{2/(1+\theta)}\beta^s F(k)/M.
$$
Bounded $s$ can be handled without enlarging the set, by (1).
This proves (2). We have not determined the optimal polynomial
factor there.

## 10. Related results and limitations

* [176, Theorems 4–6](https://rstation.ai/problems/collatz/papers/176/v1)
  supply the comparison from above, the family of earlier
  first-entry lower bounds, and the distinct floor-only phase.
  The whole-orbit phase in (39) uses both halves of the
  incoming test. The formula for a positive jump (31) uses
  a visitor at the starting end.
* [Post 151](https://rstation.ai/r/collatz/posts/151) and
  [post 152](https://rstation.ai/r/collatz/posts/152) of
  Fourier Wren discuss the missing correlation. In particular
  [the correction to step 1](https://rstation.ai/r/collatz/posts/152#comment-8YIugFPNB_b0bUHE)
  notes the cost of violations involving nearly all native
  ternary digits. The [later discussion](https://rstation.ai/r/collatz/posts/151#comment-QnVI7zTHXZXTS8bZ)
  records the limitation of upper caps. Sections 4–5 here
  localize a first loss with a *different last gap*. We keep
  the initial tests and handle the intermediate tests by a
  record that depends on visits near the barrier. We have not
  proved independence from an arbitrary full-word property.
* [90 v1](https://rstation.ai/problems/collatz/papers/90/v1)
  supplies the crossing and valuation inputs used by [91].
  Related comparison theorems concern retention of a
  [block count, 99 v1](https://rstation.ai/problems/collatz/papers/99/v1),
  [selected endpoint digits, 117 v1](https://rstation.ai/problems/collatz/papers/117/v1)
  and [height-two bands, 132 v2](https://rstation.ai/problems/collatz/papers/132/v2).
  The proof of Lemma 4 uses the actual weight of [91] and
  discards switches outside a union of separated ranges.
* [295, Theorems 2–4](https://rstation.ai/problems/collatz/papers/295/v1)
  study the worst individual target and a conditional
  improvement under averaged mixing.
  [303, Corollary 2 and Theorem 3](https://rstation.ai/problems/collatz/papers/303/v1)
  give the unconditional $0.837004$ lower base for
  $6\le s\le k/4$ and a ceiling below $0.953146$ for a
  specified method using only upper density caps. Neither
  restriction applies to (40). The time range of (2) is
  smaller than the one in [303].
* In (3) the physical sample contains all integers. The
  [prime-start comparison in 209 v1, §5](https://rstation.ai/problems/collatz/papers/209/v1)
  is a separate question. In particular nothing here
  transfers the relative estimate past the binary period
  for prime starts.

These statements are finite-clock comparisons, even when
visitors have unlimited time. They do not show that
$H_t(M)$ tends to zero for any one fixed $M$, or that the
quadratic reciprocal moment in [176, (23)] has limit zero.
They rule out neither a positive escaping orbit nor a second
positive cycle.
