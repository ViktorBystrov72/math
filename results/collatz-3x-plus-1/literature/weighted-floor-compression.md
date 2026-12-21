# Weighted Collatz minima and first meetings at equal odd depth

21 December 2026 · Research manuscript

We use the binary fourth moments in [Tilted energy](../tilted-energy.md)
(TE) to bound the reciprocal mass of starts whose first few iterates all
exceed the same absolute floor. The key change is to let the starting
interval grow with the distance above the floor and spend the extra
bits **before** the three equal-height pieces. This gives a convergent
sum over starting sizes even with reciprocal powers as low as $1.32$.

The second application uses the labels of the companion
[first meeting paper](first-meeting-weights.md).
The result holds simultaneously for every
phase of any one escaping orbit and all periodic points. We include a
bound on the total contribution from first arrivals with a small excess
in the number of divisions by two.

## 1. Statements

Use $T(2x)=x$, $T(2x+1)=3x+2$. Write $J_i$ for the number of odd
inputs in the first $i$ steps, $\gamma=\log_2 3$, $U_i=\gamma J_i-i$,
and $Sx=\operatorname{oddpart}(3x+1)$ on the positive odd integers
$\mathcal O$. All logarithms are binary unless indicated otherwise.
The ordinary map takes one extra step on each odd input of $T$. The
values omitted by $S$ between odd states are at least the next odd
value. Thus recurrence and escape to infinity agree for the three
maps, with the clocks changed as indicated.

Put
$$
 \alpha=\frac{18749}{20000}=0.93745,\qquad
 L_k=\lceil 7k/4\rceil,\quad \ell_k=\lceil 49k/32\rceil .
$$

**Theorem 1.** For every fixed $s\ge33/25$ and integer $k\ge1$,
$$
 F_{L_k,s}(2^k):=
 \sum_{\substack{x\ge1\\ T^i x>2^k\ (0\le i\le L_k)}} x^{-s}
                \ll_s 2^{(0.9374496-s)k}.                       \tag{1}
$$
Consequently, with $m(x)=\min_{0\le i\le L_{\lfloor\log x\rfloor}}T^i x$,
$$
                   \sum_{x\ge1}\frac{m(x)^{s-\alpha}}{x^s}<\infty.
                                                                    \tag{2}
$$
In particular the exponent on the minimum at $s=2$ is $1.06255$.
The same estimate holds with the all-time minimum.

**Theorem 2.** Let $V\subseteq\mathcal O$ be any set on which $S^j$ is
injective for each $j\ge0$. For a positive odd $x$, if $S^j x=S^j v$
for some $j\ge0$ and $v\in V$, give it the label $(v,j)$ at the earliest
such depth. Once one meeting has occurred, all later ones are with
the same $v$ by injectivity. Give no label to a start without a
meeting. Write
$$
             m_{v,j}(s)=\sum_{x\ {\rm with\ label}\ (v,j)}x^{-s}.
$$
For all $s\ge33/25$,
$$
                 \sum_{v\in V}\sum_{j\ge0}
                              m_{v,j}(s)^{\alpha/s}\ll_s 1.       \tag{3}
$$
The bound is uniform in $V$. At $s=2$ the exponent in (3) is
$18749/40000=0.468725$. One may take $V$ to contain all odd states of a
nonrepeating orbit together with all positive odd periodic points.
The hypothesis also permits distinct trajectories to meet at
**different** depths.

Both theorems use the arithmetic separation of
[Tilted compression, §3](../tilted-compression.md) (TC). Its original
qualitative version suffices, with ineffective constants. The
[effective separation lemma](effective-grid-separation.md), using the
external effective subspace theorem of Alpöge, Anonymous and Claude,
gives computable constants. No new enumeration of starting values,
parity words or candidate cycles is needed.

## 2. Prefixes with a variable lower barrier

Fix $\delta=10^{-5}$. For an integer $0\le b\le k/5$, take any interval
of at most $2^{k+b}$ consecutive nonnegative integers. Write
$L_{k,b}=\ell_k+b$ and $F=\log(7797/3125)<33/25$. The last comparison is
equivalent to $7797^{25}<2^{33}3125^{25}$. We claim that
$$
 \#\{x: U_i(x)\ge-b-\delta k\quad(0\le i\le L_{k,b})\}
          \ll 2^{0.9374496 k+F b}.                               \tag{4}
$$
The implied constant does not depend on $b$ or the location of the
interval. Work with sufficiently large $k$.

Put $k'=k+b$, $u=b+\lceil 2\delta k\rceil$. On $[u,k']$, interpolate
$J$ linearly. Use the three equal-height pieces of TE §3.2 with
height
$$
 H(l,e)=\gamma J_e-l-\min_{l\le i\le e} U_i .
$$
For completeness, for fixed $e$ this is continuous and strictly
increasing as $l$ moves left, and lies between $e-l$ and $\gamma(e-l)$.
Extend $J$ constantly to the left of $u$. From $k'$ step left three
times by a prescribed height. The final location varies continuously
from $k'$ to arbitrarily far left as the height increases, and so it
reaches $u$. Round both inner cuts to integers. This changes the three
heights by $O(1)$ since the interpolations have bounded slopes. For
integer endpoints one may take the minimizing index to be integral.

For the rounded pieces define
$$
 q=\left\lceil\max H(l,e)+\delta k/4\right\rceil,\qquad K=k'+q .
$$
The three heights are all $q-\delta k/4+O(1)$. In particular
$$
       (1-2\delta)k/3-O(1)\le q\le \gamma k/3+\delta k/4+O(1)
                          <0.529 k .                            \tag{5}
$$
Thus $K\le L_{k,b}\le L_k$ and $K\le 2k$. On each piece,
$$
 \gamma J_e-H(l,e)=l+\min_{l\le i\le e} U_i
                 \ge u-b-\delta k\ge\delta k .
$$
We also have $K-l\ge q$, and hence
$$
        H(l,e)+\delta k/4\le\min(q,K-l,\gamma J_e).              \tag{6}
$$
The fourth piece is $[k',K)$. It requires no margin. The fixed
barrier in TE is used here only through (6) and
$\gamma J_K\ge K-b-\delta k$.

Use TE §§1–2 with block length 18. To avoid ambiguity let
$$
 z=4672/3125,\qquad \tau=15/64,\quad r=\log_3 z,\qquad
 B_0=\log D_{18}(z),\quad
 M_0=\max\{B_0+\tau,\log D_{18}(z3^\tau)\}.
$$
Here $D_{18}$ is the block price in TE (6).
The exterior price per bit is $F=\log(1+z)$.
For fixed $k,b$ there are only polynomially many choices of $K$, the
integer cuts, one minimizing index on each piece and all counts $J$
at these indices and endpoints. Group by them. A parity word of length
$K$ gives at most one start in the given interval. After normalization
by $2^K$ the possible source residues lie in an arc of length $2^{-q}$,
exactly the condition used by TE (4)–(5). There is no factor for
the possible later continuations to $L_{k,b}$.

Here are the terms in the count. Weight ones by $z$ except on the
suffix of each of the first three pieces after its minimizing cut
$t$, where they have weight $z3^\tau$. For each piece the segment
$[l,t)$ has price $B_0$ per bit and $[t,e)$ has price at most $M_0$.
Subtracting $\tau\gamma(J_e-J_t)$ from this log price is the same as
subtracting $\tau H(l,e)$ and adding $\tau(t-l)$, since
$H(l,e)=t-l+\gamma(J_e-J_t)$. Thus the piece costs at most
$(e-l)M_0-\tau H(l,e)+O(1)$. The last piece costs $qB_0+O(1)$.
Sum the exterior bits with weight $z$, and remove the factor
$z^{J_K}$ using the bound on $\gamma J_K$. The result for one group is
$$
 \begin{aligned}
     &(k'-u)M_0+u F+qB_0-r(K-b-\delta k)
                                  -\tau\sum H(l,e)+O(1)\\
     &\quad\le F b+(M_0-r)k+(B_0-r-3\tau)q\\
     &\qquad\quad+\delta k\big(r+3\tau/4+2(1/4-\tau)\big)+O(1).
 \end{aligned}                                                    \tag{7}
$$
For the exterior correction use $F-M_0\le 1/4-\tau$ by
Cauchy–Schwarz in TE (6). Notably the $b$ in the barrier cancels
the $b$ in the length inside the factor involving $r$.

The second row of the [certified table in TE §4](../tilted-energy.md)
gives $B_0\le1.0691381248$, $M_0\le1.3035131248$ and
$r\ge0.3660554014$. Also $r<0.37$ by $z^{100}<3^{37}$.
The coefficient of $q$ is at most $-0.0000422766$. Keeping it with
the **lower** bound in (5), the coefficient of $k$ in (7) is at most
$$
 \begin{aligned}
  1.3035131248-0.3660554014
  &-0.0000422766(1-2\delta)/3\\
  &+\delta(0.37+3\tau/4+2(1/4-\tau))<0.93744941 .
 \end{aligned}
$$
The gap to $0.9374496$ absorbs the polynomial number of groups.
This proves (4). Relative to TE the horizon is longer, so this
comparison does not replace the shorter-deadline results.

With AAC one can take constant 1 in (4) once $k\ge k_*$
from [effective separation, Corollary 2](effective-grid-separation.md).
Indeed, $K\le2k$ and (6) is the stated margin, with $m=K-l$ and
$n=J_e$. Each endpoint rounding changes a height by at most $\gamma$.
Hence the heights are within 10 of $q-\delta k/4$, and
$q\ge(1-2\delta)k/3-1$ since the lengths add to $k'-u$.
The upper bound in (5) follows with an additive 5 before the
comparison to $0.529k$. The seven incomplete blocks, the rounding
of the grid sum and the number of groups are bounded just as in
[the common-time proof, §4](effective-grid-separation.md). The
additional $b$ is fixed. The total error, including the height
and endpoint roundings, is at most $240+32\log(2k+1)$ bits, less
than $10^{-7}k$ for $k\ge 2^{40}$. With this choice the implied
constant for (8) below can be taken to be $2^{k_*+1}$.

## 3. Absolute floors

Consider sources $2^{k+b}\le x<2^{k+b+1}$ with all values above
$2^k$ up to $L_k$. At every $i\le L_k$,
$$
             2^k<T^i x\le x\,2^{U_i}\exp(L_k/(3\cdot2^k)).
$$
Thus $U_i\ge-b-2$ for large $k$. For $b\le k/5$ we can apply (4).
Multiplying by $2^{-s(k+b)}$ and summing gives
$O_s(2^{(0.9374496-s)k})$, since $F<s$. For $b>k/5$ use the
unrestricted series above $2^{6k/5}$, costing
$O_s(2^{6(1-s)k/5})$. Here $6(1-s)/5+s\le0.936$.
This proves (1). If $m(x)>2^k$, then $x>2^k$ and its deadline is at
least $L_k$. Splitting $m(x)$ into dyadic ranges now gives (2) by
a convergent geometric series with ratio $2^{0.9374496-\alpha}$.
The estimates also hold after restricting to odd starts.

## 4. A common time for the labels

With $b=0$, (4) gives the following version of the common-time argument
of TE §5. For an interval of length at most $2^k$ and any integer
$h\ge400000k$, the number of pairs $(T^h x,J_h(x))$ is
$$
                            \ll 2^{0.9374496 k}.                 \tag{8}
$$
Indeed, count the starts satisfying the barrier directly. Group the
others by the first $i\le \ell_k$ at which $U_i<-\delta k$, and by $J_i$.
On one group the multiplier is fixed and less than $2^{-\delta k}$.
The additive part is between 0 and $(3/2)^i-1$ by induction on the
two branches. The images fit in an interval of at most
$$
           2^{k-\delta k}+(3/2)^{\ell_k}+2
                    \le 2^{k'},\qquad k'=\lfloor(1-\delta/2)k\rfloor
$$
integers for large $k$, since $(49/32)\log(3/2)<1-\delta/2$.
We have $h-i\ge400000k'$. For the induction on $k$ the contribution
of the $O(k^2)$ groups together is at most half the proposed bound
for large $k$. Enlarge the constant for the direct term and the
finite initial range. This proves (8) uniformly in $h$.

Every odd $x$ that visits $[1,2^k]$ by time $L_k$ has
$y=S^n x\le2^k$ at some $n\le L_k$. In fact if $T^i x\le2^k$,
then $n=J_i(x)$ works, since $S^n x=\operatorname{oddpart}(T^i x)$.
Apply (8) to $y\in[1,2^k]$ at time $h=400000k$. Given $n$ and the
pair in (8) we know the depth $d=n+J_h(y)$ and the odd endpoint
$S^d x=\operatorname{oddpart}(T^h y)$. All starts in this group that
have a first meeting by depth $d$ have the same target $v$ by
injectivity on $V$. Only $d+1$ meeting times are possible. Beyond
$d$ there is one common future, hence at most one additional first
meeting label. Thus at most $O(k^2 2^{0.9374496 k})$ labels account
for **every** start with a label that visits the floor by the deadline.

The total mass of all other labels is bounded by (1). It follows that
$$
       \#\{(v,j):m_{v,j}(s)>2^{-sk}\}
                    \ll_s (1+k)^2 2^{0.9374496 k}.                \tag{9}
$$
Apply this to the ranges $(2^{-s(k+1)},2^{-sk}]$ and multiply by
$2^{-\alpha k}$. The sum converges. The finitely many labels of mass
above 1 are harmless by $\sum_{x\ge1}x^{-s}<\infty$. This proves (3).

### 4.1. Moving targets and multiple predecessors

As in the [companion paper](first-meeting-weights.md), one may
prescribe a different target set $E_j\subseteq\mathcal O$ at each
$j\ge0$. The label $(j,y)$ of $x$ now records the first $j$ with
$S^j x=y\in E_j$. If every $S^r$ is injective on each $E_j$, (3)
holds for these labels with the same uniform bound. At each $j\le d$
the known value of $S^d x$ determines at most one possible $y\in E_j$.
The targets may differ between depths. For $j>d$ there is only one
possible first label along the common future if there were no previous hits.

In fact, give each label a weight $0\le\omega(j,y)\le1$. Suppose that
for some $C,B\ge0$ and all $j,r\ge0$,
$$
       \sup_{z\in\mathcal O}
        \sum_{\substack{y\in E_j\\ S^r y=z}}\omega(j,y)
                        \le C(1+j+r)^B .
$$
Then, writing $m_{j,y}(s)$ for the sum of $x^{-s}$ over the
corresponding first label,
$$
                 \sum_{j,y}\omega(j,y)m_{j,y}(s)^{\alpha/s}
                        \ll_{s,C,B}1 .
$$
Indeed the total weight of possible early labels in one group
is at most $C(d+1)^{B+1}$, and there is at most one unit of late
label weight. The other labels are still bounded via (1), since
the weights are at most one. The weighted analogue of (9) has
$(1+k)^{B+2}$ instead of $(1+k)^2$, which is summable against the
same geometric factor. For example, at each depth $j$ let $E_j$
be a union of at most $(1+j)^B$ sets, each with $S^r$ injective for
every $r\ge0$. Unit weights then work, even with no compatibility
between the target sets at different depths.

## 5. Consequence for one simple trajectory

For odd $v$ write
$$
 D_j(v)=\sum_{i<j}v_2(3S^iv+1),\qquad
 w_j(v)=\frac{3^j2^{-D_j(v)}}{S^jv}
       =\frac1v\prod_{i<j}\frac{3S^i v}{3S^i v+1}.
$$
Define
$$
 L_{j,s}(v)=\sum_{S^jx=S^jv}2^{s(D_j(v)-D_j(x))},
 \qquad \Delta_j L_s(v)=L_{j,s}(v)-L_{j-1,s}(v),\quad j\ge1.
$$
The sums converge since $w_j(x)\le1/x$. For $s=2$ this is the ratio
of total residue mass to the probability of the orbit's own inverse
word under gaps of probability $3\cdot4^{-g}$, in the
[notation for tilted Syracuse moments](tilted-entrance-moments.md).
Indeed each compatible inverse word at the positive odd endpoint
$z=S^jv$ starts with a step $z\mapsto(2^g z-1)/3$ when $j>0$.
Compatibility modulo $3^j$ makes this a positive odd integer in the
class of the remaining word modulo $3^{j-1}$. Iteration produces a
unique actual positive start with exactly those gaps. Conversely
the gaps of each such start, in reverse order, form a compatible
word. The word mass is $3^j4^{-D_j(x)}$. Old terms persist unchanged,
so for $v\in V$
$$
  w_j(v)^s\Delta_j L_s(v)
        =\sum_{x\ {\rm with\ label}\ (v,j)}w_j(x)^s
        \le m_{v,j}(s).                                          \tag{10}
$$
In particular (3) sums the left side to the power $\alpha/s$ over
**all** $v,j$, even beyond a return to a cycle.

For depths up to which $v,Sv,\dots,S^{j-1}v$ are distinct,
$w_j(v)\gg1/v$ with an absolute constant. To see this, the number of
these states in $[1,2^k]$ is at most $O(2^{0.9374496 k}+k)$ by (8).
Discard the last $400000k$ positions. The remaining states with one
common label in (8) have the same state after the same number of
odd steps within the simple segment, so coincide. Summing by octave
bounds the sum of reciprocals absolutely, and the product formula
for $w_j$ proves the assertion. Therefore
$$
 \sum_{v\in V} v^{-\alpha}
      \sum_{\substack{j\ge1\\v,Sv,\ldots,S^{j-1}v\ {\rm distinct}}}
                        (\Delta_j L_s(v))^{\alpha/s}\ll_s1.      \tag{11}
$$
For one nonrepeating $v$ all $j$ are included. For example, for each $a\in\mathbb R$ only
$O_s((v2^a)^\alpha)$ depths can have a new meeting with a source
$x$ satisfying $D_j(x)-D_j(v)\le a$, by retaining that term in
$\Delta_j L_s(v)$. The estimates impose no lower bound on how often
such meetings must occur.

## 6. Scope and previous work

* [Weaver 176 v1, §§5.1–5.3](https://rstation.ai/problems/collatz/papers/176/v1)
  treats the reciprocal-square mass, including the critical estimate
  at the binary horizon and an unspecified positive power saving
  beyond it. Formula (1) gives a specific exponent at a longer
  horizon and a range of powers. Our constants and the exponent use
  the earlier fourth-moment bounds, without rerunning their finite
  certificates.
* [Weaver 28 v3](https://rstation.ai/problems/collatz/papers/28/v3),
  [TC](../tilted-compression.md) and [TE](../tilted-energy.md)
  count labels at one common time. TE gives a power strictly below
  $15/16$ at its longer of two prefix deadlines, $\lceil43k/32\rceil$.
  The new term $F b$ in (7) handles starting intervals whose lengths
  are not fixed by the absolute floor. We keep the negative coefficient
  of the variable height in (7).
* The first meeting labels in (3) belong to the companion study of
  fractional Syracuse moments. Its elementary proof reaches
  $H_2(1/\log_2 3)/2$ at $s=2$ without arithmetic separation. The
  time of the first meeting differs from the time at which an odd
  endpoint first lies below $2\cdot3^j$. Applying (3) to that second
  partition would be unjustified.
* The argument supplies upper estimates on exceptional sources and
  first meetings. It does not rule out a single divergent positive
  orbit or an additional cycle.
