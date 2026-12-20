# Effective separation for the binary grids in Collatz source counts

20 December 2026 · Research note · [Source checks](2026-12-20.md)

The [interval argument](../tilted-compression.md) and the
[binary fourth-moment argument](../tilted-energy.md) use a
two-dimensional Subspace Theorem to rule out a nonzero difference
between two sums of word numerators. The original proof gives no last
exceptional height. We give an explicit height using the effective
Subspace Theorem of Alpöge, Anonymous and Claude (AAC). The height grows
very rapidly, but the estimate holds at **every** scale past that
height. The same lemma works when the required relative gap tends
slowly to zero.

The compression exponents, the placement of the four pieces, the
moment calculations and the induction on interval width belong to
the two linked manuscripts. We retain their numerical input as a
separate dependency and give bounds on the losses in the reduction.
No assertion here excludes an individual escaping orbit or an
additional positive cycle.

## 1. An integer inequality

All logarithms except $\ln$ are binary. For a nonzero integer pair
$(x,y)$ let $h=h(x,y)=\log(\max(|x|,|y|)/\gcd(|x|,|y|))$.
Use $|p|_p=1/p$. For every integer $t\ge1$ define

$$
 W(t)=5\cdot 2^{144^{76}\cdot 2^7(t+1)^6
                  (1+\lfloor\log(2(t+1))\rfloor)^7}.
$$

**Lemma 1 (using AAC).** For $xy(x-y)\ne0$ one has

$$
 \mathcal D(x,y):=|x-y|\min(|x|,|y|)\,|xy|_2\,|xy|_3
             \ge 2^{-\max\{W(t),\,h/(t+1)\}} .                  \tag{1}
$$

**Proof.** We always have $|xy|_2|xy|_3\ge1/|xy|$. Thus
$\mathcal D(x,y)\ge |x-y|/\max(|x|,|y|)\ge2^{-h}$, proving the
claim for $h\le W(t)$.

Take $h>W(t)$. At infinity take the two forms $X-Y$ and the coordinate
with smaller absolute value at the point. At both 2 and 3 use the
coordinate forms. These are bases, each row has height zero after
adjoining 1, and the product before normalization is $\mathcal D(x,y)$.
For the maximum norm the product of the three local norms is at least
$2^h$. Indeed, for the primitive point equality holds, and the common
integer factor $g$ contributes $g|g|_2|g|_3\ge1$.

If $\mathcal D(x,y)\le 2^{-h/(t+1)}$, the normalized product is at
most $2^{-(2+1/(t+1))h}$. Apply
[AAC in the rational case](effective-exponent-rotations.md#2-descent-through-a-single-point),
with dimension two, a list of six forms, field degree one,
discriminant one and parameter $t$. The multiplier `singleBound`
is $W(t)/5$. The remaining factor after division by $\ln 2$ is
$\log {\rm e}+\log 6<5$. Hence there is a nonzero integral relation
$ax+by=0$ with $h(a,b)\le4^2\cdot3^2\log{\rm e}<216$. But
$(a,b)$ is proportional to $(y,-x)$, of height $h>W(t)>216$.
This proves (1). $\square$

Here are the [statement and definitions](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L19-L81),
[bridge to the proof](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/EffectiveSubspaceProved.lean),
[theorem in the proof project](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/EffectiveSubspaceTheorem/EffectiveSubspace.lean#L16-L35)
and [external verification report](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/index.html#EffectiveSubspaceProved).
The statement file by itself contains a proof placeholder. We checked
the type and the linkage without rebuilding the project.

For example, (1) implies, uniformly in the pair as $h\to\infty$,

$$
  \log\mathcal D(x,y)\ge
       -O\left(h\frac{(\log\log h)^{7/6}}{(\log h)^{1/6}}\right).
$$

Indeed $\log W(t)=O(t^6\log^7(2t))$. Take $t$ the integer part of
a sufficiently small constant times
$(\log h)^{1/6}/(\log\log h)^{7/6}$, so that $W(t)\le\sqrt h$.

## 2. A uniform cutoff for a rounded source coordinate

Write $\gamma=\log 3$, $\delta=10^{-5}$,

$$
             k_*=2^{40}W(2^{24}).
$$

**Corollary 2.** Let $k\ge k_*$, $1\le K\le2k$, and let $q,m,n$
be integers with $0\le q\le m\le K$, $0\le n\le K$. Let $H\ge0$
satisfy

$$
             H+\delta k/4\le \min(q,m,\gamma n).                \tag{2}
$$

For $i=1,\ldots,4$ take integers $0\le B_i\le K2^H$, and set

$$
 R_i=[-3^{-n}B_i]_{2^m},\qquad G_i=\lfloor 2^q R_i/2^m\rfloor ,
$$

using the least nonnegative residue. For
$\Delta A=A_1+A_2-A_3-A_4$ one has

$$
               \Delta G\equiv0\pmod {2^q}
                    \quad\Longrightarrow\quad \Delta B=0 .     \tag{3}
$$

**Proof.** Write $\Delta G=l2^q$ and $U_i=(3^n R_i+B_i)/2^m$.
Rounding gives $|b|\le4\cdot2^{m-q}$ for $b=\Delta R-l2^m$. Put
$c=\Delta U-l3^n$. Then

$$
         x=2^m c,\quad y=3^n b,\quad
                 x-y=\Delta B,\quad |\Delta B|\le4K2^H .
$$

Suppose $\Delta B\ne0$. Neither coordinate can vanish since
$4K2^H<\min(2^m,3^n)$ by (2). From the bounds on $b$ and $\Delta B$
we have $h(x,y)\le8k$, using $m,n\le 2k$ and $\gamma<2$.
On the other hand

$$
 \mathcal D(x,y)\le|\Delta B|\,|b|2^{-m}
         \le16K\,2^{H-q}\le 2^{-\delta k/8}.
$$

For the last step $\log(32k)\le\delta k/8$ already at $k=2^{40}$
and the ratio to $k$ decreases thereafter. With $t=2^{24}$ we have
$W(t)\le k/2^{40}$ and $8/(t+1)<\delta/8$, contradicting (1).
$\square$

In [tilted compression, §3](../tilted-compression.md) and
[binary fourth moments, §1](../tilted-energy.md), take
$m=K-s$, $n=J_e$ and $H=H(s,e)$ on each of the pieces requiring
separation. In the latter paper the final piece instead lies on the
binary grid itself and needs just a congruence. The fourth moment
does not use (2) there.

## 3. Other signed sums in the literature

* [Weaver, 145 v1, Lemma 4](https://rstation.ai/problems/collatz/papers/145/v1)
  has $x=2^m a_0$, $y=3^n b_0$, $m,n\le C_1 K$, and
  $0<|x-y|\le2^p\exp(-\delta' K)$ with $2^m,3^n\ge2^p$.
  Its source bound $|b_0|\le L2^{m-p}$ gives
  $\mathcal D\le L\exp(-\delta'K)$. Both coordinates are nonzero.
  For the given coefficient bounds the height is at most
  $B K$ with $B=3C_1+1+\log^+ C_2$, where
  $\log^+ u=\max(0,\log u)$. Thus an effective sufficient condition
  for exclusion is to take $t+1>2B\ln 2/\delta'$ and
  $K>2(\ln^+L+W(t)\ln2)/\delta'$, with $\ln^+$ defined likewise.
* [rStation 266 v1, §§3.2–3.3 and Theorem 6](https://rstation.ai/problems/collatz/papers/266/v1)
  bounds the number of exceptional intervals and gives a finite-list
  guarantee. The locations are left open. Keep that paper's parameters
  and use $s\ge s_{\rm eff}$. In the notation of its three systems
  J11, R6-src and R6-end, take $(x,y)=(X_1,X_2)$ and $u=a c_0$.
  In each case the bounds in the first two steps of the proof of
  Theorem 1 give nonzero unequal coordinates, $h<6s$ and
  $\mathcal D\le4q^2s\,2^{-us}<2^{-3us/4}$. Explicitly,
  in J11 use $\min(|x|,|y|)\le2^{m+p}|a_1|$ and divide by
  $2^{m+p}3^{n+h'}$ at the finite places, where $h'$ denotes
  the ternary precision. For R6-src and R6-end divide by
  $2^m3^{n+h'}$ and use $|y|$ and $|x|$, respectively.
  Formula (1) excludes all three systems for **every** such $s$
  with $s>2W(t)/u$, $t=\lceil12/u\rceil$.
  This conclusion concerns their arithmetic separation input.
  Any other quantitative inputs and the deadlines in the applications
  require their own checks.

## 4. Consequences for the translated-interval bounds

Let $T(x)=x/2$ for even $x$ and $(3x+1)/2$ otherwise, $J_i$ the number
of odd inputs before time $i$, and $S_i=\gamma J_i-i$. The map skips
the even value $3x+1$ after an odd input. This skipped value exceeds
the input, so first descent below a prescribed lower barrier is
preserved. Each shortcut takes one or two ordinary steps.

We use the [moment calculation and rational prices, §§2–4](../tilted-energy.md)
with its [numerical certificate](../verify_tilted_energy.py).
The estimates below are implications using those prices. This note
does not re-evaluate the block convolution in the certificate.

**Corollary 3.** Put $L=\lceil ck\rceil$ and choose a row.

| $c$ | $\eta$ |
|---|---|
| $4/3$ | $469/500-10^{-6}$ |
| $43/32$ | $15/16-10^{-6}$ |

For $k\ge k_*$ and any interval $I$ of at most $2^k$ consecutive
nonnegative integers,

$$
  \#\{x\in I:S_i(x)\ge-\delta L\ (0\le i\le L)\}
                         \le 2^{\eta k}.                        \tag{4}
$$

For $k\ge0$ and every integer $h\ge400000 k$,

$$
  \#\{(T^h x,J_h(x)):x\in I\}
                         \le 2^{k_*+1}2^{\eta k}.               \tag{5}
$$

**Proof of (4).** Here are details of the uniform error bounds when
applying the cited formulas. The first three pieces are in $[0,k)$,
and the fourth is $[k,K)$, with $q=K-k$. A prescribed $K$-bit word
has at most one start in $I$, by the parity congruence modulo $2^K$.
For each of the first three pieces the numerator $B$ is a sum of at
most $K$ terms, each at most $2^H$ for the height in (2) of the
fourth-moment manuscript. Its spacing hypothesis (3) there is exactly
(2) here. Hence Corollary 2 supplies every needed integer equality.

For clarity, take the variables $z,\tau,v,r,B_0,M_0,F_0,u$ as in
§3 of that manuscript. Here $v=z3^\tau$, $r=\log_3 z$,
$B_0=\log D_{18}(z)$,
$M_0=\max(B_0+\tau,\log D_{18}(v))$, $F_0=\log(1+z)$,
and $u$ counts the exterior bits before $k$.
For a group with fixed integer cuts and counts the upper bound on
the log count, before the constant error, is

$$
      k M_0+u(F_0-M_0)+qB_0-r(K-\delta L)
                             -\tau\sum_{j=1}^3 H_j .           \tag{6}
$$

In that calculation there is a factor at most 6 from rounding the
source coordinates. There are at most seven parts with constant
weight, each with a final incomplete block of fewer than 18 bits.
For each such bit the fourth root of the unconstrained quadruple
mass is $1+w\le 2^{1/4}D_{18}(w)$, for either weight $w$.
This gives less than 40 bits of error in (6) altogether.
Summing over exterior bits already costs the term $uF_0$.
Grouping by $K$, the three integer triples of endpoints and cuts,
their odd counts, and the counts at $k,K$, even allowing a choice
of placement case, costs at most $(2k+1)^{32}$ groups.

For the short horizon, the first position is $\lceil2\delta k\rceil$.
The three greedy pieces have heights between $q-\delta k-\gamma$
and $q-\delta k$. They fit with at least one more bit to test
since $3(q-\delta k)+\lceil2\delta k\rceil\le k-\delta k+4$.
For the longer horizon the three pieces between that first position
and $k$ are initially chosen with equal interpolated heights, as in
§3.2. Rounding an endpoint by at most one changes the height by at
most $\gamma$ for a single endpoint change. This follows either from
the formula with the minimum of $S_i$, or from slopes in $[0,1]$ for
the interpolated odd count. Thus their integer heights differ by at
most 8. With $q_*=\lceil\max H_j+\delta k/4\rceil$ there are two cases.

* If $q_*\le L-k$, set $q=q_*$. Every height is between
  $q-\delta k/4-10$ and $q-\delta k/4$.
* If $q_*>L-k$, set $q=L-k$ and trim from the left when a height is
  too large. Each integer move decreases it by at most $\gamma$.
  The resulting heights lie in the same interval.

The first position of each piece in all cases is at least
$2\delta k$. This gives $s+\min S_i\ge2\delta k-\delta L\ge\delta k/4$
over that piece. Together with $s\le k$ and the height upper bound
this checks (2). All pieces have positive length by the lower bounds
on their heights. In the equal-height construction before trimming,
each length is at least $(k-\lceil2\delta k\rceil)/(3\gamma)$ before
rounding, so there is no ambiguity about their order.

Substituting these bounds in (6) gives the following three respective
upper bounds on the coefficient of $k$, with at most 200 further bits of
error per group. We use $M=\max(M_0,F_0)$ and $\rho=11/32$.

| Placement | Upper expression | Strict upper bound |
|---|---|---|
| Short | $\tfrac43(M-\tau)-(\tfrac43-2\delta)r+3\delta\tau$ | $0.937990$ |
| Equal heights | $M_0-(1-2\delta)r+\delta(3\tau+2(1/4-\tau))$ | $0.937473$ |
| Trimmed | $M-r+\rho(B_0-r-3\tau)+\delta((1+\rho)r+3\tau/4)$ | $0.937497$ |

For the first and last rows use $z=14823/10000$, $\tau=1/4$.
For the middle row take $z=4672/3125$, $\tau=15/64$,
$F_0-M_0\le 1/4-\tau$, and drop the negative term
$q(B_0-r-3\tau)$. These are the price tests (9)–(12) of
[binary fourth moments](../tilted-energy.md). To check the error
allowance, each height differs from its chosen upper endpoint by
at most 10, while the roundings in $u$, prescribed $q$ and $L$
where used cost at most one unit each. All the prices, $r$ and
$\tau$ have magnitude at most 3. The short and trimmed bounds
replace $M_0$ by $M$ on all $k-u$ nonexterior bits and then use
$F_0\le M$. Only the middle row uses the rounding bound on $u$.
For $k\ge k_*$ the total error
$240+32\log(2k+1)<10^{-6}k$ is absorbed by the displayed gaps.
This proves (4).

**Proof of (5).** Induct on $k$ uniformly over the translates and times.
The trivial count suffices for $k<k_*$. In the remaining case the
starts counted in (4) give at most $2^{\eta k}$ labels. For all other
starts fix the first violation time $i$ and $J_i$. The map to time
$i$ has common slope below $2^{-\delta L}$ and additive term between
0 and $(3/2)^i-1$, by induction on both branches. The image fits
in an interval of at most

$$
       2^{k-\delta L}+(3/2)^L+2\le2^{k'},
       \qquad k'=\lfloor(1-\delta/2)k\rfloor ,
$$

using $\log(3/2)<3/5$, $L\le(43/32)k+1$ and $k\ge2^{40}$.
Also $h-i\ge400000 k'$ because $L\le2k$. The pair at time $h-i$
from the image recovers the required pair by adding the fixed $J_i$.
There are at most $(2k+1)^2$ groups and
$(2k+1)^2 2^{-\eta\delta k/2}\le1/2$ for $k\ge2^{40}$.
Consequently the induction contributions use at most half of
the right side of (5). This proves the assertion.

**Scope of the transfer.** For $N$ consecutive positive starts,
$k=\lceil\log N\rceil$, at most $O(N^\eta)$ fail to fall strictly
below half the start by time $L$, with a computable constant.
For starts $x\ge 2^k$ and $k\ge k_*$ such failure implies
$1/2\le 2^{S_i}\exp(2L/(3x))$ for each $i\le L$, by multiplying
the branch equations. Thus $S_i\ge-2\ge-\delta L$ and (4) applies.
For smaller starts use the same argument on the dyadic shells with
their own shorter deadlines, summing a geometric series and counting
all starts below $2^{k_*}$ if necessary.

The estimate (5) also bounds the number of periodic points in $I$,
since $T^h$ is injective on their union. For the distinct states of
a single orbit one may discard at most $400000k$ transient points
just before entry into a cycle and use $h=400000k$ on the remainder.
To count different first-arrival triples to 1 (shortcut time, odd
count and ordinary time), allow at most $(h+1)^2$ early pairs.
For later arrivals the label in (5) determines the answer, including
nonarrival. This bounds how many answers there are, without deciding
which starts ever arrive. Further transfers involving a separate
irrationality or passage-law estimate retain the hypotheses and the
effectivity status of that estimate.

