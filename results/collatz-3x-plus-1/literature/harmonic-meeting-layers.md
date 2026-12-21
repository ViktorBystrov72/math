# Harmonic weights at first contact with positive Syracuse orbits

21 December 2026 · Research manuscript

We sum fractional powers of the **change** in the harmonic weight of
a first contact, simultaneously over the contact site, the odd clock
and the number of divisions by two. The comparison at the preceding
odd clock uses convolution in the division count with one independent
geometric letter. We also prove a bound for residue discrepancies in
which the interval, odd modulus and residue can be chosen separately
at each triple of indices. There is no cutoff on the contact time.

For one escaping orbit this gives a necessary condition on actual
first meetings at every offset, including a reciprocal first moment
with no size cutoff. The estimate keeps more information than the
known scalar profile of the orbit. The application to periodic
targets is separate. Neither application excludes the orbit type.

## 1. First contacts and the statements

Write $\mathcal O$ for the positive odd integers, $C(2x)=x$,
$C(2x+1)=6x+4$ and $T(2x)=x$, $T(2x+1)=3x+2$. For $x\in\mathcal O$
let
$$
 g(x)=v_2(3x+1),\quad Sx=(3x+1)2^{-g(x)},\quad
 D_r(x)=\sum_{i<r}g(S^ix),\quad \Omega_r(x)=3^r2^{-D_r(x)}.
$$
Thus $S^rx=T^{D_r(x)}x=C^{r+D_r(x)}x$. Between odd sites all
intermediate values are at least the next odd site. Initial even
runs are finite. Escape to infinity and eventual periodicity
therefore agree for the three maps. A positive orbit without
repetition leaves every finite set. Each odd cycle determines an
ordinary one, with $\{1\}$ giving $1,4,2$.

Take a forward invariant $V\subseteq\mathcal O$, meaning $S(V)\subseteq V$.
Assume first that $S$ is injective on $V$. This permits all odd
periodic points together with one forward ray in each escaping
component. A component consists of starts sharing a physical site
with arbitrary time offsets. The result also holds under
$$
  \sup_z\#\{y\in V:S^l y=z\}\le C_\epsilon 2^{\epsilon l}
                       \qquad(l\ge0,\ \epsilon>0).                \tag{1}
$$
For example the whole forward orbit of an arbitrary start satisfies
(1) with multiplicity at most $l+1$, allowing a preperiod and a cycle.
Indeed the transient part has no repetitions, and a cyclic site
has only one cyclic predecessor and at most $l$ possible transient
ancestors at depth $l$ on this orbit. The constants below are
uniform in $V$ under injectivity and may depend on (1) otherwise.

For $x\in\mathcal O$ let $F(x)=(y,r,s)$ at its first contact with $V$,
where $y=S^r x\in V$ and $s=D_r(x)$. Omit noncontacts. Write
$$
  W_{y,r,s}=3^r2^{-s}/y,\qquad
  L_{y,r,s}(I)=W_{y,r,s}\#\{x:F(x)=(y,r,s),\ x W_{y,r,s}\in I\}.
                                                                    \tag{2}
$$
Intervals here and throughout allow all endpoint conventions.
Use zero at negative clock values, let $\pi_1(g)=2^{-g}$ for
$g\ge1$ and zero otherwise, and put $\pi_k=\pi_1^{*k}$ with
$\pi_0$ unit mass at zero. The convolution is in $s$ only.
Write $|A|_{\rm int}=\sup_I|A(I)|$ for an interval function.

**Theorem 1.** For $a=0.9374496$ and $a<p<1$,
$$
 \boxed{\displaystyle
 \sum_{y\in V}\sum_{r,s\ge0}
   |L_{y,r,s}-(\pi_1*L_{y,r-1,\cdot})_s|_{\rm int}^p
                         \ll_p 1 .}                              \tag{3}
$$
In particular
$$
      \sum_{y\in V}\left(\sup_{r\ge0}
         \sum_{x:\, F(x)=(y,r,\cdot)}\frac1x\right)^p\ll_p 1.      \tag{4}
$$
The notation $(y,r,\cdot)$ allows any $s$. The same statements for
$p\ge1$ follow from these bounds. The comparison in (3) is with
the entire previous layer after adding one letter to its division
count. No independence is assumed on a positive integer trajectory.

**Theorem 2.** Fix $a<p<1$ and $A>0$. There is $\kappa>0$ such that
for $X\ge2$
$$
 \boxed{\displaystyle
 \sum_e\left[
   \sup_{\substack{I\subseteq[X,\infty),\ M\le X^\kappa\ {\rm odd}\\ b\bmod M}}
    \left|\sum_{\substack{x\in I\\F(x)=e}}
       \frac{M{\bf1}_{x\equiv b\bmod M}-1}{x}\right|
                       \right]^p\ll_{p,A}(\log X)^{-A}.}           \tag{5}
$$
Here $e$ ranges over the triples, $I$ is an interval, and $M$ is
a positive integer. The supremum lies **inside** the sum. The
result holds for every grouping of the triples into disjoint
families, even if the grouping depends on $X$. In particular it
holds for all classes of odd starts synchronized at equal odd depth
with equal division count. For this application use all cycles
and one ray per escaping component, so every odd start receives
a label. Two starts with the same label meet with those counts,
and equality of both counts persists at later odd steps. Thus
each synchronization class is a union of labels. Single labels
are finite. For infinite unions one may use bounded intervals
in (5), or use the convergent signed sums on unbounded intervals
as justified in §5.

With $I\subseteq[X,2X]$ one may replace $1/x$ by $1/X$ in (5).
This is an absolute estimate. It does not assert relative
equidistribution for a triple occupied by very few starts.

### 1.1. Inputs and comparisons

All results are deductions on paper. Here are the exact inputs
from the companion manuscripts.

* [Everywhere trace](../ternary-envelope.md), ET, (4), (6), (9)
  gives a marked inverse-word expansion with a free final letter.
  For the limiting law in §7 we also use ET (2), (10)–(13).
  The proof of the expansion uses the nonnegative estimate in
  [Tao, Proposition 7.3](https://doi.org/10.1017/fmp.2022.8),
  also in the [corrected arXiv version](https://arxiv.org/abs/1909.03562v7).
  The record parameter will be any sufficiently small positive
  rational, as allowed in ET §2.
* [Weighted minima](weighted-floor-compression.md), WM, (4) with
  $b=0$ and (8) give the two counts stated in (8) below. This uses
  [Tilted energy](../tilted-energy.md), including its numerical
  certificates, and the separation argument of
  [Tilted compression](../tilted-compression.md). We use their
  qualitative bounds. There is no claim of effective constants.
  Section 3 also gives a version with the exponent
  $h=H_2(1/\log_2 3)$ instead of $a$ that dispenses with these
  counting inputs.
* For (5) we use [Integer clocks](../integer-clocks.md), IC, (34a),
  which uses [Mixed moduli](../mixed-moduli.md), (12). For moduli
  $3^m\le(\log X)^B$ with fixed $B$ it suffices to use ET (14).
  The density identification in §7 uses
  [All dates](../all-dates.md), AD, (20) and
  [Rational restart](../rational-restart.md), RR, §6.

The scalar offset profile and its two end limits on an escaping
ray already appear in the manuscripts
[Persistent signed imbalance, (3)](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/escape-forces-a-persistent-signed-ternary-layer-imbalance/README.md)
and [Large signed imbalances, two sides of the elapsed clock](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/large-signed-first-hit-imbalances-track-bounded-sources/README.md).
The latter bounds the number of large signed first-hit deviations
uniformly over all targets, at each fixed threshold. The
[First contact entropy manuscript](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/first-contact-entropy-on-a-fixed-orbit/README.md)
controls the site distribution for a uniformly sampled odd octave.
[Harmonic weights at a deadline, §7](weighted-floor-stages.md)
bounds powers of the full first-label weights with a decreasing
factor on the starting octave. Its right-hand side is infinite
for the constant factor one. Equations (3)–(4) use no such factor.
The difference in (3) and the supremum in (4) are essential.
Related bounds for reciprocal powers above one are given in
[First meetings](first-meeting-weights.md).

IC (34a) controls the whole future after a cut in total variation
for a common modulus, residue and interval. Here (5) allows separate
tests on every first-contact triple and sums a power below one.
[Rank layers, §§6–7](../rank-layers.md) uses a different partition,
by the largest reachable power-of-two factor in a synchronization
class. We do not assume that all classes have finite rank.

## 2. Record expansion of a contact

Let $\gamma=\log_2 3$, choose a rational $0<\sigma<1-\gamma/2$,
and set $\beta=\gamma/(1-\sigma)$. For inverse letters
$g_1,\ldots,g_k$ put
$$
  t_i=\sum_{j=1}^i g_j,\qquad W_i=3^i2^{-t_i},\qquad
  B_i=\tfrac13\sum_{j=1}^i W_j.
$$
Here $B_0=t_0=0$, $W_0=1$. At a positive odd site $u$ the word
is legal if $B_k\equiv u\bmod 3^k$. Its inverse states
$z_i=(u-B_i)/W_i$ are positive odd integers. Indeed
$z_0=u$ and $3z_i+1=2^{g_i}z_{i-1}$, with divisibility forced at
each prefix by the congruence. Conversely reversing the forward
gaps of any $x$ with $S^k x=u$ gives such a word, with $z_k=x$.
Thus $\Omega_k(x)=W_k$, and $x W_k=u-B_k$.

Let $P_{r,s}(u,I)$ be the sum of $W_r$ for legal words with
$t_r=s,\ B_r\in I$. For $k\ge1$ define $F_{k,s}^{\,*}(u,I)$ by
the same sum with $t_i>\beta i$ for $1\le i<k$, leaving the
last letter free. Put $F_{0,s}^{\,*}=0$. These are ET's $P,F$.
We use the star to distinguish the latter from the contact label.
There are two useful bounds,
$$
 \begin{split}
 &\sum_{k\ge1,s\ge0}(1+k+s)^B
   \sup_{u,I}|F_{k,s}^{\,*}(u,I)
                -(\pi_1*F_{k-1,\cdot}^{\,*})_s(u,I)|<\infty
                    \qquad(B>0),\\
 &\sup_{k\ge1,u}\sum_s F_{k,s}^{\,*}(u,\mathbb R)<\infty .
 \end{split}                                                     \tag{6}
$$
Indeed ET (4) proves the first bound with the last letter also
restricted and the ordinary empty term at depth zero. The cost
of freeing the letter is $O_B((1+k)^{-B})$ for every $B$ by ET
(6), uniformly in $u$ after summation over $s$. This change is
supported on $s\le\beta k$, so placing the supremum over $u$
inside that sum costs at most $1+\beta k$. Convolution with
$\pi_1$ has all polynomial moments. Changing the empty term also
costs a finite amount. The second bound is ET (7).

At a site $w$ take every legal inverse prefix of depth $d\ge0$
for which
$$
 t_d-\beta d<t_i-\beta i\quad(0\le i<d),
 \qquad u=z_d\ \text{is prime to three}.                         \tag{7}
$$
For a legal word of length $m\ge1$ the minimum of
$t_i-\beta i$ on $0\le i<m$ is unique, since $\beta$ is irrational.
Its position is $d$ and the remaining $k=m-d\ge1$ letters are
exactly the free-last-letter family at $u$ in (6). The mark is
$B_d+W_d B'_k$ and the total is $t_d+t'_k$. This proves the
expansion ET (9). In forward order (7) says
$S^d u=w$ and $D_i(u)<\beta i$ for every $1\le i\le d$.

At a first contact $y$ in $r\ge1$ odd steps the preceding
odd state $w$ satisfies $w\notin V$, $Sw=y$. Conversely **every**
path ending at such a $w$ has avoided $V$ by forward invariance.
There are three disjoint parts of (2).

1. $r=0$ is the single start $y$.
2. $r=1$ uses each such $w$ as a single start.
3. $r\ge2$ uses (7) at $w$ followed in inverse order by the
   free segment of length $k\ge1$. Each prefix gives one start
   $u$ satisfying (7), with $F(u)=(y,d+1,D_d(u)+g(w))$.
   Denote the set of these $u$ by $\mathcal R$.

In part 3 a particular $u$ occurs at only one prefix in the
whole construction, since its first contact determines $y,d,w$
and its forward word is unique. A unit $w$ from part 2 can
also be the depth-zero prefix of part 3. The two uses account
for a bounded factor. In part 3 write $r_0=d+1$, $s_0=D_{r_0}(u)$
and $c_u=3^{r_0}2^{-s_0}/y$. At $(r,s)=(r_0+k,s_0+t)$ the
contribution from $u$ is exactly
$$
       c_u F_{k,t}^{\,*}(u,\{B:c_u(u-B)\in I\}).
$$
The affine map of the interval is fixed when $k,t$ vary.
In particular $c_u\le1/u$. More generally the weight in (2)
is comparable to $1/x$ by an absolute constant. The inputs up
to a first contact are distinct and
$$
     xW_{y,r,s}=\prod_{i<r}\frac{3S^ix}{3S^ix+1}.
$$
The sum of reciprocals over distinct inputs of any simple segment
is absolutely bounded. For a short proof see
[First meetings, §5 after (11)](first-meeting-weights.md), using
the reciprocal packing argument of
[Valbuena](https://doi.org/10.5281/zenodo.23025885).
Alternatively take $1/2<b<1/\gamma$. At most $2^{H_2(b)K}$
parity words of length $K$ have more than $bK$ ones. Each word
specifies one class modulo $2^K$ by lifting one bit at a time.
For the other inputs $x<2^K$ the state $T^K x$ is less than
$3^{bK}$ by the affine formula or the parity bijection and
$T^i x<3^{J_i(x)}$ for $x<2^i$. Here $J_i$ counts the odd
inputs of the first $i$ shortcuts. Apart from the final $K$
odd positions of the segment, the pair
$(J_K,\operatorname{oddpart}(T^K x))$ occurs at most once
for each set of distinct inputs. Dyadic summation proves the bound.

## 3. Counting the possible prefixes

For any interval of at most $2^K$ positive integers, $K\ge1$,
the two inputs from WM are
$$
 \begin{aligned}
 \#\{u:i-\gamma J_i(u)\le10^{-5}K,\ 0\le i\le L_K\}
                            &\ll 2^{aK},\\
 \#\{(T^H u,J_H(u)): u\text{ in the interval}\}
                            &\ll 2^{aK}\qquad(H\ge400000K),
 \quad L_K=\lceil49K/32\rceil .
 \end{aligned}                                                    \tag{8}
$$
The first count is also restricted to the interval. The sign in
the first condition agrees with WM (4) after reversing its $U$.

**Lemma 3.** Given $\epsilon>0$, for all sufficiently small fixed
rational $\sigma>0$ the number of distinct starts in parts 1 and
2 and of prefix starts in $\mathcal R$, combined in the octave
$[2^K,2^{K+1})$, is
$$
                         O_\epsilon(2^{(a+\epsilon)K}).           \tag{9}
$$

**Proof.** For $u\in V$ use the second count in (8) with $H=400000K$.
The pair determines $S^{J_H}u=\operatorname{oddpart}(T^H u)$,
so by (1) its multiplicity on $V$ is at most
$C_\eta 2^{400000\eta K}$. For $w$ in part 2,
$g(w)\le K+3$ so the pair determines the image of $y=Sw$
after $J_H-1$ steps. For each $y$ there are at most $K+3$ such
$w$ by the inverse formula. This proves the required count for
both parts on choosing $\eta$ small.

For $u\in\mathcal R$ first consider $D_d(u)\ge L_K$.
Before this time
$$
        i-\gamma J_i(u)\le \sigma i .
$$
Indeed if $j=J_i(u)>0$, then $i\le D_j(u)<\beta j$, and at
$i=0$ the weak inequality holds. This includes the time $D_d(u)$.
Taking $\sigma$ small enough gives the first count of (8).
Even an arbitrarily long first-contact time is charged just once.

In the other case $D_d(u)<L_K$ we have $w=S^du<2^{K+1+d}$
since $Sx\le2x$ for positive odds. Thus $g(w)\le K+d+3$,
so $D_{d+1}(u)\le H$. Fix the common-time pair, $d,D_d(u)$ and
$g(w)$, the latter three data costing only $O((1+K)^3)$ choices.
The pair determines $S^{J_H-d-1}y$, giving at most
$C_\eta2^{400000\eta K}$ choices for $y$. Now $w$ is fixed as well.

At fixed $t=D_d(u)$ and $w$, the identity
$$
       2^t w=3^d u+\sum_{i=0}^{d-1}3^{d-1-i}2^{D_i(u)}
$$
bounds the number of possible **integers** $u$ by
$$
       1+\tfrac13\sum_{i<d}2^{(\beta-\gamma)i}
                 \ll (1+K)2^{(\beta-\gamma)L_K}.
$$
Indeed the correction divided by $3^d$ lies between zero and
the displayed sum without the initial one, by (7). This step
prevents the count of short prefixes from costing one full inverse
tree per target. Choose $\sigma,\eta$ small enough that the losses
in the exponent total less than $\epsilon$, allowing also the
polynomial factors. This proves (9). $\square$

For later use associate an index $u$ to each of these entries,
retaining both uses mentioned in §2. If $a<p<1$, take
$\epsilon<(p-a)/2$. For some $\xi>0$,
$$
                  \sum_{u\ge Y}u^{-p}\ll_p Y^{-\xi}
                   \qquad(Y\ge1),                               \tag{10}
$$
where the sum is over the entries. This follows from (9) by
dyadic summation.

### 3.1. A version without the fourth-moment input

Here is a proof of (9) with $h=H_2(1/\gamma)$ in place of $a$.
Take a small $\delta>0$ such that
$H_2((1-\delta)/\gamma)<h+\epsilon/4$ and $(1-\delta)/\gamma>1/2$.
Use $L_K=K$, with barrier $\delta K$. The first count follows
directly from the final bit count and the parity bijection.
For the second count we claim $O_\epsilon(2^{(h+\epsilon/2)K})$
for $H\ge C_\delta K$. Group the remaining starts by the first
crossing $i\le K$ of $i-\gamma J_i>\delta K$ and by $J_i$.
On each group
$$
     T^i u=3^{J_i}2^{-i}u+B,\qquad 0\le B\le(3/2)^i-1.
$$
The second bound follows by induction with additive increment at
most $1/2$. Thus the images fit in an interval of at most $2^{K'}$
integers with $K'=\lceil(1-\delta)K\rceil+2$, decreasing $\delta$
if needed. For $K$ sufficiently large and $C_\delta\ge2/\delta$
we have $H-i\ge C_\delta K'$ and $K'<K$. Apply induction on $K$
to this interval, then restore the known initial odd count.
The polynomial cost of the groups times $2^{(h+\epsilon/2)(K'-K)}$
tends to zero. Increase the constant for the initial range.
This proves the claim. The proof of Lemma 3 now applies with
these bounds and a sufficiently large $C_\delta$. This variant
still uses ET for the analytic estimate. It needs no numerical
compression certificate.

## 4. Proof of the harmonic estimates

For a single entry of weight $c\le1/u$ in parts 1 and 2 the
difference in (3) consists of an atom and its convolution at the
next depth, costing at most $(1+\sum_g2^{-pg})c^p$.
For an entry of $\mathcal R$ the same difference is a translate
of the first line of (6) times $c_u$, tested on the fixed affine
image of an interval. The sum of the $p$-th powers of the suprema
in that line is finite. For instance each individual bound is
$O_B((1+k+s)^{-B})$ for every $B$, so take $B>2/p$.
By subadditivity of the $p$-th power and (10) this proves (3).

Let $L_{y,r}=\sum_s L_{y,r,s}(\mathbb R)$ and put $L_{y,-1}=0$.
As $\pi_1$ has mass one, (3) gives
$$
    \sum_{y\in V,\ r\ge0}|L_{y,r}-L_{y,r-1}|^p\ll_p1,\qquad
    \sum_y \left(\sum_{r\ge0}|L_{y,r}-L_{y,r-1}|\right)^p\ll_p1.
                                                                    \tag{11}
$$
Use the telescoping bound on the supremum in $r$ and
$1/x\ll W_{y,r,s}$ from §2 to obtain (4).

The first line of (6) is a bound in the norm of interval
discrepancy. With real marks retained this is weaker than the
total variation norm on signed measures. In the two discrete
clocks (3) does control a sum of absolute values.

## 5. Odd moduli with a separate test for each label

At a unit $u$ let $F_{k,t}^{\,*,M,b}$ impose the additional
condition $z_k\equiv b\bmod M$ in $F_{k,t}^{\,*}$.
We need the following extension of the free-letter case of ET (14).
Given $B>0$, for some $c_B>0$,
$$
 \sup_{\substack{u,I,b,\ M\ {\rm odd}\\ 1\le M\le2^{c_B k}}}
    |M F_{k,t}^{\,*,M,b}(u,I)-F_{k,t}^{\,*}(u,I)|
       \ll_B (1+k+t)^{-B}\qquad(k\ge1).                          \tag{12}
$$

**Proof of (12).** The unrestricted weight at total $t$ is at most
$3^k\pi_k(t)\le6^k(3/4)^t$ by the geometric moment at $4/3$.
This suffices for $t>20k$, with $c_B$ small. For $t\le20k$ we
may take $k$ large, since bounded $k$ cost only a fixed constant.
The free family has $t\ge\beta(k-1)+1$ and
$0\le B_k\le C_\sigma$, by the geometric series for the first
$k-1$ terms and $W_k\le(3/2)W_{k-1}$. Intersect the test with
$[0,C_\sigma]$ and use only these totals.

Choose a sufficiently small fixed $\epsilon>0$ and put
$m=\lfloor(1-\epsilon)k\rfloor,\ e=\lfloor(1-2\epsilon)k\rfloor$.
Keep the restrictions $t_i>\beta i$ only for $i\le m$.
The error in unshifted mass is exponentially small in $k$.
Here is the transport estimate. For a fixed suffix of length
$k-e$ and a fixed prefix total $v=t_e$, the admissible prefix
marks $B_e$ lie in a bounded interval and in one residue modulo
$3^k$, after subtracting the fixed suffix contribution
$3^e2^{-v}B'_{k-e}$. The integers $2^v B_e$ are distinct by
the fixed-total inverse-word identity (or successive recovery
of the last gap by subtracting $3^{e-1}$). Thus the sum of the
prefix weights $3^e2^{-v}$ is at most
$$
          3^e2^{-v}+C_\sigma 3^{e-k}\ll_\sigma 3^{e-k}.
$$
The last bound uses $v>\beta e$ and $\beta e\ge\gamma k$ by
the choice of $\epsilon$. Multiplying by the suffix weight now
costs at most a constant times the independent suffix probability.
There are at most $20k+1$ choices of $v$. A violation at
$m<i<k$ implies $t_i-t_e<\beta(i-e)$. Since $\beta<2$ and
$i-e\gg_\epsilon k$, a Chernoff bound and summation over $i$
give the asserted exponential error. This remains negligible
after multiplication by $M$ for sufficiently small $c_B$.

For the relaxed family the interval on $B_k=u-x3^k2^{-t}$
puts the starting odd integer $x$ in an interval of length
at most $C_\sigma Y$ with $Y=2^t3^{-k}\gg_\sigma2^{(\beta-\gamma)k}$.
Cut after $l=\lfloor\epsilon' k\rfloor$ shortcuts with
$0<\epsilon'<\min(\epsilon/2,(\beta-\gamma)/2)$. The label
$(\min(v_2(x),l),J_l,T^l x)$ determines whether $x$ is odd,
the endpoint at the prescribed time $t$, the total odd count
through that time and the last $m$ forward gaps whenever the
count is $k$. Indeed $J_l\le l<k-m$, so these last $m$ gaps
are entirely after the cut. The requirements
$T^t x=u,\ J_t=k$ specify exactly the odd endpoint after $k$
odd steps, since $u$ is odd. The last $m$ gaps specify the
retained inverse restrictions. Thus IC (34a) applies to the
relaxed indicator. After division by $Y$ the error is
$$
            O_B\left(l^{-B}+M2^l/Y\right)
$$
for $M\le\exp(c'_B l)$. Adjust $c_B$ again. This proves (12).
For the smaller range $M=3^m\le (1+k)^D$ the same estimate follows
from ET (14) for $t\le20k$ and the preceding tail estimate, with
constants allowed to depend on $D$. $\square$

**From (12) to (5).** First use the constant weight $W_{y,r,s}$
in place of $1/x$. Every test interval on $x$ becomes an interval
on $x W_{y,r,s}$. In the contribution of a fixed entry from part 3
of §2 this is an interval on the free mark $B_k$. Put
$K=\log_2 X$. Consider entries $u\ge\sqrt X$ first. For a free
segment the unrestricted bound
$$
  F_{k,t}^{\,*}(u,\mathbb R)\le
       \min\big(C_\sigma,6^k(3/4)^t\big)
$$
alone would not sum over $k$. Here one must also use (12).
For $k\ge c K$ with a fixed small $c>0$ it gives a summable bound
after taking $p$-th powers if $\kappa\le c c_B$ and $Bp>2$.
For $1\le k<cK$ the unrestricted bound costs
$O_p((1+K)^2 X^{\kappa p})$ after multiplication by $M+1$ and
summation over $k,t$ in the $p$-th power. The isolated entries
in parts 1 and 2 cost at most $O(X^{\kappa p})$ times their
weight to the power $p$. Including the factors $c_u^p\le u^{-p}$
and using (10), these terms are exponentially small in $K$ on
choosing also $\kappa p<\xi/4$.

For $u<\sqrt X$ the isolated entries give nothing. At $k\ge c K$
use (12) and the full sum in (10), giving
$O_{B,p,c}((1+K)^{2-Bp})$ for $Bp>2$. Choose $B$ sufficiently large.
If $k<cK$ then every contributing word has
$$
           X\le x=(u-B_k)2^t3^{-k}\le \sqrt X\,2^t ,
$$
so $t\ge K/2$. The bound $(M+1)6^k(3/4)^t$ gives an exponentially
small sum for $c$ small enough and then $\kappa$ small enough.
This proves the constant-weight assertion, by subadditivity over
the entries of the expansion. For $M=3^m\le(\log X)^D$ the
polynomial range of (12) suffices whenever $k\ge cK$, with a
slightly larger exponent depending on $D$. For smaller $k$ we
used only a trivial bound on the congruence factor.

At a fixed triple all starts satisfy $c_0\le x W_{y,r,s}\le1$
for an absolute $c_0>0$. Multiplying the summands by
$1/(x W_{y,r,s})$ is partial summation with a bounded decreasing
factor on this range. Thus the cost is at most a fixed multiple
of the interval supremum. This proves (5). On $[X,2X]$ a second
partial summation with $x/X$ yields the octave version. Grouping
the triples costs nothing by the triangle inequality and
subadditivity. For a fixed modulus and residue, (5) on bounded
intervals with left endpoint tending to infinity makes every
grouped signed sum Cauchy, justifying also the stated convention
on unbounded intervals.

## 6. An arbitrary target and the cyclic case

For an odd target $z$ write $\tau_z(x)$ for its first hit,
including time zero. Define the signed first-hit weight
$$
 B_r(z)=\sum_{\tau_z(x)=r}\Omega_r(x)
       \big({\bf1}_{x\equiv2\bmod3}-{\bf1}_{3\mid x}\big).
$$
Then we have the uniform bound
$$
        \sup_{z\in\mathcal O}\sum_{r\ge0}
                        |B_r(z)/z|^p\ll_p1
                        \qquad(a<p<1).                          \tag{13}
$$
In particular at most $C_p\epsilon^{-p}$ depths for any one target
have normalized absolute signed weight exceeding $\epsilon>0$.
The first-hit condition here excludes complete laps.

For the proof first use first contact with $V$ and the same sign
on the starting point. At $r\ge1$ every inverse parent of a start
in this layer is outside $V$ and gives a first contact at $r+1$.
The sum of the one-step weights of those parents is respectively
$0,1,2$ for the starting classes $0,1,2\bmod3$. Hence the signed
weight divided by $y$ is exactly $L_{y,r+1}-L_{y,r}$.
For $r=0$ the normalized signed weight has magnitude at most $1/y$.
Equations (10) and (11) prove the bound summed over **all**
contact sites in $V$ and all $r$.

If $z$ is nonperiodic, take its full forward orbit as $V$.
A path reaching $z$ cannot have touched a later site earlier,
so its first visit to $z$ is its first contact with $V$.
If $z$ is periodic, take the cycle as $V$. From each first contact
$y$ there is a unique remaining distance $l(y)$ to $z$ with
$0\le l(y)<P$, the least odd period. Shift the contact clock
by $l(y)$ and multiply the normalized signed weight by
$$
      y\Omega_{l(y)}(y)/z
                =\prod_{i<l(y)}\frac{3S^i y}{3S^i y+1}\le1 .
$$
Subadditivity proves (13) also in this case. It even proves the
sum of (13) over one chosen target in each distinct component.
For this purpose use the union of their forward orbits, whose multiplicity in
(1) is still at most $l+1$. The same grouping of triples proves
(5) for first visits to those chosen targets with both clocks.

For the full periodic set, repeated laps change the ordinary
reciprocal moment. Let
$$
       \rho_r(z)=\sum_{S^rx=z}\Omega_r(x)
                =3^r\mu_{1/2,r}(z),\qquad \rho_j=0\ (j<0),
$$
where the gap probabilities are $2^{-g}$ and $\mu_{1/2,r}$ is
the law of the inverse mark $B_r\bmod3^r$. This identity is the
inverse-word bijection of §2. Write $E(z)=\lim_r\rho_r(z)$.
The ordinary limit at odd integers is given by
[Weaver, 176 v1, Theorem 2](https://rstation.ai/problems/collatz/papers/176/v1)
and ET. It is positive on units and finite at positive integers
by ET and [Rational points, Theorem 1](../ternary-rationals.md).
For a periodic $z$ let $\lambda=\Omega_P(z)<1$, since the affine
term in a lap is positive. The first-hit weight at depth $r$
divided by $z$ is
$$
        \frac{\rho_r(z)-\lambda\rho_{r-P}(z)}z
          \ \longrightarrow\ \frac{(1-\lambda)E(z)}z>0.          \tag{14}
$$
Here the subtracted paths are exactly those with an earlier
visit to $z$. Thus the sum of $1/x$ over that entire basin is
infinite. At any prescribed cyclic phase the same divergence
follows by taking the corresponding progression of $r$ modulo $P$.
This is compatible with (13), which bounds signed weights.
The same last-lap subtraction and fixed-target limits are used
in the cited work on signed imbalances. Equation (14) works
also on the known cycle and provides no exclusion of extra cycles.

## 7. One escaping component, with both time differences

Suppose $v$ is an escaping odd start prime to three. One can
always move one odd step to enforce this last condition.
Put $v_j=S^jv$ and $V=\{v_j:j\ge0\}$. For an odd start $x$
in its component $\mathcal C$ let
$$
     F(x)=(v_j,r,s),\qquad h(x)=r-j,\qquad t(x)=s-D_j(v).
$$
Here $h$ denotes an offset, unrelated to the entropy exponent
of §3.1. The two differences are unchanged at any later common
site. The offset is unique because distinct sites of the ray
never repeat. Define
$$
 G(x)=\lim_{m\to\infty}\Omega_m(x)/S^mx,\qquad
 U(x)=xG(x)\in[c_0,1].
$$
This limit is the decreasing product in §2 divided by $x$.
It is positive on the component by the same simple-path bound.
For $S^rx=v_j$,
$$
        G(x)=\Omega_r(x)G(v_j)
             =G(v)\,3^{h(x)}2^{-t(x)} .                          \tag{15}
$$
Thus at fixed offsets the weight is constant. This is the
reciprocal of the limiting corrected starting value $\Phi(x)$.

Use the array
$$
  A_{j,h,t}(I)=
       \sum_{\substack{x:\,F(x)=(v_j,j+h,D_j(v)+t)\\ U(x)\in I}}
                                      G(x),\qquad
  H_h=\sum_{j,t}A_{j,h,t}(\mathbb R).
$$
All sums over offsets or division differences extend over the
integers. A triple with impossible indices contributes zero.
By multiplying the mass and the mark in (2) by the same factor
$U(v_j)\le1$, (3) gives
$$
  \sum_{j,h,t}|A_{j,h,t}-(\pi_1*A_{j,h-1,\cdot})_t|_{\rm int}^p
       \ll_p1,\qquad
  \sum_j\left(\sup_h\sum_t A_{j,h,t}(\mathbb R)\right)^p\ll_p1 .
                                                                    \tag{16}
$$
The second bound also follows from (4). In particular all $H_h$
are finite and $\sum_h|H_h-H_{h-1}|^p\ll_p1$. The finite profiles
$H_{n,h}=G(v_n)\rho_{n+h}(v_n)$ are precisely the partial sums
over $j\le n$ by the first-contact partition. They converge
uniformly in $h$. Their first differences converge in the sum
of $p$-th powers over $h$ by the first bound in (16). The
normalization of the profile in the cited
[Persistent signed imbalance, (3)](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/escape-forces-a-persistent-signed-ternary-layer-imbalance/README.md)
is obtained by dividing both profiles by $U(v)$.

### 7.1. The first moment at a synchronous meeting

For $i,r\ge0$ let
$$
 E_{i,r}=\sum_{\substack{x\in\mathcal O:\ S^rx=S^rv_i\\
                  r=0\ {\rm or}\ S^{r-1}x\ne S^{r-1}v_i}}
                         2^{D_r(v_i)-D_r(x)},\qquad E_{i,-1}=0.
$$
An earlier physical contact at any other offset is impossible.
Indeed it would lead to the same site $v_{i+r}$ after a
different number of forward steps on the ray. Thus this sum
is over the first contacts $(v_{i+r},r,\cdot)$ and
$G(v_i)E_{i,r}=\sum_t A_{i+r,-i,t}(\mathbb R)$.
Equation (16) implies both
$$
 \begin{aligned}
 &\sum_{j\ge0}\left(\max_{0\le i\le j}
                      G(v_i) E_{i,j-i}\right)^p\ll_p1,\\
 &\sum_{i,r\ge0}
    |G(v_i)E_{i,r}-G(v_{i+1})E_{i+1,r-1}|^p\ll_p1 .             \tag{17}
 \end{aligned}
$$
In particular $\sum_{r\ge0}(E_{i,r}/v_i)^p\ll_p1$ uniformly in
$i$ and $v$, and this sum tends to zero along each fixed ray as
$i\to\infty$, by the tail of the first line. Since the new
partners at depth $r$ remain partners at every later depth,
$$
 \sum_{r\ge0} E_{i,r}
  =\lim_{n\to\infty}
       \sum_{S^nx=S^nv_i}2^{D_n(v_i)-D_n(x)}
  =H_{-i}/G(v_i)<\infty.                                         \tag{18}
$$
These are first-power estimates for the **actual excess** in
the number of divisions. For example, if $m_{i,r}$ is its
minimum over that first-meeting layer (infinity for an empty
layer), the first line of (17) also holds with $E_{i,r}$
replaced by $2^{-m_{i,r}}$. The condition is stronger than
bounding the shortest word alone. The first-contact conclusion
would fail on a cycle when the offset is only specified modulo
the period. Formula (14) explains the failure of (18) there.

For a fixed $i,r$ and fixed excess $d=D_r(x)-D_r(v_i)$ the
corresponding first meetings make up a single triple in (5).
Taking different $i\ge0$ and $r\ge0$ uses disjoint triples.
Thus (5) holds summed over **all** these $(i,r,d)$, including
the option of different odd progressions for each layer.

### 7.2. A joint limiting law

Let $P_y$ be the atomless measure in ET (2) in the inverse
coordinate $B$. This is the measure $\mu_y=h(y)F_y$ used in AD,
before the change from $B$ to $y-B$. Indeed [IC §7, (25)](../integer-clocks.md#7-the-atomless-terminal-correction)
gives the same limiting mass $W_i E(z_i)$ on each legal prefix.
The distribution of the limiting correction agrees by IC §7 and
ET (2). In particular it has mass $E(y)$ and
$$
 \sum_s\sup_I|P_{m,s}(y,I)-\pi_m(s)P_y(I)|\longrightarrow0
$$
at a fixed positive odd $y$. Define finite measures
$$
   K_j=G(v_j)\,(B\mapsto G(v_j)(v_j-B))_*P_{v_j},
       \quad K_{-1}=0,\quad D_j^*=K_j-K_{j-1}.                  \tag{19}
$$
The superscript distinguishes these measures from division counts.
Each $D_j^*$ is nonnegative. In fact the inverse law at $v_j$
with first letter $g(v_{j-1})$ for $j\ge1$ gives exactly $K_{j-1}$
after this change of coordinates, by the marked equation after
ET (13). Equivalently use the positive first-contact limits below.
The supports are in $[c_0,1]$ by §2 applied to nonperiodic targets.
All $K_j$ have bounded mass by $G(v_j)\le1/v_j$ and
$E(y)\ll y$ at nonperiodic targets
([Rational points, Theorem 1](../ternary-rationals.md)).
Put $K_\infty=\sum_jD_j^*$. Its mass is positive by $E(v)>0$.

Then
$$
 \boxed{\displaystyle
 \lim_{h\to+\infty}\sum_j
  \left(\sum_t\sup_I|A_{j,h,t}(I)-\pi_h(t)D_j^*(I)|\right)^p=0.} \tag{20}
$$
For $h\to-\infty$ the same conclusion holds with the comparison
array identically zero. For each fixed $j$ the full layer of
arrivals at $v_j$ in $j+h$ odd steps with total $D_j(v)+t$
is given by the corresponding $P$ with the scaling (19).
For $j\ge1$ subtract the layer at $v_{j-1}$ in $j-1+h$ steps
with total $D_{j-1}(v)+t$. These are precisely the paths through
an earlier site, because every earlier contact must pass through
$v_{j-1}$. The mark $U(x)$ and mass $G(x)$ agree in both rows.
The two fixed-site limits apply as $h\to+\infty$. For fixed
$j$ the $\ell^1$ distance of $\pi_{j+h}(D_j(v)+\cdot)$ from
$\pi_h$ tends to zero. Indeed a unit shift of $\pi_h$ costs twice
its maximum by unimodality, hence $O(h^{-1/2})$ by Stirling's
formula. Convolve with the fixed $\pi_j$ and shift by $D_j(v)$.
The same proof works for the previous row. This proves the
individual limits and positivity in (19). Domination by (16)
now proves (20), since $D_j^*(\mathbb R)$ is itself a limit of
the masses there. For negative $h$ use that $j<-h$ gives no term.

In particular the finite masses $H_h$ tend to zero at $-\infty$
and to $\|K_\infty\|$ at $+\infty$. For weights $1/x$ instead of
$G(x)$, multiply each measure on the mark $u$ by $1/u$.
The test on any interval then costs a fixed multiple of the
interval discrepancy by partial summation. The limiting total is
$$
  \lim_{h\to+\infty}\sum_{\substack{x\in\mathcal O\cap\mathcal C\\
                                     h(x)=h}}\frac1x
       =\int\frac{dK_\infty(u)}u
       =\frac{\ln(4/3)}2\,\operatorname{dens}(\mathcal C).        \tag{21}
$$
Here the component includes even starts after taking odd parts.
Indeed $\int u^{-1}dK_j=\int(v_j-B)^{-1}dP_{v_j}(B)$.
By AD (20) for the singleton $v_j$, which has no return, this
is $\ln(4/3)/2$ times the natural density of its visiting basin.
The increasing basins exhaust the component in density. For any
fixed cutoff $Y$ all component points up to $Y$ visit $v_j$ for
sufficiently large $j$. Any point of the component missing $v_j$
then stays above $Y$ at all times. RR §6 gives a tight distribution
of the global minimum and existence of the component density,
so the missing density tends to zero. The same argument appears
in logarithmic density in
[Valbuena, Forward component mass](https://doi.org/10.5281/zenodo.23025885).
No continuity of density under arbitrary increasing unions is used.

### 7.3. Retaining the starting residue

There is $\delta>0$ such that in (20) one may prescribe a
different positive odd $M_{j,t}\le2^{\delta h}$ at each $j,t$.
More precisely, let $A^{M,b}_{j,h,t}$ also require
$x\equiv b\bmod M$ and use $M=M_{j,t}$ in the following sum.
Then as $h\to+\infty$
$$
 \sum_{j,t}\sum_{b\bmod M}\sup_I
   |A^{M,b}_{j,h,t}(I)-M^{-1}\pi_h(t)D_j^*(I)|
                                 \longrightarrow0.                \tag{22}
$$
To see this, first compare with $M^{-1}A_{j,h,t}(I)$.
By (15),
$$
       \log_2 x=t-\gamma h-\log_2 G(v)+\log_2 U(x).
$$
Under $\pi_h$, $t$ has mean $2h$ and variance $2h$. Thus by
(20) the total mass at $x<X_h=2^{(2-\gamma)h/2}$ tends to zero,
and the entire contribution there is at most twice that mass,
including the sum over $b$. Above $X_h$ apply (5), say with
$A=1$, taking $\delta\le\kappa(2-\gamma)/2$. At a fixed triple
a test on $U(x)$ is an interval test on $x$, and multiplying
$1/x$ by $U(x)=xG(x)$ costs an absolute factor by partial
summation. Summing over $b$ costs at most the supremum of the
normalized discrepancies in (5), since each term has a factor
$1/M$. Their sum over the triples is bounded by the $1/p$ power
of the sum there. Finally (20) controls the change from $A$ to
$\pi_h D_j^*$ in the comparison array, proving (22).
The same result holds with $1/x$ and $u^{-1}D_j^*(du)$.

At a fixed modulus this yields the joint limit of the first
contact site, $U(x)$, the starting residue, and
$(\log_2 x-(2-\gamma)h)/\sqrt{2h}$ under either normalized
weight. The first two coordinates have the joint law of the
corresponding measures in (19) normalized by total mass. The
residue is uniform and the last variable is standard normal,
independent of each other and of that pair, by the ordinary
central limit theorem for the geometric sum. Equation (22) is
stronger in the discrete coordinates. It permits growing odd
moduli while retaining the exact division difference.

## 8. What this leaves open

The original geometric density here is $3^r\mu_{1/2,r}$.
The largest-cylinder normalization is $2^r\mu_{1/2,r}$, and
the reciprocal-square law of
[176 v1, §5](https://rstation.ai/problems/collatz/papers/176/v1)
uses $3^r\mu_{1/4,r}$ with letter probabilities $3\cdot4^{-g}$.
The contact labels in (2) refer to positive integer equality,
without any growing representative interval. They impose neither
a first entrance into that interval nor a test of coincidence only
modulo $3^r$. The joint law (20) moves the clock through negative
positions relative to the chosen ray by taking starts with more
steps to the meeting than the ray has. It is conditional on an
escaping component existing. It gives no lower bound forcing one
to exist and no contradiction if there is one. The cancellation
in (13) is also consistent with every finite positive cycle.
