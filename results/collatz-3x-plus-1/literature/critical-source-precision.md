# Linear precision for both Collatz source laws through zero drift

21 December 2026 · Research manuscript

Prescribe any initial and final bit strings and the total on the
remaining interval. We prove precision on the scale $2^{-cn}$ for
both source laws of [Linear precision](linear-source-precision.md)
(LP), uniformly for free densities in compact subsets of $(0,1)$.
This includes the critical density $\log_3 2$. The error is relative
and of any fixed polynomial order, with $c$ allowed to depend on the
order. There is a faster effective version with slightly shorter
lists. The estimates also allow an extra factor in the modulus,
so an outgoing congruence can accompany the initial interval.

There are two ingredients. First we charge gaps between **charged
pairs**, separating a nonzero carry entering a charge from an
uncorrected return to a charge. A high valuation at an uncorrected
return allows the use of a centered real random walk even through
subsequent integer corrections. Second, reciprocity on individual
mixed pairs allows us to choose the direction of the walk after
fixing the total. This leaves a small integer for the initial
coordinate of the arithmetic argument in either direction.
The observation about adjoining the output modulus arose in a
joint discussion of the source estimates. Section 8 gives a
fixed positive proportion of extra steps for actual positive
starts surviving above their initial value, and relative
estimates for their individual continuation words.

## 1. Statements

Write $\log=\log_2$, $\gamma=\log 3$, $p_0=1/\gamma$,
$e(x)=\exp(2\pi\mathrm i x)$. Use bits $B_i$ at $0\le i<n$,
$J_i=\sum_{l<i}B_l$, and the following two residues, for an
integer $Q\ge1$.
$$
\begin{array}{c|c|c|c}
 Z & P &\text{condition}&n_*\\ \hline
 X=-\sum_{i<n}B_i2^i3^{-1-J_i} & 2^nQ &3\nmid Q & n\\
 Y=\sum_{i<n}B_i3^{J_i}2^{-i-1} & 3^hQ &2\nmid Q & n+h
\end{array}                                                        \tag{1}
$$
Take the residues modulo $P$. Powers with negative exponent use
modular inverses. For the shortcut $T(x)=x/2$ on even inputs and
$T(x)=(3x+1)/2$ on odd ones, $X\bmod 2^n$ gives precisely the source
class realizing the ordered parities. With $Y$ read the parities
from the other end of a path, as in LP (1). Each odd shortcut step
combines an ordinary odd step and its forced halving, so the shortcut
retains the positive odd orbits and their order of visits. These
estimates do not exclude exceptional escaping trajectories or
nontrivial cycles.

Fix the first $a$ and last $t$ bits arbitrarily. The $N=n-a-t$
remaining bits are either independent Bernoulli of parameter
$p$ or uniform of total $pN$ when integral. Assume $p$ lies in a
fixed compact subinterval of $(0,1)$ and
$$
                  h\ge J_a+pN\quad\text{in the ternary case}.
$$
Record the fixed strings, the counts on all consecutive disjoint
pairs starting at $a$, and the possible last single free bit.
Call this record $\mathcal R$. Put
$$
 \mathcal S_Q(Z,L)=
 \sum_{\substack{0<|f|\le 2^L,\ 1\le s\le 2^L\\
                  (f,s)=1,\ (s,P)=1}}
 \mathbb E\,\left|\mathbb E[e((f/s)Z/P)\mid\mathcal R]\right| .     \tag{2}
$$
Here $f/s$ is reduced modulo $P$ before using the character.
The same upper bounds hold for a coarser record by Jensen's
inequality.

**Theorem 1.** Let $N\ge\epsilon n_*$, with $\epsilon>0$ fixed.
For every $A>0$ some $c_A>0$ gives, uniformly for $Q\le2^{c_A n}$,
$$
                     \mathcal S_Q(Z,c_A n)\ll_A n^{-A}.            \tag{3}
$$
With [Reserving order, Theorem 3](asymmetric-jet-elimination.md)
(AJ), this is effective and we also have, for some $c,c'>0$,
$$
        \mathcal S_Q(Z,L)\ll \exp(-c'(\ln n)^{13/12}),
       \qquad L=\frac{c n}{(\ln n)^{1/6}},\quad Q\le 2^L.           \tag{4}
$$
With AJ the version for small free fractions is
$$
 \mathcal S_Q(Z,c'_A N)\ll_A n^{-A}
 \quad\text{if}\quad N\ge C_A n_*/(\ln n)^{1/4},\quad
                           Q\le 2^{c'_A N},                        \tag{5}
$$
for sufficiently large $C_A$ and small $c'_A>0$.

There is no unspecified unit multiplying the list in (2). The
choice of rational frequencies matters. A fixed tilt of the density
away from $p_0$ is unnecessary even for (4) and (5). All three
bounds concern a **fixed** auxiliary modulus, uniformly in its
allowed values. We give interval, word and gap consequences in §6.

## 2. Choosing the direction

We first work with even $N$ and a given total $j=p'N$,
where $p'$ lies in a slightly enlarged compact subinterval of
$(0,1)$. For $Y$ allow $h-J_a-j\ge-\eta w-O(1)$ with $\eta>0$
sufficiently small. Use the parameters of LP (14)
$$
 w=2\left\lfloor\frac{N}{2(K+5)}\right\rfloor,\qquad
 L=c_1 N/K^2,\qquad Q\le 2^L.                                    \tag{6}
$$
Here $K$ is a large integer, fixed or growing as specified in §5.
In particular $K\le\ln n$, $w\ge n^{1/2}$. For the proof we can
reveal the free bits in either order. Index these bits from $0$ in
the selected order and denote by $H_i$ the number of their ones
strictly before $i$. Reversal of an even block preserves its
partition into pairs up to reversal of the list.

### 2.1. Phase of an individual pair

For either residue in (1), swapping a mixed pair leaves all the
other contributions unchanged. Conditional on the record its two
orders are equiprobable, independently across mixed pairs. In
the original order its change, up to sign, gives the phase
$$
  \frac{[f(sB^{E_i})^{-1}]^{\rm cen}_{Q b^{r_i}}}{Q b^{r_i}},
 \qquad
 \begin{array}{c|cc|cc}
      & b&B & r_i & E_i\\ \hline
  X   &2&3 & n-a-i & 1+J_a+H_i\\
  Y   &3&2 & h-J_a-H_i & a+2+i .
 \end{array}                                                       \tag{7}
$$
We use this formula only where $r_i>0$. Brackets give the
representative in the half-open centered interval with negative
left endpoint. With phase $x$ the conditional modulus contributes
$|\cos(\pi x)|$ for a mixed pair and one for an unmixed pair.

Choose the binary system $(b,B)=(2,3)$ if $\gamma p'\ge1$ and the
ternary system $(3,2)$ if $\gamma p'\le1$. When this is the original
system, keep (7). Otherwise, before relabeling, use the identity
$$
 \frac{[f(sB^{E_i})^{-1}]^{\rm cen}_{Q b^{r_i}}}{Q b^{r_i}}
 \equiv\frac{f}{QsB^{E_i}b^{r_i}}-
 \frac{[f(Q b^{r_i})^{-1}]^{\rm cen}_{s B^{E_i}}}{s B^{E_i}}
                                  \pmod 1 .                       \tag{8}
$$
Indeed the two moduli are coprime and clearing them gives the
identity at each one. At a mixed pair the reversed position is
$i'=N-i-2$ and the new count before it is $j-1-H_i$.
Consequently the second term on the right, up to sign, has
the same form after exchanging the bases and interchanging $s,Q$.
In the new indexing (dropping primes) the exponents are
$$
 \begin{array}{c|cc|cc}
 \text{original} & b&B&r_i&E_i\\ \hline
 X&3&2&J_a+j-H_i&t+2+i\\
 Y&2&3&a+N-i&h-J_a-j+1+H_i .
 \end{array}                                                       \tag{9}
$$
We extend the indicated formula to unmixed pairs to define
auxiliary phases there. The actual factor on such a pair is one.

Thus in the selected order set $(q,d)=(Q,s)$ for (7) and
$(q,d)=(s,Q)$ for (9). On the portion used below put
$$
 z_i=\frac{[f(d B^{E_i})^{-1}]^{\rm cen}_{q b^{r_i}}}{q},
 \qquad x_i=z_i/b^{r_i},\qquad
       Qs B^{E_i}z_i\equiv f\pmod{b^{r_i}} .                     \tag{10}
$$
In particular $q$ is a unit at $B$, $qz_i$ is integral, and
$v_B(z_i)\ge0$. Even when $s$ in (9) has a factor $b$ the last
congruence in (10) is between integers and requires no division
by $s$.

### 2.2. Segment, regularity and recurrences

Use the $K$ windows $[lw,(l+1)w)$ for $1\le l\le K$ in the selected
order and a right buffer of $\lceil n^{1/3}\rceil$ **pairs**.
Require
$$
            |H_i-p'i|\le\eta w\qquad (i=w,2w,\ldots,(K+1)w).     \tag{11}
$$
Throughout this segment and buffer $E_i,r_i\gg w$ on regular
paths. This follows at the outer endpoints by (7), (9), (11),
the allowed shortfall in the depth and the $4w$ spare bits on
the right. Both exponents are monotone. For mixed pairs the two
exponents in (8) on the original side are the same exponents
in interchanged order. The real term in (8) therefore costs
$O(2^{L-c_2 w})$ per pair by the Lipschitz bound for the absolute
cosine, with $c_2>0$ independent of $K$. Telescoping the difference
of products costs at most $O(n2^{L-c_2 w})$ for each frequency.
We can drop all the factors outside the segment and its buffer
in an upper bound.

Until we impose the total, use independent bits of parameter
$p'$ in the selected order with the **parameter** $j$ held fixed
in (9). Thus even a reversed phase is known before its pair is
read. We only identify the reversed factors with the actual ones
on the correct total. Outside the useful range $r_i>0,\ E_i\ge0$
put the auxiliary phase equal to zero. We will require validity
of the recurrences locally on every interval used in a test.
No estimates conditional on future regularity are needed.

For the probability argument switch to indices in **pairs**,
so one step advances two bits. Write $a_i$ for the count in a pair,
$D_i=r_i-r_{i+1}$ and $m_i=E_{i+1}-E_i$. These increments are
$(D_i,m_i)=(2,a_i)$ in the binary system and $(a_i,2)$ in the
ternary system. Reduction of the centered numerator in (10) to
the next modulus $q b^{r_{i+1}}$ gives
$$
 B^{m_i}z_{i+1}=z_i+b^{r_{i+1}}c_i,\qquad
 B^{m_i}x_{i+1}=b^{D_i}x_i+c_i,\qquad c_i\in\mathbb Z .           \tag{12}
$$
Indeed the error in the first congruence before dividing by $q$
is a multiple of $q b^{r_{i+1}}$. We have $|c_i|\le6$. Call
$i$ charged when $|x_i|>1/14$. A nonzero carry touches at least
one charge, since $(b^{D_i}+B^{m_i})/14\le13/14<1$.
Put $\xi_i=D_i\log b-m_i\log B$. These are independent bounded
increments with $|\xi_i|\le2$ and
$$
 \xi_i=2-\gamma a_i\quad\text{or}\quad \xi_i=\gamma a_i-2,
         \qquad \mathbb E\xi_i\le0 .                              \tag{13}
$$
The sign choice is the reason for reversing the system. On zero
carries the real phase multiplies by $2^{\xi_i}$.

## 3. A weighted bound for the gaps, including zero drift

Number the segment pairs $1,\ldots,M$, with the first buffer pair
at $M+1$. Write
$$
 F_i=|\cos(\pi x_i)|^{\mathbf1_{\{a_i=1\}}},\qquad
 F=\prod_{\text{segment and buffer}}F_i,\qquad
 \mathcal C=\sum_{\nu=1}^s\ln(1+j_\nu-j_{\nu-1}),                 \tag{14}
$$
using factor one for an unmixed pair. Here $j_1<\cdots<j_s$ list the
indices in the segment with $c_i\ne0$, $j_0=0$. Let $\mathcal V$
require valid exponents on the entire segment and buffer, including
the endpoint after it. Off $\mathcal V$ irrelevant carries may be set
to zero.

**Lemma 2.** Uniformly in the frequency and preceding history under
the independent law of §2.2 there are $\lambda>0$ and $C<\infty$
depending only on the compact parameter bounds such that
$$
       \mathbb E[F\exp(\lambda\mathcal C)\ ;\ \mathcal V]\le C n^C.
                                                                    \tag{15}
$$
The exponent of $n$ is independent of $K$. In particular no
positive lower bound for $|p'-p_0|$ is used.

### 3.1. Accounting by charge number

The expected factor at a charge is at most
$\theta=1-2p'(1-p')(1-\cos(\pi/14))$, uniformly bounded below
one. We use a common upper bound $\theta<1$ throughout. The
partial product times $\theta^{-\#\text{charges read}}$ is a
nonnegative supermartingale, as in LP (7), including at bounded
stopping times after any given history. If $m$ is the total
number of charges including the buffer, then
$$
                         \mathbb E[F\ ;\ m=l]\le\theta^l.         \tag{16}
$$

For consecutive charged positions $u<v$ up to and including
$M+1$ call $g=v-u$ their gap. We have on $\mathcal V$
$$
 \mathcal C\le \ln(1+n)+2m\ln 2+
                          \sum_{\text{these gaps}}\ln(1+g).       \tag{17}
$$
In fact assign each carry to one of its charged endpoints. The
assigned endpoints are nondecreasing with at most two assignments
per charge. The first carry costs at most $\ln(1+n)$. Between
two consecutive carries their distance is at most one plus the
distance between assigned endpoints. Apply
$\ln(1+\sum g)\le\sum\ln(1+g)$ across intervening charge gaps.
The possible extra one in each distance costs at most $\ln 2$.

We give the precise summation rule for the rest of the proof.
A collection of tests uses disjoint intervals of pairs. Each test
starts just before the pair at a specified **ordinal number** of
a charge, or just after that pair. An interval ends at a bounded
stopping time and has a local event, determined by then. For
each dyadic label $D\ge D_0$ suppose the conditional expectation
of the product on this interval restricted to its local event
is at most $b_D$, uniformly in the history at the start. An
accepted test pays for a cost bounded by $a_D$. For the
collections below, after increasing $D_0$,
$$
       \sqrt\theta\left(1+\sum_{D\ge D_0,\ D\ {\rm dyadic}}
                           \sqrt{b_D}\exp(\lambda_1 a_D)\right)<1
                                                                     \tag{18}
$$
for some $\lambda_1>0$.

Here is why this suffices even if the choice of marked tests on
a path uses future information. Fix $m=l$, the subset of its $l$
charge numbers used, and all their labels in advance. Charges
are predictable before their pairs. Dropping the unused restrictions,
retain just the occurrence and order of these starts, disjointness,
and local tests. Bound the other factors by one. Conditional
expectations at the successive starts, starting with the last,
give an upper bound $\prod b_D$ for the expectation of $F$ on
the original event. In this argument the previous tests have
ended by the next start, which is a condition checkable there.
Unreached starts give zero contribution. The same original
expectation is at most $\theta^l$ by (16). Taking the geometric
mean and summing over all specified subsets, labels and $l$ gives
a geometric series with ratio (18). This proves an exponential
moment bound under the measure $F\,d\Pr$ on $\mathcal V$ for
the cost covered by this collection. We may apply the argument
separately to finitely many collections, using Hölder with this
measure afterwards. A cost $O(m)$ also has such a bound by (16).

Charge gaps $g<D_0$ thus present no difficulty. For a larger
gap choose dyadic $D\le g<2D$ and let $k=u+1$. Positions
$k,\ldots,v-1$ are uncharged, and all carries between them are
zero. The next three subsections pay for the gap in every case.

### 3.2. A carry entering the next charge

Suppose first $c_{v-1}\ne0$, and put $j=v-1$ locally. Since
$|x_j|\le1/14$, (12) gives
$$
        0<|c_j|\le B^{m_j}/2+b^{D_j}/14<B^{m_j},\qquad
           v_B(z_j)=v_B(c_j)<m_j,\quad v_B(c_j)\le1 .            \tag{19}
$$
For the strict bound when $B=3$ use $b^{D_j}=4$ even when
$m_j=0$. When $B=2$ we have $B^{m_j}=4$.

Starting at $k$ wait for the first charged $v$ in the gap range
(with failure if an earlier charge occurs). Require the indicated
nonzero carry, and read from $j$ through $j+T-1$ inclusive for
$T=\lceil A_0\ln D\rceil$ pairs. Require validity throughout
the test. The buffer suffices for this and all later tests.
With $A_0$ sufficiently large, the expected product on this test
from $k$ through $j+T-1$ is $O(D^{-a_*})$ for some $a_*>0$.
We detail the adaptation of LP §3.1 since the drift can now vanish.

The part with more than $\varepsilon_1\ln D$ charges read has
this bound by the stopped supermartingale for any fixed
$\varepsilon_1>0$. In the binary system we may also insist that
$\sum_{l=j}^{j+T-1}a_l\ge p'T$ for every candidate $j$ except
on an event of probability $O(D^{-2})$ by a binomial tail and a
union bound, given the history at $k$. For the rest, describe
the nonzero carries in the $T$ pairs from $j$ by their offsets,
values and the count of ones since $j$ just before each such
pair in the binary system or just after it in the ternary
system. At most $2\varepsilon_1\ln D+1$ entries occur. For $l$
entries there are at most
$\binom{T}{l}12^l\binom{2T+l}{l}$ descriptions. Taking
$\varepsilon_1$ sufficiently small after $A_0$ gives at most
$D^{1/20}$ descriptions in all for large $D$.

For $r\ge0$ let $A_r=\sum_{\nu=0}^{r-1}a_{j+\nu}$. In the
binary system (19) and the zero carries from $k$ to $j$ determine
$\sum_{i=k}^{j-1}a_i=v_3(z_k)-v_3(c_j)$, hence $z_j$.
Telescoping (12) gives
$$
 z_j+2^{r_j-2T}\sum_{l=0}^{T-1}
                 2^{2T-2l-2}3^{A_l}c_{j+l}\equiv0
                               \pmod{3^{\lfloor p'T\rfloor}}.    \tag{20}
$$
The sum has exact valuation $v_3(c_j)$ by (19). The order of
two modulo $3^b$ is $2\cdot3^{b-1}$, so (20) determines $r_j$
in its range of width at most $4D$ for large enough $A_0$ and
thus fixes $j$. In the ternary system (19) instead specifies
$2(j-k)=v_2(z_k)-v_2(c_j)$, hence $z_j$. Here
$$
     z_j+3^{r_j}\sum_{l=0}^{T-1}
               2^{2l}3^{-A_{l+1}}c_{j+l}\equiv0\pmod{2^{2T}}.   \tag{21}
$$
Again the first term in the sum has strictly smallest valuation.
The order of three modulo $2^b$ is $2^{b-2}$ for $b\ge3$,
determining $r_j$ and thereby $\sum_{i=k}^{j-1}a_i$.
The exceptional possibility $z_k=0$ is incompatible with (19).
These congruences are legitimate for the fractions (10) because
their denominator $q$ is prime to $B$. The order identities
follow by successive powering as in LP (11)–(12).

In either case the description identifies a fixed count over
a fixed length $\asymp D$ before $j$. Its probability is
$O(D^{-1/2})$ by the maximum binomial atom, without imposing
any further event. Summing over the descriptions proves the
claimed power saving.

For disjoint tests, retain the earliest such gap, skip all
subsequent gaps of this case whose right endpoints fall within
its extension, and repeat. Skipped gaps together have total
length $O(\ln D)$ for the selected gap, so its assigned cost
is $O(\ln D)$. The selected tests in alternate order form two
collections of disjoint intervals. Indeed the next selected
right endpoint is beyond the current extension, and the start
of the test two selections later is after that next endpoint.
Mark the number of the charge $u$ and start after its pair.
Equation (18) applies to both collections.

### 3.3. An uncorrected return with small valuation or appreciable drift

Suppose now $c_{v-1}=0$. Write $\nu_i=v_B(z_i)$, with $\nu_i$
finite on the gap since $x_v\ne0$. We have
$$
    \nu_k-\nu_v=\sum_{i=k}^{v-1}m_i,\qquad
    \log(1/14)<\log |x_k|+\sum_{i=k}^{v-1}\xi_i\le -1 .           \tag{22}
$$
If $\nu_v\le D^{1/3}$, (22) leaves $O(D^{1/3})$ possible pairs
of length and total. In fact each candidate $\nu_v$ fixes the
count in the binary system or twice the length in the ternary
one. The second constraint has width $\log 7$ and leaves $O(1)$
possibilities for the other integer. As above each pair has
probability $O(D^{-1/2})$ given the history through $u$.

If $|p'-p_0|\ge D^{-1/4}$, (13) has mean at most
$-2\gamma D^{-1/4}$. The sum in (22) must be positive. Hoeffding's
inequality and the union bound over lengths give probability
$O(\exp(-c\sqrt D))$. These tests start after $u$, stop just
before the next charge $v$ and already use disjoint intervals.
Their union costs $O(D^{-1/6})$ and pays for $O(\ln D)$ in (18).

### 3.4. A return with high valuation near zero drift

It remains to treat returns satisfying
$$
       \nu_v>D^{1/3},\qquad |p'-p_0|<D^{-1/4}.
$$
Set $l=\lfloor D^{1/4}\rfloor$. For a walk started at $i$ write
$S_j(i)=\sum_{a=i}^{i+j-1}\xi_a$, with $S_0(i)=0$.
If $\nu_i\ge2l$, then, through all valid pairs up to $j=l$,
$$
       x_{i+j}=x_i2^{S_j(i)}-k_j,\qquad k_j\in\mathbb Z .         \tag{23}
$$
Indeed, by telescoping (12) the difference on the right before
subtracting $k_j$ has denominator dividing $B^{\sum m_a}$, where
the sum is from $i$ through $i+j-1$. It is integral at $B$ since
$z_i/B^{\sum m_a}$ and $z_{i+j}$ both are, and $b$ is a unit
there. This proves (23) through arbitrary carries. At $k_j=0$
one has $\nu_{i+j}\ge\nu_i-2j$. Across a zero carry
$k_{j+1}=2^{\xi_{i+j}}k_j$.

We use the next $l$ pairs $[v,v+l)$. If they contain at least
$l^{1/8}$ charges, pay the $O(\ln D)$ cost equally from these.
For a single dyadic $D$ all the intervals here are disjoint since
their right-gap endpoints are at least $D$ apart. A charge thus
pays at most a constant times
$\sum_{D\ {\rm dyadic}}\ln D\,D^{-1/32}<\infty$ over all scales.

With fewer charges, first dispose of the case
$$
                 \max_{0\le j\le l}|S_j(v)|>l^{2/3}.             \tag{24}
$$
Given the history at the charge $v$ this costs
$O(\exp(-c l^{1/3}))$ by Hoeffding's inequality, since the total
absolute mean displacement is bounded. Retain the first such
$v$ and skip all later endpoints of this case in $[v,v+l)$,
then repeat. Each skipped gap has length at most $l$ and there
are fewer than $l^{1/8}$ of them. These disjoint tests start at
the indicated charge numbers before reading their pairs, cost
$O(l^{1/8}\ln D)$ in gap lengths on the logarithmic scale and
satisfy (18).

We may now assume the number of charges is below $l^{1/8}$
and (24) fails. In (23) started at $v$ this gives
$\log\max(1,|k_j|)\le l^{2/3}+1$. Among positions $v,\ldots,v+l-1$
there is a run of at least $l^{3/4}$ consecutive uncharged
positions immediately following a charge $i\ge v$. Indeed $v$
is charged, so the uncharged positions divide into at most
$l^{1/8}$ runs. All the carries between successive positions in
the run vanish. Hence the integer correction $k_{i+1-v}$ at
its start is divisible by $B^{\sum m_a}$ over these transitions.
This power has logarithm $\gg l^{3/4}$. For $B=2$ this follows
from $m_a=2$, and for $B=3$ it follows by subtracting the walk
increment, of absolute value at most $2l^{2/3}$, from twice
the number of transitions. Thus the correction is zero on the
run. It is zero also at $i$. Otherwise the unrounded value
$x_v2^{S_{i-v}(v)}$ has absolute value at least $1/2$ and the
next one at least $1/8$ by (13). This contradicts the uncharged
position $i+1$ with zero correction.

We have proved the existence of a charge $i$ with
$$
 \nu_i\ge D^{1/3}-2l\ge 2r,\qquad
 i+1,\ldots,i+r\ \text{uncharged},\qquad
                         r=\lfloor l^{3/4}/2\rfloor .             \tag{25}
$$
We bound this event **starting at the number of the charge**
$i$. No factor for the possible offset $i-v$ will be needed.

**Return estimate.** Given any history at a charge $i$ with
$\nu_i\ge2r$, the probability of the next $r$ positions being
valid and uncharged is $O(r^{-1/6})$ if $|p'-p_0|\le D^{-1/4}$.
For the proof start with independent bits of parameter $p_0$.
The walk $S_j(i)$ is centered, has positive fixed variance per
step and jumps of magnitude at most two. The interval
$$
  \left(\log\frac1{14|x_i|},\ \log\frac1{2|x_i|}\right)           \tag{26}
$$
is in a fixed compact set and has length $\log 7>2$. Visiting
it at any $1\le j\le r$ forces a charge on validity by (23),
since the unrounded absolute value lies strictly between
$1/14$ and $1/2$.

For clarity, a visit by time $r$ fails with probability
$O(r^{-1/3})$. Write $a$ for the lower endpoint of (26), so
$-\log 7\le a<0$. Stop first at or below $a-1$ or at or above
$R=r^{1/3}$. From a lower exit stop next on going strictly
above $a$ or reaching $-R$ or below. The latter walk starts in
$[a-3,a-1]$. In either experiment the probability of the distant
exit is $O(1/R)$ by the stopped centered walk and bounded
overshoots. The mean duration of each is $O(R^2)$ by the square
martingale with its variance compensation. Both statements
follow first by truncating the stopping time, using the bounded
stopped position to bound the mean duration, then passing to
the limit. The probability either experiment needs more than
$\lfloor r/2\rfloor$ steps is $O(R^2/r)$. The final upward
crossing lands strictly inside (26) by the jump bound.
For $p'$ as above the likelihood ratio on the next $2r$ bits
relative to $p_0$ has second moment
$$
       \left(1+\frac{(p'-p_0)^2}{p_0(1-p_0)}\right)^{2r}=O(1).
$$
Cauchy–Schwarz proves the return estimate.

For each remaining gap choose one $i$ witnessing (25).
If more than one endpoint $v$ assigns its cost to the same $i$,
keep only the earliest and its label $D$. Each later such
endpoint lies between the preceding one and $i$, so its gap
is at most the preceding label raised to $1/4$. Thus the total
assigned cost is $O(\ln D)$ by a geometric sum of logarithms.
For distinct marked charges $i$ the tests of (25) from $i$
through the $r$ transitions are disjoint since there are no
charges in the next $r$ positions. They have conditional cost
$O(r^{-1/6})=O(D^{-1/32})$ by the return estimate. Equation
(18) applies, including when different labels occur. This
accounts for all the gaps in (17) and proves Lemma 2.

The use of the charge number in this last step is important.
The useful run need not begin at the first high-valuation
return, and its starting time need not be selected by a stopping
rule. Testing each possible time within the run separately
would lose the power saving.

## 4. Separating the frequencies

We return to **bit indices**. In a window record $H$ at the two
ends. For every nonzero carry record its position, value and
$H_i$ in the binary system or $H_{i+2}$ in the ternary system.
A window separates if this description on all regular paths
determines the frequency in (2), with zero represented by $0/1$
also allowed. Comparisons can involve distinct paths. On a
separating window a nonzero frequency necessarily has a nonzero
carry by comparison with zero on the same path.

**Lemma 3.** At least $K/2$ windows separate, for sufficiently
small $\eta,c_1$, large $K,n$ and the parameter choices of §5.

**Proof.** We give the arithmetic details because a reversed pair
can have a different denominator for every frequency. Suppose
more than $K/2$ windows fail to separate, and list their starts
as $i_1<\cdots<i_m$ with gaps $d_l=i_{l+1}-i_l\ge w$. For each
failed comparison take the two frequencies $f_1/s_1,f_2/s_2$
in decreasing order, writing
$$
     D_l=f_1s_2-f_2s_1>0,\qquad T_l=s_1s_2,\qquad
     P_0=\prod_l D_l,\qquad M_0=K(2L+1)+L .
$$
Keep the cross-products **before** cancellation. If $\Delta z$
is the difference of the two final values at $i_l+w$, then
$$
       u_l=Q T_l\,\Delta z\,P_0/D_l\in\mathbb Z .
$$
Indeed the denominators in (10) divide $Q$ on the original side
and are $s_1,s_2$ before reduction on the reversed side. Put
$R_l=r_{i_l}$, $A_l=E_{i_l}$, $e_l=E_{i_l+w}$. All three are common
to the two paths. The carry terms in (12) cancel on telescoping
over the window, since the description specifies their weights.
Thus the starting difference is $B^{e_l-A_l}\Delta z$. Multiplying
the two starting congruences of (10) respectively by $s_2,s_1$,
subtracting and multiplying by $P_0/D_l$ now gives
$$
 \begin{split}
 W_l=B^{e_l}u_l&\equiv P_0\pmod{b^{R_l}},\\
 \log |u_l|&\le R_l\log b-(e_l-A_l)\log B+M_0 .                  \tag{27}
 \end{split}
$$
For the second line the starting difference is at most $b^{R_l}$
in absolute value. Since $M_0/w$ can be made arbitrarily small,
$0<P_0<b^{R_l}$ and $u_l\ne0$. This argument uses no inverse of
$T_l$ at $b$.

Write $\sigma=\gamma p'$ in the binary system and $\sigma=1$
in the ternary system. Put $\tau=1$ and $\tau=\gamma p'$,
respectively, so $\tau\le\sigma$. From (11)
$$
 \begin{split}
  (e_l-A_l)\log B&=\sigma w+O(\eta w),\\
  (e_{l+1}-e_l)\log B&=\sigma d_l+O(\eta w),\\
  (R_l-R_{l+1})\log b&=\tau d_l+O(\eta w).
 \end{split}
$$
In particular $R_l$ strictly decrease and $e_l$ strictly increase.
For $1\le l<m$ it follows that
$$
 \begin{split}
 W_{l+1}-W_l&=B^{e_l} b^{R_{l+1}} C_l,\quad C_l\in\mathbb Z,\\
 \log\max(1,|C_l|)&\le \sigma(d_l-w)+O(\eta w+M_0+1).             \tag{28}
 \end{split}
$$
Indeed the two summands after division cost at most
$\sigma d_l-\sigma w$ and $\tau d_l-\sigma w$ in binary logarithms
apart from the indicated errors. Equality of the rates causes
no loss. The initial coordinate used in LP (21) and (22a) gives
$$
 W_1-P_0=b^{R_1}C_0,\qquad
                    \log|C_0|\le A_1\log B+M_0+1.                \tag{29}
$$
Here $v_B(W_1-P_0)=v_B(P_0)\le M_0/\log B<e_1-c_3 w$ for some
$c_3>0$. Every nonzero difference in (28) has valuation between
$e_l$ and $e_{l+1}-c_3w$, by decreasing $c_3$ if necessary.
These statements use only the compact parameter bounds and the
smallness of $\eta,M_0/w$.

Use the nonzero entries of the integer vector
$$
                   (P_0-W_1,W_1-W_2,\ldots,W_{m-1}-W_m,W_m).
$$
Its exact $B$-adic valuations in order are separated by at least
$c_3 w$. No nonempty subsum vanishes. As in LP §4.2, at $2,3$
use the coordinate forms, at infinity replace a largest coordinate
in absolute value by the sum. If $\mathcal P$ is the product
of the absolute values of these forms and $H$ the largest
absolute entry, then $H\ge B^{e_m}|u_m|$ and
$$
 \begin{split}
 \log\mathcal P
 &\le \log P_0-e_m\log B+\log|C_0|
                     +\sum_{l=1}^{m-1}\log\max(1,|C_l|)\\
 &\le -\sigma m w+O(K(\eta w+M_0+1))\le -c_4N .                 \tag{30}
 \end{split}
$$
In the first line we removed the displayed powers of $b,B$ from
the coordinates. In the second, $(e_m-A_1)\log B$ is
$\sigma(i_m-i_1+w)+O(\eta w)$. This cancels the initial exponent
even when a prescribed end is long. Also $\log H\le C_5 n_*$
directly from (27).

For completeness divide by the gcd to get a primitive vector of
largest coordinate $H'$. This can only decrease the product, since
$g|g|_2|g|_3\ge1$ for positive integers $g$. The primitive product
is at least $1/H'$ because the coordinate products before the
replacement and the absolute value of the new sum are at least
one. Hence $c_4N\le\log H'\le C_5n_*$. Its dimension $d$ is between
two and $K+1$. For fixed $K$ and bounded $n_*/N$ use
[Evertse (1984), Theorem 2, (13)–(14)](https://www.numdam.org/item/CM_1984__53_2_225_0/)
as in LP §4.3, with both sets of places $\{\infty,2,3\}$.
The product of the parts prime to six of the entries and of
their sum is $\gg_{K,\varepsilon}(H')^{1-\varepsilon}$ for every
$\varepsilon>0$. Thus the product of forms is
$\gg_{K,\varepsilon}(H')^{-\varepsilon}$, contradicting (30)
for sufficiently small $\varepsilon$.

Alternatively AJ Theorem 3 applies with row height zero and
$\mu=c_4N/(C_5n_*)$ after normalization of the product by
$(H')^d$ if
$$
                 (K+1)^{12}(n_*/N)^4\le c_6\ln n                 \tag{31}
$$
with $c_6>0$ sufficiently small. Indeed the binary logarithm of
its threshold on $\ln H'$ is $O((K+1)^{12}(n_*/N)^4)$, while
$\ln H'\gg N\gg n/(\ln n)^{1/4}$ here. The resulting nonzero
integer relation would have coefficient logarithms at most
$4^{K+1}(K+2)^2=o(w)$ in natural logs, impossible by the unique
least $B$-adic valuation among its nonzero terms. This proves
Lemma 3. $\square$

## 5. Counting frequencies and imposing the total

For each nonzero frequency minimize $\mathcal C$ over the regular
paths at the given parameters. Call the minimum $G$, using
$+\infty$ if there is no such path. As in LP (26)–(27),
$$
                 G\ge c_7 K\ln n,\qquad
      \#\{f/s:G\le g\}\le n^{C_7}\exp(C_8 g/K).                  \tag{32}
$$
In fact take every other separating window and one carry from
each. Between successive chosen carries there are at least
$w/2$ pairs, giving the first assertion by subadditivity of
$\ln(1+x)$. On a path of cost at most $g$ some separating window
has total log cost of the distances internal to that window at
most $2g/K$. The choice of window, endpoint counts, list length
and first entry require $O(\ln n)$ bits. Each further distance
$D$ in pairs, count increment between $0$ and $2D$, and carry
can be written in $O(\ln(1+D))$ bits by prefixing the binary
lengths in unary. The description determines the frequency
across all paths. This proves (32), with constants independent
of $K$.

On the regular event Lemma 2 gives the expectation bound
$C n^C e^{-\lambda G}$ with the auxiliary phases. Irregularity
under the independent law of parameter $p'$ costs
$O(K\exp(-cN/K^2))$ by binomial tails. Imposing its mean total
$j$ at the end costs $O(\sqrt N)$ by Stirling. By (8)–(11) the
phase replacement has error $O(n2^{L-c_2 w})$ per frequency.
Summing (32) in unit intervals for $K\ge2C_8/\lambda$, and using
the trivial list size on the two errors, gives for this fixed total
$$
 \mathcal S_Q(Z,L)\ll
 n^{C_9}\left(e^{-c_8K\ln n}
       +2^{2L}K e^{-cN/K^2}+2^{3L-c_2w}\right).                  \tag{33}
$$
Here and below the polynomial degree is independent of $K$.

For independent bits average over totals, discarding
$|j-pN|>\eta w$ by the same binomial estimate after summing the
list. On the retained totals the shortfall and compact bounds of
§2 hold. Reversal is chosen separately at each total. If $N$ is
odd, first condition on the unpaired last bit and move it into the
fixed suffix. The density in the remaining even block at fixed
total changes by $O(1/N)$ and its count by at most one. This
does not change the conclusion, allowing the bounded slack already
included in §2. Taking $c_1$ sufficiently small makes the last
two errors in (33) negligible. For (3) take $K$ fixed sufficiently
large in terms of $A$, then decrease the list constant. For (4)
take $K=\lfloor c_9(\ln n)^{1/12}\rfloor$ with $c_9$ sufficiently
small for (31). Finally for (5) take the fixed $K$ of (3) and
$C_A$ sufficiently large for (31). This completes Theorem 1.

## 6. Consequences

**Intervals and two ends of an orbit.** For fixed $Q$ and $L$ in
any of (3)–(5) let $\mathcal E$ be (2) before taking the outer
expectation. As in LP (30), for any circle interval $I$, integer
$v$ and $1\le s\le2^L$ coprime to $P$,
$$
 \left|\Pr\left(\frac{[s^{-1}Z+v]_P}{P}\in I\ \middle|\ \mathcal R\right)
           -|I|\right|
    \ll \delta+(|I|+2\delta)\mathcal E,\qquad
                             \delta=\lfloor2^L\rfloor^{-1/3}.     \tag{34}
$$
Here brackets are nonnegative. Indeed convolve the intervals
expanded and contracted by $\delta$ with the Fejér kernel of
order $\lfloor 2^L\rfloor$, whose tail past $\delta$ has mass
$O(\lfloor 2^L\rfloor^{-1}/\delta)$ by the geometric sum.
Adjust by this tail. Every nonconstant coefficient has modulus
at most $|I|+2\delta$ and its frequency after reducing the
denominator is in (2). This proves the estimate with any endpoint
convention. In particular the expected supremum of the relative
error for lengths at least $2^{-L/4}$ is
$O(2^{-L/12}+\mathcal S_Q(Z,L))$. The choices in (34) may depend
on the record.

For $X$ and $3\nmid Q$ the positive starts with the sampled
$n$-bit word and $T^n x\equiv A_0\bmod Q$ are precisely
$$
                   x\equiv X+2^n3^{-J_n} A_0\pmod{2^nQ}.         \tag{35}
$$
Indeed modulo $2^n$ the parity criterion follows inductively
since the two lifts at each step have opposite next parities.
On this class the affine composition gives (35) after clearing
the powers of two. The translation is record-measurable.
For an additional input congruence $x\equiv a_0\bmod s$ with
$1\le s\le2^L$ and $(s,2^nQ)=1$ write $x=a_0+s y$. For an integer interval $J$ of
positive starts with $|J|\ge s2^n Q\,2^{-L/4}$ the expected count
with these conditions is
$$
              \frac{|J|}{s2^nQ}
             \left(1+O(2^{-L/12}+\mathcal S_Q(X,L))\right).      \tag{36}
$$
This follows from (34) after removing full periods in $y$.
Rounding its interval length costs $O(1/P)$ in the count.
For record-dependent data the same bound holds for the expected
relative error of the conditional count, with $Q$ fixed. This
includes arbitrary prescribed outgoing strings of length $l\le L$
by taking $Q=2^l$.

**Geometric gaps and a fixed clock.** Take a uniform positive
composition $g_1+\cdots+g_j=n$ with $j/n$ in a compact part of
$(0,1)$. For $h\ge j$ the residue
$$
             \sum_{i=1}^j3^{i-1}2^{-g_1-\cdots-g_i}\pmod{3^h}
                                                                    \tag{37}
$$
satisfies (3)–(5) with $Q=1$ in the corresponding depth ranges,
recording counts of disjoint bit pairs before the last bit as
in Theorem 1. In fact fix the last bit to one and take total
$j-1$ on the other $n-1$ bits. With independent geometric gaps
of mass $p(1-p)^{g-1}$ the same conclusions hold with $j$ as the
size parameter in place of $n$ and the clock included in the
record. Condition on the sum, discarding values outside fixed
proportional bounds by exponential tails, taking the retained
density interval slightly larger and the list constant smaller.
At $h=j$ the same result applies to the infinite series reduced
to this depth. In particular this gives relative accuracy on
short intervals of normalized residues also at $p=p_0$. It does
not imply absolute continuity of the measure on $\mathbb Z_3$.

## 7. Comparison and scope

The carry descriptions and single-band arithmetic build on
[LP, §§2–5](linear-source-precision.md),
[Positive drift](positive-drift-source-mixing.md) and
[Ternary modulation](ternary-modulation.md). LP gives linear
precision in the two strict drift ranges aligned with their
modulus. LP also gives separate arbitrary-unit estimates under
its own restrictions. The argument here extends the unmodulated
lists through the critical parameter and to the opposite sides.
The identities for pair phases are related to the dual binary
description of [51 v1](https://rstation.ai/problems/collatz/papers/51/v1).
See [42 v1](https://rstation.ai/problems/collatz/papers/42/v1)
for sparse Fourier descriptions.

For geometric gaps compare
[Leen, Theorem E](https://doi.org/10.5281/zenodo.23268832) and
[50 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/50/v1)
below criticality, and
[54 v1, (1) and Theorem 8](https://rstation.ai/problems/collatz/papers/54/v1)
for critical pair majorants and prescribed clocks. Their full
primitive-frequency questions differ from the restricted sum (2).
In particular with $h-j$ proportional to $\sqrt h$,
[56 v1, Theorems 1–2](https://rstation.ai/problems/collatz/papers/56/v1)
gives a positive limit for resonant frequencies $2^{d_h}$ with
$d_h=\gamma h+O(\sqrt h)$ and an asymptotic maximum. On the
binary side compare the frequencies $c3^k$ with $k=n/2+O(\sqrt n)$
in [95 v2](https://rstation.ai/problems/collatz/papers/95/v2)
and $k=p_0 n+O(1)$ on the non-stopping set in
[101 v2](https://rstation.ai/problems/collatz/papers/101/v2).
The restrictions defining that set are also different from
prescribing the total.

Even reduction modulo the conductor does not put these particular
resonances on our small lists for large $n$ and sufficiently small
linear list constant. To see this, use $Q=1$ and write the
conductor as $b^m$. For fixed nonzero $c$ and
$k\log B=m\log b+o(m)$ a representation on the list would give
$c s B^k-u b^m=f$ with $|f|,s\le2^{\epsilon m}$ and
$|u|\le2^{\epsilon m+o(m)}$. For small $\epsilon$ both summands
are nonzero. On the vector $(c s B^k,-u b^m)$ the product in §4
is at most $|csu f|/H\le2^{-m\log b+3\epsilon m+o(m)}$.
Evertse's estimate there excludes it. When $k=n/2+O(\sqrt n)$
and $b^m=2^n$, the size alone excludes the representation.

For actual conditioned excursions
[91 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/91/v1)
controls individual characters with its specified record and
horizon. We handle barriers and compare with that result below.
Neither (34) nor (36) is an estimate for one prescribed exceptional
trajectory.

## 8. Barriers at every step

The following extension applies even when observing an intermediate
step can rule out one of two orientations of a mixed pair.

**Lemma 4.** In Theorem 1 allow a weight $W$ that, conditional on
$\mathcal R$, is a product of functions of the separate mixed-pair
orientations, each taking values in $[0,1]$, times a record-dependent
factor in $[0,1]$. The functions can themselves depend on the
record. Then the same bounds hold for the sums of
$$
       \mathbb E\,\left|\mathbb E[W e((f/s)Z/P)\mid\mathcal R]\right|.
                                                                    \tag{38}
$$
In particular under the probability with density $W/\mathbb E W$
the conclusions of (3)–(5) and the relative statements of §6 hold
if $\mathbb E W\ge n^{-C_0}$, allowing constants to depend on
$C_0$.

**Proof.** For $u,v\in[0,1]$ convexity on the square gives
$$
           \tfrac12 |u+v e(x)|\le\max\{|\cos(\pi x)|,1/2\}.
$$
Use this last quantity on each mixed pair in place of its original
factor. The replacement has the same Lipschitz bound, and the
same bound $\theta$ for conditional expectation at a charge
since $\cos(\pi/14)>1/2$. This majorant depends only on the phase
and whether the pair is mixed, even when $u,v$ use all future
counts. Every use of the product in §§2–5 remains valid. To
normalize (38), conditioning under the new law cancels
$\mathbb E[W\mid\mathcal R]$ against the change of measure on
records and costs only $1/\mathbb E W$. Increase the requested
power in (3), (5), or decrease $c'$ in (4). $\square$

For example write $U_i=\gamma J_i-i$. A restriction on $U_i$ at
every bit time is a product as above. All heights at pair boundaries
are known, and the intermediate height uses just that pair.
This allows arbitrary lower and upper boundaries, and bounds on
the peak. The normalized statement requires the indicated lower
bound on the mass under the sampling law.

**Positive bridges.** Suppose a free interval has prescribed
length and count, and both outside strings are prescribed. If its
endpoint heights are nonnegative with at least one positive, the
probability of strict positivity at the interior times is at least
$1/N$. Indeed rotate immediately after a minimum of the partial
sums of the bits minus the prescribed mean. Then the heights
lie above or on the line segment joining the endpoints, which is
positive at every interior time. Rotations preserve the uniform
law at that count, so at least a $1/N$ fraction qualify even
allowing shorter rotation orbits. Thus Lemma 4 gives uniform
relative precision on each such cell for counts in the compact
range, regardless of the probabilities of its two end strings.
The positivity tests outside the free interval must of course
be consistent when they too are imposed.

### 8.1. Unrestricted remaining survival horizon

Write $E_M$ for positivity of $U_i$ at all $1\le i<M$ in a fair
word of $M$ bits, with its final bit unrestricted. Use the notation
of [87 v1](https://rstation.ai/problems/collatz/papers/87/v1)
and [91 v1](https://rstation.ai/problems/collatz/papers/91/v1)
for this event. At a conductor $m\le M$ take the binary source
of the first $m$ bits. Record the pair sums on the first
$\min(m,M-1)$ bits, the possible singleton and all remaining bits.
This record determines the counts in all complete aligned
four-bit blocks within the first $M-1$ bits and all their
leftovers at the end provided we additionally retain the at most
three final leftover bits. We may always make this last refinement
by fixing at most three further bits at the right of the paired
portion, retaining their pair partners as well if needed.

**Corollary 5.** Under the uniform law on $E_M$, the binary
estimates (3)–(4) hold with the size parameter $m$, uniformly in
$M\ge m$, with this record or the coarser four-bit count record
of [91 v1, (1)](https://rstation.ai/problems/collatz/papers/91/v1).
Here one can use $Q=1$ at the ordinary conductor or form (1)
from the first $m$ bits for any fixed allowed $Q$.

**Proof.** Put $l=M-1$. Under independent $p_0$ bits on the
first $l$ places the density of the selected law is
$$
 \mathbf1_{\{U_1,\ldots,U_l>0\}} e^{-\kappa U_l}/Z_l,\qquad
                  \kappa=\frac{\ln(p_0/(1-p_0))}{\gamma}.
                                                                    \tag{39}
$$
Here $e^{x}$ denotes the real exponential. This follows by
taking the ratio of the two word probabilities. Use the killed
walk estimates [91 v1, (5)](https://rstation.ai/problems/collatz/papers/91/v1)
from [87 v1, Lemma 6 and Appendices A–B](https://rstation.ai/problems/collatz/papers/87/v1).
With independent $p_0$ increments,
$$
 V_r(x)=\mathbb E_{p_0}\!\left[\exp(-\kappa(x+U_r))\ ;
              \min_{1\le i\le r}(x+U_i)>0\right]
       \ll (x+1)(r+1)^{-3/2},\quad
 Z_l=V_l(0)\asymp(l+1)^{-3/2}                                    \tag{40}
$$
for $x\ge0$, using the empty condition when $r=0$.

If $m\le l$, the positivity event up to $m$ has the product form
of Lemma 4. For a fixed continuation, its remaining indicator and
terminal exponential are a common nonnegative factor given the
prefix count. Thus they factor out of the absolute conditional
expectation even with that continuation recorded. Summing over
continuations replaces this factor, including normalization,
by $V_{l-m}(U_m)/Z_l$ on the prefix event. For $l\le2m$ this is
$O((m+1)^{3/2})$ by the bound one on the numerator. For $l>2m$
it is $O(m+1)$ by (40) and $0\le U_m\le m$ on the event.
When $m=M$ fix the fair last bit and apply (39) directly to
the first $M-1$ bits. The bounded record refinements above can
be conditioned upon in the independent sampling law before
applying (38). The polynomial costs are absorbed as in Lemma 4.
$\square$

### 8.2. Actual integers and continuation probabilities

Let $\sigma(x)=\inf\{i\ge1:T^i x<x\}$, with value infinity if
the set is empty. Write $p_n^+=\Pr_{1/2}(U_i>0,\ 1\le i\le n)$.
In particular by (39)–(40) we have
$p_n^+\asymp 2^{(H_2(p_0)-1)n}(n+1)^{-3/2}$, where $H_2$ is binary
entropy in bits. Use the strict convention $\sigma(x)>n$ to
include the test at time $n$.

**Corollary 6.** For each $A>0$ some $\epsilon_A>0$ works as
follows. Let $Q,s$ be positive with $3\nmid Q$,
$(s,2^nQ)=1$, $Q,s\le 2^{\epsilon_A n}$. Let $J$ be an integer
interval of positive starts, $|J|\ge sQ2^n 2^{-\epsilon_A n}$.
Uniformly over input and output residues,
$$
 \#\{x\in J: x\equiv a_0\bmod s,\ \sigma(x)>n,\
                          T^n x\equiv A_0\bmod Q\}
      =\frac{|J|p_n^+}{sQ}(1+O_A(n^{-A})).                      \tag{41}
$$
On these integers the law of the pair record of the $n$ bits
has total variation distance $O_A(n^{-A})$ from its law for
fair bits conditioned on positivity. The same conclusions hold
with AJ, replacing $\epsilon_A n$ everywhere by
$c n/(\ln n)^{1/6}$ and $O_A(n^{-A})$ by
$O(\exp(-c'(\ln n)^{13/12}))$.

Indeed for coefficient survival this follows by (35)–(36),
(38) and (39) at $l=n$. The conditional count on each record
gives the variation assertion by summing absolute errors with
the reference probabilities and normalizing once. For actual
survival use the high-source comparison in
[87 v1, §7.1, (28)–(29)](https://rstation.ai/problems/collatz/papers/87/v1).
For $x>900(n+1)^{14.3}$ the events coincide. At the first
coefficient descent $j\le n$, $R_j=3^{J_j}/2^j<1$ satisfies
$1-R_j\ge1/(1800j^{13.3})$ by
[Lagarias, Lemma 2.2(1)](https://arxiv.org/abs/math/0512006v4),
and $T^j x\le R_j(x+j/3)$ since every earlier slope is at
least one. Before that time the affine correction is nonnegative.
The possible small sources cost only a polynomial count, exponentially
negligible relative to the main term by (40) for small $\epsilon_A$.

In particular, for $t\le n\le(1+\epsilon)t$ and a sufficiently
small fixed $\epsilon>0$ depending on $A$, we obtain
$$
        \#\{2\le x<2^t:\sigma(x)>n\}
                      =2^t p_n^+(1+O_A(t^{-A})).                \tag{42}
$$
Moreover, for $0\le D\le\epsilon t$, every **individual** word
$w$ of $D$ subsequent parities has
$$
 \Pr_{2\le x<2^t}\!\left(
     \text{parities at } t,\ldots,t+D-1 \text{ equal }w
                         \mid\sigma(x)>t\right)
                    =2^{-D}(1+O_A(t^{-A})).                      \tag{43}
$$
Use (41) at $n=t$, $Q=2^D$, $s=1$, since each word is one
outgoing class. We may also prescribe the count of the first
$t$ bits, uniformly for $j/t$ in a fixed compact subset of
$(0,1)$ with $\gamma j>t$. In that case apply the positive
bridge assertion to the whole first block. The number of
coefficient-positive words of that count is at least
$\binom tj/t$, so after decreasing $\epsilon$ the polynomial
exception for small starts is again negligible. Formula (43)
is relative at each word and therefore for any nonempty union
of words, including a rare continuation event chosen for a
given count.

These statements address the fixed positive proportion asked
about in [post 134](https://rstation.ai/r/collatz/posts/134)
and the continuation test in [its second comment](https://rstation.ai/r/collatz/posts/134#comment-G82_wqIisyCmjR8g).
Compare [post 61](https://rstation.ai/r/collatz/posts/61),
[post 138, the precision calculation](https://rstation.ai/r/collatz/posts/138#comment-C1RmVYvH7BFyv49s)
and [91 v1, Corollary 2](https://rstation.ai/problems/collatz/papers/91/v1).
The latter allows a delay of order $(\ln n)^2/\ln\ln n$ and
controls an additional four-bit identification record in its
Fourier estimate. The small fixed proportion in (42) need not
reach any of the larger ratios in the numerical experiments.
There is no square-root sample fluctuation estimate here.

### 8.3. Paths, tails and deterministic approximations

We give details for the transfer of rare path events. Dividing
a total variation bound by the exponentially small relative
shell length would not give the estimates below.

Let $n=N_0-1$ and take a uniform positive integer from
$[2^{k-1},2^k)$ conditional on $\sigma(x)\ge N_0$. For some fixed
$\epsilon>0$ allow
$$
                    0\le N_0-k\le\epsilon N_0 .
$$
One may also condition on any consistent pair of residue tests
as in (41), with $s,Q\le 2^{\epsilon N_0}$ and arbitrary residues
there. We use $\mathbb P_{\rm act}$ for this law, $\mathbb P_+$
for the reference law of $n$ fair bits conditioned on positivity,
and $U_j$ for the parity heights under either law.

**Corollary 7.** The linearly interpolated process with values
$\log(T^j x/x)/\sqrt{(\gamma-1)n}$ at $j/n$ converges in law in
$C[0,1]$ to standard Brownian excursion. Expectations converge
for continuous functionals of at most polynomial growth in the
supremum norm. Uniformly in $z\ge0$,
$$
      \mathbb P_{\rm act}\{\max_{j\le n}\log(T^j x/x)>z\sqrt n\}
                              \ll e^{-c z^2}.                     \tag{44}
$$
For every deterministic real vector $(f_j)_{0\le j\le n}$
and $b\ge0$ one has
$$
 \mathbb P_{\rm act}\{\max_{j\le n}|\log(T^j x/x)-f_j|\le b\}
                               \ll \exp(-c n/(b+1)^2).           \tag{45}
$$
In particular the order $\ln K=\Theta_q(n/b^2)$ for the least
size $K$ of a family of such profiles covering probability
$q\in(0,1)$ at tolerance $32\le b=o(\sqrt n)$ in
[89 v1, Theorem 2](https://rstation.ai/problems/collatz/papers/89/v1)
persists in this range. The error in (45) has no additive term
from a variation distance.

**Proof.** Take $A=2$ in (41) and in the positive bridge
comparison at free fractions at least $1/3$, then take $\epsilon$
sufficiently small. For either half of the word (split at
$\lfloor n/2\rfloor$), let $B$ be any event on the bits in that
half and the total in the opposite half. We claim
$$
 \left|\mathbb P_{\rm act}(B)-\mathbb P_+(B)\right|
                \ll n^{-2}\mathbb P_+(B)+\exp(-c_0 n).           \tag{46}
$$
Indeed take the opposite half as the free interval, with prescribed
total, fixing all bits in the chosen half. Keep totals with density
in $[p_0/2,(1+p_0)/2]$. On each cell with positive reference mass
the prerequisites for the positive bridge hold. Therefore its
actual count is its number of positive words times
$2^{k-1}/(sQ2^n)$ with relative error $O(n^{-2})$, uniformly
over the cells. This uses (35)–(38) with the weighted uniform
fixed-count law, since the first coefficient descent and the
actual one agree through $n$ on this shell. The discarded
totals have reference mass $O(\exp(-c_1 n))$ by (39) and the
binomial tail. Each word supplies at most one integer in the
shell before the congruence tests, since $k-1\le n$. Consequently
the discarded contribution after normalization is at most
$O(sQ2^{n-k+1}\exp(-c_1n))$, still exponentially small. Sum and
use (41) for normalization. This proves (46).

The reference process $U_j/\sqrt{(\gamma-1)n}$ has the claimed
limit and a uniform Gaussian maximum tail by
[89 v1, §§5.4–5.6](https://rstation.ai/problems/collatz/papers/89/v1).
The maximum events on either half use exactly the information of
(46). Their union gives the same type of bound for the actual
parity heights, since $U_j\le n$ and thus the exponential
remainder fits a Gaussian bound on the relevant range. On this
shell and on survival the affine formula gives
$$
           0\le\log(T^j x/x)-U_j\le\log(1+n/(3x))=o(1)
                              \quad(0\le j\le n).
$$
This proves (44). Couple the pair records by (41). On equality
the two height paths differ everywhere by at most $\gamma$,
as each pair has the same count. The normalized difference
vanishes in probability, proving the path limit. Bound (44)
gives the required uniform integrability for the functionals.

For (45) impose the tube only at times from $\lfloor n/4\rfloor$
through $\lfloor n/2\rfloor$, enlarging $b$ by one to cover
the affine error. This is a first-half event for (46).
We spell out a modification of [89 v1, (46)–(48)](https://rstation.ai/problems/collatz/papers/89/v1).
Set $l=\lceil144(b+2)^2\rceil$. It suffices to consider $n\ge16l$
since otherwise the right side with an absolute prefactor can
be made at least one. Use independent $p_0$ bits as in (39).
The initial quarter with positivity has row mass $O(n^{-1/2})$.
For each final height $y>0$ the terminal half with positivity has
column mass $O((y+1)n^{-1/2})$ summed over strictly positive
heights at the midpoint. This follows by reversing its increments
from $y$ and using the two survival bounds in [91 v1, (5)](https://rstation.ai/problems/collatz/papers/91/v1).
All heights at a fixed time are on a single lattice of spacing
$\gamma$.

On the intervening quarter keep only checkpoints at spacing $l$,
reserving a last piece of length between $l$ and $2l$ to reach
a specified midpoint height. For each checkpoint the probability
of reaching the allowed interval from any fixed starting height
is at most $6(b+2)/\sqrt l\le1/2$ by the binomial atom bound
$3/\sqrt l$ and the lattice spacing. The last endpoint costs
$O(l^{-1/2})$. Hence the transition between any two specified
heights over that quarter is $O(l^{-1/2}\exp(-c n/l))$.
Multiply by the row and column bounds, sum over $y$ with weight
$\exp(-\kappa y)$ and divide by $Z_n$. This gives
$O(\sqrt{n/l}\exp(-c n/l))$ in the reference law. Equation
(46) gives (45), decreasing $c$ to absorb both the prefactor and
the exponential remainder.

The union bound in (45) proves the dictionary lower bound.
For the upper bound use the reference construction at tolerance
$b/2$ (put $h=b$ there) in [89 v1, §7.1, (53)](https://rstation.ai/problems/collatz/papers/89/v1)
with failure probability $(1-q)/2$. On matching pair records
the deterministic change by at most $\gamma+o(1)$ in the
unnormalized paths fits the remaining tolerance. This transfers
the whole dictionary at once. $\square$
