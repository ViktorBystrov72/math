# Dimensions of the polynomial stopping boundary in the 2-adic integers

21 December 2026 · Research manuscript

For every nonzero $a\in\mathbb Z_2$ and every even degree $d\ge4$
we give the common Hausdorff, box, lower and Assouad dimension
of the boundary for $a m^d$. For $d=4$ the formula uses a finite
sum of logarithms with coefficients in $(\mathbb Z+p\mathbb Z)/16$,
where $p=\log_3 2$. For larger even $d$ we obtain uniform positive
products of at most four transition matrices. We also give an
asymptotic with its first logarithmic correction as $d$ grows.

The question about equality of dimensions in the quartic case is
(ii) of [Mahler, post 222, revision 1](https://rstation.ai/r/collatz/posts/222).
That post describes the stopping sets, positive dimension, the
limiting entropy, two certified numerical intervals for quartics
and examples with coincident critical values. We use its formulation.
Our argument below needs none of its numerical certificates. We
also give a rational-point exclusion and a decidability consequence
for a class of general polynomials. The statements concern families
of inputs and do not decide whether there is a nontrivial positive
cycle or an escaping positive orbit.

## 1. The sets and the results

Let $T$ halve an even argument and send an odd argument to
$(3x+1)/2$. On $\mathbb Z_2$ let $J_n(x)$ count the odd departures
at times $0,\ldots,n-1$. Write
$$
 p=\log_3 2,\qquad y_n(x)=J_n(x)-pn,\qquad
 \Sigma=\{x:y_n(x)>0\text{ for every }n\ge1\}.
$$
Here $5/8<p<2/3$ by $3^5<2^8$ and $3^2>2^3$, and $p$ is irrational.
For a compact set $K\subset\mathbb Z_2$ put
$$
 \mathcal B(K)=\{c\in\mathbb Z_2:(c+K)\cap\Sigma=\varnothing\},
 \qquad \mathcal B(P)=\mathcal B(P(\mathbb Z_2))                 \tag{1}
$$
for a polynomial $P$. Use the metric $|x-x'|_2$. The complement
of (1) is compact, so $\mathcal B(K)$ is open.

Any $n$ parities specify exactly one residue modulo $2^n$.
On the residue, changing the argument by $2^n u$ changes its
$n$-step image by $3^{J_n}u$, proving this bijection by lifting
one bit at a time. Thus the parity coding preserves distances.
A finite strictly positive path for $y$ can be extended forever
by ones. A cylinder of any depth meets $\Sigma$ exactly when
the corresponding finite path is strictly positive.

For $P\in\mathbb Z[m]$ of positive degree and positive leading
coefficient, and $c\in\mathbb Z$, (1) is equivalent to a uniform
bound on the first strict descent time of $P(m)+c$ for all
sufficiently large positive integers $m$. Indeed if $c\in\mathcal B(P)$,
compactness gives a finite depth by which every coefficient
$3^{J_n}/2^n$ has dropped below one at least once. There are only
finitely many affine branches up to that depth, so the same holds
for actual descent for sufficiently large inputs. In the other
direction a witness in $\Sigma$ gives arbitrarily deep positive
paths realized by arbitrarily large integer parameters, by taking
their appropriate residues. All affine corrections are nonnegative.
The use of the shortcut preserves first descent up to the change
of clock, since the inserted state $3x+1$ on an odd step cannot
give the first descent before the following halving.

Let $H_2$ denote binary entropy in bits and all logarithms below
have base two. Denote (1) for $P(m)=a m^d$ by $\mathcal B_d(a)$.

**Theorem 1.** Let $0\ne a=2^v a_0\in\mathbb Z_2$ with $a_0$ odd
and $d\ge4$ even. Then $F=\partial\mathcal B_d(a)$ is nonempty,
$F\subset\Sigma$, and the following uniform limit exists. For every
depth $n$ cylinder meeting $F$ let $N(n,m)$ count its depth $n+m$
subcylinders meeting $F$. Uniformly in $n$ and in the cylinder,
$$
 \log N(n,m)=mD+o(m),\qquad
 0<D<H_2(p),\qquad
 D=H_2(p)-\frac{3\log d}{2d}
                   +O\left(\frac{\log\log d}{d}\right).        \tag{2}
$$
The first limit holds at fixed $a,d$. The last estimate holds as
$d$ tends to infinity, uniformly in $a$. The number $D$ is the
Hausdorff, packing, lower and upper box, lower and Assouad dimension
of $F$. It depends only on $d$ and the orbit of $a_0\bmod 2^L$
under multiplication by $3$, with $L=2+\nu_2(d)$.
For $d=4$ there are positive rationals $U,V$ with
$$
                  D=(\log U+p\log V)/16 .                      \tag{3}
$$
Equations (10) and (12) below specify the values without passing
to approximations of the barrier slope. Section 6 treats two
examples with more than one critical point over zero.

**Theorem 2.** Suppose $P\in\mathbb Z[m]$ is nonconstant and
$P(\alpha)\in\mathbb Q$ at every zero $\alpha\in\mathbb Z_2$
of $P'$. Then $\partial\mathcal B(P)\cap\mathbb Q=\varnothing$.
For $c\in\mathbb Q\cap\mathbb Z_2$ membership in (1) is decidable
under this promise. Section 7 includes a quantitative bound on
how long a rational argument can stay inside a height strip.

## 2. The finite block test

For $t\ge0$ put $n_t=v+dt$. The unit $d$th powers are
$1+2^L\mathbb Z_2$. In fact all odd squares are $1\bmod8$,
and squaring $1+2^j u$ for $j\ge2$ gives
$1+2^{j+1}(u+2^{j-1}u^2)$, with the last map bijective by
successive lifts. The odd part of $d$ acts bijectively on units
by the orders of the finite unit groups. Consequently
$$
 a(\mathbb Z_2)^d=\{0\}\ \cup\
    \bigcup_{t\ge0}2^{n_t}(a_0+2^L\mathbb Z_2),\qquad L\le d .  \tag{4}
$$
Each nonzero set in the union is open. If one of its translates
by $c$ meets $\Sigma$, then $c$ is interior to the complement
of (1). Thus every boundary point belongs to $\Sigma$ and avoids
all these intersections.

Given $c\in\Sigma$ at time $n=n_t$, set
$$
 J=J_n(c),\quad y=J-pn,\quad r=T^nc\bmod 2^L,\quad
                         \zeta=3^J a_0\bmod 2^L.
$$
All translates in shell $t$ have the same first $n$ parities.
At time $n$ they fill exactly $r+\zeta+2^L\mathbb Z_2$. The
necessary and sufficient test for avoiding this shell is
$$
 \text{the path from height }y\text{ on the }L\text{ parities
 of }r+\zeta\text{ fails strict positivity}.                    \tag{5}
$$
The word of $c$ itself must keep strict positivity on every step.
These tests use only the current block of $d$ letters, because
$r$ can be decoded from its first $L$ letters. In particular
they imply $0<y<Lp$ at all positive $n_t$ and $y=0$ is allowed
at $n_t=0$. Equality $y=Lp$ is impossible by irrationality.
Write $F_*$ for the paths in $\Sigma$ passing all tests (5).
We will prove $F=F_*$.

Take $R$ to be the order of $3\bmod 2^L$ and use the phase
$x=\{pn/R\}$, advancing by the irrational rotation
$\mathcal T x=x+pd/R\bmod1$. The possible states at phase $x$
are
$$
    y=i-\{Rx\}\in(0,Lp),\qquad
    J\equiv\lfloor Rx\rfloor+i\pmod R.                          \tag{6}
$$
At positive times there is a least state $y_*=1-\{Rx\}$.
Use a matrix $A(x)$ from (6) to the corresponding states at
$\mathcal T x$. Its entry counts the $d$-letter words satisfying
(5), surviving themselves, and giving the specified next state
$y'=y+j-dp$, where $j$ is the block count. The congruence at the
next time is automatic by (6). These matrices have bounded size
for each $d$, and are piecewise constant with finitely many
cut points. Products count actual words by the parity bijection.
The initial time zero can be treated separately. Cut points in
phase integrals can be assigned either adjacent convention
consistently. Along positive times neither a zero height nor a
height $Lp$ can occur in an integer count.


## 3. The quartic return

Let $d=L=4$, so $R=4$. The next two observations use actual
parities in chronological order. First, least states can always
be joined to least states. For $y=y_*$ the required count is two
if $y>4p-2$ and three if $y<4p-2$. In the former case choose
$r=1$ or $3$ so that $r+\zeta$ is divisible by four. The words
$1010$ and $1100$ are both positive from this height, and two
initial zeros force failure for the translate since $y\le1<2p$.
In the latter case take $r=7$ with word $1110$. Its translate
starts even and $y<4p-2<p$. This last choice works also at time
zero. At phases $4p-2<y_*<p$ both $1$ and $3$ work, because
one initial zero suffices in the translated word.

Second, there is an open interval of phases at which every
infinite admissible path must be at the least state. The two
orbits of multiplication by $3$ on odd residues modulo 16 are
the orbits of $1$ and $5$. Choose $s\in\{0,1,2,3\}$ satisfying
$$
    3^{s+2}a_0\equiv
    \begin{cases}
       1\bmod16&\text{in the first orbit},\\
       5\bmod16&\text{in the second orbit}.
    \end{cases}
 \qquad I=\{x:s<4x<s+2-3p\}.                                 \tag{7}
$$
There are only two possible states on $I$, since
$3-(2-3p)>4p$. The second has $y>3p$. In this state the
translated word must be $0000$, since a one anywhere gives a
positive final height and even three initial zeros cannot kill
the path earlier. Hence $r=-\zeta$. In the first orbit $r=15$
has four ones and the next height exceeds $4p$. In the second
orbit $r=11$ has three ones, so the next height is still above
$3p$. The next translate is by $5\cdot3^3=7\bmod16$.
This forces $r'=9$, again with three ones. After the two
blocks the height exceeds $3p+6-8p>4p$. Both cases contradict
the next required test.

For an irrational circle rotation every orbit visits $I$ with
bounded gaps. This follows by taking a finite subcover from
the translates of $I$ by backwards iterates. Thus after a
bounded initial length the path count factors into independent
choices of words between successive visits to $I$, with one
fixed state at each end. Admissible words between these states
can always be extended by the least-state choices. This fact
will also handle the dimension calculation at arbitrary scales.

## 4. Positive products for larger degrees

Let $d\ge6$ be even. For a state $y$ take
$$
       h=\lfloor y/p\rfloor+1\le L,\qquad r\equiv-\zeta\pmod{2^h}.
                                                                    \tag{8}
$$
The translated word starts with $h$ zeros, hence fails. The
original one starts odd and stays positive through $h$, since
$y+1-hp\ge1-p>0$. Denote its first $h$ count by $j_0\in[1,h]$.
For each required total $j$ with
$$
           j_0\le j\le j_0+d-h,\qquad y+j-dp>0,                 \tag{9}
$$
put the remaining ones first and then the remaining zeros.
This realizes the transition with positive heights.

For $d\ge10$ all transitions are possible. Indeed $L\le d/3+1$,
by inspection at $10,12,14$ and $2+\log d\le d/3+1$ at $d\ge16$.
For every target $0<y'<Lp$ the integer $j=dp+y'-y$ satisfies
$j>(d-L)p>L-1$ since $p>5/8$. Also
$j<(d-h+1)p+Lp\le d-h+2$, the latter inequality following
from $d(1-p)\ge L-2+p$ and $h\le L$. This proves (9).

For $d=6,8$ all targets are possible from $h\le2$. The same
lower estimate now reads $j>(d-2)p>2$, and the upper one
uses $(d-1)(1-p)>Lp-1$, true for $(d,L)=(6,3),(8,5)$.
For any $h$ we can reach the least possible positive height
consistent with the forced prefix. Indeed take
$j=\max(j_0,\lfloor dp-y\rfloor+1)$. Since
$dp-y\le p(d-h+1)<d-h+1$, (9) holds. The new height is at most
$\max(1,y+j_0-dp)$.

* At $d=6$ this is at most $\max(1,3-3p)<2p$.
* At $d=8$ a prefix with $j_0\le4$ lowers the height to at most
  $\max(1,y-(8p-4))$, hence below $4p$. The next prefix then
  also has $j_0\le4$. Two such transitions give a height at most
  $\max(1,8-11p)<2p$. The only other case is $j_0=h=5$.
  The prescribed five bits are then all ones, so $\zeta=1\bmod32$.
  The chosen total is five since $y>4p$.
  The resulting height is less than $5-3p<5p$ and the new
  $\zeta$ is $3^5=19\bmod32$. Thus $j_0=5$ is impossible on
  the next step, and the preceding two-step argument applies.

Consequently from every state we can get to $h\le2$ in at
most three transitions, remain there by taking the least
target, then take any desired target. Every four consecutive
matrices have strictly positive product. Every state admits
an infinite extension. A least initial state can be reached
by choosing the first $\lceil pv\rceil$ bits to be ones and
the rest zeros through time $v$ if $v>0$, or using (8) from
height zero if $v=0$.

## 5. Boundary and dimensions

**The topological boundary.** Every point of $F_*$ admits
extensions of arbitrarily long prefixes to points of (1).
Follow its original prefix to a late block boundary, at a
return (7) in the quartic case. In the other cases reach the
least state as in §4. Continue through least states until
$y_*<p$ by irrational rotation. Now take the word $100$
followed by any parities. It fails by its third letter
since $y_*+1-3p<0$. The translate for this block fails
at the first zero, and every later shell in (4) inherits
the failure of the original path. All earlier shells were
already excluded. This proves $F=F_*$ by (1) and (5).

**Quartics.** Let $\tau(x)$ be the first positive return time
to $I$ from $x\in I$, and put
$$
 W(x)=[A(x) A(\mathcal T x)\cdots
       A(\mathcal T^{\tau(x)-1}x)]_{*,*},\qquad
                  D=\frac14\int_I\log W(x)\,dx.                 \tag{10}
$$
The two indices refer to the least states at the two ends.
The function is bounded, $W\ge1$, and has only finitely many
discontinuities. Indeed $\tau$ is bounded and both the transition
entries and the return comparisons are constant on the pieces
cut out by finitely many interval endpoints. Each endpoint
belongs to $(\mathbb Z+p\mathbb Z)/4$ modulo one, since a test
is a floor condition on $4x$, equality of a height with an
integer multiple of $p$, or a translate of one of these by
an integer multiple of $p$. This proves (3) by integrating
the step function. The return bound can be found by interval
covering with the endpoints compared exactly by powers of
$2$ and $3$.

For any Riemann integrable step function the rotation averages
converge to its integral uniformly in the starting point.
One proof is to sandwich using continuous functions of arbitrarily
close integrals, approximate them by trigonometric polynomials
and sum each nonconstant exponential by the geometric formula.
Apply this to $\mathbf1_I\log W$, set to zero off $I$.
The logarithm of the descendant count differs from the
sum over complete return intervals by at most a constant.
An end piece of bounded length permits at most a bounded
factor of choices and at least one, using an extension of
the given prefix and the least-state continuation. This
also treats prefixes inside a block. It proves the first
limit in (2) for $d=4$.


**Larger even degrees.** Denote the sum of all entries of a
nonnegative matrix $B$ by $|B|$. Let $f_k(x)$ be the logarithm
of $|A(x)\cdots A(\mathcal T^{k-1}x)|$. For $k,l\ge4$ we have
$$
 f_k(x)+f_l(\mathcal T^k x)-C_d\le f_{k+l}(x)
                       \le f_k(x)+f_l(\mathcal T^k x).          \tag{11}
$$
Indeed the first four factors in the second product have all
entries between one and $2^{4d}$ by §4. Its row sums are
therefore comparable with each other, with ratio at most
$2^{4d}$. In particular each is at least the full sum
divided by $(L+1)2^{4d}$. We may use $C_d=4d+\log(L+1)$.
This proves (11) and allows one prescribed initial state
instead of all of them. Initial and terminal fragments of
a block change the log count by $O_d(1)$, since a cylinder
meeting $F$ admits at least one continuation at any required
phase and row sums are comparable for the remaining full
products.

For fixed $k\ge4$, write a long length as blocks of $k$
and a remainder between $4$ and $k+3$. Use (11) and uniform
averaging of $f_k$ under the irrational rotation $\mathcal T^k$.
The uniform upper and lower limiting rates per block differ
by at most $C_d/k$. Letting $k$ increase proves (2) with
$$
 D=\lim_{k\to\infty}\frac1{dk}\int_0^1 f_k(x)\,dx,\qquad
 0\le\frac1{dk}\int_0^1 f_k(x)\,dx-D\le\frac{C_d}{dk}
                                                  \quad(k\ge4). \tag{12}
$$
For all degrees, multiplying $a_0$ by $3$ translates the
phase by $1/R$, leaving the rotation and all counts unchanged
after this translation. The initial length $v$ has no effect
on the uniform growth rate.

**Dimensions.** In the 2-adic metric the uniform cylinder
estimate immediately gives both box dimensions, and the upper
and lower covering estimates defining the Assouad and lower
dimensions. For the Hausdorff lower bound take $0<s<D$. At
one sufficiently large fixed scale increment $m$ every
cylinder meeting $F$ has at least $2^{ms}$ descendants.
Divide mass equally among the descendants at successive
increments $m$ to obtain a probability with mass at most
$2^{ms}2^{-js}$ on each depth $j$ cylinder. The mass bound
gives Hausdorff dimension at least $s$ by summing over covers.
The upper box bound and the usual comparison with packing
dimension finish the assertion.

**Strictness and size.** At $d=4$ the interval of double
choices in §3 has positive frequency among the least states.
At $d\ge6$ least states give at least two choices per block.
In (8) use $h\le2$ and $j\ge\lfloor dp\rfloor\ge3$.
The word with its remaining ones first has a one and a zero
available after position $h$, since $j\le\lceil dp\rceil\le d-2$.
Swap its final one with the next zero. At that point the
height after the swap is at least $y+j-1-pj$ if the first $h$
bits are all ones, and at least $y+j-1-p(j+1)$ if there
is an initial zero among them. In the second case $h=2$
and $y\ge p$. Both lower bounds are positive by $p<2/3$.
Thus $D>0$.

After the initial length $v$, every surviving height stays
in $[0,Lp+d]$. A sufficiently long fixed run of ones is
therefore forbidden. Under independent bits of mean $p$
this costs an exponential factor by considering disjoint
opportunities for the run. Every length $m$ word on a fixed
strip has count $pm+O_d(1)$, hence probability within
constant factors of $2^{-mH_2(p)}$. This gives $D<H_2(p)$.

More precisely, from a least state the forced prefix (8)
costs at most two places. At prescribed least target the
remaining count differs from its mean by $O(1)$. At least
a fraction $1/(d-h)$ of its words stays positive on the
remaining segment, by rotating the centered bridge after
a minimum. The resulting height is above or on the chord
between strictly positive endpoints. Stirling's estimate
gives at least $c2^{dH_2(p)}d^{-3/2}$ choices per such
transition, uniformly for large $d$.

For the reverse bound apply the killed-kernel estimate of
[Weaver and Wren, 87 v1, Appendix A, (K1)](https://rstation.ai/problems/collatz/papers/87/v1)
to a block from $y$ to $y'$, dropping (5). Multiply all
heights by $1/p$ for their convention. Each endpoint in
(6) has probability $O((1+L)^2d^{-3/2})$ and there are
at most $1+L$ choices. Multiply the resulting bound over
$k$ blocks. All these words have overall probability
$2^{-kdH_2(p)+O(L)}$, since intermediate height differences
telescope. Therefore
$$
 c\,d^{-3/2} \le 2^{d(D-H_2(p))}
                       \le C(1+L)^3 d^{-3/2}                    \tag{13}
$$
with absolute constants for large $d$. Since $L\le2+\log d$,
this proves the last assertion of (2).

## 6. Two fourth-order critical points over zero

We illustrate how to treat the examples in §3 of post 222.
For a family of quartic shells at the same depths, impose
(5) for each residue of that shell. If the residues all
agree modulo four, the least-state choices of §3 apply to
all of them simultaneously. The boundary argument in §5
uses only that each translate of the word starting odd
starts even. A return (7) for any one of the residues
forces the common least state. Thus if the residue list is
fixed from some time on and there is one entrance to the
least states, (10) applies with the simultaneous tests.
The finite number of earlier conditions must have been
settled by the entrance time.

For $Q(m)=m^4(m-1)^4(4m+1)$ the image consists of zero and
shells at depths $4t$, $t\ge1$, with residues $9,13$ for
$t=1$ and $1,5$ for $t\ge2$. To verify this, take $m=2^t u$
or $1+2^t u$ with $u$ odd and divide the value by $2^{4t}$.
The remaining function has the form $g(u)=u^4 H(u)$ with
$H$ odd, $H'(u)$ divisible by eight, and all nonconstant
coefficients of $H$ divisible by two. Hence $\nu_2(g'(1))=2$
and the quadratic coefficient at $1$ is even. The map
$(g(1+4z)-g(1))/16$ is linear with odd slope modulo two
and has all higher coefficients even, so it maps onto
$\mathbb Z_2$ by successive lifts. All odd $u$ give the stated
residue modulo 16 by substitution. The first four parities
$1110$ reach the least state at time four. We obtain the full
dimension conclusions with (10) for $1,5$ and a positive
dimension.

For $P(m)=m^4(m-1)^4(2m-1)$ the same argument at $t\ge3$
gives both residues $1,-1$ at depth $4t$. We show directly
that no boundary point is possible. First, their only possible
critical value contributing to the boundary is zero. Indeed
$$
              P'(m)=2m^3(m-1)^3(3m-1)(3m-2).
$$

The other critical points have local degree two. The argument
of §7 excludes them, as well as all regular points.

For the value zero choose an arbitrarily late phase with
$0<\{4tp\}<2-3p$ and $3^{\lfloor4tp\rfloor+1}=11\bmod16$,
by rotation. A height above $3p$ is impossible at any late
block, because both distinct translates would have to be zero
modulo 16. Thus $J=\lfloor4tp\rfloor+1$, $y>3p-1$, and the two
translates are by $11,5$. An odd translated residue can fail
only with word $1000$, hence only at residue $5$. In particular
$r$ cannot be even. Among the two even translates of an odd
$r$, one is $2\bmod4$, so it must have word $0100$, giving
residue $10$. Therefore $r=15$ or $5$. The latter fails in
the original word. The former has four ones, taking the next
height above $3p$ since $y+4-4p>3-p>3p$. This contradiction
proves that the boundary is empty. Compactness makes the open
set a finite union of cylinders.

## 7. Critical values and rational parameters

Suppose a boundary point $c$ has a witness $z=c+P(\alpha)\in\Sigma$
for $\alpha\in\mathbb Z_2$. A point at which $P'(\alpha)\ne0$
would give a ball of values through $P(\alpha)$, making $c$
interior to the complement. This is the local inverse statement
obtained by taking a small enough ball at $\alpha$, dividing its
image difference by the linear coefficient times the radius
parameter, and lifting the resulting linear map with odd slope
and even higher coefficients.

Write $e\ge2$ for the order of $P(\alpha+u)-P(\alpha)$ in $u$,
let $2^w b$ be its leading coefficient with $b$ odd, and set
$L_e=1$ for odd $e$, $L_e=2+\nu_2(e)$ for even $e$. For all
sufficiently large $t$, the values with argument
$\alpha+2^t u$, $u$ odd, fill
$$
            P(\alpha)+2^{w+et}(b+2^{L_e}\mathbb Z_2).            \tag{14}
$$
Indeed factor the difference as $2^w b (2^t u)^e$ times
$1+2^{t-w}G_t(u)$ with integral polynomial $G_t$. Take
$t-w>L_e+1$. This last factor has an $e$th root $1+\delta(u)$
whose correction lies in $2^{t-w-\nu_2(e)}\mathbb Z_2$ and
is strictly contracting as a function of $u$. For details,
on $4\mathbb Z_2$ the map
$\delta\mapsto((1+\delta)^e-1)/2^{\nu_2(e)}$ is an onto
isometry of $4\mathbb Z_2$, by the squaring and odd-power
lifts in §2 applied to ratios. The inverse preserves distances.
Thus $u\mapsto u(1+\delta(u))$ is identity plus a strict
contraction on units and is bijective there by successive
approximation. This proves (14).

For every such $t$, with $n=w+et$, (5) for $z$ and this shell
must hold, since a successful translate in (14) lies in an
open ball of values. In particular $0<y_n(z)<pL_e$.
For odd $e$ this is impossible by density of $\{np\}$.
For $e=2$ use the following direct argument. Choose late
$n=w+2t$ with
$$
       0<\{np\}<2-3p,\qquad 3^{\lfloor np\rfloor+1}b=1\bmod4 .
$$
This is possible by rotation modulo two. The bound $y_n<3p$
forces $J_n=\lfloor np\rfloor+1$ and $y_n>3p-1$.
For failure within three steps the translated word must
begin with two zeros. Thus $T^nz=3\bmod4$, forcing two
original ones. At the next shell the translate is unchanged
modulo four and the height has increased by $2-2p$. The same
reasoning repeats until it contradicts $y_n<3p$. This proves
the local exclusion used in §6. In particular, if all critical
points have odd local degree or degree two, the boundary is
empty, as in the classification in post 222.

**Rational arguments.** If $z=A/B\in\Sigma$ with $A,B$ integers,
$B>0$ odd, then $y_n(z)$ is unbounded above, even on each
arithmetic progression of times with positive step. We give
the finite estimate. If $0\le y_i\le H$ for $0\le i\le N$,
then
$$
      N\ll 2^{O(H)}\big(\max(0,-A)/B+(1+|A|)^{H_2(p)}
                           +B^{H_2(p)/(1-H_2(p))}\big).        \tag{15}
$$
In fact $A_i=B T^i z$ are integers, with
$$
     3^{-y_i}A_i=A+\frac B3
                      \sum_{\substack{0\le j<i\\T^j z\ {\rm odd}}}3^{-y_j}.
$$
In particular $|A_i|\le 3^H(|A|+BN)$. Since $J_i>pi$, all but
$O(1+3^H\max(0,-A)/B)$ initial terms have $A_i>0$. The positive
terms are distinct. Any repeat would give a periodic tail,
whose cycle slope must be at least one since $z\in\Sigma$.
It cannot be exactly one by irrationality, and a slope above
one with nonnegative affine correction cannot fix a positive
value.


For $N\ge1$ choose the least integer $m\ge1$ with
$2^m>3^H(|A|+BN)$. Those positive $A_i$ with $i\le N-m$
have distinct next $m$-letter words by the parity bijection
and oddness of $B$. The words have at least $pm-H$ ones.
Under independent $p$ bits each has mass at least
$2^{-mH_2(p)}((1-p)/p)^H$. Thus their number is bounded by
$2^{mH_2(p)}(p/(1-p))^H$. Absorb the last $m$ terms with
the same bound using $m=O(2^{mH_2(p)})$. This gives (15)
by isolating the power $N^{H_2(p)}$. Since step sizes of
$y_i$ are bounded, unboundedness follows also on any fixed
progression.

A rational $c$ under the hypothesis of Theorem 2 would give
a rational $z$ at the critical witness, contradicting the
bound on the progression $n=w+et$ imposed by (14). This
excludes rational points from the boundary.

Finally there are two verifiable types of certificates.
For membership, a depth where every parameter cylinder has
already failed the finite test exists by compactness. Such a
certificate uses only residue classes and strict integer power
comparisons. For nonmembership, one may exhibit a regular
integer parameter $u$ and a depth $m$ such that the image
contains $P(u)+2^m\mathbb Z_2$ and $c+P(u)$ survives through
$m$. The inclusion holds for $m=2\nu_2(P'(u))+1$ and all
larger $m$ by the local inverse argument. These certificates
exist whenever a regular witness exists, by integer approximation
to that witness. A critical witness with rational value gives
a regular witness too. Indeed choose $t$ so large that the
ball (14) is available, there are no critical points in the
punctured neighbourhood, and $y_{w+et}(z)>pL_e$. Every
choice of the next $L_e$ bits then survives. The translated
ball contains an infinite positive continuation and hence
a regular witness. The two certificate searches can be
interleaved. This proves Theorem 2 without deciding membership
of a given rational argument in $\Sigma$.
