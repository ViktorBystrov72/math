# Smaller Collatz visitors at arbitrary incoming times on truncated valuation alphabets

21 December 2026 · Research manuscript

Take the ordinary positive Collatz map. Among odd starts whose first
$n$ Syracuse gaps are in $\{1,2\}$, a positive limiting fraction
have **no smaller positive visitor at any incoming time** through
the $n$-th odd iterate. The conditional fraction converges
exponentially in $n$ for natural density, and also on a specified
logarithmic range of $n$ for actual integers in $[X,2X)$.
The same holds for $\{1,2,3\}$. The unconditional odd-density bases
are $3/4$ and $7/8$. We also give the exact base on each larger
truncated alphabet, and a joint statement for two classes of ternary
source residues on the same infinite word.

We use the biased pair estimate and the shorter competitor theorem
of [Binary and truncated ballot rates](binary-inverse-survival.md)
(BI). The additional argument estimates every positive excess in a
matched inverse word, including the cost of all possible further
inverse steps. The result allows the competing visitor to take
arbitrarily many more steps than the native path.

## 1. The two clocks

Write $C(x)=x/2$ for even $x$ and $3x+1$ for odd $x$. Let $T$
halve even inputs and take $(3x+1)/2$ on odd inputs. On positive
odds let $Sx=(3x+1)/2^{v_2(3x+1)}$. Let
$$
 H(x)=\inf\{i\ge0:T^i x=T^j y\ \text{for some }1\le y<x,\
                                                      j\ge0\}.
$$
An empty infimum is infinite. For a chronological valuation word
$w=(g_1,\ldots,g_n)$ write
$$
 D_i=\sum_{j=1}^i g_j,\quad h_i=D_i-i,\quad
 N_i=\sum_{j=0}^{i-1}3^{i-1-j}2^{D_j},\quad V_i=N_i/3^i,
 \quad\tau_i=2^{-D_i}N_i\bmod3^i .                               \tag{1}
$$
On its exact cylinder of positive odd starts,
$g_j=v_2(3S^{j-1}x+1)$ and
$$
           S^i x=T^{D_i}x=C^{D_i+i}x=(3^i x+N_i)2^{-D_i}.
$$
A visitor at an earlier site can follow the remaining native path.
Conversely a visitor to the final odd site itself suffices.
Passing to the odd part of an incoming start can only decrease
that start. An ordinary orbit visits an odd target exactly when
the shortcut orbit does. Therefore
$$
 H(x)>D_n(x)\quad\Longleftrightarrow\quad
 x=\min\{y\ge1:\ C^j y=S^n x\text{ for some }j\ge0\}.            \tag{2}
$$
This includes visitors to $x$ itself at native time zero.
Escaping positive orbits and cycles correspond under these three
maps, since the omitted terms are above the next odd value and
the intervening steps are forced.

Write $\gamma=\log_2 3$, $\ell=\gamma-1$ and
$a=H_2(1/\gamma)$, where $H_2$ is binary entropy in bits.
For integers $2\le L\le\infty$ use
$$
 \mathcal A_L=\{1,\ldots,L\},\quad F_L(t)=\sum_{g\in\mathcal A_L}t^{g-1},
 \quad P_{L,t}(g)=t^{g-1}/F_L(t),\quad m_L(t)=1+tF_L'(t)/F_L(t).
$$
At $L=\infty$ all positive letters are allowed. We use independent
letters and the open interval
$$
                0<t<1,\qquad F_L(t)<2,\qquad m_L(t)<\gamma .      \tag{3}
$$
Write $\lambda_L$ for the right side of (6) below and put
$$
 c_L=-\log_2\lambda_L,\qquad B_L=c_L/(1-a),\qquad
 B_L^+=c_L/(1-\alpha_0),\qquad \alpha_0=0.9374496.              \tag{4}
$$
For $L=2,3$ the means at $1/2$ are $4/3$ and $11/7$,
respectively, and $\lambda_L=\Lambda_L:=1-2^{-L}$.

**Theorem 1.** For $L=2,3$ there is $s_L^*>0$ such that for
each fixed $\delta>0$, uniformly for $\log_2 X\ge(B_L+\delta)n$,
$$
 \#\{X\le x<2X:\ x\text{ odd},\ w_n(x)\in\mathcal A_L^n,\
                     H(x)>D_n(x)\}
   =\frac X2\,\Lambda_L^n\big(s_L^*+O_\delta(e^{-c_\delta n})\big).
                                                                    \tag{5}
$$
Here $c_\delta>0$. For natural density relative to odd positive
integers the corresponding formula is
$\Lambda_L^n(s_L^*+O(e^{-cn}))$.
Under natural density, for every $2\le L\le\infty$ the $n$-th
root of the relative odd density tends to
$$
          \lambda_L=\inf_{0<t\le1/2}\frac{F_L(t)}2(2t)^{-\ell}. \tag{6}
$$
The same root holds in octaves with $\log_2 X\ge(B_L+\delta)n$.
The transfer from density to the octave holds in total variation
over the words, by (23). These results use no arithmetic separation.

With the additional inputs stated in §8, for $L=2,3$ one may
replace $B_L$ with $B_L^+$ in (5) and (23). For orientation,
the elementary ranges include $n\le0.12057\log_2 X$ and
$n\le0.25977\log_2 X$, respectively. The additional ranges
include $n\le0.15070\log_2 X$ and $n\le0.32468\log_2 X$.

### 1.1. Ternary source shares

Let $\pi$ be Haar probability on $\mathbb Z_3$ and $\pi_A$ its
conditional probability on a fixed residue class $A$ of positive
measure. Allow also $A=\mathbb Z_3$. Given a word $w$ and a ternary
source $x_3$, compare the native inverse affine function
$$
              f_w(z)=2^{D_n(w)}3^{-n}z-V_n(w)
$$
at endpoint $z=(3^n x_3+N_n(w))2^{-D_n(w)}\in\mathbb Z_3$
with all inverse words of all finite lengths, including the empty
identity. A word $v$ of length $r$ is legal if
$z\equiv\tau_r(v)\bmod3^r$. This means every inverse step
$z\mapsto (2^g z-1)/3$ is integral over $\mathbb Z_3$, by successive
reduction. For an odd positive integer endpoint such steps also
give odd positive integers. The **order** of affine functions is
lexicographic on their real coefficients (slope, intercept).
There is no order test on ternary numbers.

Say that $w$ survives at $x_3$ when no legal inverse has a smaller
affine pair. Write $p_A(w)$ for its $\pi_A$ probability. This
definition uses a measurable countable union of loss sets, without
taking its topological closure. For each length and total there
are finitely many words, with distinct numerators by reading
successive powers of two in (1). Equal slopes force equal lengths
and totals. Thus a minimum, when attained, is unique.

A loss on a prefix persists at the endpoint after appending the
rest of the native word to the rival. Conversely, delete a longest
common suffix from a smaller rival. If the rival becomes empty,
there is a ballot violation $D_i>\gamma i$ at the remaining
native prefix. Otherwise the comparison is at a different last
letter or at native time zero, and is decided by the same
lexicographic order. The legality is unchanged at the actual
prefix endpoint. Hence survival is prefix closed for fixed
ternary source. On ballot words it is the unpaid event of
[152 v1, Definition 1.3](https://rstation.ai/problems/collatz/papers/152/v1),
including the intercept check in the case of equal slopes.

**Theorem 2.** For fixed classes $A_1,\ldots,A_k$, $k\ge1$, set
$$
       S_n(t)=\mathbb E_{w\sim P_{L,t}}\prod_{\nu=1}^k p_{A_\nu}(w).
$$
On (3), $S_n(t)$ decreases to a real analytic function $S(t)$
with $S_n(t)-S(t)=O(e^{-cn})$ locally uniformly. For each such
list the limit is either identically zero or everywhere positive
on that interval. It is positive if every $A_\nu$ is one of
$$
    \mathbb Z_3,\quad 3\mathbb Z_3,\quad
                       1+3\mathbb Z_3,\quad 7+9\mathbb Z_3.       \tag{7}
$$
On $2+3\mathbb Z_3$ even the empty native word loses. For
$A_1=\mathbb Z_3$, $k=1$ the value at $t=1/2$ gives $s_L^*$
in (5). Taking two independent source residues for the **same**
word in (7) shows that a positive fraction of infinite words
have positive all-horizon shares simultaneously in
$3\mathbb Z_3$ and $7+9\mathbb Z_3$. Indeed the expectation
of their product is positive by dominated convergence.

The distinction between an infinite sampled word and one prescribed
positive integer matters here. Statements about positive starts
below are for finite native horizons. We make no assumption that
a positive integer realizes an infinite symbolically surviving word.

## 2. Inputs on the sampled branch

For equal-length words $w,v$ of length $n$ call $v$ new when
$\tau_n(v)=\tau_n(w)$ and $v_n\ne w_n$. Write
$d=D_n(v)-D_n(w)$. The rival source at matched depth is then
$$
                y_v=2^d x_3+c_v,\qquad
                c_v=2^d V_n(w)-V_n(v)\in\mathbb Z[1/2].         \tag{8}
$$
When $d\ge0$ the offset is an integer. This follows by multiplying
the endpoint congruence by the appropriate power of two.

Here are the inputs from BI on (3).

1. [BI, Lemma 4](binary-inverse-survival.md) gives
   $P_{L,t}(\exists\text{ new }v\text{ with }d\le0)\le C e^{-cn}$.
   [BI, (23)](binary-inverse-survival.md) gives the same for first
   failure at $n$ of the ballot or asymptotic inverse comparisons
   restricted to at most $n$ odd steps. For small $t$ both rates
   can be taken to be $c_0 t$ with $c_0>0$ fixed.
2. We need the opposite orientation of the biased pair in
   [BI, Lemma 3](binary-inverse-survival.md). For clarity, let
   $X$ have shortcut parity bits with a one at zero and successive
   gaps from $P_{L,t}$. Fix $Y=3^b X+c'$ for integer $b\ge0$ and
   $c'\in\mathbb Z$. Let $\mathcal T$ be the first time with
   $T^j X=T^jY$ and $J_X(j)=b+J_Y(j)$, where $J$ counts odd
   inputs before that time. With
   $\lambda=\frac12\ln(1/(F_L(t)-1))>0$ we have
   $$
      \Pr(\mathcal T=N)\le C e^{\lambda b-\kappa N}.              \tag{9}
   $$
   Here $\kappa$ is locally bounded below by a positive constant
   and may be $\kappa_0 t$ for all sufficiently small $t$.

To verify the second input from that proof, use the signed count
$j_i=b+J_Y(i)-J_X(i)$, now starting at $b$. The two states have
odd coefficients in their common remaining digits, and activity
of the next step is still predictable. The supermartingale in
BI (9) starts at $e^{\lambda b}$. The real difference estimate
BI (10) starts at the first zero of $j_i$ and so is unchanged.
In BI (12) the first term becomes $3^{J_Y(N)}c'$.
It is still prescribed by the record of active positions and
common counts. At common ones the two future counts still differ
by $-j_i$ when $j_N=0$. Hence the backward parity tests, the
stationary renewal argument and the small-$t$ rates apply without
further change. All these estimates are finite-cylinder statements.

## 3. New competitors of positive excess

For a fixed $w$ put $\mathcal V_d(w)=\{v:\ v\text{ new at }n,\ D_n(v)-D_n(w)=d\}$. We will show that outside a set of sampled
words of probability $O(e^{-cn})$,
$$
                     \sum_{d\ge1}4^{-d}|\mathcal V_d(w)|
                                      \le C e^{-cn}.             \tag{10}
$$
For small $t$ both rates can be taken at least
$c_1 t/\ln(1/t)$, with $c_1>0$ fixed. The estimate is for typical
words. A bound on a weighted sum in expectation without the
exceptional set is unnecessary.

Choose
$$
 0<\epsilon\le\min(1/8,\kappa/(8(1+\lambda))),\qquad
                      \alpha=\epsilon\ln 2/4.
$$
For small $t$ take the upper choice so $\epsilon\asymp t/\ln(1/t)$.
We claim that except with exponentially small probability
$$
         V_n(w)\le e^{\alpha n},\qquad
         V_n(v)\le 2^d e^{2\alpha n}\quad
                           (d\ge1,\ v\in\mathcal V_d(w)).         \tag{11}
$$
The first inequality follows from the uniform fractional moment
of $V_n$ in BI (18). For small $t$ the first moment is uniformly
bounded. Choose $0<\xi<1$ small. Exclude a short rival, meaning a
new competitor of nonpositive excess, on **any** suffix of length
at least $\xi n$, using a union bound and BI Lemma 4. Also require
$$
       \sum_{j=n-\lceil\xi n\rceil+1}^n (w_j-1)
                                     \le \alpha n/\ln2 .         \tag{12}
$$
This fails with exponentially small probability by exponential
Markov, since the gaps have an exponential moment. For small $t$
we may take $\xi=c_2\epsilon/t$ with $c_2>0$ small and fixed:
$\ln\mathbb E e^{\lambda'(g-1)}=O(t)$ at fixed small $\lambda'>0$,
so the error rates for (12) and the suffix exclusions are both
at least a fixed positive multiple of $\epsilon$.

For a new $v$ let $H_i=D_i(v)-D_i(w)$. If $n-i\ge\xi n$ then
$H_i<d$. Indeed the suffixes still collide modulo $3^{n-i}$
by (1), and $H_i\ge d$ would make the suffix a short rival.
For the remaining $i$, $H_i-d$ is at most the sum in (12).
Thus $2^{H_i}\le2^d e^{\alpha n}$ for every $i$. Applying this
termwise in (1) proves (11), including simultaneously all
arbitrarily large $d$.

For fixed $d$ the integers $c_v$ in (8) are distinct by numerator
injectivity at fixed total. By (11) their number is at most
$C2^d e^{2\alpha n}$. Hence $d>\epsilon n$ contributes at most
$C e^{2\alpha n}2^{-\epsilon n}$ to (10).

For $1\le d\le\epsilon n$ use (9). Choose a large positive odd
representative $X$ of the cylinder of $w$. If $v$ occurs then
$X'=2^d X+c_v$ has gaps $v$ and the same odd endpoint, by the
successive inverse steps in §1. After $d$ shortcuts on $X'$ we
have $Y=3^b X+c'$ with $0\le b\le d$. The integers $b,c'$ are
fixed by $d,c_v$ since $X'\bmod 2^d$ is fixed. The last odd
positions before the common endpoint in aligned time are
$D_n(w)-w_n$ and $D_n(w)-v_n$. The former is at least $n-1$,
and the later position is active since the last gaps differ.
Thus the first balanced absorption is at some $N\ge n$.
For each $d,c_v$ the probability costs $O(e^{\lambda d-\kappa n})$
by summing (9). Crucially (11) puts **all** $c_v$ in a deterministic
integer interval of length at most $C2^d e^{2\alpha n}$.
A union bound therefore costs at most
$$
       C(n+1)\exp\big((\lambda\epsilon+\epsilon\ln2
                                        +2\alpha-\kappa)n\big),
$$
exponentially small with the stated choices. This proves (10).
All choices can be made locally uniform on (3).

## 4. Arbitrary excess depth and the initial positive family

The gain of an inverse word $v$ of length $r$ is
$G(v)=3^r2^{-D_r(v)}$, the reciprocal of its slope. We use
the first-crossing argument of
[100 v2, §3](https://rstation.ai/problems/collatz/papers/100/v2),
[177 v1, §7](https://rstation.ai/problems/collatz/papers/177/v1)
and [178 v1, §2](https://rstation.ai/problems/collatz/papers/178/v1).
For a Haar ternary root, the probability of any legal inverse
word with gain $>B$ for $B\ge1$ is at most $B^{-2}$.
In fact take words in inverse order at their first such crossing.
Their probabilities under the independent letter law $3\cdot4^{-g}$
sum to at most one by prefix freeness. An individual probability
is $3^{-r}G(v)^2$, and its legality has Haar measure $3^{-r}$.
This proves the bound. Equivalently one may use inverse shortcut
bits with probabilities $1/4,3/4$ for doubling and odd inversion.

A first loss at native step $n\ge1$ by a rival of more than $n$
odd steps must use a different last gap. Its last $n$ letters
constitute a new competitor in (8). Its earlier letters must
have gain strictly larger than $2^d$, since equal slopes would
force equal lengths. For $d\le0$ use BI Lemma 4. For $d>0$
the affine map (8) preserves Haar measure. The probability of
any such further gain is at most $4^{-d}$, or at most
$\pi(A)^{-1}4^{-d}$ conditional on $A$. On the exceptional set
in §3 bound the probability by one. Else sum using (10).
Together with BI (23), this bounds the probability of first
loss at $n$ in the joint experiment of Theorem 2 by
$$
                 C_{L,t,A_1,\ldots,A_k}e^{-cn}.                  \tag{13}
$$
A union bound covers all $k$ tests. For all small $t$ the rate
may be taken to be $c_3 t/\ln(1/t)$ with fixed $c_3>0$.

### 4.1. A direct lower bound on two ternary classes

For the seed take words beginning with eleven ones, then using
only letters one and two with no adjacent twos. These satisfy
all shallower comparisons by BI §5. Every nonidentity matched
pullback on every prefix has
$$
     d\ge1,\qquad c_v\text{ a positive odd integer},\qquad
     c_v<\beta 2^d-1,\qquad
     \beta=1+6(2/3)^{11}<13/12.                                 \tag{14}
$$
Indeed BI (24) and the cone argument there give slope parameter
at most seven when reaching the initial run in reverse order.
The eleven ones take it to at most $\beta$. On a shorter prefix
of the initial run the parameter stays at one. The strict cone
bound excludes $d=0$ except at the identity. In particular at
each $d\ge1$ there are at most $\beta 2^{d-1}$ possible $c_v$,
even after taking the union over all horizons. The event of a
further gain $>2^d$ at $2^d x_3+c_v$ only depends on $d,c_v$.
We need no sum over the number of occurrences of the pair.

For a uniform root conditional on its class modulo three the
crossing bound at $B\ge1$ is zero in class zero, at most
$3/(4B^2)$ in class one, and at most $3/B^2$ in class two.
Indeed class zero permits only doublings, and in class one a
doubling is required first, giving a root uniform in class two
and new threshold $2B$.

Take first $x_3\in3\mathbb Z_3$ uniformly. The identity cannot
lose at time zero. At $d=1$ only $c_v=1$ is possible and
$2x_3+1$ is uniform in class one. The union of losses at
$d\ge1$ costs at most
$$
                      3/16+3\beta/4<1,                           \tag{15}
$$
using $3\cdot4^{-d}$ per pair for $d\ge2$.

Next take $x_3\equiv7\bmod9$ uniformly. For use below, a root
prescribed modulo nine in class two or one modulo three has
crossing probability at most
$$
          (36/5)B^{-2}\quad\hbox{or}\quad (9/5)B^{-2},
                   \qquad B\ge2,                                \tag{16}
$$
respectively. Indeed the first gap $g$ is odd or even respectively.
It cannot cross alone. The next root is uniform in a class modulo
three. Apply the bound $3 B^{-2}(3/2^g)^2$ and sum over the
appropriate parity, using
$\sum_{g\ {\rm odd}}4^{-g}=4/15$ and
$\sum_{g\ {\rm even},\,g\ge2}4^{-g}=1/15$.

* At time zero $g=2$ leads to a multiple of three without a
  crossing. The remaining even gaps $g\ge4$ cost at most
  $\sum_{g\ge4,\ g\ {\rm even}}27\cdot4^{-g}=9/80$.
* At $d=1$ the possible root $2x_3+1$ is a multiple of three.
* At $d=2$ the two possible roots are $4x_3+1,4x_3+3$, congruent
  to $2,4$ modulo nine. For the first root $g=1$ leads to
  class one modulo three. Its cost at $B=4$ is at most
  $(3/4)(3/2)^2/16$. The odd $g\ge3$ cost at most $(9/20)/16$.
  For the second root apply (16). The total is at most
  $(27/16+9/20+9/5)/16$.
* For $d\ge3$ the candidate odd offsets in (14) cycle modulo
  three, so each class has at most $\beta2^{d-1}/3+1$ candidates.
  Equation (16) and the zero class give a total bound
  $9\sum_{d\ge3}4^{-d}(\beta2^{d-1}/3+1)=3\beta/8+3/16$.

These costs sum to less than
$$
        9/80+(27/16+9/20+9/5)/16+13/32+3/16
                                      =1219/1280<1 .             \tag{17}
$$
Thus the seed has uniform positive shares on both classes for
every horizon, and hence also on all classes in (7).
At $x_3\equiv2\bmod3$ a single gap one already beats the identity.

### 4.2. Continuation to all parameters in (3)

The seed has probability at least $c_t e^{-C t^2 n}$ for small
$t$ as in BI §5. To see this, prescribing the initial eleven
ones costs a fixed factor. Restricting the remaining letters to
$\{1,2\}$ retains at least $(1-t^2)^n$. Conditional on that
restriction the chance of a two is $z=t/(1+t)$, and avoiding
adjacent twos retains at least $(1-z^2)^n$. Indeed the conditional
chance that the current last letter is two is at most $z$ by
induction: from chance $p$ the update on successful extension
is $z(1-p)/(1-zp)\le z$.

By (13) the limit exists with the stated exponential error.
At small $t$ a zero limit would give the upper bound
$C_t e^{-c_3 t n/\ln(1/t)}$, contradicting (15), (17) and the seed
estimate for the classes in (7). On all of (3) the zero set is
closed by local uniform convergence, and also open. Indeed a
zero at $t_0$ gives $S_n(t_0)\ll e^{-c n}$. Only ballot words
contribute, so the likelihood ratio between $t$ and $t_0$ is at
most $(F_L(t_0)/F_L(t))^n\max(1,(t/t_0)^{\ell n})$. This is
at most $e^{cn/2}$ near $t_0$. The interval (3) is connected
because both $F_L(t)$ and $m_L(t)$ are increasing. Finally,
the first-loss probabilities are sums of word probabilities
multiplied by nonnegative coefficients independent of $t$.
Their absolute sums at a complex argument $t$ near $t_0$ are
bounded by the real estimates at $|t|$ times
$(F_L(|t|)/|F_L(t)|)^n$. Normal convergence proves analyticity.
This proves Theorem 2.

## 5. Truncating the competing arrivals

Our cutoff $R\ge n$ restricts only the number of **odd**
departures. For an odd target it suffices to keep odd incoming
sources, since taking the odd part preserves the number of odd
departures. Say that $x$ wins under this cutoff if it is the
least positive source reaching $Q=S^n x$ with at most $R$ odd
departures. We call a win lost if some smaller positive source
reaches $Q$ with no cutoff. Different winners at the same $n,R$
give different targets, even when their native words differ.

### 5.1. Counting from the source octave

Set $k=\lfloor\log_2 X\rfloor$, $J=\lfloor\gamma R\rfloor$,
$\rho=2^{a-1}$. For $1\le J\le k$ the number of lost wins
from $X\le x<2X$ is
$$
       O_\xi\big((n+1)X^{a+\xi}+(J+1)X\rho^J\big)
                          \qquad(\xi>0).                          \tag{18}
$$
This version of the exclusion estimate in
[178 v1, §5, (14)](https://rstation.ai/problems/collatz/papers/178/v1)
works on the native sources even when their targets are much
larger. We include the proof.

For each lost win take the true least source $s<x$ and its first
arrival at $Q$, at shortcut time $j$. Every intermediate integer
is at least $s$ since it too can reach $Q$. Write $J_i(s)$ for
the number of odd inputs before shortcut time $i$ and
$U_i=\gamma J_i(s)-i$. If $s\ge\sqrt X$, for $0\le i\le j$ with
$i\le 2k+4$ and $X$ large,
$$
        1\le T^i s/s\le 2^{U_i}\exp(i/(3\sqrt X)),\qquad U_i\ge-1.
$$
At $j$ there have been more than $R$ odd departures. For $j\le J$
we may extend the bits through $J$ and still have $J_J(s)>R$.
For $J<j<k$ use the preceding floor bound through $j$.
A binary parity word of length $l$ gives one residue class
modulo $2^l$, since a lift at step $i$ changes that step's
input by the odd integer $3^{J_i}$. Among $s<2X$ the condition
$\gamma J_l(s)-l\ge-1$ for $l\le k$ thus costs $O(X\rho^l)$
by the binomial bound at proportion $1/\gamma$. At fixed $s,j$
the target is determined. Summing these bounds gives the
second term in (18).

For $j\ge k$ take $l=k$. Including also all $s<\sqrt X$ at
any arrival time, we are left with a union of at most $K=O(X^a)$
forward orbits. For any nonnegative integer $h$ the map $T^h$ on their
union is injective after removing at most $hK$ states. Indeed
add the orbits successively. The new states form a simple ray,
a finite simple path to an old state, or a finite simple path
followed by a new cycle. Keep the rays and cycles and remove
up to $h$ final states of each finite simple path before it joins
another piece. The retained states have distinct images in their
respective pieces.

For any fixed $\xi>0$ and all $l\ge C_\xi(k+1)$ we have
$$
          \#T^l([1,2X]\cap\mathbb Z)\ll_\xi X^{a+\xi}.           \tag{19}
$$
Here is an elementary argument, related to the stages in
[First meetings, §6](first-meeting-weights.md). For an integer
$z$ of rank $m=\lfloor\log_2 z\rfloor$ take $m$ steps.
Choose $1/2<p<1/\gamma$ close enough to $1/\gamma$ that
$H_2(p)<a+\xi/2$. There are at most $C2^{m H_2(p)}$
exceptions to $J_m(z)\le pm$ in this octave. Otherwise
$$
             T^m z\le 2\cdot 3^{pm}+(3/2)^m
                          \le 2^{(1-\epsilon)m}
$$
for all sufficiently large $m$, with a fixed $\epsilon>0$.
The additive bound follows by induction on the two branches.
Iterate until the first exception or a bounded rank. The total
time spent is at most $C_\xi(k+1)$ by geometric decay. The stop
state and elapsed time determine the image at $l$. Summing the
exception counts over ranks and absorbing the factor $O_\xi(k+1)$
for the time proves (19).

For every cutoff winner from this octave, all intermediate states
on its native path are at least $x$. Taking the product of the $n$
odd correction factors gives $D_n\le\gamma n+n/(3X\ln 2)$,
so $D_n\le\gamma n+1$ here. Choose $h=\lceil C_\xi(k+1)\rceil$.
For a **fixed** $D=D_n$, after the $hK$ removals at the targets,
$T^{h+D}$ is injective on the original sources under consideration.
Apply (19) directly to these $x$ and sum over the $O(n+1)$ values
of $D$. Absorb $hK$ in the first term of (18). This proves (18)
without a cost depending on the size of $Q$.

### 5.2. Physical and affine order

At an odd target $Q$ the least affine pair under the cutoff is
determined by $Q\bmod3^R$. It exists since the empty word is
allowed and only finitely many words have slope at most one.
For
$$
                         Q>4(R+1)3^R                              \tag{20}
$$
its word gives the actual minimum and is the unique minimizing
word under this cutoff. Indeed, let $s$ be the least physical
source under the cutoff. Every intermediate odd state is at
least $s$. For $r\le R$ odd steps,
$Q+1\le(3/2)^r(s+1)$, so (20) implies $s>R$.
Every forward prefix of this minimizing word has homogeneous
gain at least $\exp(-R/(3s))$ by the product bound. Thus
$V_r\le(R/3)\exp(R/(3s))\le R$ by (1). Distinct slopes
differ by at least $3^{-R}$. A word with a larger slope than
the least slope cannot minimize at (20) since the offset in
the least-slope word is nonnegative. At equal slopes the
intercept comparison is exact and distinct equal-total words
have distinct numerators. No bound on the individual gaps was used.

## 6. Fixed words and density

Write $p_{A,R}(w)$ for the share in §1.1 under the cutoff.
Fix a residue class $A$ modulo $3^b$, allowing $b=0$.
On the binary cylinder of $w$, with $D=D_n(w)$, the truncated
test depends on the source modulo $3^{R-n}$ by (1). Each
joint residue class has step $2^{D+1}3^{\max(b,R-n)}$ by the
Chinese remainder theorem. At fixed $n,R,w$, (20) holds for
all sufficiently large starts. Therefore the relative density
among odds in $A$ of cutoff winners with this word is
$2^{-D}p_{A,R}(w)$.

For fixed $n$ and $R$, divide (18) by $X$ and take $X\to\infty$
with $0<\xi<1-a$. The limsup of the lost fraction is
$O_A((J+1)\rho^J)$. The same bound holds on the cumulative
interval by summing octaves. Let $R\to\infty$ and use continuity
from above of the shares. This proves
$$
 \operatorname{dens}_{\rm odd,A}
       \{x:w_n(x)=w,\ H(x)>D_n(w)\}=2^{-D_n(w)}p_A(w).           \tag{21}
$$
Only words with $D\le\gamma n$ can have positive affine share,
by comparison with the empty word. Only $D\le\gamma n+1$ can
win physically for large $X$. Consequently all sums of winner
densities here are finite at fixed $n$, even without an alphabet
restriction. The same limiting argument gives, uniformly for $R\ge n$,
$$
         \sum_{|w|=n}2^{-D_n(w)}(p_{A,R}(w)-p_A(w))
                         \ll_A (J+1)\rho^J .                     \tag{22}
$$
The sum here permits all positive gaps. Ternary null sets alone
would not give an upper bound on late arrivals at integer targets.

Summing (21) proves the natural-density assertion of (5) by
Theorem 2. For $0<t\le1/2$,
$$
       2^{-D_n}=(F_L(t)/2)^n(2t)^{-h_n}P_{L,t}(w).
$$
Only $h_n<\ell n$ can contribute to (21), giving the upper
bound in (6). For $L\ge4$ the minimizing $t$ is the unique
point $m_L(t)=\gamma$ below $1/2$, since $m_4(1/2)=26/15>\gamma$.
For $L=2,3$ it is $1/2$. For each $t$ strictly below the
minimizer, the joint survival share in Theorem 2 is bounded
below in expectation by a positive constant even after restricting
to $|h_n/n-(m_L(t)-1)|\le\epsilon$ for fixed $\epsilon>0$, by
the law of large numbers. Use the last display from below,
let $\epsilon\downarrow0$, then approach the minimizer. This
proves (6), also for the classes in (7).

## 7. A simultaneous estimate in total variation

For each $w$ let $N_{X,A}(w)$ count its winning odd sources in
$[X,2X)$ and class $A$, with **no** incoming cutoff. For each
fixed $L$, including infinity, and $\delta>0$, if
$\log_2 X\ge(B_L+\delta)n$, then for some $c>0$,
$$
 \sum_{w\in\mathcal A_L^n}
 \left|\frac{2N_{X,A}(w)}{X\pi(A)}-2^{-D_n(w)}p_A(w)\right|
                        \ll_{L,A,\delta}\lambda_L^n e^{-cn}.    \tag{23}
$$
In particular the comparison works for an arbitrary selection
of the native words that may vary with $X$ and $n$.

For $L=\infty$ the minimizer is $1-1/\gamma$, giving
$\lambda_\infty=2^{-\gamma(1-a)}$. Thus $B_L\ge\gamma$
for every $L$ by monotonicity of $F_L$ in the alphabet.
Choose $R=\lceil(B_L+\delta/2)n/\gamma\rceil$ and
$J=\lfloor\gamma R\rfloor$. Then $R\ge n$ and $J\le k$
for large $n$. The cutoff and full counts differ in normalized
total mass by at most the error claimed in (23), by (18) with
$\xi>0$ small enough, since
$$
        (1-a)J\ge c_L n+(1-a)\delta n/2-O(1),\quad
        (1-a-\xi)k\ge c_L n+c'n
$$
for some $c'>0$. The analogous difference for the densities
is bounded by (22). Both comparisons are monotone on each word.

It remains to compare the two cutoff quantities. Retain only
$D\le\gamma n+1$ as in §6. Thus $Q\ge X/2$ and (20) holds
throughout the retained cylinders. The cutoff count has error
$O_A(3^{R-n})$ per word from rounding the joint progressions
in §6. At the minimizing $t$ in (6), the change of measure in
§6 gives $\sum_{D\le\gamma n+1}2^{-D}\le(2t)^{-1}\lambda_L^n$
on this alphabet. There are therefore at most
$C_L3^n\lambda_L^n$ retained words. After normalization the
rounding costs $O_{L,A}(3^R\lambda_L^n/X)$, exponentially smaller
than $\lambda_L^n$. This proves (23). Equations (5) and (6)
now give the octave assertions, using the positive root in
(6) to absorb the error also for $L\ge4$.

## 8. A longer range from a restriction on the last incoming bits

We now prove (23) with $B_L^+$ for $L=2,3$. This section
uses additional inputs. They are [Tilted energy](../tilted-energy.md)
(TE), §§1–4, in particular its grid implication (4), Hölder
bound (5), block price (7) and the second row of its certified
table, and [Weighted floor compression](weighted-floor-compression.md)
(WM), (4), (7), (8). These are research manuscripts. They use an
arithmetic separation theorem. We use only the asymptotic form
with a fixed positive linear margin. No numerical onset follows here.

We may assume
$$
        (B_L^++\delta/2)n\le k\le10n,\qquad
        M=m_L(1/2),\quad c_*=c_L,\quad
        R=\lceil(k-\epsilon n)/\gamma\rceil                       \tag{24}
$$
for sufficiently small fixed $\epsilon>0$. Indeed §7 covers larger
$k$, and $k$ is the integer part of $\log_2 X$. In particular
$k>3.07n$, $R-n$ is bounded below by a positive multiple of $n$
and $J\le k$ for large $n$. The estimate for rounding the cutoff
counts in §7 still applies with an exponential saving.

### 8.1. Removing the cutoff in ternary probability

For $R-n\gg n$ we have
$$
     \mathbb E_{P_{L,1/2}}(p_{A,R}(w)-p_A(w))=O(e^{-cn}).       \tag{25}
$$
To see this, split according to the first prefix length $i$
where a loss occurs at the sampled ternary source. When $i\ge\eta n$
use (13) and sum the exponential tail. When $0\le i<\eta n$,
a winning rival at that prefix must have more than $R-n+i$ odd
departures, or appending the last $n-i$ native gaps would defeat
the cutoff winner. The empty rival cannot win at the prefix.
Thus the native gain there is at least one, and the longer
rival has gain strictly larger than one, as equal slopes would
force equal lengths. For a Haar target the measure of a legal
inverse of $r$ odd steps and gain at least one is at most
$$
        3^{-r}\binom{\lfloor\gamma r\rfloor}{r}
                   \le 2^{-(1-a)\gamma r}.
$$
Indeed this counts all compositions of total at most $\gamma r$
into $r$ positive parts. The entropy bound uses $1/\gamma>1/2$.
At a fixed prefix of $i$ letters the target law has density at
most $3^i/\pi(A)$ with respect to Haar measure, by (1).
Summing over $r>R-n$ and $i<\eta n$ gives an exponential saving
when $\eta$ is sufficiently small, proving (25). Multiplying by
$\Lambda_L^n$ gives the required density error.

### 8.2. A restriction on the incoming word

On the native side take all words $w$ of length $n$ in the chosen
alphabet except the following two exceptional families.

* Some consecutive subword of length $l$ has total deviating from
  $Ml$ by more than $\epsilon n$.
* Some consecutive subword of length $l\ge\epsilon n$ admits a
  new competitor of nonpositive excess in the sense of §2.

The combined probability under $P_{L,1/2}$ is $O(e^{-c_\epsilon n})$
by bounded independent letters, BI Lemma 4 and a union over
at most $n^2$ subwords. On the physical side their cutoff winners
cost $O(X\Lambda_L^n e^{-c_\epsilon n})$ too. Indeed, only
$D\le\gamma n+1$ can win and each such cylinder contains
$O(X2^{-D})$ starts since $k>3.07n$.

Consider an incoming first arrival at the target $Q$ of a
remaining word $w$, from the true least source $s$ in §5.1,
at time $j$. It uses more than $R$ odd inputs. In its **last
$n$ shortcut bits** let $m$ be the count of ones. At each $m$
the set $\mathcal C_m$ of possible last $n$ bits, over all such
sources, times and retained native words, satisfies
$$
        m\le (n+O(\epsilon n))/M,\qquad
        |\mathcal C_m|\le 2^{n-c_*m+O(\epsilon n)}.               \tag{26}
$$
All $O(\epsilon n)$ in exponents henceforth allow an additional
$O(\log(n+2))$, with absolute constants independent of $\epsilon$.

For $m=0$ there is just the all-zero segment. Otherwise the
terminal $n$ bits consist of some zeros followed by $m$ complete
gaps $v$ of total $l\le n$, since $Q$ is odd. Let $w'$ be the
last $m$ gaps of $w$. Then $\tau_m(v)=\tau_m(w')$.
Put $H_i=D_i(v)-D_i(w')$ and $d=H_m=l-D_m(w')$. We claim
$$
       H_i\le d+L\epsilon n\quad(0\le i\le m),\qquad
           V_m(v)\le2^{d+L\epsilon n}V_m(w').                    \tag{27}
$$
Delete the common suffix of the two words and let $r$ be the
remaining length. The two remaining prefixes agree in their
terminal residue modulo $3^r$, as is seen by stripping the same
last inverse steps. For $i<r$ the subwords from $i+1$ to $r$
still agree modulo $3^{r-i}$ and have different last gaps.
If $r-i\ge\epsilon n$, the second exclusion forces $d-H_i>0$.
For a shorter subword $d-H_i\ge-L\epsilon n$. For $i\ge r$
we have $H_i=d$. This proves the first inequality and then the
second by (1), including the identical-word case.

Taking $i=0$ gives $d\ge-L\epsilon n$, proving the first part
of (26). Also $V_m(w')\ll 2^{\epsilon n}$ by the first exclusion
and $M<\gamma$. At fixed $w',l$ the offsets
$2^d V_m(w')-V_m(v)$ lie in $2^{\min(0,d)}\mathbb Z$ by (8)
or directly by the residue equality. They are distinct by
numerator injectivity, and of size at most $2^{d+O(\epsilon n)}$
by (27). Thus there are at most $2^{d+O(\epsilon n)}$ choices.
There are at most $2^{Mm-c_*m+\epsilon n}$ possible $w'$,
since each has $P_{L,1/2}$ probability at least the reciprocal
of this number. Now $d\le l-Mm+\epsilon n$. Multiplying the two
bounds and summing over $l\le n$ proves (26). This count only
uses the last $m$ odd steps, with no hypothesis on the preceding
incoming path.

### 8.3. Very long and short arrivals

Let $s$ again denote the true least source. Take
$k_0=k+2$, so $s,x<2^{k_0}$. For $s<\sqrt X$ or
$j\ge\lceil49k_0/32\rceil$ there are $O(X^{\alpha_0})$ possible
$s$, by the initial floor estimate of §5.1 and WM (4) at barrier
parameter zero. The latter requires $U_i\ge-10^{-5} k_0$, which
follows from $U_i\ge-1$ for large $k$. Apply the removal argument
of §5.1 with $h=400000 k_0$ and WM (8) in place of (19) on
the **original** $x$ at time $h+D$. This gives
$O((k+n+1)X^{\alpha_0})$ lost wins, within the desired error
by (24).

For the remaining arrivals set $q=j-k_0$ and use $U_i\ge-1$
for $i\le j$. We have
$$
         U_j\ge k_0-j-O(\epsilon n),\qquad
         T_0=\log_3(1/(\gamma-1)) .
$$
The inequality follows from $J_j(s)>R$. For a block of length
$l$ with $\gamma$ times its count minus $l$ equal to $u$, the
number of words is at most $2^{al-T_0 u}$. Indeed under
independent bits of bias $1/\gamma$ each such word has mass
$2^{-al+T_0 u}$.

First suppose $q\le k_0/1000$, allowing negative $q$.
Use this last count on $j-n$ bits, then (26) on the terminal
$n$ bits, with at most $2^{1+(-q)_+}$ possible sources for
a complete word. Since $U_{j-n}=U_j+n-\gamma m$, the binary
logarithm of the number of sources at fixed $j,m$ and prefix
count is at most
$$
 \begin{aligned}
   &(-q)_++a(j-n)-T_0(U_j+n-\gamma m)+n-c_*m+O(\epsilon n)\\
   &\hspace{5mm}\le a k_0-\chi_L n+a(q)_++O(\epsilon n),\\
   &\chi_L=T_0-(1-a)-(\gamma T_0-c_*)/M .                         \tag{28}
 \end{aligned}
$$
Here $\gamma T_0>c_*$, and the negative $q$ terms are favorable
since $T_0>1-a$. At fixed $j$ each source specifies one target.

### 8.4. The fourth moment with a restricted terminal segment

It remains to consider $q>k_0/1000$ and $j<\lceil49k_0/32\rceil$.
Write
$$
 z=4672/3125,\quad r=\log_3 z,\quad \tau=15/64,\quad
 B_0=1.0691381248,\quad M_0=1.3035131248,\quad \Delta=10^{-5}.
$$
We use $B_0,M_0$ as **upper bounds** for the logarithmic block
prices of TE (7), (8), as certified in TE §4. Thus
$$
        M_0-r<a,\qquad B_0-r-3\tau<0,\qquad r<T_0 .              \tag{29}
$$

Use $b$ now for a terminal piece length, $b=\max(n,q)$, ending at $j$.
Before it place three consecutive pieces backwards from $j-b$,
each of height $q-\Delta k_0$ up to rounding. The height of
$[l,e)$ is
$$
      \mathcal H(l,e)=\gamma J_e-l-\min_{l\le i\le e} U_i
           =\max_{l\le i\le e}\{i-l+\gamma(J_e-J_i)\}.
$$
Interpolate the count linearly. Each height increases continuously
and strictly as its left endpoint moves left. Piece lengths are
at most their heights and at least their heights divided by
$\gamma$. Stop this placement if it would cross
$u=\lceil2\Delta k_0\rceil$.

For $q\le n$ all three fit since $k_0-n-2q\ge k_0-3n>u$.
For $q>n$ they start backwards at $k_0$. If they fail to fit,
the three equal real heights covering $[u,k_0]$ are smaller than
$q-\Delta k_0$. In that case use the shorter test time in
WM (5)–(7). Explicitly round the equal-height cuts, and take
$q'$ the ceiling of their maximum rounded height plus
$\Delta k_0/4$. Then $q'\le q$ for large $k_0$. The needed
floor holds up to $k_0+q'$, and the calculation of WM (7)
therefore bounds these starts by $O(2^{\alpha_0 k_0})$.
The longer horizon in the statement of WM (4) is not needed
in this case. We have used exactly the equal-height test in
its proof, before the extension to a common deadline.

In the remaining case round the three cuts to integers, keeping
the start at least $u$. Every height changes by $O(1)$. On each
of the three pieces TE (3) holds: $j-l\ge q$,
$\gamma J_e-\mathcal H(l,e)\ge u-1$ and
$q-\mathcal H(l,e)\ge\Delta k_0-O(1)$. The piece ends are
at most $k_0$. Group by the cuts, a minimizing position per
piece, all counts there and at the endpoints, and $m$ from
(26). There are only polynomially many groups.

Here is the change in the grid estimate. Give ones weight $z$
on the last piece. Let $E$ be its weighted fourth energy in the
grid of $2^q$ cells in TE (4)–(5). We claim
$$
 \log_2 E^{1/4}
       \le B_0(q-n)_++(n-q)_+/4
                +3(n-c_*m)/4+r\gamma m+O(\epsilon n).            \tag{30}
$$
For $b=n\ge q$ the last piece contributes one residue modulo
$2^n$ per word, distinct at fixed count. Indeed its numerator
up to the fixed odd factor in TE §1 gives exactly the binary
starting residue up to an odd unit. Grouping into cells therefore
leaves at most $2^{n-q}$ choices in any cell. Three terminal
words fix the cell of the fourth by the grid collision equation.
This gives $E\le z^{4m}|\mathcal C_m|^3 2^{n-q}$.

For $b=q>n$ the last piece has exact grid residues modulo $2^q$.
On the initial $q-n$ bits use the block argument of TE (7), at
weight $z$, to bound the fourth root of the mass enforcing the
collision modulo $2^{q-n}$ by $O(2^{B_0(q-n)})$. We may enlarge
the projected initial words there, keeping the exponent parameter
in the numerator fixed as in TE §2. With these four initial
segments fixed, divide the remaining congruence by $2^{q-n}$.
It is a prescribed signed sum modulo $2^n$ of the four terminal
numerators, with odd coefficients. Three of the terminal words
fix the fourth by the same injectivity at count $m$. Thus the
remaining mass is at most $z^{4m}|\mathcal C_m|^3$ uniformly
in the lower bits and the carry. This proves (30).

Let $p$ be the total length of the three height pieces,
$d_0=j-b-p$ the exterior prefix length. By the bias count in
§8.3 its cost in bits is at most $a d_0-T_0 U_{d_0}$. For each
fixed exterior word use TE (5) with (30). On the first three
pieces give ones weight $z$ up to a minimum of $U$ on the
piece, then $z3^\tau$ after it, as in WM (7). The block prices
and removal of the $3^\tau$ factors give $p M_0-\tau\sum\mathcal H$.
Removing the $z$ factors on all four pieces subtracts
$r(p+b+U_j-U_{d_0})$. The exterior and terminal height terms
are bounded above by a constant since $T_0>r$ and the floor
is $-1$. Each word specifies at most one source since $j>k_0$.
This gives the following log count in each group:
$$
    a(j-b)+(M_0-r-a)p-3\tau q-rb
                        +\log_2 E^{1/4}+3\tau\Delta k_0+O(1).
$$
Insert (30), drop the nonpositive $p$ coefficient and use
$r\gamma-3c_*/4>0$ with (26). The result is at most
$$
       a k_0-\psi_L n+3\tau\Delta k_0+O(\epsilon n),\qquad
       \psi_L=r-(1-a)-(r\gamma-3c_*/4)/M.                         \tag{31}
$$
Indeed for $q\le n$ the remaining coefficient
$a-3\tau-1/4$ of $q$ is negative. For $q\ge n$ the coefficient
of $q-n$ is $B_0-r-3\tau<0$, and the estimate at $q=n$
already suffices.

### 8.5. Checking the slack

The required saving from $a k_0$ is at most $G_L n+O(1)$,
where $G_L=c_*(a-\alpha_0)/(1-\alpha_0)$, by (24).
The following strict bounds suffice.

| $L$ | Upper bound on $G_L$ | Lower bound on $\chi_L$ | Lower bound on $\psi_L$ |
|---|---:|---:|---:|
| 2 | 0.08300 | 0.1691 | 0.1143 |
| 3 | 0.03852 | 0.0683 | 0.03874 |

For example these follow by interval substitution from
$1.5849625007<\gamma<1.5849625008$,
$0.949955<a<0.949956$,
$0.36605540<r<0.36605541$,
$0.48807713<T_0<0.48807714$ and the definitions in (4).
For an elementary rational check of logarithms of $1\le x\le3$,
take the first 32 terms of
$2\sum_{i\ge0}v^{2i+1}/(2i+1)$, $v=(x-1)/(x+1)$, with
remainder bounded by $2v^{65}/(65(1-v^2))$. Use reciprocals
for $x<1$. Since $k_0\le10n+2$, the extra cost in (28) is
at most $0.01n+O(1)$ and in (31) at most $0.000071n+O(1)$.
Both leave a strict saving. Take $\epsilon$ sufficiently small
and then $n$ large to absorb all polynomial group counts.
The terms at exponent $\alpha_0$ have their own strict saving
by (24). Together with (25) and the cutoff comparison this
proves (23) and (5) in the additional range.

## 9. Comparison and limitations

* [100 v2](https://rstation.ai/problems/collatz/papers/100/v2)
  studied the ascending all-one word and
  [152 v1, Theorem 4](https://rstation.ai/problems/collatz/papers/152/v1)
  gives explicit simultaneous unpaid shares for specified protected
  languages. We use a weaker elementary seed in §4. The conclusion
  here is an average over all words of each alphabet, without a
  fixed header in the conclusion. The countable-union convention
  is the same as in 152.
* [167 v1](https://rstation.ai/problems/collatz/papers/167/v1)
  treats all prefixes against rivals of no more than the native
  odd depth. [178 v1, (1), (1a), (2b)](https://rstation.ai/problems/collatz/papers/178/v1)
  uses **all** incoming times and a prescribed native shortcut
  deadline. It gives sharp bounds in that setting. Here the native
  deadline is the word-dependent $D_n(x)$, the gaps are restricted,
  and the ternary source is tested jointly with the sampled word.
  The estimates in §§5–7 keep the transfer on the source scale.
  The refinement in §8 uses the terminal restriction (26) on the
  other incoming path in a fourth-moment estimate. See also [180 v1, §3](https://rstation.ai/problems/collatz/papers/180/v1)
  for the transfer for a different family.
* [339 v1](https://rstation.ai/problems/collatz/papers/339/v1)
  also uses arbitrary incoming times. It prescribes repetitions of
  the signed $-17$ cycle word followed by a specified departure
  and two long runs, with a uniform guarantee for **every** free
  continuation up to a stated length in shortcut bits. Here we
  give a positive limiting proportion under independent gap laws
  and a relative asymptotic for growing native depth on actual
  intervals. We do not give a uniform guarantee over deterministic
  continuations.
* The exact base over the full alphabet in (6) is consistent with
  the critical shortcut estimates of 178. The positive limiting constant and exponential relative
  error in (5) are only asserted at two strictly expanding laws. The slack in (4) is sufficient for the proof. We do not
  assert that it is necessary.

If a least positive counterexample exists it can never meet a
smaller positive orbit. The estimates show that for selected
finite histories this test can leave a large set of positive starts
even with unlimited time on the incoming side. They give neither
an escaping positive integer nor a proof that all positive starts
eventually cycle. The exclusion of additional positive cycles
also remains open.
