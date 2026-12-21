# Biased Collatz mergers and decoding on both sides of zero drift

21 December 2026 · Research manuscript

## 1. Two results

Let $T$ denote the shortcut Collatz map, taking a positive integer $x$ to
$x/2$ for even $x$ and to $(3x+1)/2$ for odd $x$. Write
$\log=\log_2$, use $\ln$ for natural logarithms, and put
$\gamma=\log 3$, $p_0=1/\gamma$. A bit is the parity of an input
to $T$. For the first result, prescribe independent bits with
$\Pr(1)=p$ to one input $X$. This specifies $X$ in the $2$-adic
integers, or modulo $2^N$ for any finite horizon $N$. The other
input $Y$ is determined by one of the two relations
$$
 \begin{array}{c|c|c}
   &\text{initial relation}&j_i\\ \hline
  - & X=3^bY+c & J_Y(i)-J_X(i)-b\\
  + & Y=3^bX+c & J_Y(i)-J_X(i)+b .
 \end{array}                                                       \tag{1}
$$
Here $b\ge0$ and $c$ are integers, and $J$ counts ones before time
$i$, starting at time zero. Define $\mathcal T$ as the first $i\ge0$
with $j_i=0$ and $T^iX=T^iY$, with $\inf\varnothing=\infty$.

**Theorem 1.** Suppose $0<p<1$, $p\ne 1/2$. For all $N\ge1$,
uniformly in $b,c$ and in the choice of row,
$$
 \Pr(\mathcal T=N)\le
 C\exp\{\lambda j_0-c_1\ln^2(N+1)\},\qquad
             \lambda=\tfrac12\ln(p/(1-p)).                        \tag{2}
$$
The constants $c_1>0,C<\infty$ can be chosen uniformly on compact
subsets of the parameter range. In particular all moments of the
finite part of this clock are finite. No assertion of certain
absorption is made.

For the second result let $w_r=(g_1,\ldots,g_r)$ consist of
independent geometric gaps with
$\Pr(g_i=k)=p(1-p)^{k-1}$ for $k\ge1$. Define
$$
 D_i=\sum_{h\le i}g_h,\qquad
 Y_0=0,\qquad Y_i=2^{-g_i}(1+3Y_{i-1})\pmod {3^i}.
                                                                    \tag{3}
$$
We reuse $Y$ with a subscript for this ternary residue. Reversing
the order of the gaps gives the reduction of the random series
$\sum_{i\ge1}3^{i-1}2^{-D_i}$ in $\mathbb Z_3$. The log multiplier
per bit in a typical long word is $\gamma p-1$.

**Theorem 2.** There exists $\eta>0$ such that for
$p_0-\eta<p<1$ the following hold, with constants depending on $p$.

* There is an estimate of $g_r$ given only $Y_r$ with error at most
  $C e^{-c_2 A_p(r)}$, where
$$
 A_p(r)=
 \begin{cases}
   \ln^2(r+1),&p<p_0,\\
   r^{1/3}\ln^{2/3}(r+1),&p=p_0,\\
   r,&p>p_0 .
 \end{cases}                                                       \tag{4}
$$
* In bits, for a constant $0<C_p<\infty$,
$$
 H(Y_r)=r H_2(p)/p-C_p+O(e^{-c_3 A_p(r)}),                         \tag{5}
$$
  where $H_2$ is binary entropy.
* With probability at least $1-Ce^{-c_4\ln^2(r+1)}$, **every**
  word $v$ of $r$ positive gaps with
  $Y_r(v)=Y_r(w_r)$ and $g_r(v)\ne g_r(w_r)$ has
$$
                          D_r(v)>D_r(w_r)+\sqrt r .                \tag{6}
$$
  Almost surely there is a finite random $L$ such that for all
  $r\ge L$, all words of the same length and residue with no
  larger total coincide with $w_r$ after position $L$.
  The difference between the sampled total and the least total
  in its residue class, and the number of minimizers, both
  stabilize almost surely.

The claims concern random input bits or random gaps. They leave
open the behavior of an individual positive integer.

### Relation to earlier bounds

[Exponential renewal, §2](exponential-renewal.md) gives an
exponential bound in (2) for positive drift and small initial
count gap. [Critical inverse phases, §3](critical-inverse-phases.md)
gives a stretched exponential bound at zero drift, also for
certain renewal inputs. We will use their predictable
disagreement and reverse count arguments. The issue for (2) is
negative drift, where even a long run of identical bits can
decrease the size of an integer difference. We charge a logarithm
of the length of each such run by testing the bits after it.

[Leen, Theorem C](https://doi.org/10.5281/zenodo.23268832)
gives the entropy rate $\min(\log 3,H_2(p)/p)$.
The identity in §5 below and monotonicity already imply almost
sure recovery from the infinite series when $H_2(p)/p\le\log 3$.
At the entropy threshold near $0.60909$ there is an unbounded
deficit by [Weaver 135, Theorem 1](https://rstation.ai/problems/collatz/papers/135/v1).
[Weaver 9, v2](https://rstation.ai/problems/collatz/papers/9/v2)
has a bounded loss at $p=3/4$. At $p=p_0$,
[Critical targets, Theorem 1](critical-targets.md) gives a constant
second term with error $O(\exp(-c r^{1/10}))$. We give a faster
rate there and obtain (5) on an open interval reaching into
negative drift. Our proof gives no claim down to the entropy
threshold.

## 2. A cost for alignment

For (1) the two bits at a step either agree or disagree predictably.
Indeed $i$ prescribed bits of $X$ specify a single residue modulo
$2^i$. At each lift both new states have odd coefficients in the
remaining binary input, so both next bits change together. More
explicitly, write the two inputs as a fixed pair plus arbitrary
integer multiples of $(2^i3^b,2^i)$ in the first row or
$(2^i,2^i3^b)$ in the second. At time $i$ the increments are
multiples of the corresponding powers of three, with ratio
$3^{j_i}$ for the increment of the second state relative to the
first. One can choose positive representatives as large as needed,
also respecting $X\equiv c\bmod 3^b$ in the first row. When
$j_i=0$ the difference is a known integer $d_i$. This also
explains why the event $\mathcal T=N$ uses just $N$ sampled bits.

Call a disagreement active, and write $m$ for their number by
time $N$. A wait is an agreeing step with $j_i=0$. In a string
of $N$ steps put
$$
 R=\#\{\text{steps other than waits}\},\qquad
 W=\sum_w\ln(1+w),\qquad \mathcal L=R+W,                            \tag{7}
$$
where $w$ ranges over lengths of maximal positive runs of waits.
The same quantities are used on subintervals, with any intersected
runs cut at the boundaries. The count gap on an interval starts
at its actual value on the original path.

**Lemma 3.** Under the hypotheses of Theorem 1 there are
$C,c_5>0$ with the same uniformity such that, for $u\ge0$,
$$
 \Pr(\mathcal T=N,\ \mathcal L\ge u)
       \le C\exp(\lambda j_0-c_5 u).                              \tag{8}
$$

### 2.1. Active steps

At an active step with sampled bit $B$ the count gap changes by
$1-2B$. At other steps it stays fixed. With
$\omega=2\sqrt{p(1-p)}<1$ and $m_i$ the number of active steps
before $i$, the process
$e^{\lambda(j_i-j_0)}\omega^{-m_i}$ is a martingale of mean one.
In particular
$$
                  \Pr(j_N=0,\ m\ge h)\le e^{\lambda j_0}\omega^h.
                                                                    \tag{9}
$$
We will first give the other bounds without the factor
$e^{\lambda j_0}$. To recover the exact factor in (8) we take care
of a possibly large initial count gap at the end of §2.3.

### 2.2. Charging a wait to the following bits

At a count tie before absorption $d_i=T^iY-T^iX$ is nonzero. The
number of consecutive waits starting there, with no time limit, is
exactly $w=v_2(d_i)$. After the $w$ waits the new difference is
$3^K z$ with $z=d_i/2^w$ odd and $K$ the number of sampled ones
in the run. This follows by applying the same branch to each
state. Given the past at the start, $K$ is binomial $(w,p)$.
On $\mathcal T=N$ we must have $w<N-i$.

Fix an absolute $\alpha>0$ so small that $H_2(\alpha)<1/4$.
For large $w$ set
$$
       a=\lceil\log(1+w)\rceil+2,\qquad
       q=\min(a,N-i-w).
$$
After the run read the next $q$ sampled bits. The following test
will be used.

* If $q=a$, use the actual two strings on these $q$ steps.
* If $q<a$, require simultaneous equality of states and counts
  at their end as well. Failure of this requirement discards the
  path.

Given the past up to $i$, the probability of passing this test
with at most $\alpha a$ disagreements in the $q$ steps is at most
$C(1+w)^{-1/4}$. To see this, fix the $q$ sampled bits immediately
**after** the run. These are independent of $K$. A set of
disagreement positions specifies the other $q$ bits. The strings
determine the two states at their start modulo $2^q$, hence
$3^Kz\bmod 2^q$. For $q=a$ this fixes at most one
$0\le K\le w$, since the order of $3$ modulo $2^a$ is $2^{a-2}$
for $a\ge3$. The order follows by repeated squaring from
$v_2(3^2-1)=3$ and the odd powers are $3\bmod4$. If $q<a$,
the two strings must have equal counts and the terminal equality
then gives the **integer** difference at their start by the affine
iteration formula. Again at most one $K$ works. There are at most
$2^{aH_2(\alpha)}$ position sets, and the largest binomial mass
is $O((1+w)^{-1/2})$ uniformly on the indicated compact parameter
sets. This proves the probability bound.

Here is a way to use the tests with no independence assumption
between successive runs. Scan from time zero. If the current
pre-step gap is zero and $d_i\ne0$, compute $w=v_2(d_i)$. At
$w\ge w_0$ perform the test, advancing $w+q$ steps, discarding
the path if $w\ge N-i$ or if the test fails. In all other cases
advance one step. An absorption before $N$ can always be discarded.
Every decision to start a test and both lengths are determined
by bits strictly before the test. Let $m'$ be the number of
disagreements in the $q$ steps of a test.

For some $\xi>0,B>0$ and all sufficiently large fixed $w_0$,
the conditional expectation of
$$
         {\bf1}_{\rm pass}\exp\{\xi\ln(1+w)-B m'\}
$$
at each test is at most one. Indeed the part with $m'\le\alpha a$
costs $C(1+w)^{\xi-1/4}$, the other at most
$(1+w)^\xi e^{-B\alpha a}$. Take $\xi<1/4$ and then $B$ large.
Multiplication along the scan and conditional expectation, with at
most $N$ advances, give
$$
 \mathbb E\left[{\bf1}_{\{\mathcal T=N\}}
       e^{\xi W_*-Bm}\right]\le1,\qquad
       W_*=\sum_{\rm tests}\ln(1+w).                              \tag{10}
$$
Here the tested strings are disjoint, so $\sum m'\le m$.

There are at most $m+1$ runs of waits, since two such runs are
separated by an active step. Cutting a run into parts increases
the sum in (7). The parts read within the $q$ following bits
contribute at most $\sum q\le C W_*$, since $\ln(1+l)\le l$.
The parts used as the $w$ bits at the starts of tests contribute
$W_*$. In each original run the steps scanned one at a time
can only form a final piece of length below $w_0$, since the
remaining length of the run is known whenever such a step is read.
Thus
$$
      W\le C_0(W_*+m+1),\qquad
 \Pr(\mathcal T=N,\ W\ge v,\ m\le h)\le C e^{-c_6v+C_1h}.        \tag{11}
$$

### 2.3. Nonzero count gaps

We give a record bound to keep its cost uniform in the length
of waits. Fix the number $m$ of disagreements and the number $R$
of non-waits. Record the sampled bits at the $m$ disagreements
in order. These determine the count gaps in the $m+1$ intervening
intervals of agreement, including the end intervals. For each
interval record its length and its number of ones. For $W\le v$
the number of records is at most
$$
 \exp\{C_2(m+1)(1+\ln(1+R/(m+1)))+3v\}.                          \tag{12}
$$
Indeed the lengths in intervals with nonzero gap have sum
$R-m$, so weak compositions and the arithmetic-geometric mean
bound on the numbers of possible counts give the first term.
For zero-gap intervals of lengths $w$, the product of $1+w$ is
at most $e^v$. The number of lists of these lengths is at most
$e^{2v}(\sum_{w\ge0}(1+w)^{-2})^{m+1}$ by summing their inverse
squared weights. Their counts have at most $e^v$ choices.

For a fixed record with $j_N=0$ consider the set $I$ of positions
in agreeing intervals of nonzero gap. It has size $R-m$. If the
record has fewer than $p|I|/2$ ones there, it costs at most
$C e^{-c_7|I|}$ by independence on this fixed set. Otherwise
use the affine numerators in the equality at $N$. A bit string
$B_0,\ldots,B_{N-1}$ acts as
$$
       x\longmapsto
       2^{-N}\left(3^{J(N)}x+
                \sum_{i<N}B_i2^i3^{J(N)-J(i+1)}\right).
$$
In the difference of the two numerators the term from the
original inputs is known by (1) and the two total counts.
Disagreement terms are known as well. Agreeing ones at a zero
gap cancel, and each one in $I$ contributes
$$
                  \pm 2^i3^{e_i}(3^{|j_i|}-1),
$$
where $e_i$ is the smaller of the two subsequent one counts.
The sign, $|j_i|$ and $e_i$ are determined for each ordinal
within the recorded intervals. From right to left, $e_i$
strictly increases at these ones. Thus after placing the ones
to its right, reduction modulo $3^{e_i+1}$ prescribes the parity
of $i$ or makes the record impossible.

Read sampled bits in each indicated interval backwards. Skip
the constraint on the first one encountered in each interval.
Every next gap must have a prescribed parity and has probability
at most $1/(2-p)<1$ of meeting it. This estimate is unconditional
on the recorded counts. One may extend each interval by fresh
independent bits and discard paths running out of positions.
Different intervals use disjoint bits. Hence the probability of
the record together with terminal equality is at most
$C e^{-c_8 R+C_3(m+1)}$, including the case of few ones.

To conclude, take $u\le\mathcal L<2u$, first for large $u$.
Use (9) for $m\ge\epsilon u$. When $m<\epsilon u$ and
$W\ge\delta u$ use (11). In the remaining case $R\ge(1-\delta)u$
and $R<2u$. Multiply (12) by the last record probability and
sum over $R,m$, with only polynomial cost in $u$. Choose
$\delta$ sufficiently small and then $\epsilon$ sufficiently
small depending on $\delta$. Both latter estimates decay
exponentially in $u$, with rates bounded away from zero as
$\epsilon\downarrow0$ at fixed $\delta$. Since $|j_0|\le m$ on
terminal equality, inserting the factor $e^{\lambda j_0}$ costs
at most $e^{|\lambda|\epsilon u}$ there. This is absorbed by
decreasing $\epsilon$ again. Summing the resulting bounds over
dyadic intervals proves (8) for large $u$. For bounded $u$ use
(9) with $h=0$. This proves Lemma 3.

## 3. The clock bound

If a bit string of length $n$ and count $K$ ends at $Q$,
its start is
$$
 x=2^n3^{-K}Q-V,\qquad
 V=\tfrac13\sum_{\substack{0\le t<n\\ B_t=1}}
                                  2^{t-\gamma J(t)}.              \tag{13}
$$
All prefix exponents satisfy $t-\gamma J(t)\le n-K$, the total
number of zeros. On $\mathcal T=N$ consider a run of waits
starting with $n$ steps left. At this tie the two remaining
strings have the same total count $K$, so (13) gives
$$
      2^w\le |d_{N-n}|\le 2n\,2^{n-K}.
$$
Except with probability $C e^{-c\sqrt N}$ all suffixes of the
sampled string of length $n\ge\sqrt N$ have $K\ge pn/2$, by the
binomial tail bound and summation. Thus at these starts
$w\le(1-p/4)n$ for large $N$.

Here and below we use a deterministic observation. If every run
starting with $n\ge n_*$ steps left has $w\le(1-\zeta)n$ for
fixed $0<\zeta<1$, the cost on a string of length $N\ge n_*$ is
at least
$$
   c_\zeta\big(\ln^2(N+1)-\ln^2(n_*+1)\big).                     \tag{14}
$$
In fact the decrease of $\ln^2(n+1)$ in one step is bounded.
Across a run it is at most
$2\ln(n+1)w/(\zeta n)\le 2\ln(1+w)/\zeta$ by concavity.
Stop when fewer than $n_*$ steps remain.

Apply (14) at $n_*=\lceil\sqrt N\rceil$ and then (8). For the
exceptional suffixes, (9) with $h=|j_0|$ suffices if
$|j_0|\ge\ln^2(N+1)$. Otherwise the exceptional probability
absorbs the cost of including $e^{\lambda j_0}$ in (2).
This proves Theorem 1.

## 4. Comparing all regular source words

A gap word $w_r$ has bit string $10^{g_1-1}\cdots10^{g_r-1}$.
It can be sampled by prescribing an initial one, followed by
independent Bernoulli-$p$ bits, and stopping just before the next
one after the $r$-th one. We never condition the future bits on
this stopping position.

A regular word has bit length at most $3r$ and satisfies, on each
bit interval of length $l$ and count $K$,
$$
          |K-pl|\le E(l),\qquad
 E(l)=
 \begin{cases}
    \epsilon(l+r^{2/3}),&p<p_0,\\
    r^{2/3}\ln^{1/3}(r+1),&p=p_0,\\
    \epsilon r,&p>p_0 .
 \end{cases}                                                      \tag{15}
$$
Here $\epsilon>0$ is a sufficiently small fixed number. In this
section take $p\ge3/5$. The probability of irregularity is at most
$C e^{-cB_p(r)}$ with
$$
 B_p(r)=r^{2/3}\quad(p<p_0),\qquad
 B_p(r)=A_p(r)\quad(p\ge p_0).
$$
The bounds follow from the exponential tail for $D_r>3r$,
the binomial deviation estimate on all intervals in the first
$3r$ bits, and $(l+r^{2/3})^2/l\ge4r^{2/3}$. Prescribing one
initial bit costs a constant factor.

**Lemma 4.** For some $\eta>0$, if $p_0-\eta<p<1$,
the probability that the sampled word $w=w_r$ is regular and
that **some** regular $v$ of $r$ gaps has
$$
                 Y_r(v)=Y_r(w),\qquad g_r(v)\ne g_r(w)            \tag{16}
$$
is at most $C e^{-cA_p(r)}$.

### 4.1. Alignment from the right

Given (16), choose a sufficiently large positive integer $Q$
in the common residue class. Both words lift to actual positive
starts ending at $Q$. Indeed each inverse gap acts by
$Q\mapsto(2^gQ-1)/3$. The final congruence gives integrality
at every step by reducing modulo three and dividing by three.
Every pulled-back state at a gap start is odd. No parity is
prescribed at the very end.

Align the two bit strings at the right endpoint. We only use
the last $\lfloor r/2\rfloor$ bits, present in both. Label the
sampled string $X$ and the other $Y$. At a cut with $n$ bits
remaining, let the two remaining counts be $K_X,K_Y$. Write
$j=K_X-K_Y$. This gap evolves as in (1) when moving forward.
By (13), the two states at the cut satisfy a relation (1) with
$b=|j|$ and some integer offset. If $j\ge0$, for instance,
$Y=3^jX+3^jV_X-V_Y$. Uniformly at this cut
$$
       |j|\le2E(n),\qquad
       |c|\le 2n\cdot 2^{(1-\gamma p)_+ n+3\gamma E(n)}.          \tag{17}
$$
This follows by bounding every prefix exponent in (13)
by $(1-\gamma p)_+ n+\gamma E(n)$.

Let $h$ be the number of bits left at the **first** simultaneous
equality of states and count gap zero in this alignment. It exists
at the latest at the end. Since the last ones are at different
positions, equality can occur only after the later of them.
In particular $h$ is at most the length of the common terminal
string of zeros. By (15), $h=O(\epsilon r^{2/3})$ for $p<p_0$,
$h=O(E(r))$ for $p=p_0$ and $h=O(\epsilon r)$ for $p>p_0$.
For large $r$ and small $\epsilon$ the later one lies inside
the aligned segment, so these definitions are valid.

For $h\le n\le\lfloor r/2\rfloor$ let $L(n)$ denote the cost
(7) from this cut through the first equality, on $n-h$ steps.
In particular $0\le L(n)\le n$.

### 4.2. Lower bounds on the remaining cost

For $p<p_0$ and $\lceil r^{3/4}\rceil\le n\le\lfloor r/2\rfloor$
we have $L(n)\gg\ln^2(r+1)$. Indeed for a run with $s\ge r^{7/10}$
steps left until first equality, the sampled count in those $s$
steps is at least $ps/2$ by (15). Use the argument of §3 ending
at the first equality and apply (14) with $n_*=\lceil r^{7/10}\rceil$
to the $n-h$ steps. The two powers $3/4$ and $7/10$ are distinct.

For $p=p_0$ and $r/4\le n\le\lfloor r/2\rfloor$ we have
$L(n)\gg A_p(r)$. At a tie with $s$ bits left until first
equality, (13) and (15) give
$2^w\le 2s\,2^{\gamma E(r)}$. Thus all runs have length at most
$C E(r)$. Since $\ln(1+w)/w$ is decreasing, the cost of the $n-h$
steps is at least
$$
       (n-h)\frac{\ln(1+C E(r))}{C E(r)}
                 \gg r^{1/3}\ln^{2/3}(r+1).
$$

For $p>p_0$ and the same range $r/4\le n\le\lfloor r/2\rfloor$,
we have $L(n)\gg_p r$ if $\epsilon$ is small enough.
Here are details of the potential argument from
[Exponential renewal, (13)](exponential-renewal.md).
At a count tie use $P=\log\max(1,|d|)$ for the integer difference.
On a run of $w$ waits with $k$ ones its change is $\gamma k-w$.
In an excursion of length $l$ from a tie to the next tie,
the change is at least $-(1+\gamma)l$. In fact the new difference
is $2^{-l}(3^k d+A)$ with $|A|\le3^l$ from the affine numerators.
For $|d|>2\cdot3^l$ it has modulus at least $2^{-l-1}|d|$,
and otherwise the initial potential is at most $1+\gamma l$.
Summing from the first tie to first equality gives
$\gamma K-(n-h)\le 2\gamma R$ for the sampled count $K$,
including a possible initial interval of nonzero gap among
the $R$ non-waits. The lower bound on $K$ from (15) proves
the claim.

### 4.3. A short description of the starting relation

Fix two cuts $n>n'>h$, with $\ell=n-n'$. Let $L_{\rm win}$ be
the cost on the $\ell$ bits between them. At most one run of
waits is cut at $n'$, so
$$
      L_{\rm win}\le L(n)-L(n')+\ln(1+3r).                        \tag{18}
$$
Suppose
$$
      \ell\ge (1-\gamma p)_+ n+3\gamma E(n)+\log(4n)+2 .           \tag{19}
$$
The starting gap $j$, the sampled bits in the window and its set
of disagreement positions then determine the integer $c$ at the
left cut. Indeed the two bit strings determine the two states
modulo $2^\ell$, and (17) leaves at most one possible offset in
this class. They also specify the new signed count gap $j'$ and
offset $c'$ at the right cut. To see the latter, apply the two
affine updates to any pair of representatives of the recovered
relation with these bits. Changing the lift cancels in the new
relation, since the ratio of slopes is $3^{j'}$.

For fixed cut locations and initial count gap, the number of
disagreement sets occurring with $L_{\rm win}\le v$ is at most
$C e^{C_4v}$ with an absolute $C_4$. One can record each non-wait
step by a symbol indicating agreement or disagreement. Each
maximal run of waits uses a different type of symbol followed by
a prefix code for $w$ of length $O(\ln(1+w))$, for example its
binary length in unary followed by its binary expansion. Such
records determine the sets, and have total bit length at most
a constant times (7). Also
$$
                         |j'|\le 2 L_{\rm win}.                    \tag{20}
$$
Indeed, if the window contains a tie then $|j'|$ is at most
the number of subsequent disagreements. Otherwise
$L_{\rm win}=\ell$ and $|j'|\le 2E(n')\le 2\ell$ by (17) and (19).

Fix a small $\kappa>0$ such that
$$
                2\kappa(C_4+2|\lambda|)<c_5/2                   \tag{21}
$$
with $c_5$ from (8). It can be fixed uniformly for
$3/5\le p\le p_0$. We seek a window as in (19) with
$$
                   L(n)-L(n')\le \kappa L(n') .                   \tag{22}
$$
For $p<p_0$ choose $0<\beta<1/8$ so small that
$\ln(1+\kappa)>5|\ln(1-2\beta)|$. Take $\eta>0$ small enough
that $\gamma\eta<\beta/4$ and $p_0-\eta\ge3/5$.
Choose $\epsilon$ sufficiently small in (15). Starting at
$n=\lfloor r/2\rfloor$ use successive $n'=\lfloor(1-\beta)n\rfloor$
as long as $n'\ge\lceil r^{3/4}\rceil$. Every window satisfies
(19) for large $r$. If (22) always failed, $L(\lfloor r/2\rfloor)$
would be at least $(1+\kappa)^k$ times the final cost for $k$
windows. But
$$
           k\ge \frac{\ln r}{4|\ln(1-2\beta)|}-O(1),
$$
since each retained cut is at least $1-2\beta$ times the preceding
one. This contradicts $L(\lfloor r/2\rfloor)\le r$ by §4.2.

For $p=p_0$ use consecutive windows of length
$\lceil 6\gamma E(r)\rceil$ while $n'\ge r/4$. Their number is
$\gg r/E(r)\gg\ln r$. Again (19) holds and geometric growth would
contradict §4.2. For $p>p_0$ take a sufficiently large **fixed**
number of equal integer windows starting at $\lfloor r/2\rfloor$
and ending no earlier than $r/4$. The lower bound in §4.2 is
$c(p)r$ uniformly for sufficiently small $\epsilon$, so more
than $\ln(1/c(p))/\ln(1+\kappa)$ windows suffice. We can first
fix the number, then take $\epsilon$ small enough that (19) holds
for windows of length $\lfloor r/(5k)\rfloor$ when using $k$
of them. This proves the existence of a window in every case.

### 4.4. Applying the bound on fresh bits

Take such a window. Split $L(n')$ into unit ranges $[u,u+1)$.
All parameters $D_r(w),h,n,n',j,u$ have only polynomially many
choices in $r$. By §4.2, $u\gg A_p(r)$, so in particular
$\ln r=o(u)$. Equations (18) and (22) imply $L_{\rm win}\le2\kappa u$
for sufficiently large $r$. Enumerate descriptions as in §4.3
for the window, of which there are at most $C e^{2C_4\kappa u}$.

For each choice, expose the sampled bits up to the right cut,
excluding the bit at that cut. The resulting candidate relation
at the cut is fixed, or the description can be discarded.
Discard candidates violating (20) with $L_{\rm win}$ replaced
by $2\kappa u$. The remaining necessary test is the **first**
simultaneous equality after precisely $n'-h$ steps with cost
at least $u$. The future sampled bits are independent with
parameter $p$ for this test. In particular we have not conditioned
on $D_r(w)$ being the true total, on regularity, or on the
window selection rule. These quantities were only used to index
the tests or to prove that one of them must succeed. The sampled
bit at absolute position zero is earlier than every such window.

By (8), the conditional probability for a candidate is at most
$C\exp(4|\lambda|\kappa u-c_5u)$. The count of descriptions is
absorbed by (21). Summation and a smaller positive constant
in the exponent absorb the polynomial number of choices.
This proves Lemma 4.

## 5. Entropy and shortest words

For each residue choose any regular word giving it, returning
its last gap, and return 1 if there is no such word. Equations
(15)–(16) give the first assertion of Theorem 2. If $e_i$ is
the error probability, revealing the error indicator and using
the geometric maximum entropy bound for a positive integer of
mean at most $1/(p e_i)$ on error gives
$$
            H(g_i\mid Y_i)\le H_2(e_i)+e_i\log(\mathrm e/(p e_i)).
$$
Terms at zero error are taken by continuity. By (3), knowing
$g_i$ makes $Y_i$ and $Y_{i-1}$ equivalent data, and $g_i$ is
independent of $Y_{i-1}$. It follows that
$$
 H(w_r\mid Y_r)=\sum_{i=1}^r H(g_i\mid Y_i),\qquad
 H(Y_r)=rH_2(p)/p-\sum_{i=1}^r H(g_i\mid Y_i).                     \tag{23}
$$
The series converges with the asserted error by (4), reducing
the positive exponential constant. Its first term is positive
because $Y_1$ only gives the parity of $g_1$. This proves (5).
For comparison, when the entropy rate is $H_2(p)/p$, (23)
already implies $H(g_i\mid Y_i)\to0$ since in the reversed
order these are the decreasing conditional entropies of the
first gap given successively more digits of the infinite series.
The finite entropy of the gap permits passage to the limit
by truncation. Thus the series determines its first gap almost
surely, and undoing the first affine map recovers each later
gap in turn. The new bounds give quantitative finite-depth
conclusions.

One more step is needed to handle **all** alternatives in (6).
Use natural logarithms for the following random information.
Write $P_i(w)=p^i(1-p)^{D_i(w)-i}$ and let $\nu_i$ be the law
of $Y_i$. Along the chronological random sequence put
$$
 I_i=\ln\frac{\nu_i(Y_i)}{P_i(w_i)}
     =\sum_{j=1}^i -\ln \Pr(g_j\mid Y_j),                         \tag{24}
$$
where each conditional mass is evaluated at the sampled values.
Indeed the joint mass of $g_j,Y_j$ is the product of the gap
mass and $\nu_{j-1}(Y_{j-1})$ by (3), giving telescoping.
Thus $I_i$ increases to a finite $I_\infty$ almost surely and
in mean. By (23) the mean tail after $i$ is $O(e^{-c A_p(i)})$.
In particular
$$
       \Pr(I_\infty>z)\le C e^{-c A_p(\lfloor z\rfloor)}
                            \qquad(z\ge1).                        \tag{25}
$$
For large $z$ split at $i=\lfloor c' z\rfloor$. Then
$I_i\le-\ln P_i(w_i)$, a sum of independent variables with an
exponential moment, so $\Pr(I_i>z/2)\le C e^{-c z}$ when $c'$
is small. For the rest use the mean tail and Markov's inequality.

Off the exceptional events in Lemma 4 and (15), a competitor
violating (6) must be irregular. Its probability as a word is
at least $(1-p)^{\sqrt r}P_r(w_r)$. On $I_r\le r^{3/5}$ this
implies that at the sampled residue the posterior probability
of irregular words is at least
$(1-p)^{\sqrt r}e^{-r^{3/5}}$. Averaging the posterior recovers
the unconditional probability of irregularity. For $p<p_0$ it
is $O(e^{-c r^{2/3}})$, and for $p>p_0$ it is $O(e^{-c r})$.
The probability of $I_r>r^{3/5}$ is covered by (25).

At $p=p_0$ make just the following change in this last argument.
Use auxiliary regularity (15) with $E(l)=r^{5/6}$, giving
irregularity probability $O(e^{-c r^{2/3}})$. The proof of
Lemma 4 works with this choice and an error
$O(\exp(-c r^{1/6}\ln(r+1)))$ for a pair of auxiliary regular
words. In fact the lower bound in §4.2 becomes
$\gg r^{1/6}\ln(r+1)$ and the number of windows in §4.3
is $\gg r^{1/6}$. Thus the same posterior argument applies.
Combining these estimates proves (6) in the stated probability
form.

By summability, almost surely (6) holds for all sufficiently
large $i$ at once. If two words with equal residues end in the
same gap, their preceding residues coincide by (3). Removing
a common suffix preserves the difference of totals. Hence a
competitor with no larger total cannot have its last difference
at any of these large indices. Conversely every such competitor
at a fixed earlier cut extends by the sampled suffix to a
competitor at every later cut. The list at a fixed cut under a
total bound is finite, so the claimed stabilization follows.
This completes Theorem 2.

We have not obtained a matching lower bound in (2) for a worst
offset, an optimal decoding rate or a numerical value of $\eta$.
