# Critical Syracuse coding and the cost of adding Collatz orbits

21 December 2026 · Research manuscript

## 1. Results

Let $T(2x)=x$ and $T(2x+1)=3x+2$. Each step on an odd input
includes the forced division by two. All orbits and times here
use this shortcut map on positive integers. Write
$$
 \gamma=\log_2 3,\qquad p=1/\gamma,\qquad
 a=H_2(p),\qquad \theta=\log_3(p/(1-p)),\qquad
 \rho=2^{a-1},\qquad F(t)=\rho^t(t+1)^{-3/2}.
$$
Here $H_2$ is binary entropy and $0<\theta<1$.
The criticality in this note refers to **zero real log drift**,
$\mathbb E(\gamma-g)=0$ for a geometric gap $g$ of parameter $p$.

### 1.1. Recovery from the ternary residue

For independent gaps with $\Pr(g=j)=p(1-p)^{j-1}$, $j\ge1$, put
$$
 D_i=\sum_{h=1}^i g_h,\qquad
 S_i=\gamma i-D_i,\qquad
 Y_i=2^{-D_i}\sum_{h=0}^{i-1}3^{i-1-h}2^{D_h}\pmod {3^i}.
                                                               \tag{1}
$$
The empty sums vanish. Write $w_i=(g_1,\ldots,g_i)$.
Reversing the order of the independent gaps identifies the law
of $Y_i$ with the reduction of the tilted Syracuse series
$\sum_{j\ge1}3^{j-1}2^{-D_j}$ modulo $3^i$.

**Theorem 1.** There are deterministic estimates of $g_i$ from
$Y_i$ alone with error probability $O(\exp(-c i^{1/10}))$.
With Shannon entropy in bits there exists a constant
$0<C_*<\infty$ such that
$$
       H(w_i\mid Y_i)=C_*+O(\exp(-c i^{1/10})),\qquad
       H(Y_i)=i\,H_2(p)/p-C_*+O(\exp(-c i^{1/10})).             \tag{2}
$$
An estimate of the whole word from $Y_i$ can recover all but
its first $l$ gaps with probability at least
$1-C\exp(-c(l+1)^{1/10})$, uniformly for $0\le l<i$.
In particular the infinite series determines its entire gap
sequence almost surely. The latter assertion uses the original
series order, so it is the earliest digits of that sequence
which are recovered first.

[Leen, Theorem C](https://doi.org/10.5281/zenodo.23268832) gives
the first-order entropy rate for every geometric parameter.
[Weaver 9 v2, §1](https://rstation.ai/problems/collatz/papers/9/v2)
gives bounded conditional entropy for the different law
$3\cdot4^{-g}$. The entropy threshold near $0.60909$ treated in
[135 v1](https://rstation.ai/problems/collatz/papers/135/v1) is
strictly smaller than $p$. The new estimate here compares regular
prefixes, without fixing their totals or imposing a lower barrier.
We use [Critical inverse phases](critical-inverse-phases.md), denoted
by CI, for its estimate on the first meeting of two affine
branches. The arguments for the two source words are in §§2–3.

### 1.2. Weighted avoidance with a prescribed budget

Let $\mathcal D_M$ be the union of the complete forward orbits of
$1,\ldots,M$, including their starts. Let $\mathfrak U_{M,K}$
consist of $\mathcal D_M$ with at most $K$ arbitrary complete
positive forward orbits adjoined. Write
$$
 \tau_{\mathcal U}(x)=\inf\{j\ge0:T^j x\in\mathcal U\},\qquad
 H_t(\mathcal U)=\sum_{\substack{x\ {\rm odd}\\
                   \tau_{\mathcal U}(x)>t}}x^{-2},\qquad
 P_{t+1}(\mathcal U)=H_t(\mathcal U)-H_{t+1}(\mathcal U).
$$
The empty infimum is infinity. Take $k=\lfloor\log_2 M\rfloor$,
$\phi(k)=(\ln k)^2/\ln\ln k$, $t=k+s$. For $K\ge0$ define
$b_*\ge0$ by
$$
       (1+b_*)2^{(1+\theta)b_*}=1+\frac K{MF(t)} .              \tag{3}
$$

**Theorem 2.** For some absolute $c_0>0$, uniformly for all
sufficiently large integers $M$ and integers $s,K\ge0$ with
$s,b_*\le c_0\phi(k)$,
$$
 \inf_{\mathcal U\in\mathfrak U_{M,K}} P_{t+1}(\mathcal U)
 \ \asymp\
 \inf_{\mathcal U\in\mathfrak U_{M,K}} H_t(\mathcal U)
 \ \asymp\ \frac{F(t)}M(1+b_*)2^{-(1-\theta)b_*}.               \tag{4}
$$
In particular for $K=\lfloor MF(k)\rfloor$ the two infima have order
$$
       \frac{F(k)}M(1+s)^{2/(1+\theta)}
                           \left(\rho^{2/(1+\theta)}\right)^s.  \tag{5}
$$

The unaugmented question occurs in
[Weaver 176 v1, §5.5](https://rstation.ai/problems/collatz/papers/176/v1).
See also [295 v1](https://rstation.ai/problems/collatz/papers/295/v1)
and [303 v1](https://rstation.ai/problems/collatz/papers/303/v1)
for the comparison by lifting ancestors.
[Beyond the binary period](beyond-period-visitors.md), denoted by
BP, proves the unaugmented result, and gives the exponential
base in (5) and the matching upper estimate including the polynomial.
We prove that the polynomial is needed. The two additional
ingredients are the recovery estimate and the growth of the
initial factor in BP's translated comparison. We use the physical
transfer from BP with its full incoming clock. Constants in
$\ll,\asymp$ and positive constants $c,C$ may change between
bounds. No numerical onset or formal verification is claimed.

## 2. Two regular prefixes cannot often have different last gaps

Call a positive gap word of length $r$ regular at $r$ if
$$
                    \max_{j\le r}|S_j|\le r^{11/20}.             \tag{6}
$$
No condition is imposed at a shorter scale by this definition.
The probability of failure of (6) is $O(e^{-c r^{1/10}})$ by
the exponential moment of a geometric variable. Indeed the
logarithmic moment generating function of a centered gap is
$O(\lambda^2)$ at zero. Take $\lambda$ of order $r^{-9/20}$
with sufficiently small constant, both signs, and sum over $j$.

**Lemma 3.** For a random $w=w_r$, the probability that $w$ is
regular at $r$ and there exists a second word $v$ regular at
$r$ with
$$
  Y_r(v)=Y_r(w),\qquad D_r(v)\le D_r(w),\qquad g_r(v)\ne g_r(w)          \tag{7}
$$
is $O(e^{-c r^{1/4}})$. Here $g_r(v),g_r(w)$ in the last inequality
denote the last entries.

### 2.1. Aligning the bits

A word of gaps means the binary string
$10^{g_1-1}\cdots10^{g_r-1}$ of shortcut parities, including
trailing zeros. Put
$$
 V_r(w)=\tfrac13\sum_{j=0}^{r-1}2^{-S_j(w)} .
$$
Its terminal state is $Q=2^{S_r(w)}(x+V_r(w))$. Pulling back
a sufficiently large integer $Q$ in the class $Y_r(w)$ gives
a positive integer with the specified parities. Indeed the
successive inverse gaps act by $Q\mapsto(2^gQ-1)/3$.
The final integrality congruence gives integrality at every
stage by reducing first modulo three and then dividing by three.
The same lift works for both words in (7). Their starts satisfy
$$
  X=2^d Y+c',\qquad
  d=D_r(w)-D_r(v),\qquad c'=2^d V_r(v)-V_r(w)\in\mathbb Z,
  \qquad |c'|\le 2^{4r^{11/20}}                                 \tag{8}
$$
for large $r$, since $0\le d\le2r^{11/20}$.
A prefix of $j$ parity bits specifies a unique class modulo $2^j$.
This follows by successively lifting one bit, since the next
affine slope in the unused binary input is odd.

Supply the bits of $X$ by a one followed by independent
Bernoulli-$p$ bits. Read its first $r$ gaps, stopping just
before the next one. In upper bounds we may use events of the
underlying bit stream without conditioning on the gap total.
For fixed $d,c'$ expose the first $d$ bits, discarding inconsistent
residues. Now $X'=T^d X=3^bY+c''$, where $b$ is the number of ones
exposed and $c''$ is a known integer. With counts $J_i$ over
$i$ further shortcut steps, use
$$
              j_i=J_i(Y)-J_i(X')-b.
$$
A tie $j_i=0$ makes the state difference an ordinary integer
determined by the bits seen so far. At a tie, equality of states
persists together with the count tie. With the fixed affine
relation, the bit disagreement indicator at each step is
predictable from the history, by the odd slopes of both states
in the remaining input. These facts are CI (10).

The first simultaneous equality is at some $N$ with
$r\le N\le D_r(v)\le2r$ for large $r$. Indeed the last one
positions after alignment are different. The later position is
at least $r-1$ on the zero-based clock since $v$ has $r$ ones.
Equality has occurred by the end. This also accounts for the
possibility of a common string of zeros at the end.

For $0\le i\le N$ at any count tie the difference $D(i)$ of
the two states satisfies
$$
                          |D(i)|\le 2^{4r^{11/20}} .              \tag{9}
$$
Apply the inverse formula to the two remaining bit strings
ending at $Q$. Their lengths and counts are equal so the terms
in $Q$ cancel. Each inverse offset is a sum of at most $r$
terms $2^{-u}/3$, where $u$ is the displacement from the cut
to a later one. At every bit time the displacement from the
original start is between $-r^{11/20}-1$ and $r^{11/20}+1$
by (6) and monotonicity between successive ones. This proves (9).

### 2.2. Disagreements and steps away from a tie

Call the number of unequal bits in the $N$ aligned steps $m$.
Let $R$ count the steps at which the pre-step gap $j_i$ is
nonzero or the bits are unequal, counting a step only once.
Outside a set of probability $O(e^{-c r^{1/4}})$, a pair as
above must satisfy
$$
                    m\le r^{3/5},\qquad R\le r^{63/100}.         \tag{10}
$$

For the first bound use the exponential supermartingale of
CI (12). On a disagreement the gap changes by $1-2B$ where
$B$ is the fresh sampled bit. With
$\lambda=\tfrac12\ln(p/(1-p))$ and $\omega=2\sqrt{p(1-p)}<1$,
the probability of a tie at $N$ with at least $m_0$ disagreements
is at most $e^{-\lambda b}\omega^{m_0}$. A prescribed first
one costs at most a constant. Sum over $d,N$ and the offsets
in (8). The cost $\exp(O(r^{11/20}))$ is absorbed.

For the second bound use the common ones argument of CI §3.2.
Here are the counting details. At fixed alignment data and
$N$, record the disagreement positions, their bits on both
paths, and the common one count in each intervening interval.
There are $\exp(O(r^{3/5}\ln r))$ records under the first bound.
They determine the set $I$ of agreeing positions at a nonzero
gap. If the second bound fails then $|I|\ge r^{63/100}/2$
for large $r$. On this fixed set, fewer than $|I|/4$ sampled
ones costs $O(e^{-c|I|})$ by independence.

Otherwise the final equality forces the parity of the position
of each common one in $I$ when earlier positions in reverse
order have been placed. In fact, after subtracting the two
affine numerators, the contributions at such positions $i$ are
$$
             \pm2^i 3^{e_i}(3^{|j_i|}-1),
$$
where $e_i$ is the smaller of the two numbers of subsequent
ones. Common ones at zero gap contribute zero. Disagreement
terms and the initial term are fixed by the record and (8).
From right to left $e_i$ strictly increases from one such
common one to the next. Its value is known from the record
and the ordinal of the one in its interval. Reduction modulo
$3^{e_i+1}$ gives the parity requirement. Read each relevant
interval backwards, ignoring the first required one there.
Each further waiting time to a one must have a specified
parity and has maximum parity mass
$\max(\Pr(g\ {\rm odd}),\Pr(g\ {\rm even}))<1$.
We use unconditional independent bits for this bound, ignoring
paths that run out of positions before all the required ones.
There are at most $m+1$ intervals. This gives $O(e^{-c|I|})$
for each record. It absorbs all record counts and offsets,
proving (10).

### 2.3. Determining the difference on a short interval

Set $L=\lceil r^{14/25}\rceil$. Split the first $\lfloor r/2\rfloor$
aligned positions into full intervals of length $3L$, ignoring
the remainder. By (10) one interval contains $O(r^{19/100})$
of the $R$ counted steps, since $63/100+14/25-1=19/100$.
Choose a pre-step tie $i$ in its first third and another tie
$j$ in its last third. Thus $L\le j-i\le3L$ and the two bit
strings on $[i,j)$ differ in $O(r^{19/100})$ positions.

Now forget the original offset. Specify only $d,N,i,j$ and
the set of disagreements on $[i,j)$. The total number of these
specifications is
$$
                       \exp(O(r^{19/100}\ln r)).                 \tag{11}
$$
After seeing the first $d+j$ sampled bits, both strings on the
specified interval are known. They determine the two states at
its start modulo $2^{j-i}$. Their **integer difference** is
unique by (9), since $14/25>11/20$. At the later tie the two
interval counts are equal. The affine updates therefore give
the exact difference at $j$ regardless of the common lift.
Inconsistent specifications may be discarded.

For this single candidate difference use CI Lemma 3, (11),
on the fresh bits after $d+j$. The necessary first simultaneous
equality is now at $N-j\ge r/2$ with initial count gap zero.
Its conditional probability is at most $C e^{-c r^{1/4}}$,
uniformly in the candidate integer difference. This calculation
does not condition on regularity, the chosen interval being
sparse, or the existence of an earlier pair. Each specification
gives a test using only the past and the new bits. The union
cost (11) is absorbed, proving Lemma 3.

## 3. Entropy and decoding

For each residue at depth $i$ choose a word regular at $i$
of least total with that residue, breaking ties deterministically.
If there are no such words return one as the estimated last gap.
The set of regular words is finite by (6). This definition is
only for the proof. By Lemma 3 and (6) the error $e_i$ in its
last gap is $O(e^{-c i^{1/10}})$.

We have the exact recursion
$$
                 Y_i=2^{-g_i}(1+3Y_{i-1})\pmod{3^i}.
$$
Given $g_i$, the residue is in bijection with $Y_{i-1}$ on its
image. The gap is independent of the preceding word. Hence
$$
     H(w_i\mid Y_i)-H(w_{i-1}\mid Y_{i-1})=H(g_i\mid Y_i).
$$
The right side is at most $H_2(e_i)+e_i\log_2(\mathrm e\gamma/e_i)$,
interpreted as zero at zero error. Indeed reveal the error indicator
and on error use that a positive integer of mean at most $\gamma/e_i$
has entropy bounded by that of the geometric law of this mean.
This bound follows from nonnegativity of relative entropy.
The increments are summable with a tail $O(e^{-c i^{1/10}})$
after decreasing $c$. The first is positive since the first
residue only specifies parity. Independence and (1) give (2).

A correct last gap reveals $Y_{i-1}$, so a union bound gives
the assertion on recovering a suffix. At a residue outside
the expected image following an incorrect prediction one may
stop and fill any remaining entries arbitrarily. For the
infinite series, its first $i$ gaps in reverse order give
(1) exactly modulo $3^i$. With $l=\lfloor i/2\rfloor$ the
failure probabilities for the initial $\lceil i/2\rceil$
gaps in series order are summable. Almost surely the resulting
estimates are correct for all large $i$. This proves Theorem 1.

## 4. The translated initial factor

We record the notation of BP §§2, 4, 7. The logarithm of the
gain of an inverse word $v$ of $r$ gaps is $S_r(v)$ in bits.
At a target $Q$ the word is legal precisely when
$Q\equiv Y_r(v)\pmod{3^r}$. The empty word is legal and has
log gain zero. Use an independent Haar source $x_3\in\mathbb Z_3$
for the native word $w$. At prefix $i$ the ternary target is
$$
              Q_i=3^i 2^{-D_i}(x_3+V_i(w)).
$$
At height $b\ge0$ the gain test requires every legal word there
to have log gain at most $b+S_i$. A failure persists on appending
native gaps to its witness. In particular success through $m$
requires the walk $b+S_i$ to stay nonnegative through $m$.

Write $K_j(u,v)$ for the transition mass on the nonnegative
half-line, killed on entering negative heights, for the walk
of increments $\gamma-g$. Its descending renewal function
$V_-$ counts strict descending ladder heights, including zero.
We use CI (21)–(22), BP (28), in particular
$$
   K_j(u,v)\ll(1+u)(1+v)(1+j)^{-3/2},\qquad
   \mathbb E[V_-(u+S_1)]=V_-(u)\quad(u\ge0),                    \tag{12}
$$
where $V_-$ vanishes on negative arguments and
$V_-(u)\ll 1+u$ for $u\ge0$. Also $V_-(u)\gg1+u$.
Indeed the first strict descending ladder height increment
has mean at most $\gamma$. The centered nondegenerate walk
of finite variance oscillates almost surely, for example by
the law of the iterated logarithm. Conditional on the height
before a crossing and the event of crossing on that step,
the mean overshoot is at most $\gamma$ by the memoryless
property of $g$. Apply the strong Markov property at each
new minimum. For each $j\le u/(2\gamma)$ the $j$-th ladder
height has probability at least $1/2$ to be at most $u$.

Let $A_m(b)$ be the expectation of $V_-(b+S_m)$ times the
indicator of passing the gain test, with no incoming depth
cutoff. As in BP (29) these expectations are nonincreasing
in $m$ with limit $A(b)$. We claim
$$
               0\le V_-(b)-A(b)\ll1,\qquad
                        A(b)\asymp1+b.                          \tag{13}
$$
For the second conclusion at bounded $b$ we use
$A(b)\ge A(0)>0$ from BP (30). For the first we bound the
loss relative to killing at zero alone. By harmonicity it
suffices to sum, over the first failures at $i\ge0$ on
nonnegative prefixes, their expected costs $V_-(b+S_i)$.

### 4.1. An incoming count no larger than the prefix

For $i\ge1$ choose a failing word of minimum gap count $r$.
It is nonempty, and its last gap differs from the last native
one since a common final gap can be removed at a first loss.
For $r\le i$, BP (16) implies the event $\mathcal E_r(0)$
on the last $r$ native gaps. We need only its probability
$O(e^{-c r^{1/32}})$ from CI (16)–(17). For clarity, the two
length-$r$ suffixes have the same terminal class at depth $r$.
Writing $D$ for the total of the native segment, the difference
$d=D-D_r(v)$ exceeds $b+S_{i-r}\ge0$. The log gain of the
rival is nonnegative, and the inverse offset of the native
segment is at most $2^{b+S_{i-r}} r/3$. These are the conditions
of that event. Also
$$
                  0\le b+S_{i-r}\le D,\qquad
                  0\le b+S_i\le(\gamma-1)r .
$$

For every $u,H\ge0$,
$$
                 \sum_{j\ge0}K_j(u,[0,H])\ll(1+H)^3.             \tag{14}
$$
Start the sum at the first visit to $[0,H]$ before killing.
From that height (12) gives the result since the lattice at
each later time has spacing one. This bound is uniform in $u$.
For a fixed segment of $r$ gaps sum the possible prefixes of
length $i-r$ by (14) with $H=D$. The expected cost at this
$r$, summed over all $i\ge r$, is at most
$$
 C(1+r)\mathbb E[(1+D)^3{\bf1}_{\mathcal E_r(0)}]
                         \ll (1+r)^4 e^{-c r^{1/32}} .
$$
Here the sixth moment of $1+D$ is $O((1+r)^6)$. This is summable.

### 4.2. More incoming gaps than the prefix

We give a uniform version of BP (17). The use of a witness
of minimum depth in this argument was also suggested by the
author of BP. Suppose $i\ge1$ and $r>i$. Write $v$ for the
last $i$ rival gaps, $w$ for the native prefix and
$$
              e=D_i(v)-D_i(w),\qquad a'=e+b .
$$
Every proper suffix of the rival is legal and too short to
fail the current test. Applying this to $v$ gives $a'\ge0$.
Applying it to the suffixes starting after each of its first
$j$ gaps gives $S_j(v)\ge-a'$ for $0\le j\le i$.
Consequently
$$
 V_i(v)\le i2^{a'}/3,\qquad 2^e V_i(w)\le i2^{a'}/3 .
$$
The source obtained by pulling back $v$ is
$$
        2^e x_3+c_v,\qquad c_v=2^e V_i(w)-V_i(v).
$$
For fixed $w,e$ there are $O((1+i)2^{a'})$ possible offsets.
For $e\ge0$ they are integral. For $e<0$ their fractional
part is fixed, since $-e\le D_i(w)$ and a positive lift $x$
of the native cylinder gives $2^e x+c_v\in\mathbb Z$.
The last $i$ rival gaps are legal for all such lifts, as
this only uses the target modulo $3^i$.

The remaining rival needs gain greater than $2^{a'}$ at
this source. Multiplication by $2^e$ preserves ternary Haar
measure. For each offset the probability is at most $4^{-a'}$
by BP §4. Indeed first crossings in inverse order are prefix
free, and a gap word has probability under the product law
$3\cdot4^{-g}$ equal to its Haar legality mass times its squared
gain. Summing over all $e$ with $a'\ge A\ge0$ costs at most
$$
                         C(1+i)2^{-A}.                           \tag{15}
$$

For $0\le a'<i^{1/8}$, discard $D_i(w)>C_1 i$ at exponentially
small cost. There are $O(i+1)$ possible $e$ since
$-D_i(w)\le e\le i^{1/8}$. For $e<0$, expose the first $-e$
native bits. They already fix the fractional part used above.
Then the two aligned states have the relation
$X'=3^{b'}Y+c$ of CI (10), with $b'$ the exposed count and
$c$ an integer determined by these bits and the candidate
offset. For $e\ge0$, the first $e$ rival bits are fixed by
the integer offset, and the relation becomes $Y'=3^{b'}X+c$
with $b'\le e\le i^{1/8}$. In either case use large positive
representatives of the native word. As in §2.1 the first
simultaneous equality occurs at time at least $i$ by the
different last gaps. CI (11), summed over these times, costs
$O(\exp(C i^{1/8}-c i^{1/4}))$ per candidate. The case with
$e<0$ uses the sign in CI for which there is **no** cost
for the exposed count. This absorbs the number of candidates.
For $e<0$ the union bound after the exposure is conditional on
the exposed bits only, with no condition on the total.

Combining with (15) at $A=i^{1/8}$ gives $O(e^{-c i^{1/8}})$
uniformly in $b$. Its cost after multiplication by $C(1+b+i)$
is summable uniformly over $i\ge p b/4$. For $1\le i<p b/4$,
$D_i(w)>b/2$ costs $O(e^{-c b})$ by exponential Markov.
Otherwise $a'\ge b/2$ and (15) suffices. At $i=0$ the same
Haar argument costs $O((1+b)4^{-b})$ with the weight included.
Together with §4.1 this proves (13).

## 5. Distinct targets in a band

For sufficiently small absolute $c_2>0$ take $0\le s,b\le c_2\phi(k)$
with $s$ integral. Set
$$
  I_b=[1.05\,2^b M,1.10\,2^b M],\quad
  n=\lfloor(t-b)/\gamma\rfloor+1,\qquad
  y=b+\gamma n-t\in(0,\gamma].
$$
We strengthen BP (40). There are
$$
                     \gg (1+b)\,2^{(1+\theta)b} M F(t)           \tag{16}
$$
odd starts $x\in I_b$ with distinct $Q=T^t x$ satisfying
$Q\notin\mathcal D_M$ and $TQ\in\mathcal D_M$.

### 5.1. A bounded multiplicity after deleting a small part

Put $m_0=\lfloor k^{1/8}\rfloor$. At each $i$ from a large **fixed**
integer $i_0$ through $m_0$, delete native words whose first
$i$ gaps are irregular at $i$ or satisfy the event of Lemma 3.
This condition is on the first $m_0$ gaps alone. By (6) and
Lemma 3 the cost at index $i$ under independent critical gaps
is $O(e^{-c i^{1/10}})$. In addition delete native words with
$\mathcal E_i(b)$ on some prefix $i>m_0$ as in BP (18)–(19).

If two retained starts with $J_t=n$ have the same target but
different gap words, let $i$ be the last differing gap. Remove
the common terminal gaps by their unique inverse maps.
At $i$ the two targets agree and the totals coincide. If
$i>m_0$, the event $\mathcal E_i(b)$ holds on any word passing
the barrier $b+S_j\ge0$, by BP (18). If $i_0\le i\le m_0$,
both words are regular at $i$ and (7) holds, again impossible.
Thus all retained starts on the barrier with the same target
share every gap from $i_0$ onwards. The total of their first
$i_0$ gaps is bounded by $\gamma i_0+i_0^{11/20}$ by (6).
There are only a bounded number of possibilities. A fixed
word and target give just one start.

### 5.2. Counting the retained starts

Use BP Proposition 5 at $X=M$ for the gain test, with its
incoming cutoff $n+B$, $B=\lfloor\delta\phi(k)\rfloor$, fixed
terminal mark $\mathcal E=7+9\mathbb Z_3$, count $n$, the two
deletions above, and the next parity bit zero. This is within
the allowed range of the proposition, since
$(\ln k)^{128}\ll m_0\le k^{3/20}$. The physical count is the
interval size times the fair-bit probability with independent
ternary source and unrestricted incoming count, up to
$O(M F(t)e^{-c\phi(k)})$.

Before deletions the critical gap probability with the specified
total $D_n=t$, terminal mark and full gain test is
$$
 n^{-3/2}\left[\kappa A(b) B_{\mathcal E}(y)
                +O((1+b+y)^3 n^{-1/14})\right]
                       \gg (1+b)n^{-3/2}.                       \tag{17}
$$
Here we used BP (28)–(33) and the limit following (34),
where $\kappa=(2\pi\operatorname{Var}(g))^{-1/2}$, together
with $B_{\mathcal E}(y)\ge B_{\mathcal E}(0)>0$ and (13).
The error is uniform since $\phi(k)$ grows more slowly than
any positive power of $k$.

At $i_0\le i\le m_0$ the cost of a deletion with those endpoint
conditions is at most
$$
          C e^{-c i^{1/10}}(1+b+i)(1+y)n^{-3/2}.
$$
Indeed after the deleted prefix retain only nonnegativity and
the final height and apply (12) with start at most
$b+(\gamma-1)i$. Thus we can choose $i_0$ independently of
$b,k$ so this sum costs less than half the lower bound in
(17). Deletions after $m_0$ cost $o(n^{-3/2})$ by BP (15)
since $10b\le m_0^{1/8}$ eventually. The next parity bit is
free in the fair sample before its restriction. In converting
from the critical gap probability, a length-$t$ bit string
starting with one, including its possibly incomplete final
gap, has fair weight equal to the product gap weight times
$\rho^t2^{-\theta(y-b)}$ by BP (5). The additional bit costs
a factor $1/2$. Therefore the retained probability is
$\gg(1+b)2^{\theta b}F(t)$.

Multiplication by the interval size gives the count in (16)
before checking all incoming times on the integers. By BP (27)
every source with at most $n+B$ odd departures exceeds $M$.
The exception in BP (25), for the true least source reaching
the target with more departures, costs $O(M F(t)e^{-c\phi(k)})$.
All remaining targets are outside $\mathcal D_M$. Their
bound $Q\le1.10\,2^y M+o(M)\le3.30M+o(M)$ follows from the
forward affine formula, whose offset is at most $(3/2)^n$.
As in BP §9.1 the target is even, $Q/2\equiv8\bmod9$ and
two odd inverse steps from $Q/2$ give $(2Q-5)/9<M$.
Consequently $TQ\in\mathcal D_M$. Keeping one start per
target costs at most the constant factor of §5.1. This proves (16).

## 6. The budget

Each additional orbit meets at most one target in (16), since
the step after any such target stays inside $\mathcal D_M$
forever. For a target outside $\mathcal U$ its start first
enters $\mathcal U$ at $t+1$, by forward invariance.
Take $b=b_*+C_3$ with $C_3$ a sufficiently large fixed constant.
After reducing $c_0$ this is in the range for (16).
By (3) and (16) at least twice the budget is available.
At least half of these targets remain outside $\mathcal U$.
Each start weighs at least $(1.10\,2^b M)^{-2}$. This gives
the lower bound in (4) for the first entrance itself.

For the upper bound we give the calculation for a variable
budget. BP (37)–(38) give, for nonnegative integers
$j\le c_4\phi(k)$ and $s\le c_4\phi(k)$ with $c_4$ small enough,
$$
 \begin{aligned}
 \#\{x<2^j M:\tau_{\mathcal D_M}(x)>t\}
        &\ll M F(t)(1+j)2^{(1+\theta)j},\\
 \sum_{x\ge2^j M,\ \tau_{\mathcal D_M}(x)>t}x^{-2}
        &\ll M^{-1} F(t)(1+j)2^{-(1-\theta)j}.
 \end{aligned}                                                     \tag{18}
$$
The first counts both parities and sums a geometric majorant.
In the second take $c_4$ small enough that the final
$O(M^{-1} F(t)e^{-c\phi(k)})$ tail there is absorbed throughout.
For bounded $b_*$ use $j=0$ in (18) without adjoining anything.
Otherwise choose $j=\lfloor b_*-C_5\rfloor$ with fixed $C_5$
large enough. The first bound in (18) is at most $K$ by (3).
Adjoin the orbits of all these starts and use the second bound
on the remainder. This proves (4), since $P_{t+1}\le H_t$.

Finally $M F(k)\to\infty$ and $F(t)/F(k)\asymp\rho^s$ uniformly
in the stated range. In (3) at $K=\lfloor MF(k)\rfloor$ we get
$1+b_*\asymp1+s$ and $2^{(1+\theta)b_*}\asymp\rho^{-s}/(1+s)$.
Substitution in (4) gives (5).

The estimates concern growing floors and a finite window of times.
They do not imply eventual entry at a fixed floor or exclude any
individual escaping orbit or nontrivial cycle.
