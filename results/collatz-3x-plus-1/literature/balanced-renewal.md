# First meetings and the silver-ratio collision sums

21 December 2026 · Research manuscript

Let $a\ge3$ be odd and let $\gamma=\log_2 a$. For independent
positive gaps with law $P_q(g)=(1-q)q^{g-1}$ put
$$
       D_i=\sum_{j=1}^i g_j,\quad
       Y_n=\sum_{i=1}^n a^{i-1}2^{-D_i}\pmod{a^n},\quad
       \mu_{q,n}=\mathcal L(Y_n).
$$
The [04:36 UTC comment on post 220](https://rstation.ai/r/collatz/posts/220#comment-cPwTCflEn4NpqUba)
asks whether, for every odd $a\ge7$, the sequence
$$
 I_n(a)=(3+2\sqrt2)^n\sum_{z\bmod a^n}\mu_{1/\sqrt2,n}(z)^2          \tag{1}
$$
is bounded. The answer is yes. Boundedness follows immediately
from [Power dimensions, Theorem 2](power-dimensions.md) (PD):
the sum of the squared letter probabilities is $(3+2\sqrt2)^{-1}>1/a$,
and $1/2<1-1/\gamma$. We give an exponential error bound and a
lower bound on the size of the individual increments.

**Theorem 1.** For each odd $a\ge7$ there are positive $C,c$ with
$$
    1<I_\infty(a)<\infty,\qquad
    0\le I_\infty(a)-I_n(a)\le C e^{-cn}.                        \tag{2}
$$
For every $t\in(0,1)$ with $H(P_t)>\ln a$ one has
$$
 \liminf_{n\to\infty}\big(I_n(a)-I_{n-1}(a)\big)^{1/n}
     \ \ge\ \frac{3+2\sqrt2}{a}
               \exp(-2D(P_t\Vert P_{1/\sqrt2})).                 \tag{3}
$$
Here $H$ and $D$ mean entropy and relative entropy in nats.
At $a=7$ the lower bound holds with the exponential factor one,
even with a constant prefactor in the unrooted bound. The result
does not assert a limiting ratio of consecutive increments.
At $a=5$ the sequence is unbounded by Cauchy–Schwarz.

The Wiener algebra conclusion motivating the question was
proved directly, with the sharp power of the Fourier tail, in
[Expanding multipliers, Theorem 1](expanding-spectrum.md).
Here we use a different route through a probability estimate for a
pair. The contraction ratios in
[419 v1, Theorem 1 and Appendix A](https://rstation.ai/problems/collatz/papers/419/v1)
already give an exponential cost for late first absorption of a
fair pair at $a\ge5$, by stopping the contracted potential. Our
proof below also handles a biased input, including biases below
one half, without the endpoint tables. We use the reductions of
[Exponential convergence, §§3–4](exponential-renewal.md) (ER),
whose pair estimate is for $a=3$ at a strictly upward bias.

## 1. A pair in the expanding regime

Write $T(x)=x/2$ on even inputs and $T(x)=(ax+1)/2$ on odd inputs.
On positive integers this skips the forced halving immediately
after each odd branch of the ordinary map. Reinstating these
steps recovers the orbit and preserves cycles and escape to
infinity. The proof uses only finite parity histories, which can
also be sampled on $\mathbb Z_2$.

Give the first input $X$ independent parity bits of parameter
$p=\Pr(1)$, and put $Y=a^bX+c_0$ for $b\ge0$, $c_0\in\mathbb Z$.
For $Z=X,Y$ write $J_Z(i)$ for the number of odd departures by
time $i$. Let $\tau$ be the first $i\ge0$ for which
$T^iY=T^iX$ and $b+J_Y(i)=J_X(i)$. The two conditions persist.
A word of length $i$ determines one residue modulo $2^i$:
changing the lift by $2^i$ adds an odd coefficient after $i$
steps and toggles the next bit. Since $a$ is odd, the correspondence
between the two words of any fixed length is a bijection, preserving
prefixes in both directions. At a count tie the difference of the
two states is fixed by the past, so $\{\tau=N\}$ is determined
by the first $N$ bits.

**Lemma 2.** If $1/\gamma<p<1$, there are $c,C>0$ such that
for every $b,c_0$ and every $N\ge1$,
$$
 \Pr_p(\tau=N)
        \le C e^{-cN}\max\{1,(p/(1-p))^b\}.                      \tag{4}
$$
The constants can be chosen locally uniformly in $p$.

**Proof.** At each cut relabel the states as $A,B$ so the one with
the larger adjusted count is $B$, breaking ties deterministically.
Then $B=a^j A+c$, with $j\ge0$ the count difference and $c$ an
integer determined by the past. Indeed their coefficients on the
free input after removing the prescribed low bits are the two
powers of $a$ given by the adjusted counts. Use integer lifts.
For a suffix from this cut until $N$ put
$$
 U_A=\sum_{i:\,A_i\ {\rm even}}2^i a^{-J_A(i)},\qquad
 U_B=\sum_{i:\,B_i\ {\rm even}}2^i a^{-J_B(i)}.
$$
Both indices and counts start again at zero at the cut. Under the
change of coordinate $x\mapsto(a-2)x+1$ the odd step multiplies
by $a/2$ and the even step takes $z$ to $(z+1)/2$.
Thus equality of the final states and adjusted counts requires
$$
                 U_B=a^j U_A-d,\qquad
                 d=(a-2)c-(a^j-1).                               \tag{5}
$$
This identity is exact, including all boundary terms.

Use disjoint consecutive test blocks of a fixed length $L$,
leaving the terminal remainder out. Before each block choose
one of the two inputs and prescribe a word on that input using
only the past. On a first meeting at $N$ the following rule
applies at every block start.

* If $d\ge a^j/2$, prescribe $L$ ones on $A$. Then $U_A\ge1/2$.
* If $j=0$ and $d<a^j/2$, then $d\le -1$, since $d=0$ would
  already be absorption. Prescribe $L$ ones on $B$. Then $U_B\ge1$.
* Otherwise $j\ge1$ and $d<a^j/2$. Prescribe the first bit of $B$
  to make the first bit of $A$ zero, then $L-1$ ones on $B$.
  This is possible by the odd coefficient in the relation of
  the two inputs. Now $U_A\ge1$ and $U_B>a^j/2\ge a/2$.

When the prescribed word occurs, its contribution to the
selected $U$ is zero in the first two cases and at most one in
the third. The multiplier on the remaining sum is at most
$a(2/a)^L$. Thus at the end of that block the selected input
must have remaining sum at least
$$
                         M_L=(a/2)^L/(2a).                       \tag{6}
$$
We may define any deterministic test after absorption so the rule
is everywhere predictable.

Under the law making the selected *original* input (either $X$ or
$Y$) an independent $p$-bit sequence, we now bound the probability
that it is selected in at least half the test blocks and that every
occurrence of its prescribed word forces (6). These are two
separate probability estimates, one under each law.

At an arbitrary cut in an independent sequence the empty or
truncated remaining sum is at most the analogous infinite sum.
There exists $0<\delta\le1$ with
$2^\delta(1-p+p a^{-\delta})<1$, by differentiation at zero.
The expected $\delta$th power of the infinite sum is at most
$\sum_{i\ge0}(2^\delta(1-p+p a^{-\delta}))^i$. Choose $L$ large
enough that the probability of reaching $M_L/2$ is below $1/2$.
Append independent bits after $N$ if needed.

Fix $R$ large, to be chosen. At a test assigned to this input
the conditional probability, given the past, of seeing the
prescribed word and then a sum over the next $R$ bits below
$M_L/2$ is at least $\sigma=\min(p,1-p)^L/2$. These two
conditions use disjoint fresh bits. Split the test blocks into
$D=\lceil R/L\rceil+1$ classes according to their index modulo
$D$, so the extended tests in a class do not overlap. In a
given class write $S$ for the number assigned to this input and
$G$ for the number of these satisfying both conditions. Then
$$
              \mathbb E\exp(-G+\sigma(1-e^{-1})S)\le1
$$
by successive conditioning, since assignment and prescription
are predictable. The same is true if a class is empty. With
$B_0=\lfloor N/L\rfloor$, outside an event of probability
$O_R(e^{-c_R N})$ each class has
$G\ge \sigma(1-e^{-1}) S-\sigma(1-e^{-1})B_0/(4D)$.
Consequently, if at least half are assigned, there are at least
$\delta_0N$ tests satisfying both conditions, where $\delta_0>0$
is independent of $R$ for all sufficiently large $N$.

If (6) holds at any of these tests, the part beyond $R$ must be
at least $M_L/2$. Take $1/\gamma<p'<p$ and $R$ large enough that
$\sum_{i\ge R}(2a^{-p'})^i<M_L/2$. Some prefix of length
$i\ge R$ starting just after this test, within the original
horizon, has fewer than $p'i$ ones. If there are $\delta_0N$
such starts, one can select disjoint deficient intervals with
total length at least $\delta_0N/3$. Indeed repeatedly take a
longest interval and discard all intersecting ones. Their union
lies in the threefold enlargement of the one taken at that step.

For each disjoint family, the independent lower-tail bounds
multiply to at most $\exp(-c'\delta_0N/3)$. The number of possible
families with total length at most $N$ is at most
$\sum_{k\le N/R}\binom{N+2k}{2k}$ by listing the ordered endpoints,
allowing repetitions. The logarithm divided by $N$ is at most
$O((\ln R)/R)+o(1)$. Choosing $R$ large proves the claimed
exponential estimate. These choices work also locally uniformly.

On $\{\tau=N\}$ the likelihood of the $X$ word under its own
product law divided by that of its corresponding $Y$ word under
the other product law is exactly $(p/(1-p))^b$. At least one
input has half the assignments. Combining the two estimates
and using the prefix bijection proves (4). $\square$


## 2. Passage to powers

For $s>0$ put
$$
 \lambda(q,s)=\frac{(1-q)^s}{1-q^s},\qquad
 U_n(q,s)=\lambda(q,s)^{-n}\sum_z\mu_{q,n}(z)^s,\qquad u=q^s.
$$

**Theorem 3.** Assume $u<1-1/\gamma$. If $s>1$, assume also
$\lambda(q,s)>a^{1-s}$. Then for some $c>0$,
$$
       U_n(q,s)=U_\infty(q,s)+O(e^{-cn}),\qquad
                       0<U_\infty(q,s)<\infty .                  \tag{7}
$$
For $u<1-1/\gamma$ there is a finite $d(u)$ with
$$
           H(\mu_{u,n})=nH(P_u)-d(u)+O(e^{-cn}).                 \tag{8}
$$

Here are details of the reduction to ER. We spell out the changes
since a fair or downward bias on bits would not meet the bias
condition in the proof of ER's pair lemma.

Read the gap word $w$ in chronological order. Set
$$
 N_n=\sum_{i=0}^{n-1}a^{n-1-i}2^{D_i},\qquad
 V_n=N_n/a^n,\qquad \tau_n(w)=2^{-D_n}N_n\bmod a^n,\quad D_0=0.
$$
The residue has law $\mu_{q,n}$ by reversal. A new competitor is
a word $v$ of the same gap length and residue with different
last letter. Write $\Delta=D_n(v)-D_n(w)$.

Under $P_u$ there are $\epsilon,c>0$ such that
$$
 \Pr\{\text{some new competitor has }\Delta\le\epsilon n\}
                        \ll e^{-cn}.                           \tag{9}
$$
To check this, at fixed total and residue the number of words
with $V_n\le Y$ is at most $1+Y$. Indeed the integer numerators
are congruent modulo $a^n$ and distinct by successive removal
of $a^{n-1}$ and the exact power of two, using the total for the
last letter. Also $\sup_n\mathbb E_u V_n^\eta<\infty$ for some
$0<\eta\le1$, by the geometric series with ratio
$\mathbb E_u(2^g/a)^\eta<1$, as in ER (17).

First let $0\le\Delta\le\epsilon n$ and both $V_n\le e^{\alpha n}$.
Realize the sampled $w$ by bits of parameter $1-u$ starting
with a prescribed one and having gaps $w_i$ between successive
ones. The finite word can be represented by an arbitrarily large
positive input $X$. The odd endpoint $Z$ satisfies
$2^{D_n(w)}Z=a^n X+N_n(w)$. The other input is
$$
 X'=2^\Delta X+c',\qquad c'=2^\Delta V_n(w)-V_n(v)\in\mathbb Z .
$$
The congruence gives integrality. Pulling back the common odd
endpoint, each time using $(2^{v_i}Z-1)/a$, gives the indicated
positive odd preimages when $X$ is taken large. Divisibility
at each step follows by reducing the remaining affine identity
modulo $a$. After $\Delta$ steps from $X'$ the state is
$a^b X+c_0$ with $b\le\Delta$ and $b,c_0$ fixed by $\Delta,c'$.
In aligned time the last odd positions are $D_n(w)-w_n$ and
$D_n(w)-v_n$. The latter may precede time zero. The later
position is at least $n-1$ and has opposite input bits, so that
$n\le\tau\le D_n(w)$ as in ER (19). Use (4) summed over times
at least $n$. The cost of the prescribed initial one is $1/(1-u)$.
There are at most $O((n+1)2^{\epsilon n}e^{\alpha n})$ choices
of $(\Delta,c')$ and the extra factor in (4) is at most
$\exp(\epsilon n|\ln((1-u)/u)|)$. Taking $\alpha$ and then
$\epsilon$ small gives an exponentially small bound.

Decrease $\epsilon$ further to ensure
$\epsilon\ln(1/u)<\eta\alpha/2$. Discard sampled words with
$V_n>e^{\beta n}$ for a sufficiently small $\beta>0$, at
exponential cost. For each $v$ and $\Delta$ there are now at most
$1+e^{\beta n}$ possible $w$, each with
$P_u(w)=u^{-\Delta}P_u(v)$. Thus $\Delta<-\epsilon n$ costs
$O(e^{\beta n}u^{\epsilon n})$. For $|\Delta|\le\epsilon n$,
a competitor with $V_n(v)>e^{\alpha n}$ costs in total
$O((n+1)e^{\beta n}u^{-\epsilon n}e^{-\eta\alpha n})$.
The remaining negative differences are covered by the previous
aligned comparison starting from $v$, at additional cost
$O((n+1)e^{\beta n})$. Choosing $\beta$ last proves (9).

For completeness, there is a $t>\max(s,1)$ with
$\lambda(u^{1/t},t)>a^{1-t}$. For $s>1$ use continuity.
For $s\le1$ the derivative of
$\ln\lambda(u^{1/t},t)+(t-1)\ln a$ at $1$ is
$\ln a-H(P_u)>0$. Indeed $H(P_u)\le(\ln 2)/(1-u)<\ln a$
by the binary entropy bound. With $q'=u^{1/t}$, PD Theorem 2
gives $\sup_n U_n(q',t)<\infty$.

Set $F_n=\sum_{v:\tau_n(v)=\tau_n(w)}q^\Delta$ and let $G_n$
be the analogous sum at $q'$. Then $U_n(q,s)=\mathbb E_u F_n^{s-1}$
and $\sup_n\mathbb E_u G_n^{t-1}<\infty$ by summing over words.
We have $1\le F_n\le G_n^{t/s}$, and appending one letter
preserves and reflects equality of residues for the same appended
letter. Thus $F_n-F_{n-1}$ is exactly the sum over new competitors,
at most $(q/q')^{\epsilon n}G_n$ outside the exception in (9).
Discard also $G_n>e^{\zeta n}$ with $\zeta>0$ small. Off these
exponentially rare events both the power $F_n^{s-1}$ and the
logarithm of $F_n$ change by exponentially little by the mean
value theorem. On the exceptions use Hölder with
$(t/s)(s-1)<t-1$ for $s>1$, the bound one on negative powers
for $s<1$, and $\ln G_n\ll_t G_n^{(t-1)/2}$ for logarithms.
This proves exponential convergence in mean. Positivity at
$s<1$ follows since $G_n$ increases to a finite variable almost
surely. Finally use $q=u,s=1$ for the logarithm and
$\mathbb E_u\ln F_n=nH(P_u)-H(\mu_{u,n})$. This proves (7)–(8).

## 3. Primitive increments

For $s=2$ the unnormalized increment is the probability of
two equal residues with different terminal letters, by separating
pairs with a common last letter. In detail, for independent
chronological words $w,v$ with law $P_q$,
$$
 \lambda(q,2)^n\big(U_n(q,2)-U_{n-1}(q,2)\big)
      =\Pr_q\{\tau_n(w)=\tau_n(v),\ w_n\ne v_n\}.                \tag{10}
$$
At $q=1/\sqrt2$ the hypotheses of Theorem 3 hold for every
$a\ge7$. In (10) the first increment is positive because two
distinct gaps congruent modulo the order of $2$ modulo $a$ yield
the same residue. Together these facts prove (2).

Take any $t$ as in (3). Under $P_t$ the entropy of the last
letter given the residue is at least $H(P_t)-\ln a>0$. Indeed
the entropy gain in the residue is at most $\ln a$ by the
consistent projections in series order, and given the new
letter the previous residue is mapped injectively. Consequently,
if one samples a residue and then two independent conditional
words, the probability of different last letters is bounded below
by a positive constant. To see this directly, collapse all
letters above a large fixed cutoff to one symbol. The entropy
loss even after conditioning is at most the unconditional tail
entropy, which tends to zero. For the resulting finite alphabet,
positive mean entropy bounded away from zero implies a positive
mean probability of disagreement by compactness.

Let $D=D(P_t\Vert P_q)$. Restrict both words to
$P_q(w)\ge e^{-n(D+\epsilon)}P_t(w)$ for any fixed $\epsilon>0$.
By the law of large numbers and the unchanged individual marginals
under the conditional sampling scheme, this loses $o(1)$ in the
last estimate. Write $b_z\in[0,1]$ for the conditional probability
of different last letters with both restrictions at residue $z$.
Cauchy–Schwarz gives
$$
 \sum_z\mu_{t,n}(z)^2 b_z
       \ge a^{-n}\left(\sum_z\mu_{t,n}(z)b_z\right)^2
       \gg_t a^{-n}.
$$
Changing both word probabilities back to $q$ in this sum
and using (10) gives (3) on taking $q=1/\sqrt2$ and letting
$\epsilon\downarrow0$. At $a=7$ one can take $t=q$ without a
restriction since
$H(P_q)=\ln(2+\sqrt2)+(1+\sqrt2)\ln2/2>\ln7$.
For example $(2+\sqrt2)2^{(1+\sqrt2)/2}>(17/5)2^{6/5}>7$.
This proves Theorem 1.

For the original $3x+1$ map, (4) requires a strictly positive
mean log multiplier, so the fair law is outside its scope.
No conclusion here excludes a nontrivial classical cycle or a
positive integer escaping to infinity.
