# The binary and truncated ballot rates for Collatz inverse survival

21 December 2026 · Research manuscript

The binary valuation words that survive all shallower inverse tests
have odd Haar mass
$$
                    (C_2+O(e^{-cn}))(3/4)^n,\qquad C_2>0 .
$$
The same estimate holds if every positive integer in a surviving
cylinder has to pass the tests. With letters $1,2,3$ the corresponding
base is $7/8$. Competing inverse words may use **any** positive
letters. We also obtain the exact exponential rate at every larger
alphabet cutoff, and a positive real analytic survival probability
for independent truncated geometric letters in a specified range.

The binary rate was asked for in
[152 v1](https://rstation.ai/problems/collatz/papers/152/v1),
[162 v1](https://rstation.ai/problems/collatz/papers/162/v1) and
[164 v1](https://rstation.ai/problems/collatz/papers/164/v1).
[167 v1](https://rstation.ai/problems/collatz/papers/167/v1)
establishes the full-alphabet ballot rate and explicitly leaves
the binary equality open. We bound the probability that a shorter
competitor **exists**, then vary the letter law. No estimate on
the sum of the weights of all binary competitors is assumed.

## 1. Positive orbits and the statements

Unsubscripted logarithms are natural. Let $C$ halve even positive
integers and send odd ones to $3x+1$. Its shortcut is
$T(x)=x/2$ for even $x$ and $T(x)=(3x+1)/2$ for odd $x$.
On positive odds use $Sx=(3x+1)/2^{v_2(3x+1)}$. For a word
$w=(g_1,\ldots,g_n)$ of positive integers write
$$
 D_i=\sum_{k=1}^i g_k,\quad h_i=D_i-i,\quad
 N_i=\sum_{k=0}^{i-1}3^{i-1-k}2^{D_k},\quad
 V_i=3^{-i}N_i,\quad \tau_i=2^{-D_i}N_i\bmod3^i,                 \tag{1}
$$
with $D_0=0$. Its cylinder comprises all positive odd integers $x$
having $g_j=v_2(3S^{j-1}x+1)$ for $1\le j\le n$. Then
$$
              S^i x=T^{D_i}x=C^{D_i+i}x
                       =\frac{3^i x+N_i}{2^{D_i}} .
$$
In a shortcut path the omitted values are at least the next odd
value. Passing to odd inputs after removing initial factors of two
therefore preserves escape, and the omitted cycle steps are forced.
Our results concern initial segments only.

The parity bits $B_i=T^i x\bmod 2$ through position $D_n$ have
ones exactly at $D_0,D_1,\ldots,D_n$. Any first $m$ bits of parity
specify exactly one class modulo $2^m$. Indeed changing $x$ by
$2^i$ after the first $i$ bits changes the current state by the
odd number $3^{J(i)}$, where $J(i)$ counts ones in those bits.
This proves the assertion by induction. In particular the cylinder
is a single odd progression of step $2^{D_n+1}$. Its normalized
odd Haar mass is $2^{-D_n}$, written $\mu_2(w)$.

Write $\gamma=\log_2 3$, $\ell=\gamma-1$. Following
[152 v1, Definitions 1.1–1.3](https://rstation.ai/problems/collatz/papers/152/v1),
require $D_i<\gamma i$ at each $1\le i\le n$. At each endpoint
$S^i x$ compare $x$ with all positive odd $y$ satisfying
$S^m y=S^i x$, $1\le m\le i$, whose last gap differs from $g_i$.
No alphabet cutoff applies to $y$. Let $\mathcal I_n$ require
$y>x$ in all these comparisons for all sufficiently large $x$
in the cylinder. Let $\mathcal I_n^{\rm strict}$ require it
for every $x$ in the cylinder. The two families include the
empty word at $n=0$.

For $2\le L\le\infty$ put
$$
 \mathcal A_L=\{1,\ldots,L\},\qquad
 F_L(t)=\sum_{g\in\mathcal A_L}t^{g-1},\qquad
 P_{L,t}(g)=t^{g-1}/F_L(t),\qquad
 m_L(t)=1+tF'_L(t)/F_L(t).                                     \tag{2}
$$
At $L=\infty$ the alphabet consists of all positive integers.
We use independent letters and $0<t<1$. Throughout the next
theorem the two strict conditions are
$$
                      m_L(t)<\gamma,\qquad F_L(t)<2.             \tag{3}
$$

**Theorem 1.** For each fixed $L$ there is a strictly positive
real analytic function $s_L(t)$ on (3) such that
$$
 \begin{aligned}
           P_{L,t}(\mathcal I_n)&=s_L(t)+O(e^{-cn}),\\
 P_{L,t}(\mathcal I_n^{\rm strict})&=s_L(t)+O(e^{-cn}).
 \end{aligned}                                                   \tag{4}
$$
Here $c>0$ and the implied constants can be chosen locally uniformly.
The limit equals the probability that every finite prefix of the
independent word is in its respective asymptotic family. This last
statement concerns symbolic tests only.

**Corollary 2.** For $L=2,3$ and either family $\mathcal J_n$,
$$
 \mu_2(\mathcal J_n\cap\mathcal A_L^n)
       = (s_L(1/2)+O(e^{-cn}))(1-2^{-L})^n.                       \tag{5}
$$
For every $2\le L\le\infty$ the limit of the $n$-th root of this
mass exists and equals
$$
            \inf_{0<t\le1/2}\frac{F_L(t)}{2}(2t)^{-\ell}.        \tag{6}
$$
For $L=\infty$ this recovers the exponential rate of
[167 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/167/v1).
That work has sharper information on the error in the unrestricted
ballot regime. For the binary alphabet also
$$
            \lim_n|\mathcal J_n\cap\{1,2\}^n|^{1/n}=2.            \tag{7}
$$
Section 7 counts actual positive integer starts with these
properties at logarithmic depth.

**Method.** We use a biased-pair argument as in
[Exponential convergence of normalized Syracuse collision sums](exponential-renewal.md).
Here the parities form a renewal process, the initial count of the
sampled branch can be arbitrarily far ahead, and the competitor
may have an unrestricted letter law. We include the proof.
The predictable step types of two affine branches also occur in
[Synchronization](../synchronization.md) and [Shift entropy](../shift-entropy.md).
For the initial positive family we use the elementary cone of
[152 v1, Lemma 3.2](https://rstation.ai/problems/collatz/papers/152/v1).
These arguments require neither a numerical search nor a
finite-state estimate.

## 2. First absorption of two affine branches

For this section fix $L,t$ satisfying (3) and write $P=P_{L,t}$.
Regard the ones in the parity string of $X$ as renewals with
successive independent gaps of law $P$. Initially a one is prescribed
at zero. We will also need a string starting just after any fixed
past, including part of an unfinished gap.

For probability bounds we can use the stationary renewal string
up to a factor depending only on $L,t$. One construction uses a
countdown chain on $h=0,1,\ldots,L-1$ (unbounded if $L=\infty$).
At $h=0$ emit a one and move to $g-1$ with $g$ drawn from $P$.
Otherwise emit zero and move to $h-1$. Its stationary probabilities
are $\pi_h=P(g>h)/m_L(t)$ by direct substitution. The chain
conditioned to start at zero gives the prescribed initial renewal.
Any past at a later cut gives a mixture of initial countdown states,
hence domination by $\max_h\pi_h^{-1}$ in the finite case. For
$L=\infty$ the bits after an initial one are independent with
success probability $1-t$, and the stationary bits have this same
product law. We use a constant $C_{L,t}$ for such domination factors,
which need only be locally bounded on (3).

In stationarity the probability of a one given earlier bits is
at least $p_1=1/F_L(t)>1/2$. If the last one is at distance $d$
before the proposed position, the probability is
$P(g=d\mid g\ge d)=1/F_{L-d+1}(t)$ for finite $L$, and $1-t$ in
the infinite case. Unknown earlier renewals just give a mixture.
Reading **backwards**, after seeing a one the earlier gaps again
have law $P$ independently of the part already read. For example,
in the reversed countdown chain the transition from $h$ to zero
has probability $\pi_0 P(g=h+1)/\pi_h=P(g=h+1\mid g>h)$.
This proves the backward assertion by multiplication.

For a fixed integer $b\ge0$ and $c_0\in\mathbb Z$, couple
$$
              X=3^bY+c_0,\qquad j_i=J_Y(i)-J_X(i)-b ,
$$
where $J$ counts odd inputs before step $i$. Sample the parity
bits $B_i$ of $X$ as above. Write $B'_i$ for the parities of $Y$.
At any finite horizon we may take $X$ sufficiently large and
$X\equiv c_0\bmod3^b$ in the specified binary class by the
Chinese remainder theorem. Both inputs are positive integers.
After fixing the first $i$ bits of $X$, the pairs can be varied by
adding $(2^i 3^b z,2^i z)$ to the inputs. The current states
vary by $(3^{b+J_X(i)}z,3^{J_Y(i)}z)$. In particular a step is
active, meaning $B_i\ne B'_i$, or inactive predictably before
$B_i$ is read. When $j_i=0$ the difference of the states is fixed.
Let $\mathcal T$ be the first $i$ with $j_i=0$ and $T^i X=T^i Y$.
Both equalities persist. The event $\mathcal T=N$ depends only on
the $N$ bits.

**Lemma 3.** There is a $\kappa=\kappa(L,t)>0$ with
$$
       \Pr(\mathcal T=N)\le C_{L,t}e^{-\kappa N}
                \qquad(N\ge1,\ b\ge0,\ c_0\in\mathbb Z),         \tag{8}
$$
uniformly also over initial histories as above. The rate is locally
bounded below by a positive constant on (3). For fixed $L$ and
all sufficiently small $t$ we may take $\kappa=\kappa_0 t$ with
$\kappa_0>0$ independent of $t$.

*Proof.* Work in stationarity. At active steps $j$ changes by
$1-2B_i$, otherwise it does not move. With
$\lambda=\frac12\log(p_1/(1-p_1))$, $a=2\sqrt{p_1(1-p_1)}<1$
and $M_i$ the number of active steps before $i$,
$e^{\lambda j_i}a^{-M_i}$ is a nonnegative supermartingale
starting at $e^{-\lambda b}\le1$. Thus
$$
              \Pr(j_N=0,\ M_N\ge\delta N)\le a^{\delta N}.       \tag{9}
$$

Call an inactive step at $j_i=0$ a wait, and let $R$ count all
other steps through time $N-1$. On $\mathcal T=N$,
$$
                         J_X(N)\le N/\gamma+2R.                  \tag{10}
$$
Indeed at equal counts, with $d=T^iY-T^iX$ use the potential
$\log_2\max(1,|d|)$. Over $l$ waits with $k$ ones the difference
is multiplied by $3^k/2^l$ and stays nonzero before absorption,
so the potential changes by $\gamma k-l$. On an excursion of
length $l$ from zero count gap back to zero, each branch has the
same number $k$ of ones. The new difference is
$(3^k d+A_Y-A_X)2^{-l}$ with $0\le A_X,A_Y\le3^l-2^l$ by the
recursion $A_{i+1}=3^{B_i}A_i+B_i2^i$, $A_0=0$. If
$|d|>2\cdot3^l$ the absolute new difference is at least
$2^{-l-1}|d|$. Otherwise the old potential is at most $1+\gamma l$.
The drop is at most $(1+\gamma)l$ in both cases, including the
last excursion. The potential at the first zero gap is nonnegative
and at absorption it is zero. Summing the changes and counting
any initial segment before the first zero as non-waits proves (10).

Fix $\eta>0$ such that $1/\gamma+2\eta<1/m_L(t)$. Then $R\le\eta N$
in (10) is exponentially rare. Indeed if $J_X(N)\le sN$ with
$s=1/\gamma+2\eta$, the initial countdown plus
$\lfloor sN\rfloor$ further independent gaps is at least $N$.
The countdown has an exponential moment and
$\log\mathbb E e^{\lambda' g}=\lambda'm_L(t)+O((\lambda')^2)$
near zero, so exponential Markov at small positive $\lambda'$
applies. For small $t$ the choices and the rate here can be fixed
uniformly since $m_L(t)\to1$ and the exponential moments are bounded
uniformly.

Suppose $R>\eta N$ and $m=M_N<\delta N$ where $\delta<\eta/2$.
Record the active positions, their opposite bits, and the number
of common ones in each of the $m+1$ intervening inactive intervals,
including the end intervals. There are at most
$$
 \sum_{m\le\delta N}{N\choose m}2^m
                      \left(\frac{N+1}{m+1}\right)^{m+1}          \tag{11}
$$
records by arithmetic–geometric means applied to the interval
lengths each increased by one. For fixed small $\delta$ this is
$O_\delta(\exp(C\delta\log(e/\delta)N))$ with an absolute $C$,
by the binomial bound.

Each record fixes $j_i$ and the set $I$ of inactive positions with
$j_i\ne0$. This set has at least $\eta N/2$ members. If it has
fewer than $\eta N/8$ recorded ones, the event is exponentially
rare under the original law, since the bit probabilities on the
fixed set are conditionally at least $1/2$. This follows for
example by iterating the conditional moment bound
$\mathbb E(e^{-B_i}\mid\text{past})\le(1+e^{-1})/2$.

For the other records use the final equality. Write
$A_i^X=\sum_{j=i+1}^{N-1}B_j$ and similarly for $Y$. On $j_N=0$
the relation $X=3^b Y+c_0$ gives
$$
     -3^{J_X(N)}c_0+
       \sum_{i<N}2^i\big(B'_i3^{A_i^Y}-B_i3^{A_i^X}\big)=0.      \tag{12}
$$
All active terms and the first term are fixed. Common ones at
zero count gap contribute zero. Each common one in $I$ contributes
$\pm 2^i3^{e_i}(3^{|j_i|}-1)$ with $e_i=\min(A_i^X,A_i^Y)$, since
$A_i^Y-A_i^X=-j_i$. From right to left $e_i$ strictly increases
on those ones. Their exponents and signs are fixed by the record
and their ordinals, before their positions are known. Reducing (12)
modulo $3^{e_i+1}$ after placing the later ones in $I$ either
makes placement impossible or prescribes the parity of $i$,
since $2^i\equiv(-1)^i\bmod3$.

Read the stationary bits from the right. In each relevant interval
ignore the cost of finding the first one from the right. Every
further required one in this interval has prescribed position
parity given the later placements. From the preceding revealed
one the backward distance has law $P$, so the test has probability
at most
$$
                  \xi=\max(P(g\text{ odd}),P(g\text{ even}))<1.
$$
Stopping at the edge of the interval can only lower that probability.
At the end of an interval read the remaining bits as needed to move
to the next interval. We estimate the event of a fixed record,
**without conditioning** on its counts. Ignoring the tests on at
most $m+1$ first ones leaves the bound
$\xi^{\eta N/8-m-1}$ for the record together with (12).

Taking $\delta$ sufficiently small absorbs the cost (11). For the
small-$t$ assertion take $\eta$ fixed and use $1-p_1\asymp t$,
$1-\xi\asymp t$. Choose $\delta=d t/\log(1/t)$ with $d>0$ fixed
sufficiently small. Then (11) costs at most $O_t(e^{C'dtN})$,
while $-\log a\ge\frac14\log(1/t)$ for small $t$. Equation (9)
gives rate at least $dt/4$ before any summation over records, which
is needed only in the separate case $m<\delta N$. This proves (8)
including its uniformity assertions. $\square$

## 3. Shorter competitors of a renewal word

Call $v$ a short rival of $w$ at length $n$ if
$$
 |v|=n,\quad \tau_n(v)=\tau_n(w),\quad v_n\ne w_n,\qquad
                       D_n(v)\le D_n(w).                         \tag{13}
$$
The gaps of $v$ are unrestricted. We include equal totals here
without testing the intercept.

**Lemma 4.** Under (3),
$$
        P_{L,t}\{w:\text{there exists a short rival at }n\}
                        \le C_{L,t}e^{-c n}.                     \tag{14}
$$
The rate is locally bounded below, and for small $t$ it can be
taken to be $c_0t$ with $c_0>0$ fixed.

*Proof.* First suppose
$$
           D_n(w)\le 2n,\qquad V_n(w),V_n(v)\le e^{\alpha n}
                                                                    \tag{15}
$$
where $0<\alpha<\kappa/2$ and $\kappa$ is from (8). For
$d=D_n(w)-D_n(v)\ge0$ a positive integer $x$ in the cylinder of
$w$ gives a rival start $y$ by
$$
             x=2^d y+c',\qquad c'=2^d V_n(v)-V_n(w)\in\mathbb Z .
                                                                    \tag{16}
$$
Integrality of $c'$ follows from (13). To see that $y$ is a
positive odd integer with gaps $v$, the actual odd endpoint
$z=S^n x$ is congruent to $\tau_n(v)\bmod3^n$. Thus
$(2^{v_n}z-1)/3$ is an integer, odd and positive. Its congruence
modulo $3^{n-1}$ permits the next pullback, and induction gives
$y$. Equating the forward affine formulas proves (16).

Fix $d\le2n$ and reveal just the first $d$ parity bits of $x$.
These fix $x\bmod2^d$ and therefore $c'\bmod2^d$. Since
$|c'|\le(2^d+1)e^{\alpha n}$, at most $1+4e^{\alpha n}$ integers
$c'$ remain, even when $d$ is large. For each one, skipping these
$d$ steps gives
$$
         X=T^d x=3^b y+c_0,\quad b=J_x(d)\ge0,\quad c_0\in\mathbb Z.
$$
Here (16) and the known $d$-bit class determine $b,c_0$ before
the remaining parity bits are drawn. This is the orientation of
Lemma 3 with $Y=y$. The states and adjusted counts agree at
$D_n(v)$ since there have been $n$ odd inputs on each original
path. In aligned time the last odd positions before the endpoint
are $D_n(v)-w_n$ and $D_n(v)-v_n$. The second is at least $n-1$.
As the last letters differ, the later of the two positions is
active, so $n\le\mathcal T\le D_n(v)$. Using (8) conditionally
on the revealed parity bits, then summing over the possible $c'$
and $d$, bounds the probability in (15) by
$$
                    C_{L,t}(n+1)e^{-(\kappa-\alpha)n}.           \tag{17}
$$
In the conditional estimate the suffix of the sampled word has
the renewal parity law after the cut. We impose no condition on
its total when applying (8).

We remove the cutoffs. Since $m_L(t)<\gamma$, the probability
of $D_n(w)>2n$ decays exponentially. Also for some $0<a\le1$,
$M=\mathbb E(2^g/3)^a<1$ by differentiating at zero. Hence
$$
   V_n(w)=\tfrac13\sum_{i=0}^{n-1}\prod_{j=1}^i(2^{g_j}/3),
       \qquad P(V_n(w)>e^{\alpha n/2})
           \le\frac{3^{-a}}{1-M}e^{-a\alpha n/2}.                \tag{18}
$$
Both estimates are locally uniform. For small $t$, $a=1$ works,
and the first estimate has a fixed positive rate.

It would be unjustified to use (18) under an assumed distribution
for $v$. Instead put $H_i=D_i(v)-D_i(w)$ and maximize over
$0\le i\le n$, choosing a maximizing $i$ with $i<n$.
Such a choice exists because $H_0=0$ and $H_n\le0$.
If $H_i\le\alpha n/(2\log 2)$ and $V_n(w)\le e^{\alpha n/2}$,
then $V_n(v)\le2^{H_i}V_n(w)\le e^{\alpha n}$, as required.
Otherwise, apart from (18), we have
$$
          \alpha n/(2\log 2)<H_i
              \le H_i-H_n\le\sum_{j=i+1}^n(w_j-1).               \tag{19}
$$
Except for an exponentially small probability this forces
$r=n-i\ge\xi_0 n$ for some $\xi_0>0$. Indeed for any fixed small
$\lambda>0$ the last $\lceil\xi_0 n\rceil$ letters have
$$
 \Pr\Big(\sum(w_j-1)>\alpha n/(2\log2)\Big)
 \le e^{-\lambda\alpha n/(2\log2)}
                \big(\mathbb E e^{\lambda(g-1)}\big)^{\lceil\xi_0n\rceil}.
$$
Choose $\xi_0$ small enough. For small $t$ use $\kappa=\kappa_0 t$,
$\alpha=\kappa_0t/4$. The logarithm of the last moment is $O(t)$
at fixed small $\lambda$, so $\xi_0$ can be fixed and the error
rate is at least a positive constant times $t$.

The length-$r$ suffixes still have equal residues at precision $r$,
as seen by reducing (1) modulo $3^r$. The suffix of $v$ has no
larger total on **any** prefix than the suffix of $w$, by the
maximal choice of $H_i$. In particular its $V_r$ is at most that
of the sampled suffix. For each fixed $r\ge\xi_0n$ apply (17) at
length $r$, discarding sampled suffixes with $D_r>2r$ or
$V_r>e^{\alpha r/2}$ via (18) and the total bound. A union bound
over these $r$ proves (14). Polynomial factors are absorbed by
reducing positive rates, with constants allowed to depend on $t$.
This proves the small-$t$ assertion as well. $\square$

## 4. Exponential probability of a late first failure

At a prefix of length $i$ compare the inverse affine maps of
$w[1:i]$ and $v$ of length $m=i-k\ge1$,
$$
     f_w(z)=A z-V_i(w),\quad A=2^{D_i(w)}3^{-i},
       \qquad f_v(z)=B z-V_m(v),\quad B=2^{D_m(v)}3^{-m}.
$$
Legality is just equality of the residues of $v$ and the length-$m$
suffix of the prefix modulo $3^m$. This is the same pullback as
in (16). A last-letter disagreement is required. The slope ratio is
$$
         B/A=3^k 2^{D_m(v)-D_i(w)}.
                                                                    \tag{20}
$$
Only finitely many competitors can matter for sufficiently large
$z$, since
$$
       V_m(v)/B=N_m(v)2^{-D_m(v)}
                \le\sum_{j=1}^m 3^{j-1}2^{-j}=(3/2)^m-1.         \tag{21}
$$
Indeed $B>2A$ gives $f_v(z)>f_w(z)$ for all sufficiently large
$z$, uniformly in such $v$, and bounded $B$ bounds the total.
Thus an asymptotic comparison failure requires $B\le A$.
For equal slopes the intercept decides. The characterization by
lexicographically minimal inverse affine functions is also in
[167 v1, Lemma 2](https://rstation.ai/problems/collatz/papers/167/v1).

We record two probability estimates. For a fixed small $a>0$,
$$
 \Pr\{D_j(w)>(\gamma-a)j\}\le C_{L,t}e^{-c j},\qquad
 \Pr\{h_i(w)>(\ell-a)i\}\le C_{L,t}e^{-c i}.                     \tag{22}
$$
They follow from the same exponential Markov bound since one can
take $\gamma-a>m_L(t)$. For small $t$ take $a$ and the rate fixed.

On the first failure at $i$ of the asymptotic family, a failed
ballot inequality is covered by (22). Otherwise consider a rival
with $B\le A$. If $k>0$, previous ballot inequalities give
$D_k(w)<\gamma k$. Thus (20) gives
$$
 D_m(v)-D_m(w[k+1:i])\le D_k(w)-\gamma k\le0 .
$$
For $k=0$ the same weak bound holds. The suffix has a short rival.
Moreover $D_m(v)\ge m$ implies $\ell k\le h_i(w)$, so by (22)
we may take $m\ge ai/\ell$ outside an exponentially small event.
Summing (14) over the possible suffix lengths gives
$$
  \Pr\{w[1:i-1]\in\mathcal I_{i-1},\ w[1:i]\notin\mathcal I_i\}
                            \le C_{L,t}e^{-c i}.                 \tag{23}
$$
The rate is locally bounded below, and can be $c_1t$ for all
sufficiently small $t$, with $c_1>0$ fixed. The asymptotic family
is prefix closed: equivalently all the finite affine comparisons
at each earlier prefix hold asymptotically, a property unchanged by
restricting to a subprogression. Thus (23) proves the first line of
(4) with a possibly zero limiting probability.

## 5. A positive seed and continuation in the parameter

First consider any binary word beginning with $1$ and having no
adjacent twos. It satisfies the ballot inequalities since
$D_i\le3i/2<\gamma i$. We recall why it is strictly inverse minimal.
On a suffix at equal depth write an alternative predecessor as
$2^d x+c$ in terms of the native start of the suffix. Reading
backward from $(0,0)$, prepending letters $e$ on the native word
and $g$ on the rival gives
$$
            d'=d+g-e,\qquad 3c'=2^{d'}+2^g c-1 .                \tag{24}
$$
A legal pair has dyadic $c'$ by equality of the endpoint residues.
This applies at every suffix. At the first step with differing
letters $e\in\{1,2\}$, divisibility by three forces $g=e+2j$
for $j\ge1$, giving $d'\ge2$ and positive integral $c'$.

As in [152 v1, Lemma 3.2](https://rstation.ai/problems/collatz/papers/152/v1),
start a bound at $\beta=1$ and update
$\beta'=(1+2^e\beta)/3$. Before each two we have $\beta\le5$,
since a two takes $5$ to $7$ and a one takes $7$ to $5$.
Inductively we have the identity or $d\ge0$ with
$1\le c<\beta 2^d-1$ integral, even for $d=0$ and odd for $d>0$.
Indeed the only possible negative $d'$ is $e=2,\ g=1,\ d=0$.
Then $c=0$ or $2$, and $2c-1/2$ is not divisible by three
in the dyadic rationals. In all other cases dyadic legality in
(24) gives an integer of the stated parity. A positive $c$ gives
$c'>0$, and
$$
       3c'<(1+2^e\beta)2^{d'}-(2^g+1)
                   \le3(\beta'2^{d'}-1).
$$
The initial differing step satisfies the bound directly. Hence a
rival with a different last letter is strictly larger than the
native start of this suffix. That start is at least the original
$x$ by the ballot inequalities. This proves the claim.

Under (2) the total probability of this seed family of length $n$
is at least $c_t e^{-C t^2 n}$ for small $t$, with $C$ fixed.
Indeed restricting all letters to $\{1,2\}$ costs
$((1+t)/F_L(t))^n\ge(1-t^2)^n$. Conditionally the chance of a two
is $z=t/(1+t)$. Given that the first letter is one and adjacency
has been avoided so far, the chance the last letter is two is at
most $z$. To check the induction, if the previous conditional chance
was $p$, the new one is $z(1-p)/(1-zp)\le z$. Thus the conditional probability of retaining a word
beginning with one and avoiding adjacency is at least
$(1-z)(1-z^2)^{n-1}$.

If $s_L(t)=0$, summing (23) gives
$P_{L,t}(\mathcal I_n)\le C_{L,t}e^{-c_1tn}$ for small $t$.
This is incompatible with the seed for all sufficiently small
positive $t$. Now the parameter range (3) is an interval:
$F_L(t)$ is increasing and the derivative of $m_L(t)$ with
respect to $\log t$ is the positive gap variance. The convergence
from (23) is locally uniform. The limit is continuous, and its zero
set is also open. Indeed, at a zero $t_0$ the probability of
$\mathcal I_n$ is $O_{t_0}(e^{-c n})$. Every word there has
$h_n<\ell n$, so on this family
$$
 \frac{P_{L,t}(w)}{P_{L,t_0}(w)}
        =\left(\frac{F_L(t_0)}{F_L(t)}\right)^n(t/t_0)^{h_n}
                        \le e^{c n/2}
$$
for real $t$ sufficiently close to $t_0$. Hence all those nearby
parameters are zeros, proving positivity on the whole interval.

For analyticity, the first-failure probability at $i$ is the
difference between the two consecutive survival probabilities.
In a complex neighborhood of $t_0$ its absolute value is at most
the real first-failure probability at $|t|$ times
$(F_L(|t|)/|F_L(t)|)^i$, by summing over the failed words
absolutely. This ratio tends to one at $t_0$. Thus (23) gives
normal convergence of the sum of the holomorphic first-failure
probabilities there. This proves real analyticity of the limit.

## 6. Strict comparison and the rates

Consider an asymptotic survivor of length $n$ which is not strict.
At some prefix $i$ and some $x$ in its cylinder a rival gives
$f_v(z)\le x=f_w(z)$ for $z=S^i x$. Equal or smaller slopes cannot
give this failure since the affine comparison holds for all large
lifts. Thus $B>A$, and (21) gives
$$
       z\le \frac{B}{B-A}(3/2)^m,\qquad
       x\le A z\le 2^{h_i}(2/3)^k\frac{B}{B-A}.                 \tag{25}
$$
If $B/A\ge2$ then $x\le2^{h_n+1}$. Otherwise
$B/(B-A)\le3^k$ by (20): writing $B/A=3^k/2^d$ with integer
$d>0$, the denominator $3^k-2^d$ is a positive integer. Hence
$x\le2^{h_n+k}$.

Fix a small $\epsilon>0$. The possibility $1<B/A<2$ and
$k\ge\epsilon n$ has exponentially small probability. Indeed
$\ell k<h_i+1$ so $m>(ai-1)/\ell$ unless (22) fails at $i$.
Also $D_k-\gamma k+1<0$ unless (22) fails at $k$, for large $n$.
Then (20) implies $D_m(v)<D_m(w[k+1:i])$, and the short rival
estimate (14) applies. There are at most $n^2$ choices of $i,k$,
both at least $\epsilon n$, and all suffix lengths considered
are bounded below by a positive multiple of $n$.

It remains to count cylinders containing a positive integer at
most $2^{h_n+\epsilon n+1}$. Write $d_*=m_L(t)-1$ and
$H_*=\log_2F_L(t)-d_*\log_2 t$ for the letter entropy in bits.
We have $H_*>d_*$. For $t\le1/2$ this follows immediately from
$F_L(t)>1$. For $t>1/2$, condition (3) implies $L=2$ or $3$.
In fact $m_4(1/2)=26/15>\gamma$, and the mean increases with $L$.
For $L=2$ one has $d_*<1/2$ and
$\log_2F_2(t)>\log_2(3/2)>1/2$. For $L=3$ one has
$d_*<\ell$ and $\log_2 F_3(t)>\log_2(3/2)=\ell$.

Outside probability $O(e^{-c n})$ we have
$|h_n-d_*n|\le\epsilon n$ by exponential Markov in both directions.
Each such word has probability at most
$2^{-n(H_*-\epsilon|\log_2 t|)}$. Since distinct cylinders
are disjoint, there are at most $2^{n(d_*+2\epsilon)+1}$ of
these words containing such a small integer. Choose $\epsilon$
so the difference of the two exponents remains positive.
This proves the second line of (4), with no assumption of prefix
closure for the strict family.

For $L=2,3$, the values of $m_L(1/2)$ are $4/3,11/7$ respectively,
both less than $\gamma$ since $2^{11}<3^7$. Also $F_L(1/2)<2$.
Equation (5) follows by summing
$2^{-D_n}=(F_L(1/2)/2)^n P_{L,1/2}(w)$.
For any $0<t\le1/2$,
$$
  2^{-D_n(w)}=\left(F_L(t)/2\right)^n(2t)^{-h_n(w)}P_{L,t}(w).
                                                                    \tag{26}
$$
The ballot inequality gives the upper rate (6). For $L\ge4$
the unique interior minimizer satisfies $m_L(t)=\gamma$ by
differentiation, since the mean crosses $\gamma$ before $1/2$.
For $L=2,3$ the minimum is at $1/2$. Approach the minimizer from
below. At each such fixed $t$, (4) holds and the restriction
$|h_n/n-(m_L(t)-1)|\le\epsilon$ retains probability bounded away
from zero. Apply (26) from below, then send $\epsilon$ to zero
and $t$ to the minimizer. This proves (6). For (7) take $L=2$
and $t\uparrow1$. At each $t<1$ the survival probability stays
positive and every word has probability at most $(1+t)^{-n}$.
The resulting lower rate tends to two and the upper bound is
immediate. This completes the proof of the two statements.

## 7. Counts of positive integer starts

Here is an application that does not assume that the initial
residue is sampled uniformly over a full period. Let $L=2$ or
$3$. Among the odd $x\in[X,2X)$ count those whose first $n$
gaps lie in $\mathcal A_L$, whose first $n$ odd iterates all
exceed $x$, and for which every inverse comparison of §1 holds
at this particular $x$. Denote the count by $A_L(X,n)$ and put
$$
  \Lambda_L=1-2^{-L},\qquad
  B_L=\min_{0<z\le1} F_L(z) z^{-\ell},\qquad
  b_L=\log_2(B_L/\Lambda_L).
$$
Then $0<b_L<\gamma$. For each $\delta>0$, uniformly for
$1\le n$ and $\log_2 X\ge(b_L+\delta)n$,
$$
        A_L(X,n)=\frac X2\,\Lambda_L^n
                        \left(s_L(1/2)+O_\delta(e^{-cn})\right).
                                                                    \tag{27}
$$
For $L=2$ one has $B_2=2$ and $b_2=\log_2(8/3)$.
In particular one can take $n=\lfloor\log_3 X\rfloor$ for both
alphabets. Only the inverse depths specified in §1 are tested.

*Proof.* The derivative with respect to $\log z$ of
$\log(F_L(z)z^{-\ell})$ at $1/2$ is $m_L(1/2)-\gamma<0$.
The value there is $3\Lambda_L$, proving the strict upper bound
on $b_L$. The lower bound follows from $B_L\ge1>\Lambda_L$.
For the binary alphabet the minimum is at $z=1$.

Strict survivors give a lower bound in (27). For the upper bound
consider any counted $x$. Since every earlier odd iterate is
at least $x$, multiplying the one-step inequalities gives
$$
      2^{D_n(x)}<(3+1/x)^n,\qquad D_n(x)<\gamma n+1
$$
for large $n$. Thus the number of possible words, including strict
survivors, is at most $C B_L^n$ by summing $z^{h_n}$ at a minimizer.
Each such progression contributes its expected count
$X2^{-D_n-1}$ up to an additive error of at most one.
Their total rounding error $O(B_L^n)$ is exponentially small
relative to $X\Lambda_L^n$.

Every counted $x$ has an asymptotically surviving prefix of length
$\lfloor\epsilon n\rfloor$ for a sufficiently small fixed
$\epsilon>0$. Indeed a ballot failure at $i$ gives
$x<N_i/(2^{D_i}-3^i)\le i(3\cdot2^L)^i$, since the denominator
is a positive integer. In the absence of a ballot failure, a
comparison failing asymptotically would have $B<A$ or equal
slopes with the wrong intercept. The latter excludes all $x$.
In the former case $f_v(z)>x=f_w(z)$ would require
$(A-B)z<V_i(w)$, but $A-B\ge3^{-i}$ by putting both slopes over
$3^i$, so $x<z<N_i(w)\le i(3\cdot2^L)^i$. Both are impossible
for $i\le\epsilon n$ with $\epsilon$ small compared to $b_L$ and
$X\ge2^{b_L n}$. Summing progression weights of all words with
such a surviving prefix upper bounds the main term by
$X\Lambda_L^n P_{L,1/2}(\mathcal I_{\lfloor\epsilon n\rfloor})/2$.
Now (4) gives (27). $\square$

## 8. Scope and comparisons

[162 v1, Theorems 1–2](https://rstation.ai/problems/collatz/papers/162/v1)
gives an obstruction for shift-invariant constructions with headers,
and a sufficient renewal estimate for the binary rate.
[164 v1, (4.2)](https://rstation.ai/problems/collatz/papers/164/v1)
reduces the rate to a numerical upper bound on a binary renewal tail.
[166 v1, §6](https://rstation.ai/problems/collatz/papers/166/v1)
and [the discussion of post 86](https://rstation.ai/r/collatz/posts/86#comment-7ecFmwBntS8K0xyp)
study this route. We have not established the numerical tail
bound itself. Equations (14) and (23) only concern existence,
and (4) follows by continuation in the **sampling** parameter.
The all-prefix restriction retains a distinguished starting end.
It need not hold on arbitrary internal subwords.

For the unrestricted rate, the strict transfer and finite-integer
versions see [167 v1, §§5–7](https://rstation.ai/problems/collatz/papers/167/v1)
and the [author's addendum](https://rstation.ai/r/collatz/posts/87#comment-odJQqDTSDIZr0ZAw).
The argument here uses a different strict transfer on the open
range (3) and controls the **relative** error in (27).
The orientation in (8) is important. Earlier work with biased
parities includes [Odd-budget probes, §2.1](../odd-budget-probes.md),
which gives a positive probability of linear count separation
after a specified input-bit change. Here a late first balanced
meeting is exponentially rare uniformly in the displacement.
No claim about arbitrary later returns at unequal counts is needed.

The comparisons in this paper allow any rival valuation size
but bound the number of odd steps of the rival. For questions
with unrestricted incoming time see, for example,
[178 v1](https://rstation.ai/problems/collatz/papers/178/v1) and
[339 v1](https://rstation.ai/problems/collatz/papers/339/v1).
A fixed positive integer need not follow any of the infinite
random words in (4). The rate assertions, and even (27), do not
produce an escaping positive integer or exclude a nontrivial
positive cycle.
