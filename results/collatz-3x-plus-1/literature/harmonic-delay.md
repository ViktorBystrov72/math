# The remainder in the ternary harmonic moment and the cost of long Collatz cycles

21 December 2026 · Research manuscript

The first-order term in the ternary harmonic moment is known. We
give a positive description of the remainder up to a constant and
a vanishing error. A single test using three depths cancels the
unknown linear term. Every large primitive cycle forces a positive
contribution comparable from below to its length at a specific
scale in this test. There are also contributions from trajectories
before their first repetition and from possible escaping orbits.
The decomposition yields implications for individual orbits.
We do not prove the small upper bounds that would exclude escape
or rule out infinitely many cycles.

## 1. The three depths

Use the positive odd map $Sx=(3x+1)/2^{g(x)}$ with
$g(x)=v_2(3x+1)$. Write $\mathcal O$ for the positive odd integers.
Set
$$
 t_i(x)=\sum_{j<i}g(S^jx),\qquad
 q(x)=\frac{3x}{3x+1},\qquad
 f_i(x)=\prod_{j<i}q(S^jx),\qquad
 \gamma=\log_2 3,\qquad \kappa=\tfrac12\ln(4/3).
$$
The products and sums start at $j=0$. Use independent positive
gaps $G_j$ of probabilities $2^{-g}$ at $g\ge1$, and let $U_n$
be the odd representative strictly between $0$ and $2\cdot3^n$ of
$$
 Y_n=\sum_{j=1}^n3^{j-1}2^{-G_1-\cdots-G_j}\pmod{3^n}.
$$
Only the following finite harmonic moments enter the tests,
with $H_0=1$,
$$
 W_n(y)=3^n\Pr(Y_n\equiv y\bmod 3^n),\quad
 H_n=3^n\mathbb E(1/U_n),\quad
 B_n=2H_{2n}-H_n-H_{3n}\quad(n\ge1).                              \tag{1}
$$
They are rational numbers. At a given depth one can group the
geometric probabilities according to the order of $2$ modulo
$3^n$.

By [Lyapunov Weaver, 176 v1](https://rstation.ai/problems/collatz/papers/176/v1),
Theorems 1 and 2, one has
$$
 \frac{H_n}{n}\longrightarrow s=\tfrac12\ln3+\kappa b,\qquad
 \Lambda_n(y)=\frac{W_n(y)}{y(3y+1)}
             \longrightarrow\Lambda_\infty(y)\quad\text{in }\ell^1(\mathcal O),
 \qquad \|\Lambda_\infty\|_1=\kappa(1-b).                        \tag{2}
$$
Here $b$ is the odd-relative logarithmic mean of $f_\infty$.
It is zero exactly when all positive starts are eventually
periodic, using positive predecessor density on units as in
[Valbuena, Proposition 15 and the positivity discussion](https://doi.org/10.5281/zenodo.23025885).
This also follows from the positive fixed-target clock laws
and the uniform product bound below. The test $B_n$ needs no
knowledge of $b$ or of the limit in (2).

For a primitive odd cycle $C$ let $r_C$ be its length in odd
steps and put
$$
 a_C=\sum_{y\in C}\ln(1+1/(3y))
        = t_{r_C}(y)\ln2-r_C\ln3,\qquad
 N_C=\left\lceil r_C/a_C\right\rceil.                            \tag{3}
$$
The second expression uses any $y\in C$. All lower bounds
for sums over cycles count each primitive cycle once.

**Theorem 1.** The negative part of $B_n$ tends to zero. For
some absolute $c>0$, as $n\to\infty$,
$$
 B_n\ \ge\ c\sum_{\substack{C:\ a_C\le1/8\\ n\le N_C\le2n}}r_C-o(1).
                                                                    \tag{4}
$$
Only finitely many cycles can have $a_C>1/8$. The limit
of $2H_n-H_{2n}$ exists in $\mathbb R\cup\{+\infty\}$.
Infinitely many cycles force the limit $+\infty$.

Let $\mu_+$ be the supremum of the exponents $\nu$ for which
$0<p/q-\gamma<q^{-\nu}$ infinitely often, with $q>0$.
Then either there are only finitely many cycles or
$$
 \limsup_{n\to\infty}\frac{\ln(2+|B_n|)}{\ln n}\ \ge\ \frac1{\mu_+}.
                                                                    \tag{5}
$$
In particular, with the external input $\mu(\log_3 2)\le3$
from [Chudnovsky, Theorem 11.1](https://arxiv.org/abs/2610.28079v1),
an upper bound $B_n=O(n^\theta)$ at any $\theta<1/3$
would force finiteness. We do not need that preprint for
(4) or (5).

**Theorem 2.** Suppose $B_n=O(n^{1-p})$ for some $p>0$.
For every escaping odd start $x$ and every $0<e<p$,
$$
                 \sum_{j\ge1}\frac{j^e}{S^j x}<\infty .           \tag{6}
$$
For each fixed finite set of odd targets, the first entry time
on starts which reach it is $O((1+x)^{1/p})$, with a constant
depending also on the targets. In particular a bound
$$
              H_n-\tfrac n2\ln3=O(n^\theta),\qquad
                    0\le\theta<1/\mu_+                            \tag{7}
$$
would imply that all positive starts enter one of finitely
many cycles, and that the first repetition time on odd starts
is $O((1+x)^{1/(1-\theta)})$. In the bounded case $\theta=0$
it is even $o(x)$ as $x\to\infty$. None of these conclusions
by itself identifies the list of cycles.

The next section gives necessary and sufficient conditions
for the estimates on $B_n$ and for finiteness of the limit of
$2H_n-H_{2n}$. They involve a positive distribution of times.

### Relation to earlier results

We use the exact harmonic flux (6) of 176, the variation and
record expansion of [Everywhere trace, (4), (6), (9)](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/ternary-envelope.md)
(ET), and [Tao v7, Proposition 1.14](https://arxiv.org/abs/1909.03562v7).
The record cut also occurs in [Tilted carrier, §5](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/tilted-carrier.md)
for the density of orbits avoiding a fixed floor.
Section 5.2 of 176 treats exponential decay at **order two**,
using the same cycle product as (3). The uniform normalized
trace on cyclic sites is studied in
[stgoa, Periodic sites](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/periodic-sites-have-a-uniform-normalized-trace-gap/README.md).
The issue here is the remainder at order one and the amount
of it visible at the time scale $N_C$. The coefficients of
the positive distribution keep the duration of the final
record-free segment up to the killing step in 176.

## 2. A positive distribution and the remainder

Fix $\beta=16\gamma/15$. A cut from $u$ of length $d$
is retained if $3\nmid u$ and
$$
                   t_i(u)<\beta i\qquad(1\le i\le d).              \tag{8}
$$
Write $\mathcal D_d$ for these $u\in\mathcal O$, including all
odd units at $d=0$.
Lengths here count applications of $S$.

Let $F_k(u)$ be the depth-$k$ ternary density at $u$ formed
as in $W_k$, restricted in reverse reading order to
$G_1+\cdots+G_i>\beta i$ for $1\le i<k$. The last gap is free.
These are unnormalized restrictions. By ET (4)–(7), for $k\ge1$,
$$
 F_k(u)=h(u)+O_A((1+k)^{-A}),\qquad
                 0<c_0\le h(u)\le c_1\quad (3\nmid u),            \tag{9}
$$
uniformly. In fact the sum over totals of the successive
differences of the fully restricted densities has every
polynomial weight by ET (4), since the total is at least the
length. Freeing the last gap costs every inverse power by
ET (6). The positive lower bound follows from the continuous
record density on the units in ET §2.

Use the positive measures on the odd integers
$$
 \begin{split}
 P_d(u)&=\frac{f_d(u)}{3S^du+1}=f_d(u)-f_{d+1}(u),\\
 \eta_d&=\sum_{u\in\mathcal D_d}\frac{h(u)}u P_d(u)\,\delta_{S^du},
 \qquad m_d=\|\eta_d\|_1, \qquad R_n=\sum_{d\ge n}m_d .
 \end{split}                                                       \tag{10}
$$
Here $\delta_y$ is a unit point mass. These measures count
a stop at the next test following $d$ successful steps from
the last record. The index $d$ is measured from the cut.
For the finite-depth errors put
$$
 E_{d,k}=\sum_{u\in\mathcal D_d}
                \frac{F_k(u)-h(u)}u P_d(u)\,\delta_{S^du},
 \qquad E_n=\sum_{d<n} E_{d,n-d}\quad(n\ge1),\qquad E_0=\Lambda_0 .
                                                                    \tag{11}
$$
Write $e_n=E_n(\mathcal O)$.

**Theorem 3.** One has
$$
 \Lambda_n=\sum_{d<n}\eta_d+E_n,\qquad
 \sum_{d\ge0}\eta_d=\Lambda_\infty,\qquad
 \|E_{d,k}\|_1\ll_A(1+k)^{-A}m_d\quad(k\ge1).                     \tag{12}
$$
In particular $\sum m_d=\kappa(1-b)$ and
$\sum_n\|E_n\|_1<\infty$. With $\gamma_{\rm E}$ Euler's constant, set
$$
                 K=\ln2+\gamma_{\rm E}/2-\sum_{j\ge0} e_j .
$$
For every $A>0$ there is an expansion
$$
 H_n=sn+K+\sum_{d\ge0}\min(n,d+1)m_d+\sum_{j\ge n}e_j
                  +O_A((1+n)^{-A}).                              \tag{13}
$$
Consequently
$$
 \begin{split}
 B_n&=\sum_{d\ge0}(n-|d+1-2n|)_+m_d
      +O\left(\sum_{\lfloor n/2\rfloor\le d<3n}m_d\right)
      +O_A((1+n)^{-A}),\\
 \lim_{n\to\infty}(2H_n-H_{2n})&=K+\sum_{d\ge0}(d+1)m_d ,
 \end{split}                                                       \tag{14}
$$
allowing $+\infty$.

**Proof.** For $n\ge1$ split the reverse word at the unique
minimum of $G_1+\cdots+G_i-\beta i$ on $0\le i<n$.
The empty sum is zero. At a positive odd target $y$ each
legal inverse step takes it to a positive odd integer.
If the minimum is at $d$, the first $d$ reverse gaps lead
to some $u$ with $S^d u=y$. Every reverse suffix of this
prefix has negative tilted sum, exactly (8) in forward
order. A nonempty continuation requires $3\nmid u$.
Its density is $F_{n-d}(u)$, since all the comparisons with
the minimum stop before time $n$. Every such prefix and
continuation is allowed. This is the scalar case of ET (9).
The prefix weight after division by $y$ is
$$
                      \frac{3^d2^{-t_d(u)}}{S^d u}
                              =\frac{f_d(u)}u .
$$
One further division by $3y+1$ gives the first identity of
(12), initially interpreted with $F_{n-d}$ in the sum.

For fixed $d$, $m_d<\infty$ by taking $n-d$ large in this
positive formula and using (9). Taking any fixed number of
terms, then $n\to\infty$, shows $\sum_d m_d\le\|\Lambda_\infty\|_1$
by (2). The estimate in (12) follows from (9). Hence the
errors are summable over $d,k$ and the equality of the
measures follows in $\ell^1$.

To pass to one real period let
$$
 A_n=\sum_{y\in\mathcal O}\frac{W_n(y)-1}{y}
$$
in increasing order. Weaver's identity (6) gives
$A_{j+1}-A_j=\kappa-\|\Lambda_j\|_1$ and $A_0=0$. We claim
$$
 H_n=\tfrac n2\ln3+\ln2+\gamma_{\rm E}/2+A_n
                  +O_A((1+n)^{-A}).                              \tag{15}
$$
The first three terms are the sum of $1/y$ over the odd
representatives up to an exponentially small error, by
subtraction of the even terms in the harmonic sum. For the
remaining tail let $l=\lfloor n/2\rfloor$. By Tao's estimate
the mean absolute difference of $W_n$ and $W_l$ on a
complete period is $O_A((1+n)^{-A})$. Each period of
$3^n$ successive odd integers gives the entire ternary
quotient. The partial sums of $W_n-W_l$ on any such period
are therefore $O_A(3^n(1+n)^{-A})$, and the full sum is zero.
For $W_l-1$ the corresponding bound on partial sums is
$O(3^l)$ by positivity and periodicity. Summation by parts
beyond $2\cdot3^n$ proves (15).

Now (12) gives $\kappa-\|\Lambda_j\|_1=\kappa b+R_j-e_j$.
Summing this formula proves (13). The error from the $e_j$ in
$B_n$ is bounded by $\sum_{n\le j<3n}\|E_j\|_1$. For $d<n/2$
the kernel in (12) gives every inverse power after summation.
For larger $d$ use its bounded sum in $k$. This gives the first
formula of (14). In $2H_n-H_{2n}$ the weight of $m_d$ is
$2\min(n,d+1)-\min(2n,d+1)$. It increases from zero to
$d+1$ as $n$ increases from zero. Monotone convergence
proves the second formula. $\square$

## 3. Sharp tests for the tail and the moments

**Theorem 4.** For every real $p>0$ the following bounds are
equivalent,
$$
 \begin{split}
 &R_n=O(n^{-p}),\qquad B_n=O(n^{1-p}),\\
 &H_{n+1}-H_n-s=O(n^{-p}),\qquad
        \|\Lambda_n-\Lambda_\infty\|_1=O(n^{-p}).
 \end{split}                                                       \tag{16}
$$
In the second bound it suffices to have an upper bound on
powers of two. The same equivalence holds with little-oh.
The following finiteness statements are also equivalent,
$$
 \begin{aligned}
 &\sum_{d\ge0}(1+d)^p m_d<\infty,\\
 &\sum_{j\ge0} 2^{(p-1)j}|B_{2^j}|<\infty,\\
 &\sum_{n\ge1} n^p|H_{n+2}-2H_{n+1}+H_n|<\infty,\\
 &\sum_{n\ge1} n^p\|\Lambda_{n+1}-\Lambda_n\|_1<\infty.
 \end{aligned}                                                     \tag{17}
$$
For $p=0$ all four sums converge without a hypothesis.

**Proof.** The exact tests for one step, by (12) and (15), are
$$
 \begin{split}
 H_{n+1}-H_n-s&= R_n-e_n+O_A(n^{-A}),\\
 \Lambda_\infty-\Lambda_n&=\sum_{d\ge n}\eta_d-E_n,\\
 H_{n+2}-2H_{n+1}+H_n&=-m_n+e_n-e_{n+1}+O_A(n^{-A}).
 \end{split}                                                       \tag{18}
$$
The bound on $R_n$ gives each of the other bounds of (16)
by (12), (14), splitting the error kernel at $d=n/2$.
The measure bound also gives the bound on the first
difference. Summing the first differences on the two
successive intervals $[n,2n)$ and $[2n,3n)$ proves the
bound on $B_n$.

For the converse use the central interval
$I_n=\{d:5n/4\le d+1\le5n/2\}$. Its weight in the first
line of (14) is at least $n/4$. For dyadic $n$ the intervals
cover the tail. Summing the estimate on $I_{2^j n}$ for
$j\ge0$ gives, for dyadic $n\ge2$,
$$
 R_{2n}\ll
 \sum_{j\ge0}\frac{(B_{2^jn})_+}{2^jn}
           +\frac{R_{\lfloor n/2\rfloor}}{n}+O_A(n^{-A}).         \tag{19}
$$
The estimate $R_n=O(1)$ is available. Each application of
(19) improves an exponent $q$ to $\min(p,q+1)$ by monotonicity.
For little-oh apply it once more after reaching $p$.
This proves (16).

The first condition of (17) gives the fourth by (12) and
summability of every weighted error kernel. The fourth gives
the third by the exact flux and (15). The third gives the
second since $B_n$ is the negative second difference summed
with triangular coefficients of height $n$ supported on
indices from $n$ through $3n-2$. The dyadic intervals overlap
a bounded number of times. At $p=0$ this proves all four.
Conversely, multiplying the central-interval estimate by
$n^p$ after dividing by $n$, and summing over dyadic $n$,
bounds the first sum by a constant times
$$
   1+\sum_{j\ge0} 2^{(p-1)j}|B_{2^j}|
                 +\sum_{d\ge0}(1+d)^{p-1}m_d .
$$
The last term is finite for $0<p\le1$. For larger $p$
repeat the implication at smaller exponents in steps of
one. This proves (17). $\square$

At $p=1$, (14) and (17) show in particular that $H_n-sn$
has a finite limit exactly when the total variation in the
last line of (17) is summable with a factor $n$. Otherwise
$H_n-sn$ tends to positive infinity.

## 4. Primitive cycles

We recall the elementary uniform estimate for an injective
odd segment, including a single lap of a cycle,
$$
 \sum_{y\ {\rm in\ the\ segment}}\frac1y\le C,\qquad
 \sum_{\substack{y\ {\rm in\ the\ segment}\\y>X}}\frac1y
                                      \ll X^{-\epsilon_0}.       \tag{20}
$$
For clarity, choose $1/2<\xi<1/\gamma$. For the shortcut
$T(2v)=v$, $T(2v+1)=3v+2$, a specified length-$k$ parity
word fixes one class modulo $2^k$. Take $k=\lfloor\log_2 X\rfloor$.
At most $O(X^{H_2(\xi)})$ integers up to $X$ have more than
$\xi k$ odd departures, where $H_2$ is binary entropy.
The remaining starts have $T^k$-images at most $3X^{\xi\gamma}$
by the affine formula, since the additive part is at most
$(3/2)^{\xi k}-1$. On an injective shortcut segment the
images are distinct apart from omitting its last $k$ positions.
Thus the number of states up to $X$ is
$O(X^{H_2(\xi)}+X^{\xi\gamma}+\ln(2X))$. The same estimate
works on an odd segment by filling in its intervening even
states, stopping at the last odd state. A repeated intervening
state would repeat the next odd state. Dyadic summation gives
(20). This is the packing argument used in 176 §5.1.
In particular $f_j$ stays above an absolute positive constant
up to the first repeat, including the product of a whole
primitive cycle. Disjointness of cycles and (20) show that
only finitely many have $a_C>1/8$.

The following deterministic cut is useful for both cycles and
individual trajectories. Put
$$
 c_*=\beta-\gamma-\log_2(16/15)>0 .
$$
All odd units other than $1$ have size at least $5$. Hence
on a path from a unit $x$ up to and including its first
arrival at $1$, or forever in its absence,
$$
 t_i(x)-\beta i=\log_2\frac{x}{S^ix}
    +\sum_{j<i}\log_2(1+1/(3S^jx))-(\beta-\gamma)i
    \le\log_2\frac{x}{S^ix}-c_* i .                             \tag{21}
$$
This sequence, including the value zero at $i=0$, has a
unique maximum at $l=l(x)$ by irrationality of $\beta$.
On an infinite path its values tend to $-\infty$.
Writing $u=S^l x$, one has
$$
 l\le c_*^{-1}\log_2 x,\qquad
 u\le 2^{-c_*l}x,\qquad
 u\in\mathcal D_d
 \quad\text{for every remaining length }d .                      \tag{22}
$$

Let $C$ be a cycle with $a=a_C\le1/8$, $r=r_C$,
$N=N_C$, and let $\mathcal U_C=C\cap\bigcap_d\mathcal D_d$.
Every $x\in C$ leads to a point of $\mathcal U_C$ by (22).
For a fixed pair $(u,l)$ there is at most one such $x$ on
the cycle. Summing $1/x\le 2^{-c_*l}/u$ thus gives
$$
              \sum_{u\in\mathcal U_C}\frac{h(u)}u
                 \gg \sum_{x\in C}\frac1x\asymp a.               \tag{23}
$$
The constants are independent of the cycle.

Suppose $n\le N\le2n$. Then $n\ge4r$. For $d+1$ between
$3n/2$ and $5n/2$ the survival $f_d(u)$ is bounded below
by an absolute constant, since at most $3N/r+1$ laps are
needed. The interval contains $\gg n/r$ complete laps,
and the sum of $1/(3y+1)$ over one lap is comparable to $a$.
Thus
$$
 \sum_{3n/2\le d+1\le 5n/2}P_d(u)\gg (n/r)a\gg1
                           \qquad(u\in\mathcal U_C).
$$
Its triangular weight in (14) is at least $n/2$. By (23)
the cycle therefore contributes $\gg na\gg r$ to the
positive term of (14). These contributions are disjoint
over cycles and the error in (14) tends to zero. This
proves (4) and the assertion about the negative part.

The same argument at $n=N_C$ gives for every $p>0$
$$
     \sum_{d\ge0}(1+d)^p m_d
                \gg_p\sum_{C:\,a_C\le1/8}r_C^p a_C^{1-p}.       \tag{24}
$$
In particular (14) gives the claimed divergence in the
case of infinitely many cycles. These cycles must include
unbounded $r_C$, since for any fixed length $r$ the positive
gap $t_r\ln2-r\ln3$ is bounded away from zero and (20)
applies. For every $\nu>\mu_+$ and all sufficiently large
$r_C$ one has $a_C\ge(\ln2)r_C^{1-\nu}$, so $N_C\ll r_C^\nu$.
Use (4) at $n=N_C$ to get (5). For infinite $\mu_+$ the
conclusion (5) is immediate. Taking reciprocals preserves
the ordinary irrationality exponent, which bounds $\mu_+$.
This finishes the proof of Theorem 1.

## 5. What the bounds would force on a single path

Let $J(x)$ be the first odd depth with $S^{J(x)}x=1$,
or infinity. For a unit $x$ use (22). If $j\ge n$ and
$n>2c_*^{-1}\log_2 x$, then $d=j-l\ge n/2$. Up to $J(x)$,
$f_d(u)\ge f_j(x)$. Thus by using just this one $u$ in (10),
$$
 \sum_{n\le j\le J(x)}\frac{f_j(x)}{3S^jx+1}
                  \ll x R_{\lfloor n/2\rfloor}.                 \tag{25}
$$
For a multiple of three start instead from $Sx\le2x$,
a unit, and decrease the initial index by one. This gives
the same result for all starts with $R_{\lfloor n/3\rfloor}$
on the right once $n\ge C\ln(2+x)$. The estimate does not
require an upper bound for $J(x)$.

By (16) the right side under the hypothesis of Theorem 2
is $O(x n^{-p})$. On an escaping path (20) bounds $f_j$
below and summation on dyadic intervals proves (6). In
fact the sum of $1/S^jx$ over all $j\ge n$ on such a
path is $O(x n^{-p})$ in this range. For a first entry to
a finite set other than at depth zero, all preceding states
are distinct. If the path had already visited $1$, no new
target could occur. Thus for entry at $j$ above the logarithmic
threshold the left side at $n=j$ is bounded below by a
positive constant depending only on the largest target.
This gives the asserted $O((1+x)^{1/p})$. For little-oh
in (16) this argument gives $o(x^{1/p})$ for the first
entry time as $x\to\infty$.

Finally (7) implies $b=0$ by (2) and $B_n=O(n^\theta)$
by (1). Use (5) and the first-entry conclusion with the
finite union of cycles as target, adding at most a bounded
number of steps for a repetition. If $\theta=0$, (13)
implies $\sum (d+1)m_d<\infty$, hence $R_n=o(1/n)$.
This proves Theorem 2.

### Limit of the method

The positive terms in (14) allow a lower bound by selecting
any family of cycles. A large observed value at some depth
does not certify a cycle. The weights in (10) include every
segment satisfying (8), even one which ends at $1$.
Conversely, even if one proved that only finitely many cycles
exist, (13) could still have a large remainder from paths
which take a long time to enter them. In particular the
first-order equivalence in 176 is not enough to bound (14).

## 6. One fixed set of starts and a uniform converse

Two observations suggested during the review of §§1–5 allow
us to remove the changing domain in (10) and to characterize
the existence of **any** power bound in (16). The fixed-domain
argument came from the author of [Uniform terminal energy](uniform-terminal-energy.md).
The comparison with a uniform orbit bound came independently
from the author of [Critical source precision](critical-source-precision.md).

Let $\mathcal D$ consist of odd positive units $u$ satisfying
(8) through $J(u)$ inclusive, with every $i\ge1$ tested if
$J(u)=\infty$. Thus $1\in\mathcal D$. Write
$$
 \begin{split}
 \eta_d^*&=\sum_{u\in\mathcal D}\frac{h(u)}u P_d(u)\,\delta_{S^du},
   \qquad
 \delta=1-H_2(1/\beta)>0,\\
 D_n&=\sup_{x\in\mathcal O}\frac{f_n(x)-f_\infty(x)}x .
 \end{split}
$$
Here $D_n$ is a scalar. It tends to zero by truncating the
supremum and taking pointwise limits.

**Theorem 5.** For some $c>0$,
$$
 \begin{split}
 \|\eta_d-\eta_d^*\|_1&\ll e^{-cd},\qquad
 \sum_{u\in\mathcal D}u^{-1+\epsilon}<\infty\quad(0<\epsilon<\delta),\\
 R_n&=\sum_{u\in\mathcal D}\frac{h(u)}u
                    (f_n(u)-f_\infty(u))+O(e^{-cn}),\\
 D_{3n}&\ll R_n+e^{-cn},\qquad R_n\ll D_n^\delta .
 \end{split}                                                       \tag{26}
$$
In particular, for $p>0$, the bound $B_n=O(n^{1-p})$ implies
both of the following uniform orbit estimates at exponent $p$.
Conversely the two estimates at exponent $p$ imply
$B_n=O(n^{1-p\delta})$.
$$
 \begin{array}{ll}
 J_{\rm rep}(x)+N_{C(x)}\ll x^{1/p}
         &\text{on eventually periodic starts},\\[2pt]
 \displaystyle\sum_{j\ge n}\frac1{S^jx}\ll x n^{-p}
         &\text{on escaping starts, }n\ge1 .
 \end{array}                                                       \tag{27}
$$
Here $C(x)$ is the eventual odd cycle and $J_{\rm rep}(x)$
is the first positive odd depth at which a previous state
reappears. Thus for the question of existence of *some*
positive exponent, the two orbit estimates are equivalent
to a power saving for the three-depth test.

**Proof.** First consider $2^k\le u<2^{k+1}$, $k\ge1$.
Let $j$ be the number of odd departures in the first
$k$ shortcut steps. Then $t_j(u)\ge k$ since the next
odd input is at index $t_j(u)$. If $u\in\mathcal D_d$
and $k\le\beta d$, either $j>d$ or $k\le t_j(u)<\beta j$.
In both cases $j\ge k/\beta$. The same conclusion holds
on $\mathcal D$, since at a finite first visit to $1$
from $u>1$ the product formula gives
$t_{J(u)}(u)\ge \log_2 u+\gamma J(u)$ and hence
$J(u)>k/(\beta-\gamma)>k$.
The parity bijection and the binomial bound therefore give
at most $O(2^{(1-\delta)k})$ eligible $u$ in either case.
This proves the first-line moment assertion in (26).

For $u>2^{\beta d}$ in $\mathcal D_d$ we can instead use
$S^d u\ge 2^{-(\beta-\gamma)d}u$. Consequently the sum
of the terms of (10) over such $u$ is $O(3^{-d})$.
Together with the octave estimate this makes the
contribution from $u>2^{\epsilon d}$ exponentially small
for each fixed small $\epsilon>0$, on both domains.

Take $\epsilon<c_*/2$ and $u\le2^{\epsilon d}$. If $J(u)\ge d$,
all the remaining tests after $d$ through $J(u)$ hold by
(21), so the domains agree. If $J(u)<d$, membership in
$\mathcal D_d$ implies membership in $\mathcal D$.
If only the latter holds then a test fails after $J(u)$
by time $d$. On the cycle at $1$ the tilted sum increases
by $2-\beta$ per step. Thus
$$
       (2-\beta)(d-J(u))\ge c_* J(u)-\epsilon d .
$$
It follows that $d-J(u)\gg d$ and
$f_d(u)\le(3/4)^{d-J(u)}$. Summing proves the
exponential estimate in (26). Telescoping $P_d$ gives
the second line.

For $D_{3n}$, discard $x>2^{c_*n/2}$ at exponentially small
cost. For a unit $x$ use (22), with $l\le n/2$.
If $J(x)\le 2n$, then $f_{3n}(x)\le(3/4)^n$.
Otherwise all terms from depth $3n$ through $J(x)$, if
present, are counted after shifting by $l$ in $R_n$ with
coefficient at least $c_0/x$. For $2n<J(x)<3n$ keep just
the term at depth $J(x)$, also present in $R_n$. In both
finite cases the term at the first visit to $1$ is
$f_{J(x)}(x)/4$, enough to cover all later stops within
a factor four. On an infinite path use every term from $3n$
on. For $3\mid x$ start at $Sx\le2x$, losing one step and
a factor at most two in the reciprocal normalization. For
large $n$ this still gives $l\le n/2+O(1)$ and the same
conclusion. This proves the lower comparison in (26).

For the upper comparison sum directly over $\mathcal D_d$,
discarding $u>2^{\beta d}$ at cost $O(3^{-n})$ in the
whole tail. Every remaining $u$ passes the octave test
just proved, independent of $d$. Its total after summing
over the retained $d\ge n$ is $O(\min(1/u,D_n))$.
Therefore
$$
 R_n\ll 3^{-n}+
 \sum_{k\ge0}2^{(1-\delta)k}\min(2^{-k},D_n)
              \ll 3^{-n}+D_n^\delta\ll D_n^\delta .
$$
The last inequality uses the start $1$, for which
$f_n-f_\infty=(3/4)^n$.

Finally $D_n=O(n^{-p})$ is equivalent to (27).
On escape use (20) and telescope the stopping probabilities
from depth $n$ onward. For eventual periodicity put $l$
equal to the entry time into $C=C(x)$.
The survival through $l+N_C$ is bounded below by an
absolute constant by (20) and (3), since at most
$N_C/r_C+1$ laps follow the simple prefix. Also
$r_C\ll N_C$ by (20). This proves necessity by taking
$n=l+N_C$. Conversely the survival after entry is at most
$\exp(a_C-(n-l)/N_C)$ for $n\ge l$, by counting full laps.
For $n\le 2l$ use survival at most one and for $n>2l$
use the exponential bound. This gives $f_n(x)\ll x n^{-p}$
under the first line of (27). Now apply (16), (26) and
monotonicity of $D_n$. $\square$

The upper comparison in (26) uses only the octave count
and ET. Thus in the reverse implication from (27) one may
use the estimates (12)–(19) with any fixed ET tilt
$\beta=\gamma/(1-\sigma)$, $0<\sigma<1-\gamma/2$ rational.
The loss factor $\delta$ in the exponent can be taken
arbitrarily close to $1-H_2(1/\gamma)$ from below.
No uniformity in the tilt is needed.

### 6.1. A larger converse exponent

The upper comparison can use [Weighted minima, (4)](weighted-floor-compression.md)
(WM). This refinement was suggested during the review of
Theorem 5 by the author of Uniform terminal energy. In the
implication from (27) to the bound on $B_n$ one may replace
the loss factor $\delta$ by
$$
                         g=0.0625504 .                         \tag{28}
$$
In fact choose the ET tilt with
$0<\beta-\gamma<10^{-5}/2$. Use (12)–(16) for this tilt.
For $d\ge n$ the part of (10) with $u>2^{n/3}$ has total
$O(e^{-cn})$ after summing over $d$. To see this, first
discard $u>2^{\beta d}$ as in (26). For the rest, use the
octave count at the chosen tilt and sum $P_d(u)$ over all
retained $d$ at each fixed $u$ before summing in $u$.

In the remaining octaves $1\le k\le n/3$, consider the
first $i\le\lceil49k/32\rceil$ shortcut steps of $u$. For
$i>0$ the number $j$ of odd departures satisfies
$1\le j\le i\le d$ and $t_j(u)\ge i$. Hence (8) implies
$$
 \gamma j-i>-(\beta-\gamma)j\ge-10^{-5}k .
$$
By WM (4) with barrier parameter zero, at most
$O(2^{(1-g)k})$ starts per octave pass these tests. Since
the tests involve no $d$, the same summation as in (26)
now gives $R_n\ll D_n^g+e^{-cn}$ for the chosen tilt.
This proves (28) via (16). This use of a smaller tilt does
not require (21) or the fixed-domain assertion for that tilt.

### Checks

The [companion script](checks/harmonic-delay-check.py) checks the signs
of the two kernels in (14), two moments of a cyclic stopping
law, and the sign of the margin in (21). The exact first
two positive-depth values are $H_1=7/5$ and
$H_2=1078923/595595$. The script also compares the first two
harmonic fluxes numerically using the digamma function for
the infinite reciprocal sums. These checks do not estimate
the large-depth remainder.
