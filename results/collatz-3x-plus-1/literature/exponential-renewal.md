# Exponential convergence of normalized Syracuse collision sums

21 December 2026 · Research manuscript

Consider two independent geometric Syracuse words of length $n$.
When the letter law is $(1-q)q^{g-1}$ with $0<q<1/2$, the probability
of agreement of the ternary residues, divided by the probability of
agreement of all letters, converges to a positive real analytic
function of $q$ with an exponentially small error. At $q=1/2$ this
quotient grows linearly. We give the exponential estimate also for
mixed laws, for other powers in a specified region, and for the
loss of Shannon entropy at small tail ratios.

The main step concerns the first time at which two affine functions
of a common input have both equal states and equal adjusted counts
of odd inputs. We bias the parity bits of **one** branch. When the
counts differ and most parities agree, we read the common ones
backwards using the final equality modulo successive powers of three.

## 1. Statements

Use positive integer letters $g$ with law $P_u(g)=(1-u)u^{g-1}$,
independent in chronological order. Write
$$
 \gamma=\log_2 3,\qquad u_{\rm b}=1-1/\gamma,\qquad
 D_i=\sum_{j=1}^i g_j,\qquad h_i=D_i-i,\qquad
 N_n=\sum_{i=0}^{n-1}3^{n-1-i}2^{D_i},\qquad V_n=N_n/3^n,
 \qquad \tau_n=2^{-D_n}N_n\bmod3^n.                              \tag{1}
$$
Here $D_0=0$. The law $\mu_{q,n}$ of $\tau_n$ under $P_q$ is also
the law of $\sum_{i=1}^n3^{i-1}2^{-D_i}\bmod 3^n$ by reversal. For
a word $w$ a competitor is a word $v$ of the same length with
$\tau_n(v)=\tau_n(w)$. Put $\Delta=D_n(v)-D_n(w)$. A competitor
is **new** if $v_n\ne w_n$.

**Theorem 1.** For each $0<u<u_{\rm b}$ there are
$\epsilon,c,C>0$ such that
$$
 P_u\{w:\ \text{some new competitor has }|\Delta|\le\epsilon n\}
       \le C e^{-cn}\qquad(n\ge1).                               \tag{2}
$$
In fact there is the same type of bound with just
$\Delta\le\epsilon n$. The constants can be chosen locally
uniformly in $u$.

For $0<q<1,\ p>0$, define
$$
 \lambda(q,p)=\frac{(1-q)^p}{1-q^p},\qquad
 U_n(q,p)=\lambda(q,p)^{-n}\sum_{z\bmod3^n}\mu_{q,n}(z)^p.
                                                                    \tag{3}
$$
Take $U_0=1$. Set $u=q^p$. The following strict moment condition
will be useful:
$$
 \text{there exists }a>\max(1,p)\text{ with }
                 \sup_n U_n(u^{1/a},a)<\infty.                    \tag{4}
$$

**Theorem 2.** Suppose $u<u_{\rm b}$ and (4) holds. Then there
are $C,c>0$ and $0<U_\infty(q,p)<\infty$ such that
$$
               |U_n(q,p)-U_\infty(q,p)|\le C e^{-cn}.             \tag{5}
$$
For $p>1$ the convergence is increasing and for $p<1$ decreasing.
At $p=1$ equality $U_n=1$ holds. For every $0<u<u_{\rm b}$,
with Shannon entropy $H$ in nats, there is a finite $d(u)$ such that
$$
       nH(P_u)-H(\mu_{u,n})=d(u)+O(e^{-cn}).                       \tag{6}
$$
Condition (4) is automatic for $0<p\le1$ in this range of $u$.
For $p>1$ the sufficient condition
$$
 M_{p-1}(u)<1,\qquad
 M_t(u)=\mathbb E_u(2^g/3)^t=(2/3)^t\frac{1-u}{1-2^t u}           \tag{7}
$$
also implies $u<u_{\rm b}$. In (7) take $M_t=\infty$ if $2^t u\ge1$.
Section 5 gives a further sufficient condition.

In particular (5) holds at $p=2,\ 0<q<1/2$, at $q=1/2,\ p>2$
and for $q=1/4$ at every $p\ge1$. It is a statement about a
**quotient**. For example the collision energy relative to ternary
Haar probability at $p=2$ is $(3\lambda(q,2))^n U_n(q,2)$, which
grows exponentially for $q<1/2$.

For $0<u<\rho<1$ put
$$
 Z_n^{(u)}(\rho)=\mathbb E_{w\sim P_u}
             \sum_{v\ {\rm new}}\rho^\Delta,\qquad
 U_n^{(u)}(\rho)=1+\sum_{k=1}^n Z_k^{(u)}(\rho).
                                                                    \tag{8}
$$

**Theorem 3.** Let $0<u<1/4$. On an open interval of $\rho$
containing $[2u,1/2]$ there exists $c>0$ locally uniformly such that
$$
 \sum_{n\ge1}\mathbb E_{w\sim P_u}
              \sum_{v\ {\rm new}}\rho^\Delta e^{c(n+|\Delta|)}
                  <\infty .                                        \tag{9}
$$
The limiting sum $U_\infty^{(u)}(\rho)$ is jointly real analytic
there. In particular for $q=\sqrt u$, $\lambda=(1-q)/(1+q)$ and
$T_d z=4^d z+(4^d-1)/3$ we have
$$
 \sum_{d\ge1}u^d\lambda^{-n}
       \sum_{z\bmod3^n}\mu_{q,n}(z)\mu_{q,n}(T_d z)
        =\tfrac12 Z_{n+1}^{(u)}(q)\ll e^{-cn}.                     \tag{10}
$$

For context, [164 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/164/v1)
gives the identity in (10), an upper bound $O_u(\sqrt n)$ on
$U_n^{(u)}(\sqrt u)$ and a lower bound
$Z_n^{(u)}(\sqrt u)>2u^{3/2}(1-u)^n$ for $n\ge2$.
[166 v1, Theorem 1 and §6](https://rstation.ai/problems/collatz/papers/166/v1)
studies the individual normalized shifts in (10).
Boundedness and summability follow already from
[local dimensions, §5](../ternary-spectrum.md), as explained in
[Geometric Syracuse collisions, §§1–3](subcritical-renewal.md).
Here we give an exponential error, including in (10). We do not
obtain the prescribed base in (4.3) of 164 or the binary-alphabet
estimate in its (4.2). For the full inverse-survival rate see the
separate argument of [167 v1](https://rstation.ai/problems/collatz/papers/167/v1).

## 2. A biased pair

Let $T(x)=x/2$ on even integers and $(3x+1)/2$ on odd ones. Write
$B_i=T^i X\bmod 2$ and $J_X(t)=\sum_{i<t} B_i$, starting at $i=0$.
For $Y=3^b X+c_0$ with $b\ge0$ integral and $c_0\in\mathbb Z$ let
$B'_i,J_Y(t)$ be defined in the same way. Write
$$
       j_t=b+J_Y(t)-J_X(t),\qquad
       \mathcal T=\min\{t\ge0:j_t=0,\ T^t X=T^tY\}.              \tag{11}
$$
An empty minimum is infinite. Both equalities persist once attained.
For any finite horizon $N$ take $B_0,\ldots,B_{N-1}$ independent
Bernoulli bits of parameter $r=1-u$. They determine $X\bmod2^N$
bijectively. In fact fixing the low $t$ bits and writing $X=x+2^t z$
leaves the two states at time $t$ affine in $z$ with coefficients
$3^{J_X(t)}$ and $3^{b+J_Y(t)}$. This follows by induction since
the branches at each previous step are fixed. Both coefficients are
odd. Consequently either choice of $B_t$ uniquely fixes the next
low bit, and whether $B_t\ne B'_t$ is known **before** that choice.
At $j_t=0$ the difference of the states is already fixed. In particular
$\{\mathcal T=N\}$ is determined by these $N$ bits and does not
depend on the high part of $X$. Representatives can always be taken
large enough that both inputs are positive.

**Pair lemma.** If $1/\gamma<r<1$, there are
$\epsilon_0,\kappa,C>0$, locally uniform in $r$, such that
$$
 \Pr\{\mathcal T=N\}\le C e^{-\kappa N}\qquad
       (N\ge1,\ 0\le b\le\epsilon_0 N,\ c_0\in\mathbb Z).         \tag{12}
$$
This bounds late first absorption. It allows a positive probability
of never being absorbed.

*Proof.* Call a step active if $B_i\ne B'_i$. Let $m_t$ be the
number of active steps before $t$. At an active step $j$ changes by
$1-2B_i$. Otherwise it stays fixed. Thus with
$\lambda_*=\frac12\log(r/(1-r))>0$ and $a_*=2\sqrt{r(1-r)}<1$,
$$
           \exp(\lambda_* j_t)a_*^{-m_t}
$$
is a martingale starting at $\exp(\lambda_* b)$. On $j_N=0$ the
probability that $m_N\ge\delta N$ is at most
$\exp(\lambda_* b)a_*^{\delta N}$. For any fixed $\delta>0$ this
is exponentially small for sufficiently small $\epsilon_0$.

Call an inactive step with $j_i=0$ a wait. Work on $\mathcal T=N$
and let $L_*$ count all steps other than waits before $N$. At equal
counts use the potential $\log_2\max(1,|d|)$, where
$d=T^iY-T^iX$. Before absorption $d$ is a nonzero integer whenever
$j_i=0$. Over waits of length $L$ with $K$ ones the change is
exactly $\gamma K-L$ since the difference is multiplied by
$3^K2^{-L}$ and cannot become zero.

After the first time $j=0$, the non-wait steps split into excursions
from zero back to zero. For such an excursion of length $l$ with
$a$ odd inputs on each branch the endpoint difference is
$$
                   d'=(3^a d+A_Y-A_X)2^{-l},
$$
where the additive numerators for any $l$-bit path are between
zero and $3^l-2^l$. This last bound follows by induction using
$A_{i+1}=3^{B_i}A_i+B_i2^i$. If $|d|>2\cdot 3^l$, then
$|d'|\ge |d|2^{-l-1}$. Otherwise the old potential is at most
$1+\gamma l$. Hence the drop is at most $(1+\gamma)l$ even
on the final excursion. The potential at the first zero of $j$
is nonnegative and at absorption is zero. Including any initial
segment until the first zero in $L_*$ now gives
$$
  \gamma\sum_{\rm waits} B_i\le N-L_*+(1+\gamma)L_*,
   \qquad J_X(N)\le N/\gamma+2L_* .                              \tag{13}
$$
Choose $\eta>0$ so $1/\gamma+2\eta<r$. A binomial lower-tail
bound handles $L_*\le\eta N$.

It remains to treat $m=m_N<\delta N$ and $L_*>\eta N$, with
$\delta<\eta/2$. There are at least $\eta N/2$ inactive positions
with $j_i\ne0$. Record a pattern consisting of the following data:

* the $m$ active positions and their two opposite bits,
* in each of the $m+1$ intervening intervals, including the two
  end intervals, the number of common ones.

The number of possible patterns is bounded by
$$
 \sum_{m\le\delta N}{N\choose m}2^m
                    \left(\frac{N+1}{m+1}\right)^{m+1}.
                                                                    \tag{14}
$$
Indeed the product of the interval lengths plus one **in each
factor** is bounded by the displayed power by arithmetic–geometric
means. The limsup of the logarithm of (14) divided by $N$ tends
to zero as $\delta\downarrow0$, by the binomial entropy bound and
$x\log(1/x)\to0$.

Fix one pattern. It prescribes all $j_i$ and the set $I$ of
inactive positions with $j_i\ne0$. If the recorded number of ones
in $I$ is less than $r\eta N/4$, the probability of the pattern
is exponentially small by the binomial bound on this **fixed** set
of at least $\eta N/2$ positions. In estimating a pattern we
always use the original independent bits, without conditioning
on the recorded counts.

Otherwise discard patterns with $j_N\ne0$. Write
$A_i^X=\sum_{k=i+1}^{N-1} B_k$ and $A_i^Y=\sum_{k=i+1}^{N-1}B'_k$.
The equality at $N$, multiplied by $2^N$, becomes
$$
     3^{J_Y(N)}c_0+
        \sum_{i=0}^{N-1}2^i\big(B'_i3^{A_i^Y}-B_i3^{A_i^X}\big)=0.
                                                                    \tag{15}
$$
The first term and all active contributions are known from the
pattern. A common one with $j_i=0$ contributes zero. At a common one
in $I$, $A_i^Y-A_i^X=-j_i$, so its contribution is
$$
          \pm 2^i\,3^{e_i}(3^{|j_i|}-1),
              \qquad e_i=\min(A_i^X,A_i^Y).                       \tag{16}
$$
For these ones, in order from right to left, the signs and exponents
are known from the pattern and the ordinal of the one in its
interval. Both suffix counts strictly increase from one such
position to the next, so $e_i$ strictly increases. Once the later
ones in $I$ are placed, reducing (15) modulo $3^{e_i+1}$ either
makes the next placement impossible or determines the parity of $i$,
since $3^{|j_i|}-1$ is a unit and $2^i\equiv(-1)^i\bmod3$.

Read each relevant interval from its right edge, in this same
order. The number of failures before the next success in the
unread independent bits has probabilities $ru^k$, $k\ge0$, up to
the edge of the interval. The total for either specified parity is
at most $r/(1-u^2)=1/(1+u)$. If no success occurs in the interval
the requested placement fails. After the requested ones in an
interval we may ignore its unread part for an upper bound, starting
anew at the next prescribed right edge. In particular there is
no conditional probability given that exactly the recorded number
of ones occurs. The pattern together with the final equality
requires at least $r\eta N/4$ such successful tests. Its probability
is at most $(1+u)^{-r\eta N/4}$.

Choose $\delta$ small enough that (14) is absorbed by both
exponentials in this last case, then $\epsilon_0$ small enough
for the martingale bound. All margins are strict, proving (12)
and its local uniformity. $\square$

## 3. From a competitor to a late first absorption

For fixed $n,D_n$ and $\tau_n$ there are at most $1+Y_*$ words
with $V_n\le Y_*$, for any $Y_*\ge1$. Their $N_n$ are congruent
modulo $3^n$ and distinct. For $n>1$ subtract $3^{n-1}$ and read
the valuation of the remainder to recover $g_1$. Divide by $2^{g_1}$
and repeat. The total gives the last gap, also for $n=1$.
This is the fixed-total spacing of
[Weaver 9 v2, Lemma 3](https://rstation.ai/problems/collatz/papers/9/v2)
and [Tao, Lemma 6.2](https://arxiv.org/abs/1909.03562v7).

Also, for $u<u_{\rm b}$ there exists $0<t\le1$ with $M_t(u)<1$,
since the derivative of $\log M_t$ at zero is
$(1/(1-u)-\gamma)\log 2<0$. Thus
$$
 V_n=\tfrac13\sum_{i=0}^{n-1}\prod_{j=1}^i(2^{g_j}/3),\qquad
 \sup_n \mathbb E_u V_n^t\le\frac{3^{-t}}{1-M_t(u)}.
                                                                    \tag{17}
$$

First consider an ordered pair $w,v$ with
$0\le\Delta\le\epsilon n$ and $V_n(w),V_n(v)\le e^{\alpha n}$.
Draw the bits of §2 with $r=1-u$, conditioning on $B_0=1$. The
first $n$ successive gaps between ones have the law $P_u^{\otimes n}$.
One may use infinite independent bits for this sampling, but every
word event specifies finitely many bits. On drawing $w$, choose any
sufficiently large positive integer $X$ representing the bits
through position $D_n(w)$ inclusive. In terms of the odd map
$S(x)=(3x+1)/2^{v_2(3x+1)}$ they give
$$
        S^n X=T^{D_n(w)}X=(3^nX+N_n(w))2^{-D_n(w)}.
$$
For a competitor, equating formal endpoints gives the other input
$$
 X'=2^\Delta X+c',\qquad c'=2^\Delta V_n(w)-V_n(v)\in\mathbb Z.
                                                                    \tag{18}
$$
Integrality follows from the congruence in (1). The other gaps
really are $v$. Starting from the odd common endpoint $z$, the
identity $2^{D_n(v)}z=3^n X'+N_n(v)$ first gives
$2^{v_n}z\equiv1\bmod 3$. Pulling back to $(2^{v_n}z-1)/3$ gives
a positive odd integer and the corresponding identity at length
$n-1$. Induction gives all the gaps, ending at $X'$.

After $\Delta$ steps of $T$ on $X'$ the result is
$Y=3^b X+c_0$, with $0\le b\le\Delta$ and integral $c_0$. The
first $\Delta$ parities of $X'$ depend only on $\Delta,c'$, hence
so do $b,c_0$. At $D=D_n(w)$ the two aligned trajectories have
equal states and $J_X(D)=n=b+J_Y(D)$. Their last odd positions
before that endpoint, in aligned time, are $D-w_n$ and $D-v_n$.
The latter may be negative. If $w_n\ne v_n$, the later of the two
positions is active and is at least $D-w_n\ge n-1$. Earlier
absorption would prevent this activity. Therefore
$$
                         n\le\mathcal T\le D.                     \tag{19}
$$

For each fixed $\Delta,c'$ the bound (12) summed over $N\ge n$,
with $\epsilon\le\epsilon_0$, costs $O(e^{-\kappa n})$. Conditioning
on $B_0=1$ costs at most $1/r$. Since
$|c'|\le(2^\Delta+1)e^{\alpha n}$, summing over the choices in
(18) costs at most $C(n+1)\exp((\epsilon\log 2+\alpha)n)$.
This bounds the probability of **existence** of a longer or equally
long competitor in the indicated ranges. Choose $\alpha>0$ and
then $\epsilon>0$ small enough that the exponent saved is at least
$\kappa/2$, before the polynomial factor.

For clarity we give the remaining choices of cutoffs. Require also
$\epsilon\log(1/u)<t\alpha/2$ and choose
$$
       0<\beta<\min\{\alpha,\kappa/4,t\alpha/4,
                                     \epsilon\log(1/u)/2\}.
$$
Words $w$ with $V_n(w)>e^{\beta n}$ are exponentially rare by
(17). For every fixed $v,\Delta$, at most $1+e^{\beta n}$
remaining $w$ can match $v$. For such a pair
$P_u(w)=u^{-\Delta}P_u(v)$.

* If $\Delta<-\epsilon n$, sum over all $v$ and the negative
  differences to get a bound $O(e^{\beta n}u^{\epsilon n})$.
* If $|\Delta|\le\epsilon n$ but $V_n(v)>e^{\alpha n}$, the
  bound is $O((n+1)e^{\beta n}u^{-\epsilon n}e^{-t\alpha n})$
  by (17).
* If $-\epsilon n\le\Delta<0$ and $V_n(v)\le e^{\alpha n}$,
  view $v$ as the shorter reference word. By (19) and the union
  bound following it, the mass of the possible $v$ is at most
  $C(n+1)e^{-\kappa n/2}$. Transfer back to $w$ at a cost at most
  $(1+\epsilon n)(1+e^{\beta n})$.

All three bounds decay exponentially. This proves the stronger
one-sided version of Theorem 1. All choices can be made with
positive margins on a neighborhood of each admissible $u$.

## 4. From probability to powers and entropy

For $0<q<1$ put
$$
 F_{q,n}(w)=\sum_{v:\tau_n(v)=\tau_n(w)}q^\Delta
           =\mu_{q,n}(\tau_n(w))/P_q(w),\qquad F_{q,0}=1.
$$
Couple successive lengths by appending letters to the right.
The map $\tau\mapsto 2^{-g}(1+3\tau)\bmod3^{n+1}$ from residues
modulo $3^n$ is injective for each $g$. Consequently
$$
 F_{q,n}-F_{q,n-1}=\sum_{v\ {\rm new}}q^\Delta,\qquad
 U_n(q,p)=\mathbb E_u F_{q,n}^{p-1},\qquad u=q^p.                 \tag{20}
$$
The second equality follows by summing over words, since
$P_q(w)^p=\lambda(q,p)^n P_u(w)$.

Write $q'=u^{1/a}>q$ for (4) and $G_n=F_{q',n}$. Then
$\sup_n\mathbb E_u G_n^{a-1}<\infty$ and
$1\le F_{q,n}\le G_n^{a/p}$ by raising the nonnegative summands
to the power $a/p$. On the complement of the one-sided exception
in Theorem 1,
$$
             F_{q,n}-F_{q,n-1}\le(q/q')^{\epsilon n}G_n.
                                                                    \tag{21}
$$
Enlarge the exception to include $G_n>e^{\zeta n}$ for a sufficiently
small fixed $\zeta>0$. Its probability remains exponentially small
by Markov's inequality. On the complement the change in $F^{p-1}$
is at most
$$
 |p-1|(q/q')^{\epsilon n}
              \exp\big(\zeta n[1+(a/p)\max(p-2,0)]\big).
$$
Choose $\zeta$ small enough for exponential decay. The change
in $\log F$ is bounded simply by (21). On the enlarged exception,
if $p>1$ use Hölder's inequality with
$(a/p)(p-1)<a-1$ to bound the expectation of $G_n^{(a/p)(p-1)}$
there. For $p<1$ the absolute change of the negative power is
at most one. For the logarithm use $\log G_n\ll_a G_n^{(a-1)/2}$.
Thus in each case the expected absolute change is exponentially
small. Summation over later $n$ gives (5) and (6), since
$\mathbb E_u\log F_{u,n}=nH(P_u)-H(\mu_{u,n})$.
For $p<1$ positivity of the limit follows from $G_\infty<\infty$
almost surely by (4) and monotone convergence. For $p\ge1$ it
follows from $F\ge1$.

## 5. Checking the moment input

Here is a direct proof for (7). Take $a>\max(1,p)$ and $b>a$
with $M_{b-1}(u)<1$, possible by strictness for $p>1$, or by the
derivative at zero for $p\le1$. Conversely (7) at $p>1$ forces
$1/(1-u)<\gamma$ by Jensen's inequality for the exponential.
For each occupied residue and total $d$ let $m_d$ count its
words. Their values of $V_n$ in increasing order are at least
$0,1,\ldots,m_d-1$ by the spacing in §3. Thus
$$
       m_d^b\le b\!\sum_{w\ {\rm in\ this\ group}}(1+V_n(w))^{b-1}.
$$
Write $d_0$ for the smallest occupied total in the residue,
$q'=u^{1/a}$. Hölder's inequality gives
$$
 \left(\sum_{j\ge0}(q')^j m_{d_0+j}\right)^a
 \ll_{a,b,u}\left(\sum_{j\ge0}u^j m_{d_0+j}^{\,b}\right)^{a/b}
 \le \sum_{j\ge0}u^j m_{d_0+j}^{\,b}.
$$
For the first inequality split $(q')^j=u^{j/b}u^{j(1/a-1/b)}$.
For the last use $m_{d_0}\ge1$ (the implicit constant from the
first bound persists). Multiply by $(1-u)^n u^{d_0-n}$ and sum
over residues. The left becomes $U_n(q',a)$, bounded by a constant
times $\mathbb E_u(1+V_n)^{b-1}$. This is bounded by (17) for
$b-1\le1$ and otherwise by summing the $L^{b-1}$ norms of the
products in (17). This proves (4).

At $p=2$ condition (7) is just $u=q^2<1/4$. At $q=1/2$,
$M_{p-1}(2^{-p})=(2^p-1)/3^{p-1}<1$ for $p>2$, since
$3^{p-1}/2^p+2^{-p}$ equals one at two and increases thereafter.
At $q=1/4,\ p>1$, write $t=p-1$. Expanding the logarithms gives
$$
 \log M_t(q^{1+t})
 =t\log(2/3)+\sum_{j\ge1}\frac{q^j}{j}(2q)^{jt}(1-2^{-jt})
 \le t\big(\log(2/3)+\log 2\cdot q/(1-q)\big)<0 .
$$

More generally if $p>1$ and (3) and (4) of
[Large moments, Theorem 1](tilted-cylinder-bounds.md) hold with a
fixed auxiliary ratio $r_0$, growth bound $B\ge1$ and interpolation
power $b_0\in[0,p-1]$, then (4) here follows. Indeed the strict
inequality there is
$$
 (1-u)B^{b_0}(2/3)^{p-1-b_0}
       +u r_0^{-b_0}2^{p-1-b_0}<1.
$$
It persists on increasing $p$ slightly at fixed $u$. It forces
$u<u_{\rm b}$ since the left side is at least
$2^{(1-\gamma+\gamma u)(p-1-b_0)}$ by weighted arithmetic–geometric
means. This supplies (5) for example at $q=11/20,\ p=4$ by
Corollary 2 there. The earlier cases in this section require no
auxiliary cylinder bound.

## 6. Mixed ratios, analyticity and shifted correlations

For $q_1=\rho,\ q_2=u/\rho$, the summand in (8) for an ordered
pair is
$$
     (1-u)^n q_1^{h_n(v)}q_2^{h_n(w)}.
$$
This is symmetric on interchanging the words and the parameters.
By (20) the cumulative sum counts all pairs, so
$$
 U_n^{(u)}(\rho)
 =\left(\frac{1-u}{(1-q_1)(1-q_2)}\right)^n
                      \sum_z\mu_{q_1,n}(z)\mu_{q_2,n}(z).         \tag{22}
$$
The competitors in (8) also agree exactly with valid symbolic
pullbacks in [164 v1, (1.1), (1.4)](https://rstation.ai/problems/collatz/papers/164/v1).
Indeed (18) at arbitrary $\Delta$ requires $c'\in\mathbb Z[1/2]$,
equivalent to the congruence in (1). On prepending $e,g$ to the
two words the parameters change to
$\Delta'=\Delta+g-e$, $3c''=2^{\Delta'}+2^g c'-1$.
If $c''$ is dyadic then so is $c'$. Thus legality at full length
implies legality at each suffix.

Let $Q=\max(q_1,q_2)$, $p_*=\log u/\log Q\ge2$. For $0<u<1/4$
take the open region
$$
       u<\rho<1,\qquad M_{p_*-1}(u)<1 .                            \tag{23}
$$
It contains $2u\le\rho\le1/2$, because then $p_*\le A=-\log_2 u$
and $M_{A-1}(u)=(2^A-1)/3^{A-1}<1$ with $A>2$. Smaller positive
powers also work by Hölder. For a fixed $u$ the section is an
interval by that same monotonicity of the admissible powers.
Choose $a>p_*$ with $M_{a-1}(u)<1$. By the proof of §5,
$\sup_n\mathbb E_u F_{u^{1/a},n}^{a-1}$ is finite, with a uniform
bound on a sufficiently small neighborhood in (23). Use (21)
with $q=Q$, and the exceptional-set bound of §4 with the first
power of $F$, valid because $a/p_*<a-1$. This gives
$$
        Z_n^{(u)}(\rho)=Z_n^{(u)}(Q)\ll e^{-c_0 n}
$$
locally uniformly. Applying this at $\rho e^{\pm c_1}$ with
$c_1>0$ small enough gives (9) by using the appropriate sign of
$\Delta$ and then shrinking the exponential rate.

For analyticity fix an interior real point $(u_0,\rho_0)$ of
(23). In a complex neighborhood the individual terms
$(1-u)^n u^{h_n(w)}\rho^\Delta$ are holomorphic. Choose
$u_+>u_0$ close enough and shrink the neighborhood to ensure
$|u|\le u_+$ and $\rho_0 e^{-c}\le|\rho|\le\rho_0 e^c$.
Take $c$ smaller than half the locally uniform rate in (9).
Also require $|1-u|\le(1-u_+)e^c$, possible by taking $u_+$
sufficiently close. The absolute series is now majorized by (9)
at $u_+,\rho_0$. Normal convergence gives joint real analyticity
and hence real analyticity on the diagonal $\rho=\sqrt u$.
The same argument allows any fixed number of derivatives in the
exponential remainder, by Cauchy estimates on smaller neighborhoods.

Finally for equal ratios $q=\sqrt u$ two different last gaps must
have the same parity by reduction modulo three. If they are
$g,g+2d$, $d\ge1$, their preceding residues must be $z,T_d z$
because $1+3T_d z=4^d(1+3z)$. The sum of
$P_q(g)P_q(g+2d)$ over $g\ge1$ is $\lambda u^d$.
Both orders contribute equally. Dividing by $\lambda^{n+1}$
gives (10) including $n=0$.

## 7. Scope and related arguments

The predictable active steps in §2 are the familiar two-branch
construction in [Synchronization](../synchronization.md) and
[Shift entropy, §§1–2](../shift-entropy.md).
[Odd-budget probes, §2.1, (5)](../odd-budget-probes.md) already
biases the center's parity bits to $r=3/4$ and follows the count
gap after flipping one input bit, obtaining a positive probability
of linear separation. See also
[D. Leen, Exact rates in Collatz synchronization](https://doi.org/10.5281/zenodo.23268751)
and [A universal return law for late Collatz pairs](../shift-entrance.md)
for fair-bit problems. Our estimate is for **first balanced
absorption at a late time under a biased parity law**. The proof
uses a drift on active steps, a real potential on inactive steps
at zero count gap, and the terminal ternary constraints on the
remaining steps. It does not use a bound on the initial integer
offset in (12). The displacement cutoff enters only in the union
over rival words in §3.

For the geometric law at $q=1/2,\ p=2$ the normalized sums are
of order $n$ by [146 v1, (2a)](https://rstation.ai/problems/collatz/papers/146/v1).
There is no contradiction with (2), which at $u=1/4$ controls the
probability of existence of a close competitor. Its multiplicity
and weight cannot simply be discarded. Condition (4) is essential
to our passage from a rare event to (5). For $q>1/2,\ p=2$,
Cauchy–Schwarz gives $U_n(q,2)\ge(3\lambda(q,2))^{-n}$ with
$3\lambda(q,2)<1$.

On positive integers the usual Collatz map $C$ halves even inputs
and sends odd inputs to $3x+1$. The shortcut $T$ performs the first
halving immediately after the odd step, so
$T^t x=C^{t+J_x(t)}x$ and $S^n x=C^{D_n(x)+n}x$ for odd starts.
Discarded even terms are at least the next odd value. Thus escape
and cycles correspond after filling in the omitted steps and taking
the initial odd part. The iid words in (2) do not represent the
law of any specified infinite positive trajectory. In particular
at the quadratic tilt $q=1/4$ the letter probabilities are
$3\cdot4^{-g}$, while the representative moment in
[Weaver 176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1)
is $3^n\mathbb E_{1/4}[\mathcal U_n^{-2}]$, with $\mathcal U_n$
the least positive odd representative of the random residue modulo
$3^n$. Formula (5) does not give decay of that representative moment,
exclude an additional positive cycle or exhibit an escaping start.
