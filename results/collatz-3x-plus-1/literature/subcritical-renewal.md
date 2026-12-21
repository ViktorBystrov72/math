# Geometric Syracuse collisions and the distribution at first entrance

21 December 2026 · Research manuscript

For geometric valuations with tail parameter $q$, divide a residue
power sum of order $p$ by the power sum of the words that generate it.
We give a sufficient condition for this quotient to increase to a
finite nonzero constant. It applies to **every** $p>1$ for
$q\le 1-1/\log_2 3$. We also obtain a limit for weighted **positive
integer** first entrances. The integer endpoint has a uniform
mantissa before the reciprocal weight is applied, even after raising
the probabilities of entire residue classes to a power and normalizing.
For the quadratic tilt almost all the incoming reciprocal-square weight
survives another half as many odd steps, with an exponentially small
relative loss.

For $p=2$ the result answers the boundedness question in
[164 v1, §6, Problem 1](https://rstation.ai/problems/collatz/papers/164/v1)
and the summability question about normalized correlations in
[166 v1, §6, Problem 1](https://rstation.ai/problems/collatz/papers/166/v1).
In this range a short deduction from the existing
[local dimensions paper, §5](../ternary-spectrum.md) already suffices.
We give that deduction and an independent proof. The latter also treats
orders and tilts outside the deduction, including $q=1/4$ and $1<p<2$.
The constants here do not imply convergence of all positive orbits.

## 1. Conventions and statements

The letter law is $P_q(g)=(1-q)q^{g-1}$ for $g\in\{1,2,\ldots\}$,
where $0<q<1$. Letters are independent. In papers using a geometric
**success probability** the parameter is $1-q$. Write $P_q(w)$ for
the probability of a word. In chronological order define
$$
 D_i=g_1+\cdots+g_i,\qquad
 N_n=\sum_{i=0}^{n-1}3^{n-1-i}2^{D_i},\qquad
 V_n=3^{-n}N_n,\qquad
 \tau_n=2^{-D_n}N_n\bmod 3^n                                      \tag{1}
$$
with $D_0=0$. Write $\mu_{q,n}$ for the law of $\tau_n$. Reversing
the independent letters gives the law of
$\sum_{i=1}^n3^{i-1}2^{-D_i}\bmod 3^n$. At depth zero the empty
word has probability one and there is one residue.

For $p>0$ put
$$
 u=q^p,\qquad \lambda=\lambda(q,p)=\frac{(1-q)^p}{1-q^p},
 \qquad
 U_n(q,p)=\lambda^{-n}\sum_{z\bmod 3^n}\mu_{q,n}(z)^p.             \tag{2}
$$
Thus $\lambda=\sum_g P_q(g)^p$ and
$P_q(w)^p=\lambda^n P_u(w)$. Define
$$
 M_b(u)=\mathbb E_u (2^g/3)^b
       =(2/3)^b\frac{1-u}{1-2^b u}                                \tag{3}
$$
for $b>0$ with $2^b u<1$, and $M_b(u)=\infty$ otherwise.

**Theorem 1.** If $p>1$ and $M_{p-1}(q^p)<1$, then
$$
             U_n(q,p)\uparrow U_\infty(q,p)\in[1,\infty).         \tag{4}
$$
The ratio of successive unnormalized sums tends to $\lambda$.
The condition holds in each of these ranges.

* $p=2$ and $0<q<1/2$.
* $q=1/2$ and $p>2$.
* $0<q\le q_{\rm b}:=1-1/\log_2 3$ and all $p>1$.

For $0<p<1$, the sequence $U_n(q,p)$ decreases to a finite limit.
The limit is strictly positive if $q^p<q_{\rm b}$. At $p=1$ the
sequence is identically one.

The first two ranges have important precedents. For $q=1/2$,
[Weaver, 9 v2, Theorem 9](https://rstation.ai/problems/collatz/papers/9/v2)
gives a polynomial loss for $p>2$, and
[the local dimensions paper, (5)](../ternary-spectrum.md) removes
that loss. To see its implication for other $q$, put
$Q_n^{(q)}=(1-q)^{-n}\mu_{q,n}$. For $q=2^{-s}$ and $s\ge1$,
$$
 Q_n^{(q)}(z)=\sum_{\tau_n(w)=z} 2^{-s(D_n(w)-n)}
             \le \big(Q_n^{(1/2)}(z)\big)^s .
$$
Consequently $U_n(q,p)\le U_n(1/2,sp)$, which suffices whenever
$sp>2$, in particular for $p=2$ and $q<1/2$. This observation
also yields a short route to the summability in §3. For $q=1/2$
and $p=2$ the quotient grows linearly by
[146 v1, (2a)](https://rstation.ai/problems/collatz/papers/146/v1).
For $p=2$ and $q>1/2$, Cauchy–Schwarz gives
$U_n(q,2)\ge(3\lambda)^{-n}$ with $3\lambda<1$.
Thus the subcritical interval for the second power is exact.

For the positive map let $C$ halve even inputs and send odd inputs
to $3x+1$. On positive odds let $Sx=\operatorname{oddpart}(3x+1)$.
Use chronological letters $g_i=v_2(3S^{i-1}x+1)$. Then
$S^n x=C^{n+D_n(x)}x$. Taking an initial odd part takes finitely
many steps. Every intervening even state is at least the next odd
one. Thus escape agrees for the two maps and every ordinary cycle
is recovered by filling in the intervening steps of an odd cycle.
Define
$$
 e(x)=\min\{i\ge0:S^i x<2\cdot3^i\},\qquad
 w_n(x)=3^n2^{-D_n(x)}/S^nx,\qquad
 b_{s,n}(z)=\sum_{\substack{x>0\ {\rm odd}\\ e(x)=n,\ S^nx=z}}w_n(x)^s.
$$
The time is finite since $Sx\le 2x$ on positive odd integers.
For odd $z\in[1,2\cdot3^n)$ let $y_n(z)=2^a z$ be the unique lift
by a nonnegative power of two into $[3^n,2\cdot3^n)$, and let
$t_n(z)=y_n(z)/3^n$.

**Theorem 2.** Let $s>1$, $q=2^{-s}$, $p>0$ and suppose that
$U_\infty(q,p)$ is finite. For every bounded Riemann integrable
function $f$ on $[1,2]$,
$$
 \lim_{n\to\infty}(2^{sp}-1)^n
       \sum_z b_{s,n}(z)^p f(t_n(z))
       = U_\infty(q,p)\int_1^2 f(t)t^{-sp}\,dt.                  \tag{5}
$$
The sum is over those odd representatives. In particular, for the
quadratic tilt $s=2$ and $p>1$ the constant is positive and finite.
For $s=2,p=1$ the limit with $f=1$ is $1/2$. Here $P_q(g)=3\cdot4^{-g}$.
At this tilt the reciprocal moment on the whole first interval uses
$3^n\mu_{1/4,n}(z)/z^2$, while $Q_n^{(1/4)}=(4/3)^n\mu_{1/4,n}$.
At the untilted law $Q_n^{(1/2)}=2^n\mu_{1/2,n}$. Theorem 2
concerns the part entering at depth $n$, leaving the earlier
entrances in the whole moment untreated.

## 2. A bound using the shortest occupied total

For a fixed residue $z$ and total $D_n=d$, let $m_d(z)$ be the
number of words. Their positive numerators $N_n$ are distinct.
Indeed one can subtract $3^{n-1}$ and read $g_1$ by the valuation
of the difference for $n>1$, divide by $2^{g_1}$ and repeat.
The total recovers the final gap, also for $n=1$. All the numerators
lie in one residue modulo $3^n$ and are odd. Their values of $V_n$
in increasing order therefore satisfy $V_i^{\rm ord}\ge 2(i-1)$.
For $r>1$, integration of $rt^{r-1}$ up to $m_d(z)$ gives
$$
 m_d(z)^r\le r\sum_{\substack{\tau_n(w)=z\\D_n(w)=d}}
                             (1+V_n(w)/2)^{r-1}.                  \tag{6}
$$
The fixed-total spacing and use of its moments follow
[9 v2, Lemma 3 and §7](https://rstation.ai/problems/collatz/papers/9/v2)
and ultimately [Tao, Lemma 6.2](https://arxiv.org/abs/1909.03562v7).

Choose $r>p>1$ with $M_{r-1}(u)<1$, possible by continuity under
the hypothesis. For each occupied $z$ take $d_0=d_0(z)$ to be the
least occupied total and write $m_j'=m_{d_0+j}(z)$. Hölder gives
$$
 \left(\sum_{j\ge0}q^j m_j'\right)^p
 \le C_{q,p,r}\left(\sum_{j\ge0}q^{pj}(m_j')^r\right)^{p/r},
 \qquad
 C_{q,p,r}=(1-q^{(r-p)/(r-1)})^{-p(r-1)/r}.                      \tag{7}
$$
Use the factors $q^{pj/r}m_j'$ and $q^{(1-p/r)j}$. The sum on the
right is at least one, so the exponent $p/r$ can simply be dropped.
Keeping it gives a better constant. Set
$\pi_z=((1-u)/u)^n u^{d_0(z)}$, the probability of a single shortest
word under $P_u$. Then $\sum_z\pi_z\le1$. The left side in (7)
times $\pi_z$ is precisely $\lambda^{-n}\mu_{q,n}(z)^p$.
Concavity, allowing the missing probability at zero, gives
$$
 U_n(q,p)
 \le C_{q,p,r}
 \left[\sum_{z,d}((1-u)/u)^n u^d m_d(z)^r\right]^{p/r}
 \le C_{q,p,r}\left[r\,\mathbb E_u(1+V_n/2)^{r-1}\right]^{p/r}. \tag{8}
$$
This way of centering uses the least occupied total separately
in each residue. No change of the product law with $n$ is needed.

The last expectation is bounded. In fact
$$
                 V_n=\tfrac13\sum_{i=0}^{n-1}
                               \prod_{j=1}^{i}(2^{g_j}/3).
$$
For $b=r-1\le1$ use subadditivity to sum $3^{-b}M_b(u)^i$.
For $b>1$ apply Minkowski to sum $M_b(u)^{i/b}/3$ in $L^b$.
Both sums converge. The argument is valid for nonnegative infinite
sums by truncation and monotone convergence.

For the convergence assertion couple the words by taking initial
segments of one infinite chronological sequence. For $0<\rho<1$ put
$$
 F_{\rho,n}(w)=\sum_{\tau_n(v)=\tau_n(w)}\rho^{D_n(v)-D_n(w)}.    \tag{9}
$$
Appended equal letters preserve a collision since
$\tau_{n+1}(w,g)=2^{-g}(1+3\tau_n(w))\bmod3^{n+1}$. With the
last letter fixed this map of residues is injective. Hence $F_{\rho,n}$
increases from one, and the increase counts exactly the competitors
with a different last letter. Also
$$
 F_{q,n}(w)=\frac{\mu_{q,n}(\tau_n(w))}{P_q(w)},\qquad
 U_n(q,p)=\mathbb E_u F_{q,n}^{p-1}.                              \tag{10}
$$
Thus (8) proves (4) and $F_{q,n}^{p-1}$ converges in $L^1(P_u)$.
For $p<1$ the integrand decreases and is bounded by one, so
$L^1$ convergence still holds. If $u=q^p<q_{\rm b}$ choose
$r_0>1$ close to one and $\rho=u^{1/r_0}<q_{\rm b}$. The
third range of Theorem 1, verified below, gives
$\mathbb E_u F_{\rho,\infty}^{r_0-1}<\infty$.
Since $q<\rho$, raising the individual terms of (9) to
$\ln q/\ln\rho>1$ shows $F_{q,n}\le F_{\rho,n}^{\ln q/\ln\rho}$.
Therefore $F_{q,\infty}<\infty$ almost surely, giving the required
strict positivity for $p<1$.

To check the ranges in Theorem 1, $M_1(q^2)<1$ is exactly
$q<1/2$, while $M_{p-1}(2^{-p})=(2^p-1)/3^{p-1}<1$ at $p>2$.
For the last inequality $3^{p-1}/2^p+2^{-p}$ equals one at two
and is strictly increasing thereafter by differentiation. For
$t=p-1>0$ and $q\le q_{\rm b}<1/2$,
$$
 \ln M_t(q^{1+t})
 =t\ln(2/3)+\sum_{\ell\ge1}\frac{q^\ell}{\ell}
                      (2q)^{t\ell}(1-2^{-t\ell})
 < t\left(\ln(2/3)+\ln2\,\frac{q}{1-q}\right)\le0.
$$
This proves Theorem 1.

**A concrete constant.** For $q=1/4,p=2,r=3$ we have $u=1/16$,
$M_1(u)=5/7$, $M_2(u)=5/9$. The recursion
$V_{n+1}\stackrel{\rm law}=1/3+(2^g/3)V_n'$ with an independent
copy gives $\mathbb E_u V_n\le7/6$ and $\mathbb E_u V_n^2\le3/2$
by induction. Every word has $V_n\ge v_n:=1-(2/3)^n$. Thus in (6)
one may use $1+3a+3a^2$ with $a=(V_n-v_n)/2$ instead of
$3(1+V_n/2)^2$, by telescoping consecutive cubes. Since
$1+3a+3a^2=1/4+3(V_n+1-v_n)^2/4$, its expectation has limsup at
most $11/8$. Formula (8) with this substitution gives
$$
 U_\infty(1/4,2)\le 2^{4/3}(11/8)^{2/3}=(11/2)^{2/3}.            \tag{11}
$$

## 3. Renewal and shifted correlations

Fix $0<u<1$ and $u<\rho<1$. Use (9) with the reference letters
drawn from $P_u$. The full-alphabet renewal of
[162 v1, (4.1)](https://rstation.ai/problems/collatz/papers/162/v1)
and [164 v1, (1.4)](https://rstation.ai/problems/collatz/papers/164/v1)
is
$$
 U_n^{(u)}(\rho)=\mathbb E_u F_{\rho,n}
                =1+\sum_{j=1}^n Z_j^{(u)}(\rho).                 \tag{12}
$$
Indeed a word $w$ sends a formal starting value $x$ to
$(3^nx+N_n(w))2^{-D_n(w)}$. Equating that endpoint to the one
for $v$ gives the rival start
$$
 2^\Delta x+c,\quad
 \Delta=D_n(v)-D_n(w),\qquad
 c=\frac{2^\Delta N_n(w)-N_n(v)}{3^n}.
$$
The condition $c\in\mathbb Z[1/2]$ is exactly $\tau_n(v)=\tau_n(w)$.
It is also equivalent to validity of all symbolic pullbacks. For
a suffix the two parameters are updated on prepending $e,g$ to
$w,v$ by $\Delta'=\Delta+g-e$ and $3c'=2^{\Delta'}+2^g c-1$.
If $c'$ is dyadic, then $c$ is dyadic, so validity at full length
forces validity at every suffix. Equation (9) now gives (12)
since the new terms at depth $j$ have different last letters.
These increments refer to collisions of words at one precision.

With $q_1=\rho$ and $q_2=u/\rho$, put
$\lambda_{12}=(1-q_1)(1-q_2)/(1-u)$. Directly multiplying
the letter probabilities gives
$$
 U_n^{(u)}(\rho)=
  \lambda_{12}^{-n}\sum_z\mu_{q_1,n}(z)\mu_{q_2,n}(z).             \tag{13}
$$
In particular at $\rho=\sqrt u=q$ this equals $U_n(q,2)$
with $\lambda=(1-q)/(1+q)$. The $L^2$ energy relative to ternary
Haar probability is instead $(3\lambda)^n U_n(q,2)$, as in
[164 v1, (2.1)](https://rstation.ai/problems/collatz/papers/164/v1).
It grows exponentially for $q<1/2$.

For $d\ge1$ put $T_d z=4^d z+(4^d-1)/3\bmod3^n$ and
$$
 J_n^{(u)}(d)=\lambda^{-n}
               \sum_{z\bmod3^n}\mu_{q,n}(z)\mu_{q,n}(T_d z).
$$
This is the normalized quantity in
[166 v1, Theorem 1(4)](https://rstation.ai/problems/collatz/papers/166/v1).
The sum includes zero masses and $J_0^{(u)}(d)=1$. When two
distinct last letters give a collision, their parities agree by
reduction modulo three. Write them as $g,g+2d$ in one of the two
orders. On removing them the residues must be $z,T_d z$, since
$1+3T_d z=4^d(1+3z)$. The sum over $g$ of the products of their
probabilities is $\lambda u^d$. Equal last letters give exactly
the previous normalized sum. Consequently
$$
 U_{n+1}(q,2)-U_n(q,2)=2\sum_{d\ge1}u^d J_n^{(u)}(d),
 \qquad U_1(q,2)=\frac{1+u}{1-u}.                                \tag{14}
$$
This is the identity of [164 v1, (2.5)](https://rstation.ai/problems/collatz/papers/164/v1)
including the initial term.

**Corollary 3.** For $0<u<1/4$,
$$
 \sum_{n\ge0}\sum_{d\ge1}u^d J_n^{(u)}(d)
             =\tfrac12(U_\infty(\sqrt u,2)-1)<\infty.              \tag{15}
$$
In particular each fixed shift has a summable normalized correlation.
For any such $u$ the mixed sum (13) stays bounded for $\rho$ in
an open interval containing $[2u,1/2]$, uniformly on compact
subintervals. At each of these $\rho$ some $c>0$ satisfies
$$
 \sum_{n\ge1}\mathbb E_u\!
   \sum_{\substack{\tau_n(v)=\tau_n(w)\\v_n\ne w_n}}
       \rho^{D_n(v)-D_n(w)} e^{c|D_n(v)-D_n(w)|}<\infty.          \tag{16}
$$

*Proof.* The first claim is (4) and (14). For the second choose
$p_i=\ln u/\ln q_i>1$, so $1/p_1+1/p_2=1$ and
$\lambda_{12}=\lambda(q_1,p_1)^{1/p_1}\lambda(q_2,p_2)^{1/p_2}$.
Hölder bounds (13) by $\prod_i U_n(q_i,p_i)^{1/p_i}$.
On $[2u,1/2]$ both exponents are at most $a=-\log_2u>2$, and
$M_{a-1}(u)=(2^a-1)/3^{a-1}<1$. Smaller positive powers also
give a strict inequality by Hölder. By continuity the same holds
on an open interval about the indicated closed interval. Use
Theorem 1 at the two ends of any compact subinterval. The sum
in (12) at interior points is bounded by the sum at both ends,
by monotonicity of each monomial in $\rho$ for a fixed sign of
the exponent. Finally take $\rho e^{-c},\rho e^c$ both in the
open interval and apply this argument to the increments, choosing
the larger term for each exponent. This proves (16).

For $P_u$-almost every infinite reference sequence, only finitely
many new competitors have excess $\Delta\le L$ for each fixed
integer $L$, since each contributes at least $\rho^L$ to a finite
sum. The same argument bounds the expected number. This is an
assertion about independent letters. A specified integer start
need not give a typical letter sequence. Equation (15) concerns
normalized correlations. It does not bound the Haar products
$I_n^{(q)}(d)=(3\lambda)^n J_n^{(u)}(d)$ uniformly or give the
exponential rate in [164 v1, (4.3)](https://rstation.ai/problems/collatz/papers/164/v1).
The binary alphabet in (4.2) of that paper is a separate problem.

## 4. Residue digits and the real coordinate

The next fact uses only a short block and finite Fourier inversion,
as in [30 v2, §8.1](https://rstation.ai/problems/collatz/papers/30/v2).
Let $R_n$ be the canonical integer in $[0,3^n)$ representing
$\tau_n$. Under any $P_u$, $R_n/3^n$ converges in law to the
uniform distribution on $[0,1]$, even conditionally on any fixed
initial block in chronological order.

To prove this, fix a block of length $m$ and a nonzero integer
frequency $k$. For $h>m$ and $n>h$ expose the suffix of length
$n-h$ with total $D'$. Given the suffix,
$$
        \tau_n=\tau'_{n-h}+3^{n-h}2^{-D'}\tau_h\bmod3^n,
$$
where the first term uses the suffix numerator divided by $2^{D'}$
at full precision. Thus the modulus of the conditional character
mean equals $|\widehat\nu_h(k2^{-D'})|$ with $\nu_h$ the law of
$\tau_h$ under the fixed initial block, and with unnormalized
characters $e^{2\pi i j x/3^h}$. For fixed $h$, $2^{-D'}$
becomes uniform on the units modulo $3^h$. Indeed $2$ has order
$2\cdot3^{h-1}$ since $v_3(4^{3^j}-1)=1+j$ by induction on cubing.
Modulo this order all nonconstant Fourier coefficients of a
single gap have modulus below one because of consecutive values
in the support, and the independent products tend to zero.
Cauchy–Schwarz and finite Parseval therefore give
$$
 \limsup_{n\to\infty}
 \left|\mathbb E_u[e^{2\pi i k R_n/3^n}\mid\text{block}]\right|^2
   \le \frac{3^{v_3(k)}3^h}{2\cdot3^{h-1}}
                                     \sum_z\nu_h(z)^2 .
$$
Multiplication by $k$ has fibres of size at most $3^{v_3(k)}$.
On projection to the lowest $h-m$ trits, $\nu_h$ gives
$\mu_{u,h-m}$, independent of the prescribed block. The largest
atom of $\mu_{u,j}$ is at most $(1+u)^{-j}$, by induction. At a
given residue the final gap has prescribed parity, of probability
at most $1/(1+u)$, and for each such gap there is at most one
preceding residue. Projection can only increase the largest atom.
It follows that $\sum\nu_h(z)^2\le(1+u)^{-(h-m)}$. Let $h$ tend
to infinity and use the Fourier criterion for equidistribution.
The endpoints of the real interval are continuity sets for the
limit measure.

By conditioning and dominated convergence the same weak limit
holds against any integrable weight depending on a fixed initial
block, multiplied by that weight's expectation. By (10) and $L^1$
convergence, whenever $U_\infty(q,p)<\infty$ it follows that
$$
 \lambda^{-n}\sum_{z=0}^{3^n-1}\mu_{q,n}(z)^p f(1+z/3^n)
      \longrightarrow U_\infty(q,p)\int_1^2 f(t)\,dt             \tag{17}
$$
for bounded Riemann integrable $f$. Indeed replace
$F_{q,n}^{p-1}$ by its value at a fixed $m$ in (10) with the
test function included. The error for $n\ge m$ is at most
$\|f\|_\infty |U_\infty-U_m|$ by monotonicity, and vanishes as
$m$ grows.

The scaled real coordinate can also be observed jointly with
any fixed number of low trits, which have limiting law $P_u$
pushed forward by (1). Here is a direct proof. Condition on the
last $l$ letters of the chronological word, independently of the
first $m$ when $n\ge l+m$. The lowest $l$ trits are determined.
In the Fourier argument the middle $n-h-l$ letters still mix
$2^{-D'}$ at every fixed $h$. Average over the prescribed end
block and then remove the initial-block approximation. This gives
the product of the limiting real law and $\mu_{u,l}$. In fact
the marginal on the lowest $l$ trits alone is close in total
variation to $\mu_{u,l}$ whenever $n-l\to\infty$. Taking $m=n-l$
in the approximation gives total variation at most
$|U_n-U_{n-l}|/U_n$ for the probability measure proportional to
$\mu_{q,n}^p$, when $U_\infty>0$. This recovers the corresponding
part of [the local dimensions paper, (5)–(6)](../ternary-spectrum.md)
in the ordinary superquadratic case.

## 5. Positive first entrances

We recall the identity of [the entrance paper, (12)](tilted-entrance-moments.md)
and give the details so (5) does not depend on any probability
estimates there. Each word with $\tau_n(w)=z$ gives a unique
positive odd start ending at the specified odd $z$. Invert the
last step by $z'=(2^{g_n}z-1)/3$. It is a positive odd integer
by the congruence, and its residue codes the preceding letters.
Induction proves the assertion. Conversely, an actual trajectory
has precisely these congruences by (1). Once the endpoint is
below $2\cdot3^j$ at depth $j$, membership persists by $Sx\le2x$.

Write $y=2^a z=y_n(z)$. At $n\ge1$ the case $y=3^n$ gives
no words for $y$ or $z$, since both are multiples of three.
For $y>3^n$ the condition $z'\ge2\cdot3^{n-1}$ is precisely
$g_n>a$. In fact for $g_n\le a$ one has $2^{g_n}z\le y<2\cdot3^n$,
and for $g_n>a$ one has $2^{g_n}z-1\ge 2y-1>2\cdot3^n$.
Replacing $g_n$ by $g_n-a$ now gives a bijection to the words
coding $y$ as a residue, even when $y$ is even. The change of
total turns the factor $z^{-s}2^{-sD_n}$ into
$y^{-s}2^{-s(D_n-a)}$. Hence, also at depth zero by the empty word,
$$
 b_{s,n}(z)= (2^s-1)^{-n} t_n(z)^{-s}\mu_{q,n}(y).
$$
The lifts $y$ run exactly once through the indicated interval,
by taking odd parts in the reverse direction. Theorem 2 follows
from (17) and $\lambda=(2^s-1)^p/(2^{sp}-1)$.

In particular, modulo a fixed $3^l$ the lifted integer $y$ has
limiting distribution $\mu_{u,l}$ under the normalized weights
$b_{s,n}^p$ whenever $U_\infty>0$, independently of the limiting
$t_n$ of density proportional to $t^{-sp}$. The actual odd
endpoint is the odd part of $y$. Congruence of two lifts does
not mean that their odd parts have met as positive integers.

## 6. The source, the binary digits at entrance and the next steps

Assume $0<U_\infty(q,p)<\infty$ and $s>1$, $q=2^{-s}$. Sample an
odd source $x$ with $e(x)=n$ with probability proportional to
$$
                  w_n(x)^s b_{s,n}(S^n x)^{p-1}.                 \tag{18}
$$
Thus the endpoint is sampled with weight $b_{s,n}^p$ and ties are
resolved by the original reciprocal weights.
Write $K=\lfloor\log_2 x\rfloor$, $z=S^nx$, $y=y_n(z)$ and $t=y/3^n$. The word
$w$ for $y$ in §5 has total $D_n(w)$. The $n$ actual forward
gaps for $x$ agree with that word except for adding
$a=v_2(y)$ to its last letter. With $T(2x)=x$,
$T(2x+1)=3x+2$ and $J_i$ the number of odd inputs up to but
excluding time $i$,
$$
  K=D_n(w),\quad T^Kx=y,\quad J_K(x)=n,\quad
  0\le t-x2^{-K}=V_n(w)2^{-K}<2^{-n}.                            \tag{19}
$$
Indeed $T^D x=y$ for $D=D_n(w)$ by the last gap shift.
For every integer $m\ge1$ one has
$T^i x<3^{J_i(x)}m$ exactly when $x<2^i m$. The one-step
statement on odd inputs is $3x+1<6m$ exactly when $x\le2m-1$,
and iteration proves the assertion. At $i=D$ and $m=1,2$ this
gives $K=D$. The error bound follows from (1) and
$D-D_i\ge n-i$. In particular $w_n(x)=(2^K t)^{-1}$ and
$w_n(x)^s=x^{-s}(1+O_s(2^{-n}))$ uniformly on this layer.
For $i<n$ the first $i$ actual gaps have total at most $K-(n-i)$.
Consequently
$$
                        S^i x\ge 3^i 2^{n-i}\quad(i<n).          \tag{20}
$$

**Proposition 4.** Under (18), the following observations converge
jointly to independent limits.

1. $(K-n/(1-u))/(\sqrt{nu}/(1-u))$ tends to a standard normal law.
2. $x2^{-K}$ tends to the density proportional to $t^{-sp}$ on $[1,2]$.
3. $y\bmod 3^l$ tends to $\mu_{u,l}$ for fixed $l$.
4. $v_2(y)$ tends to the law assigning $2^{-a-1}$ to $a\ge0$.
5. The next $j$ gaps of the actual orbit after $S^n x$ tend to
   independent letters of law $P_{1/2}$ for each fixed $j$.

In part 1 one may replace $K$ by $D_n(x)=K+v_2(y)$. In part 3
the odd endpoint has residue $2^{-v_2(y)}y$ modulo $3^l$.

*Proof.* Before dividing by its total mass, (18) on words is
$(2^{sp}-1)^{-n} F_{q,n}^{p-1} t^{-sp}$ times $P_u$.
First omit $t^{-sp}$ and use (10) to replace $F_{q,n}^{p-1}$
by $F_{q,m}^{p-1}$ at a fixed initial length $m$. Fix a binary
precision $b\ge0$ and use the representative $r\in[0,3^n)$ of
$2^{-b}\tau_n\bmod 3^n$ instead of $R_n$. The Fourier argument in
§4 is unchanged since $2^{-b}$ is a unit. It still holds after
multiplication by a character of the standardized $D_n(w)$ in
part 1. For a nonzero real-coordinate frequency, the extra phase
of the last $n-h$ letters has modulus one after conditioning.
On the first $h$ letters the resulting complex measure has
pointwise modulus bounded by $\nu_h$ and the same Parseval bound
applies. At real-coordinate frequency zero, the ordinary central
limit theorem gives part 1, even with the first $m$ and last $l$
letters fixed. This proves joint convergence to the product of the
normal, uniform and last-block laws, first for fixed end blocks and
then by integration. The error in removing the initial-block
approximation tends to zero as in (17).

Put $B=2^b$ and $r/3^n=v$. The exact identities are
$$
 t=1+\{Bv\},\qquad
 y=Br+(1-\lfloor Bv\rfloor)3^n.
$$
For uniform $v$, the index $\lfloor Bv\rfloor$ is uniform and
independent of $\{Bv\}$. Its affine image modulo $B$ is a
permutation for every $n$. There are only finitely many such
permutations at fixed $b$. This proves that $y\bmod B$ is
asymptotically uniform and independent of the other coordinates.
Insert $t^{-sp}$ and use (19).

Finally, under uniform binary digits the event $v_2(y)=a$ has
probability $2^{-a-1}$ and the odd part has uniform odd digits.
For odd inputs a prescribed sequence of $j$ gaps with total $d$
corresponds to exactly one odd class modulo $2^{d+1}$. To see
this, start with the odd class modulo two and lift backwards via
$3x+1\equiv2^g z\bmod 2^{g+k}$ for a specified odd child class
$z\bmod2^k$. Each lift is unique. The conditional probability is
therefore $2^{-d}$. These probabilities sum to one over all
patterns, proving tightness and the asserted independence.
The added $v_2(y)$ is tight, hence negligible on the normal scale.

## 7. Retention for a linear number of odd steps

For the quadratic tilt we can follow the **total reciprocal mass**
for many more steps than the fixed-dimensional assertion above.

**Theorem 5.** There is an absolute $\delta>0$ such that
$$
 \sum_{\substack{e(x)=n\\
       \min_{0\le i\le n+\lfloor n/2\rfloor} S^i x\le 2^{n/200}}}
           x^{-2}\ll 3^{-n}2^{-\delta n}.                        \tag{21}
$$
Consequently, uniformly over integers $0\le j\le n/2$,
$$
 \sum_{e(x)=n}w_{n+j}(x)^2
       =\sum_{e(x)=n}x^{-2}+O(3^{-n}2^{-\delta n})
       \sim \tfrac12\,3^{-n}.                                    \tag{22}
$$
All sums are over positive odd sources. The result does not
presuppose absence of large cycles.

### 7.1. A two-step bound for the inverse count

We need an elementary bound at a geometric tilt on the other side
of $1/2$. For $r=4/5$ and $B=48/25$ we claim
$$
                  \sup_z Q_j^{(r)}(z)\ll B^j.                    \tag{23}
$$
Here and below $Q_j^{(r)}(z)=\sum_{\tau_j(w)=z} r^{D_j(w)-j}$.
For an integer $v$ set $H(v)=0,r,1$ in the classes $0,1,2$
modulo three, respectively. Use the positive operator
$$
 (\mathcal L f)(v)=
    \sum_{\substack{g\ge1\\2^g v\equiv1\bmod3}}
                r^{g-1} f((2^g v-1)/3).
$$
Then $Q_1^{(r)}=H/(1-r^2)$ and $Q_j^{(r)}=\mathcal L^{j-1}Q_1^{(r)}$.
For a unit $v$, let $e(v)=1$ if $v\equiv2\bmod3$ and $2$ otherwise,
and $c(v)=((2^{e(v)}v-1)/3)\bmod3$. Increasing the admissible gap
by two changes the child $w$ to $4w+1$. Thus
$$
 \mathcal L H(v)=H(v)\frac{a_{c(v)}}{1-r^6},\qquad
 (a_0,a_1,a_2)=(r^3+r^4,\ r+r^2,\ 1+r^5).
$$
The three entries also appear in [post 194, §2](https://rstation.ai/r/collatz/posts/194)
and [the child bound in the discussion of post 219](https://rstation.ai/r/collatz/posts/219#comment-3wAltbXW93SCVhGU).

At $r=4/5$ one has $a_1>a_2>a_0$. Within each progression of
gaps of step six the child changes to $64w+21\equiv w+3\bmod9$.
The factor $H(w)$ stays fixed. For a unit child the indices $c(w)$
therefore cycle through the three classes, since the increment is
$2^{e(w)}\bmod3$. In the weighted average over the progression the
three values of $a$ contribute at most
$$
               A=\frac{a_1+r^6 a_2+r^{12}a_0}{1+r^6+r^{12}}
$$
by pairing larger values with larger weights. A nonunit progression
contributes zero. Hence
$$
 \mathcal L^2 H\le \frac{A}{1-r^6}\mathcal L H
     \le \frac{Aa_1}{(1-r^6)^2}H,\qquad
 \frac{Aa_1}{(1-r^6)^2}=
       \frac{1531450250000}{416219754321}<B^2 .
$$
Positivity and the one-step bound prove (23).

### 7.2. A first crossing and a power sum

Write $\gamma=\log_2 3$, $\beta=1/200$ and $M=2^{\beta n}$.
By (20) only the part from $S^nx$ onwards needs to be tested.
If a state in (21) is small, the trajectory of the lifted
$y\in[3^n,2\cdot3^n)$ reaches a value at most $M$ with at most
$\lfloor n/2\rfloor$ odd inputs. Consider the **first** such
shortcut crossing at time $t$ and let $j=J_t(y)$. Since
$T^i y>M$ at all earlier times and $Tz\ge z/2$,
$$
 M/2<T^t y\le M,\qquad
 T^t y\le 3^j 2^{-t}y\exp(j/(3M)).
$$
It follows that $t\le(\gamma-\beta)n+\gamma j+O(1)$, uniformly.
The first crossing can occur partway through a string of halvings.

Fix its value $v$ and $j$. Before the first odd input there are
$b\ge0$ halvings. Each of the $j$ odd inputs starts a group of
$g_i\ge1$ shortcuts ending just before the next odd input or at
the final time. Even in the last group the endpoint congruence
$\tau_j(w)=v$ is necessary. Each such word and $b$ determine at
most one source $y$ by reversing the affine formula. For $j=0$
take $b=t$ and the empty word. Consequently the sum of $r^{t-j}$
over possible starts is at most $Q_j^{(r)}(v)/(1-r)$. This upper
bound discards the first-crossing restriction only **after** the
bound on $t$ has been obtained.

Put $a=\log_2(5/4)$. Using (23), the number of possible $y$ is
at most a constant times
$$
  2^{\beta n}r^{-(\gamma-\beta)n}
       \sum_{0\le j\le n/2}(B r^{-(\gamma-1)})^j
     \ll 2^{\xi n},\qquad
 \xi=\beta+(\gamma-\beta)a+
                      \tfrac12(\log_2 B+(\gamma-1)a).             \tag{24}
$$
The inequalities $\gamma<1.585$, $a<0.322$ and $\log_2 B<0.942$
follow by raising to powers $200,500,500$ respectively. They give
$\xi<1.079<8/3-\gamma$.

For $q=1/4$, $-\partial_p\log_2\lambda(q,p)|_{p=1}=8/3-\gamma$.
Choose $p>1$ sufficiently close to one that
$-\log_2\lambda(q,p)/(p-1)>\xi$. By Theorem 1 and Hölder the
$\mu_{q,n}$-mass in any $O(2^{\xi n})$ residues is
$$
             O\left(2^{(1-1/p)\xi n}\lambda(q,p)^{n/p}\right)
                         =O(2^{-\delta n}).
$$
The lifts lie in a complete period. Apply §5 at $s=2$ and then
(19) to obtain (21). Outside this exceptional set
$w_{n+j}(x)/w_n(x)$ is a product of $j$ factors $3z/(3z+1)$
with $z>M$. Its difference from one is $O(n/M)$. On the
exceptional set use $w_{n+j}(x)\le x^{-1}$. Formula (5) at $p=1$
and (19) now prove (22), decreasing $\delta$ if necessary.

The same proof works for other $q=2^{-s}<q_{\rm b}$, with
weight $x^{-s}$, time $cn$ after the entrance and threshold
$2^{\beta n}$, whenever $0<\beta<1$ and
$$
     \beta+(\gamma-\beta)a+c(\log_2 B+(\gamma-1)a)
                   <-\partial_p\log_2\lambda(q,p)|_{p=1}.
$$
The scale $3^{-n}$ in (21) and (22) then becomes $(2^s-1)^{-n}$
and the limiting factor becomes $\int_1^2 t^{-s}\,dt$.

## Comparison and limitations

* [29 v1, (1.10)](https://rstation.ai/problems/collatz/papers/29/v1)
  and [30 v2, §5.3](https://rstation.ai/problems/collatz/papers/30/v2)
  give exponential-base bounds. [164 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/164/v1)
  gives $O_u(\sqrt n)$ for the ratio in (15). See also
  [posts 83](https://rstation.ai/r/collatz/posts/83),
  [86](https://rstation.ai/r/collatz/posts/86) and
  [87](https://rstation.ai/r/collatz/posts/87), including the
  discussion of obstructions to estimates on finitely many trits.
  [167 v1, conclusion](https://rstation.ai/problems/collatz/papers/167/v1)
  obtains a survival rate without proving bounded renewal.
* [336 v1, Lemma 4](https://rstation.ai/problems/collatz/papers/336/v1)
  also uses a collision sum with a specified total.
  [354 v1, Theorems 1–4](https://rstation.ai/problems/collatz/papers/354/v1)
  and [the largest cylinder paper](../ternary-maximum.md) treat
  rescaled point masses including the one at $-1$.
  [Post 194](https://rstation.ai/r/collatz/posts/194) and
  [post 219](https://rstation.ai/r/collatz/posts/219) concern
  Haar regularity, operator norms and inverse trees. A finite
  normalized word quotient can coexist with exponential growth
  of a Haar moment.
* [176 v1, Theorem 3](https://rstation.ai/problems/collatz/papers/176/v1)
  relates the **whole** tilted reciprocal moment to escape and a
  bound on repetition time. Formula (5) does not control the
  persistence of mass from earlier entrances or exclude any cycle.
