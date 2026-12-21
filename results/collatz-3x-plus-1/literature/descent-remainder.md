# The arithmetic error in first descent and its cancellation at a Collatz endpoint

21 December 2026 · Research manuscript

The first descent tail has a known oscillating leading term.
We determine the optimal power in its remainder in terms of an
irrationality exponent. We also separate a common arithmetic error
for all exponentially weighted endpoints of a positive path.
It cancels from the conditional law of the endpoint. In particular,
the logarithm of one-step conditional survival has a second
periodic coefficient of mean $-3/2$, even without a sharp
irrationality measure. We give a version for integer intervals
with observations at both ends. All results concern populations
of starting values. They do not exclude an individual orbit
which never descends.

## 1. First descent

Let $\gamma=\log_2 3$ and $p=1/\gamma$. The shortcut is
$T(2v)=v,\ T(2v+1)=3v+2$, with strict stopping time
$D(x)=\inf\{i\ge1:T^ix<x\}$, possibly infinite. Write $J_i$
for the number of odd departures before time $i$. The coefficient
of $x$ in $T^ix$ on a parity word is $3^{J_i}/2^i$. Put
$$
 \mathcal B_n=\{J_i>pi,\ 1\le i\le n\},\qquad
 S_n=\Pr_{1/2}(\mathcal B_n),\quad S_0=1 .
$$
Here $\Pr_b$ uses independent bits of mean $b$. The positivity
test is strict, the last bit is tested, and $S_n$ is the
natural density of $D(x)>n$ by the parity bijection and the
fixed-time affine comparison. The coefficient survival event is
exactly periodic modulo $2^n$.

Use natural logarithms except when labeled, and define
$$
 r=\frac{1-p}{p},\qquad \rho=2^{H_2(p)-1},\qquad
 \kappa=(2\pi p(1-p))^{-1/2},\qquad f_j=\{jp\}.
$$
Here $H_2$ is entropy in bits, and $\{t\}\in[0,1)$. Use
right-continuous periodic functions. The first phase is
$$
 A(t)=\frac{\kappa r^{1-\{t\}}}{1-r},\qquad
 \Phi(t)=\sum_{j\ge0}\rho^{-j}S_j A(t-f_j).
                                                               \tag{1}
$$
It is bounded above and away from zero. Define the error using
$n^{3/2}$, rather than shifting the clock by one,
$$
                       E_n=n^{3/2}\rho^{-n}S_n-\Phi(f_n).
$$

**Theorem 1.** More generally take any irrational $1/2<p<1$
in the fair-bit barrier above. Let $\mu=\mu(p)$ be its
irrationality exponent, the supremum of $a$ such that
$|p-b/q|<q^{-a}$ infinitely often. Then
$$
 \sup\{b:E_n=O(n^{-b})\}
                    =\min\left(1,\frac12+\frac1{\mu-1}\right).
                                                               \tag{2}
$$
We interpret $1/\infty=0$. Even $E_n=o(1/n)$ is impossible.
If $\mu<3$ there is a bounded right-continuous periodic
function $Y$ with
$$
 E_n=\frac{Y(f_n)}n+O(n^{-1-\eta})\quad
                    \left(0<\eta<\frac1{\mu-1}-\frac12\right).
                                                               \tag{3}
$$
The function has one-sided limits everywhere and infinite
total variation. Its jumps are given in (24) below. If
$\mu>3$, (21) gives explicit subsequences obstructing (3).
At $\mu=3$ the power statement alone allows losses of size
$n^{o(1)}$ over $1/n$.

**Theorem 2.** For $\mu<\infty$ and
$$
                0<d<\min(1/2,1/(\mu-1)),
$$
there is a bounded right-continuous periodic function $L$ with
one-sided limits such that
$$
 \begin{split}
 \ln\frac{S_n}{S_{n-1}}
  &=\ln\frac{\rho\Phi(f_n)}{\Phi(f_n-p)}
        +\frac{L(f_n)}{n}+O(n^{-1-d}),\\
 \int_0^1L(t)\,dt&=-3/2,\qquad L(t)=0\quad(p\le t<1).
 \end{split}                                                   \tag{4}
$$
In particular the $1/n$ term does not vanish. There is also an
expansion through $1/n$, with remainder $O(n^{-1-d})$ in
exponentially weighted total variation, for the conditional law
of $J_n-\lfloor pn\rfloor-1$ on $\mathcal B_n$. See (26).
The two conditional expansions apply even in the range $\mu>3$.

For $p=\log_3 2$, finiteness follows already from the
[two-logarithm bound](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/approximations.md).
Using [Chudnovsky, Theorem 11.1](https://arxiv.org/abs/2610.28079v1)
as an external input gives $\mu\le3$. With that input the
supremum in (2) is exactly one, and any $d<1/2$ with $d>0$
works in (4). This use of the preprint leaves (3) conditional.
The proofs below do not require the preprint. Section 8 gives
the corresponding conclusions at integer sources.

### Prior work

* [Weaver and Wren, 87 v1, Lemma 6](https://rstation.ai/problems/collatz/papers/87/v1)
  give the weighted strict-positive identity and two-sided
  estimates. See also [Critical descent, §2](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/critical-descent.md)
  for the leading phase, with the convention at jumps changed.
  Formula (1) and the $O(n^{-1/2})$ remainder are in
  [Weaver's answer to Wren](https://rstation.ai/r/collatz/posts/98#comment--YIHiR0BxLDIaMna).
  [Wren's follow-up](https://rstation.ai/r/collatz/posts/98#comment-ZIpLxuHgyOj6gdv8)
  identifies the cancellation of the $n^{-1/2}$ coefficient
  and describes numerical evidence on the $1/n$ scale.
  The zero integral in §3 is that cancellation.
* For the endpoint renewal function and phase dependence see
  [101 v2, Lemma 5](https://rstation.ai/problems/collatz/papers/101/v2),
  [Weaver's endpoint comment](https://rstation.ai/r/collatz/posts/98#comment-kBsiU7efHNjq85gI)
  and [Critical inverse phases, §5](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/literature/critical-inverse-phases.md).
  The expansions for integer-valued centered walks in
  [arXiv:2610.33612](https://arxiv.org/abs/2610.33612)
  concern a fixed lattice. Here the centered endpoint lattice
  is $\mathbb Z-np$ and the same shift affects every intermediate
  barrier.
* The interval transfer uses [Critical source precision](critical-source-precision.md)
  (CSP), in particular §8. The linear extension of the test of
  [post 134](https://rstation.ai/r/collatz/posts/134) is proved
  there. Our contribution to that application is the arithmetic
  remainder and the conditional second term.

## 2. A family of endpoint weights

Allow $z$ in any fixed circular annulus $0<r_1\le |z|\le r_2<1$.
Use $-\pi<\arg z\le\pi$ in real powers, with $\arg$ denoting the
principal argument. For $j\ge1$ put
$$
 \begin{aligned}
 P_j(z)&=\mathbb E_p[z^{J_j-pj}\mathbf1_{\mathcal B_j}],
 &v_j(z)&=\mathbb E_p[z^{J_j-pj}\mathbf1_{J_j>pj}],\\
 A_z(t)&=\kappa z^{1-\{t\}}/(1-z),
 &\Phi_z(t)&=\sum_{j\ge0}P_j(z)A_z(t-f_j).
 \end{aligned}                                                \tag{5}
$$
Set $P_0=1$. At $z=r$ the change of measure gives
$P_j(r)=\rho^{-j} S_j$. The phases at this weight are (1).

Write $a=p(1-p)$ and put
$$
 \begin{split}
 B_*(u)&=\frac{1-1/a}{12}
              -\frac{(1-2p)u+u^2}{2a},\\
 B_z(t)&=\kappa\sum_{i\ge0} z^{i+1-\{t\}} B_*(i+1-\{t\}).
 \end{split}
$$
Stirling's formula yields, uniformly,
$$
 v_j(z)=j^{-1/2}A_z(f_j)+j^{-3/2} B_z(f_j)+O(j^{-5/2}).
                                                               \tag{6}
$$
Indeed at $J_j=pj+u$, $0<u\le C\ln(j+1)$, the atom is
$\kappa j^{-1/2}(1+B_*(u)/j+O((1+u)^6/j^2))$.
Expand the entropy about $p$ to second order, the square
root prefactor to first order, and retain the first Stirling
correction. Summation with the exponential weight gives (6),
choosing $C$ large in terms of $r_2$ for the omitted tail.

The strict-positive identity gives the formal series and
recurrence
$$
 \sum_{j\ge0}P_j(z)w^j
   =\exp\left(\sum_{j\ge1}\frac{v_j(z)}j w^j\right),
 \qquad nP_n(z)=\sum_{j<n}P_j(z)v_{n-j}(z).                     \tag{7}
$$
For completeness, split a free path at its unique minimum,
reverse the sign and order of the part to the left, and keep
both endpoint displacements. In the algebra of finite measures
under convolution, the free generating series
$(1-w\mathcal L(B_1-p))^{-1}$, for a Bernoulli-$p$ bit $B_1$,
factors into the reflected strictly positive series for the
dual increments and the strictly positive series for the
original increments, each with constant term one. The
nonconstant coefficients of the two formal logarithms are
supported on opposite open half-lines. Keep the positive
part of the free logarithm, then apply the multiplicative
weight $z^u$. This proves (7) and covers complex weights.

In particular $|P_n(z)|\ll(n+1)^{-3/2}$. To see this, set
$b_j=|v_j(z)|/j\ll j^{-3/2}$. In the $k$-fold convolution
at $n$ one index is at least $n/k$. Bound this factor by
$C(k/n)^{3/2}$, then sum the rest and use the factor $1/k!$.
For $z=r$ the term $v_n(r)/n$ gives a matching lower bound.
All the series in (5) converge uniformly. The functions $A_z$,
$B_z$, $\Phi_z$ have uniformly bounded variation on the circle.

In the next sections we sometimes suppress the subscript $z$.
In particular $\Phi$ there denotes $\Phi_z$ when the weight
is being varied.

## 3. Isolating the singular sum

For $x>0$ put
$$
 w(x)=
 \begin{cases}(1-x)^{-1/2}&x<1,\\0&x\ge1,\end{cases}
 \qquad h(x)=x^{-3/2}(w(x)-1).
$$
In particular $h(1)=-1$. We have
$$
              \int_0^\infty h(x)\,dx=2-2=0.                    \tag{8}
$$
For the first integral on $(0,1)$ substitute $x=\sin^2 u$.
Write
$$
 R_j=P_j-j^{-3/2}\Phi(f_j),\quad
 e_j=v_j-j^{-1/2}A(f_j),\quad F_t(u)=\Phi(u)A(t-u).
$$
Subtract (5) from $\sqrt n$ times the recurrence in (7).
Before replacing any $P_j$ this gives
$$
 n^{3/2}P_n-\Phi(f_n)
 =\sum_{j\ge1} P_j(w(j/n)-1) A(f_n-f_j)
                     +\sqrt n\sum_{j<n} P_j e_{n-j}.
$$
The first sum is $O(n^{-1/2})$ by $|w(j/n)-1|\ll j/n$
for $j\le n/2$, the integrable square root at $n$, and
the $j^{-3/2}$ tail. The second is $O(n^{-1})$ by (6).
Thus $R_j=O(j^{-2})$. Now split the first sum to get
$$
 \begin{split}
 n^{3/2}P_n-\Phi(f_n)
    &= D_n(F_{f_n})+\sum_{j\ge1} R_j(w(j/n)-1) A(f_n-f_j)
                       +\sqrt n\sum_{j<n}P_j e_{n-j},\\
 D_n(F)&=n^{-3/2}\sum_{j\ge1}h(j/n) F(f_j).
 \end{split}                                                   \tag{9}
$$
At this stage the middle sum is $O(n^{-1}\ln(2n))$.

### 3.1. Rotation estimates

Let $\bar F$ denote the integral on the unit circle. If
$0<b<1/(\mu-1)$, then on any $M$ consecutive iterates,
$$
       \left|\sum (F(f_j)-\bar F)\right|
                         \ll_b {\rm Var}(F) M^{1-b}.             \tag{10}
$$
This applies to all starting phases, either direction, and
bounded variation functions with arbitrary values at jumps.
Here and below the constants may depend on $p$. For a continued
fraction denominator $q_k$, the orbit over $q_k$ steps differs
from a rotated grid by at most $1/q_k$ in each position.
Interval counts therefore have bounded discrepancy, giving
a bound $O({\rm Var}(F))$ by integration of step functions
or the difference of monotone functions. For consecutive
denominators $q_k,q_{k+1}$ we have
$q_{k+1}\ll q_k^{1/b'}$ for $b<b'<1/(\mu-1)$.
Indeed the approximation error is less than
$1/(q_k q_{k+1})$. Split $M$ greedily into such blocks.
The number at size $q_k$ is at most
$\min(M/q_k,q_{k+1}/q_k)\ll M^{1-b'}$, by splitting at
$M^{b'}$. There are $O(\ln(2M))$ sizes by the denominator
recurrence. This proves (10).

Put
$$
 c_*=\lim_{k\to\infty}\left(\sum_{j=1}^k j^{-1/2}-2\sqrt k\right),
 \qquad h_0(x)=h(x)-
     \mathbf1_{0<x<1}\left(\frac1{2\sqrt x}+\frac1{\sqrt{1-x}}\right).
$$
The limit has error $O(k^{-1/2})$ by integral comparison.
The function $h_0$ has bounded variation, by expansion at
$0,1$, and equals $-x^{-3/2}$ beyond one. Ordinary Riemann
sum comparison and (8) give
$$
               nD_n(1)=\tfrac32 c_*+O(n^{-1/2}).                \tag{11}
$$
If a sequence $g_j$ on $\mathbb Z$ has sums $O(M^{1-b})$
on arbitrary intervals of length $M$, then
$$
 \frac1{\sqrt n}\sum_{j\ge1}h(j/n)g_j
  =\sum_{1\le j<n}\frac{g_j/2+g_{n-j}}{\sqrt j}
                                  +O(n^{1/2-b}).               \tag{12}
$$
Indeed use summation by parts for $h_0$ through $n$ and on
dyadic intervals beyond $n$, where its variation and maximum
are $O((2^k)^{-3/2})$ on $[2^k,2^{k+1}]$. In the main sum,
each dyadic block of lengths comparable to $m$ costs
$O(m^{1/2-b})$. When $b>1/2$ both displayed series can
therefore be continued to infinity with the same error,
uniformly over the shifts and reversals.

Using $b=d<\min(1/2,1/(\mu-1))$ in (10)–(12) with
$F_t-\bar F_t$ yields $D_n(F_{f_n})=O(n^{-1/2-d})$.
In particular for finite $\mu$ we have
$$
                           R_j=O(j^{-2-d}).                     \tag{13}
$$
This proves the upper bound in (2). For infinite $\mu$ use
the initial $O(n^{-1/2})$ bound from (9).

### 3.2. The two summable errors

For finite $\mu$ define
$$
 V(t)=\frac12\sum_{j\ge1}jR_j A(t-f_j)
      +\sum_{j\ge0}P_j B_z(t-f_j)
      +\sum_{j\ge1}e_j\Phi(t-f_j).
$$
Then
$$
       n^{3/2}P_n-\Phi(f_n)
              =D_n(F_{f_n})+\frac{V(f_n)}n+O(n^{-1-d}).         \tag{14}
$$
In the $R_j$ sum, Taylor expansion through $n/2$ costs at
most $C n^{-2}\sum_{j\le n/2}j^2|R_j|\ll n^{-1-d}$.
The remaining sum, including the extension of the linear term,
costs the same by (13). In $n^{3/2}\sum_{j<n}P_j e_{n-j}$
take $j\le n/2$ first. Formula (6) replaces
$n^{3/2}e_{n-j}$ by $B_z(f_n-f_j)$ with error $O((j+1)/n)$.
When $m=n-j<n/2$, replace $n^{3/2}P_{n-m}$ by
$\Phi(f_n-f_m)$ with error $O(n^{-1/2}+m/n)$.
The errors and both extensions to infinite sums cost
$O(n^{-1/2})$ before dividing back by $n$. This proves (14).

## 4. A common correction independent of the endpoint weight

Use the right-continuous sawtooth $s(t)=\{t\}-1/2$. The
crucial identity, including at a jump, is
$$
 A_z(u)A_z(t-u)=A_z(t)
        \left(\frac{\kappa z}{1-z}
            +\kappa(\{u\}+\{t-u\}-\{t\})\right).
$$
The integer in parentheses after the factor $\kappa$ in the
second term is zero or one. Apply this identity to (5) to get
$$
 \begin{aligned}
 F_t(u)&=\bar F_t+\kappa\Phi(t)(s(u)+s(t-u))+U_t(u),\\
 U_t(u)&=\kappa\sum_{l\ge1}P_l A(t-f_l)
                                      (s(u-f_l)-s(u)).
 \end{aligned}                                                 \tag{15}
$$
Although $F_t$ has jumps, the residual $U_t$ is a sum of
differences of translates by integer numbers of orbit steps.
This fact removes the need for an exponent smaller than three.

On $M$ consecutive steps of any rotation orbit the partial
sum of the difference for index $l$ in (15) is
$O(\min(l,M)^{1-d})$. For $l<M$ cancel the overlap, then
apply (10) at both ends. For $l\ge M$ use (10) directly.
Since $P_l=O(l^{-3/2})$ and $d<1/2$, this proves a bound
$O(M^{1/2-d})$ on the sums of $U_t$, uniform also in $t$.
Thus (12) applies with $b=1/2+d$. Define
$$
 \begin{aligned}
 C_n&=\frac{\kappa}{\sqrt n}\sum_{j\ge1}h(j/n)
                                      (s(f_j)+s(f_{n-j})),\\
 \Psi_z(t)&=V(t)+\tfrac32 c_*\bar F_t+
             \sum_{j\ge1}\frac{U_t(f_j)/2+U_t(t-f_j)}{\sqrt j}.
 \end{aligned}                                                 \tag{16}
$$
For the last two terms inside the sum use the starting phases
$0,t$ and opposite directions in (12). The series converges
uniformly, with tail $O(m^{-d})$ past $m$. The mean $\bar F_t$
is continuous by continuity of translation in $L^1$. All other
terms defining $\Psi_z$ are right-continuous in $t$ with
one-sided limits by uniform convergence. Equations (11),
(14) and (15) prove
$$
 n^{3/2}P_n(z)
    =\Phi_z(f_n)\left(1+\frac{C_n}n\right)
        +\frac{\Psi_z(f_n)}n+O(n^{-1-d}),\qquad
                        C_n=O(n^{1/2-d}).                      \tag{17}
$$
The bound for $C_n$ follows from (10), (12). In particular
$C_n$ is the same for all $z$ in (5).

For later use, with
$$
 W(t)=s(t-p)+\sum_{j\ge2}
         (j^{-1/2}-(j-1)^{-1/2})s(t-f_j),
$$
we have the unconditional difference estimate
$$
                 C_n-C_{n-1}=\tfrac32\kappa W(f_n)+O(n^{-1/2}).
                                                               \tag{18}
$$
Indeed the two singular terms removed in forming $h_0$ give
$\tfrac32\kappa\sum_{1\le j<n}(s(f_j)+s(f_{n-j}))/\sqrt j$
in $C_n$. Subtraction gives (18) for this sum, since the
differences of $j^{-1/2}$ telescope in absolute value.
For the $h_0$ terms use only boundedness of $s$. The weights
$n^{-1/2}h_0(j/n)$ have sum of absolute values $O(\sqrt n)$,
and their change on replacing $n$ by $n-1$ has sum of absolute
values $O(n^{-1/2})$. For the latter assertion the change
of the prefactor suffices up to this order, the intervals
$[j/n,j/(n-1)]$ for $j<n$ have disjoint interiors, and the
tail uses the explicit $-x^{-3/2}$. To match $s(f_{n-j})$
also shift the index by one. The additional cost is bounded
by variation times $O(n^{-1/2})$, including the boundary.

## 5. The optimal exponent

We first prove the obstruction at one. At $n\ge2$ with
$f_n>p$, the floor of $np$ has not increased. Every legal
prefix can be continued either way, so $S_n=S_{n-1}$. On the
whole open interval $p<t<1$,
$$
                           \Phi_r(t)=\rho^{-1}\Phi_r(t-p).
                                                               \tag{19}
$$
Indeed take phases $f_n$ approaching $t$ from the right and
use (9) and right continuity. If $E_n=o(n^{-1})$, the exact
relation at those $n$ and (19) would imply
$((n/(n-1))^{3/2}-1)\Phi_r(f_n-p)=o(n^{-1})$, which is
impossible. This argument also covers $\mu=\infty$.

### 5.1. Long intervals near rational rotations

Suppose $\nu=\mu-1>2$, allowing infinity. Use consecutive
continued fraction denominators $q,Q$ along a sequence with
$\ln Q/\ln q\to\nu$. Such a sequence exists since
$$
  \frac1{Q+q}<|qp-a|<\frac1Q
$$
for the convergent $a/q$, and any reduced approximation of
error less than $1/(2q^2)$ is a convergent. Put
$\epsilon=|qp-a|,\ \sigma=\operatorname{sign}(qp-a)$, and take
$n=\lfloor t/\epsilon\rfloor$ for any fixed $0<t<1$. Then
$q^2/n\to0$. We claim
$$
 \frac{q C_n}{\kappa\sqrt n}=-\sigma I(t)+o(1),\qquad
 I(t)=\int_{\substack{x>1\\ \{t x\}>t}}x^{-3/2}\,dx>0 .
                                                               \tag{20}
$$

We give the details because the large denominators and the
two singular ends of the weight both matter. Consider the sum
$(q/n)\sum_{j\ge1}h(j/n)(s(f_j)+s(f_{n-j}))$. On a compact
interval away from $0,1$, partition into complete consecutive
blocks of length $q$, discarding partial blocks at cost
$O(q^2/n)$. Replacing $h$ by its value at one end of each block
costs $O(q^2/n)$ by its variation on this interval. For
$j_0\le j<j_0+q$ write
$$
               jp=(ja+\sigma\epsilon j)/q.
$$
The residues $ja\bmod q$ form a permutation. The sum of $s$
over that grid translated by $\sigma\epsilon j_0/q$ equals
$s(\sigma\epsilon j_0)$, since
$\sum_{i=0}^{q-1}s((i+y)/q)=s(y)$. Allowing the actual varying
translation costs $O(q\epsilon)$ in the block sum unless
$\epsilon j$ crosses or touches an integer there. Each
exceptional block costs $O(1)$ by the grid estimate, and
there are $O(1)$ such blocks on a fixed compact range.
The reversed argument uses $\epsilon(n-j)$. As
$n\epsilon\to t$, ordinary Riemann sums yield the integral
of $h(x)(s(\sigma t x)+s(\sigma t(1-x)))$ on that range,
up to $o(1)$.

On $x>K>2$, block sums of either sawtooth are bounded on
complete blocks. On a remaining partial block they are
$O(q)$. Summation by parts against $x^{-3/2}$ bounds the
scaled tail by $O(K^{-1/2}+(q^2/n)K^{-3/2})$.
Near $0,1$ choose $0<b<1/\nu$ close enough to $1/\nu$
that $3/2-b<\nu/2$, possible since $(\nu-1)(\nu-2)>0$.
For $\nu=\infty$ take $b=0$ and use trivial discrepancy
for short sums. At either end, in either direction, a partial
sum of length $m$ is $O(m^{1-b})$ through $q$ and
$O(m/q+q^{1-b})$ beyond $q$, by (10) and complete blocks.
Summing by parts against the inverse square root of the
distance in indices, the contribution at distances at most
$\delta n$ from either singularity is
$$
                  O\left(\sqrt\delta+
                             q^{3/2-b}/\sqrt n\right)
$$
after scaling. To see this, sum the dyadic bounds
$(q/\sqrt n)m^{1/2-b}$ up to $q$, then
$(q/\sqrt n)(\sqrt m/q+q^{1-b}/\sqrt m)$ above $q$.
The bounded part $h_0$ on these intervals satisfies the same
estimate by variation, and $j=n$ costs $O(q/n)$. The second
term tends to zero by the choice of $b$. This proves the
integral limit on the entire half-line.

Off a null set the sum of sawteeth in that integral equals
$\sigma(t-1+\mathbf1_{\{tx\}>t})$. The constant disappears
by (8) and the indicator is supported on $x>1$. This proves
(20), including strict positivity of $I(t)$.

In fact even when $\mu=\infty$, the function $U_t$ in (15)
has partial sums $O(\sqrt M)$ by simple cancellation of the
overlap, using $|P_l|\ll l^{-3/2}$. Equations (9), (11),
(12) with $b=1/2$ therefore give an error $O(\ln(2n)/n)$
after retaining just $\Phi_r(f_n)C_n/n$ in $E_n$.
Consequently along the selected sequence
$$
                 E_n=-\frac{\sigma\kappa I(t)}{q\sqrt n}
                               \Phi_r(f_n)(1+o(1)).             \tag{21}
$$
Here $q\ln n=o(\sqrt n)$. Since $\ln q/\ln n\to1/\nu$,
(21) proves the remaining lower bound in (2).

## 6. When the scalar second phase exists

For $\mu<3$ take $1/2<b<1/(\mu-1)$. Apply (12) directly to
$F_t-\bar F_t$ using (10). In (14) put $z=r$ and choose
$d>b-1/2$. We obtain (3) with $\eta=b-1/2$ and
$$
 Y(t)=V(t)+\tfrac32 c_*\bar F_t+
 \sum_{j\ge1}
  \frac{\tfrac12(F_t(f_j)-\bar F_t)+F_t(t-f_j)-\bar F_t}{\sqrt j}.
                                                               \tag{22}
$$
Here $V$ and $F$ are evaluated at $r$. The series is uniformly
convergent by (12) and summation by parts. Its one-sided
limits may be computed term by term. Write $\Delta$ for
the right value minus the left limit, including at zero on
the circle. At $t=f_l$, $l\ge0$,
$$
  \Delta A(0)=-\kappa,\quad
  \Delta\Phi(f_l)=-\kappa P_l,\quad
  \Delta B_r(0)=-\kappa B_*(0).                                \tag{23}
$$
In the first summand involving $F_t$ only $j=l\ge1$
contributes to the jump. Together with the $R_j$ sum in
$V$ this gives $-\kappa lP_l/2$. In the second, use
$F_t(t-f_j)=\Phi(t-f_j)A(f_j)$. Together with the $e_j$
sum it contributes $-\kappa\sum_{1\le j\le l}v_jP_{l-j} =-\kappa lP_l$ by (7). The integral term is continuous.
Thus
$$
                 \Delta Y(f_l)
                    =-\kappa(\tfrac32 l+B_*(0))P_l.            \tag{24}
$$
All other jumps vanish. Since $P_l\asymp (l+1)^{-3/2}$, the
absolute jump sizes have divergent sum. This proves the
variation assertion. The normalization $n^{3/2}$ matters here.
Using $(n+1)^{3/2}$ adds $3\Phi_r/2$ to $Y$.

## 7. Conditional survival and endpoint coefficients

Assume $\mu<\infty$. Define $Z=\Psi_r/\Phi_r$. Taking natural
logarithms in (17) costs $O(n^{-1-2d})$ in the quadratic term
because $C_n=O(n^{1/2-d})$. Subtract the expression for
$n-1$ and use (18). This gives (4) with
$$
           L(t)=-\tfrac32+Z(t)-Z(t-p)+\tfrac32\kappa W(t).
                                                               \tag{25}
$$
The integral of $W$ vanishes by absolute summability.
Equation (19) and exact constancy of $S_n$ at the corresponding
dates give $L=0$ on $(p,1)$ by right continuity and density
of the rotation, and at $p$ by the same convention.

For the full endpoint law define coefficients $\phi_i(t),\psi_i(t)$
by expanding $z^{\{t\}-1}\Phi_z(t)$ and
$z^{\{t\}-1}\Psi_z(t)$, respectively, in powers $z^i$ for
$i\ge0$. They are well-defined analytic series on $|z|<1$.
Indeed every term of $\Phi_z(u)A_z(t-u)$ carries a power
$z^{1-\{t\}}$ times a series in nonnegative integer powers,
by the identity preceding (15). The same statement holds
for every term of $P_j A_z(t-f_j)$, $P_j B_z(t-f_j)$,
$R_j A_z(t-f_j)$, $e_j\Phi_z(t-f_j)$ and hence for (16).
Integrals and limits preserve analyticity after removing
the common power. One can first take finite sums and
integrals, then use the uniform convergence on every circle
$|z|=R<1$ with $R>0$ and the maximum principle on the disk.

Put $i_n=J_n-\lfloor pn\rfloor-1$. Then, with $t=f_n$,
$$
 \Pr_{1/2}(i_n=i\mid\mathcal B_n)
   =\frac{r^{1-t+i}}{\Phi_r(t)}
     \left(\phi_i(t)+\frac{\psi_i(t)-Z(t)\phi_i(t)}n\right)
                               +\mathcal E_{n,i},\quad i\ge0,
 \qquad
 \sum_{i\ge0} e^{\lambda i}|\mathcal E_{n,i}|
                         \ll_\lambda n^{-1-d}
                  \quad(0<\lambda<\ln(1/r)).                   \tag{26}
$$
To prove this choose $r e^\lambda<R<1$. Apply Cauchy's estimate
to (17) after removing the common power, with an error
$O_R(R^{-i}n^{-1-d})$ in each coefficient. Multiply by
$r^{1-t+i}$ and divide by the expression at $r$ in (17).
The identical $C_n/n$ terms cancel. The bounded correction
times $O(C_n/n^2)$ and the geometric tails fit (26).
The leading coefficients are nonnegative, and summing
the signed second-order coefficients gives zero.

For example at time $n+1$ the only possible drop is a final
zero from $i_n=0$ when $f_n>1-p$. Thus (26) also gives (4)
by using the single lowest admissible endpoint. In particular
the signed correction in (26) cannot vanish identically.

## 8. Integer sources and three clocks

We now specialize to $p=\log_3 2$. Fix $A_0>2$, choose
$c>0$ sufficiently small, and let $I$ be any interval of
consecutive positive integers. Throughout the comparison let
$$
 3\nmid Q,\quad (s,2Q)=1,\quad s,Q\le2^{cn},\quad
                    |I|\ge sQ\,2^{(1-c)n},                     \tag{27}
$$
with positive integer moduli. Test
$x\equiv a_0\bmod s,\ T^n x\equiv A_0'\bmod Q$ for any two
residues. For an event $B$ let $N_n(B)$ count the starts
in $I$ satisfying these tests and $B$. We use the input
of CSP, §8, [revised version](critical-source-precision.md).
By CSP (41),
$$
 \begin{split}
 N_n(D>n)&=\frac{|I|}{sQ} S_n(1+O(n^{-A_0})),\\
 N_n(D>n-1)&=\frac{|I|}{sQ} S_{n-1}(1+O(n^{-A_0})).
 \end{split}                                                   \tag{28}
$$
For the second line the test at time $n$ has two preimages
modulo $2Q$ at time $n-1$, an even one and an odd one.
For the latter solve $3v+2\equiv A_0'\bmod Q$. Take a margin
in the choice of $c$ for this bounded change of parameters.
The two tests in (28) thus use the same population. In
particular (4) holds for the logarithm of the ratio of these
counts. Equations (17), (21) give the tail and its optimal
remainder power after the same normalization as in (2).

Put $R(t)=\rho\Phi_r(t)/\Phi_r(t-p)$. Uniformly for $f_n<p$,
$$
 \begin{split}
 N_n(D=n)=\frac{|I|}{sQ}\frac{\rho^{n-1}\Phi_r(f_{n-1})}{(n-1)^{3/2}}
 \bigg[ &(1-R(f_n))
       \left(1+\frac{C_{n-1}+Z(f_{n-1})}{n-1}\right)\\
        &-\frac{R(f_n)L(f_n)}{n}
                          +O(n^{-1-d})\bigg].
 \end{split}                                                   \tag{29}
$$
The factor $1-R(f_n)$ is bounded below by a positive constant
on these dates. Indeed at a first coefficient drop at time
$n\ge2$ the last bit is zero and the prefix of length $n-1$
must be positive and have exactly $j=\lfloor pn\rfloor$ ones.
This is possible precisely when $f_n<p$. In that case the
prefix has endpoint $j-p(n-1)=p-f_n\in(0,p)$.
Of all such prefixes at least a fraction $1/(n-1)$ are
positive, by rotating the centered bridge after a minimum.
The unconstrained tilted atom has mass $\gg n^{-1/2}$ by
Stirling. Dividing by the survival estimate from (7) proves
the lower bound for the actual fair drop probability conditioned
on survival through $n-1$, hence also for the limiting factor
by (4) and right continuity. This yields (29) with a relative
remainder of the displayed order.

For $f_n>p$ a drop is impossible in the coefficient model.
On positive integers of size $x>900(n+1)^{14.3}$ the first
coefficient drop and the first actual drop agree through $n$,
by [87 v1, §7.1](https://rstation.ai/problems/collatz/papers/87/v1).
Indeed, until the first drop of the coefficient, each
$3^{J_i}/2^i$ is at least one, so the additive correction
in initial coordinates is at most $n/3$. The logarithmic
separation quoted there absorbs it. Thus on excluded dates
there are at most $O(n^{14.3})$ exceptional small positive
integers, and no such exceptions when the window is above
that threshold. We do not assume equality of the two stopping
times for every positive integer.

### 8.1. Odd and ordinary time

An odd start first drops below itself during a run of halvings.
For a coefficient drop with $j\ge1$ odd departures the date is
$$
       n_j=\lfloor\gamma j\rfloor+1,\qquad
       m_j=n_j+j=\lfloor(1+\gamma)j\rfloor+1.                   \tag{30}
$$
Indeed $n_j-1<\gamma j<n_j$, and conversely these are
exactly the allowed dates above one. On replacing the odd
shortcut by $3x+1$ and its forced halving, the inserted state
lies above the starting value prior to strict descent. The
ordinary drop thus occurs at $m_j$. On the odd-only map
$x\mapsto\operatorname{oddpart}(3x+1)$, any remaining halvings
after the drop keep it below the start. The first drop on
this clock occurs at $j$.

Consequently (29) with $n=n_j$ counts first drops at $j$
on the odd clock, or $m_j$ on the ordinary clock, with the
same observations at the original input and shortcut date.
For the ordinary clock the latter is also the state at the
drop. On the odd clock it may precede the end of the last
halving run. No uniformity for that different observation is
implicit here. The small-source exception is still polynomial.
For clarity, if the first odd drop is at $j$, let $n'$ be
the first actual shortcut drop. The odd count there is $j$.
If $n'\le n_j$, coefficient comparison forces $n'=n_j$.
If $n'>n_j$, by time $n_j$ there have been at most $j$
odd steps. The coefficient has then dropped, a contradiction
for large starts. For the ordinary clock use the comparison
through its prescribed date, which is a bounded multiple
of $n_j$. This also excludes all other large ordinary dates
up to the same small-source exception. Even starts drop at
time one on both maps where they are defined.

The odd tail through $j$ is given by (28) at $n_j$. For the
ordinary tail through $m\ge m_1$, take the largest $j$ with
$m_j\le m$ and use the same tail at $n_j$. Indeed, if a
shortcut drop were to give an ordinary one by $m$, apply the
comparison through $m$ and (30). For the odd tail use that
the first $j$ odd steps failing to drop implies the shortcut
drop, if any, has more than $j$ odd departures. The preceding
argument also rules out a later first shortcut drop with at
most $j$ odd departures after survival through $n_j$.
Counts for odd starts in these formulas use the whole
integer window in the prefactor. Conditioning the input
itself on being odd doubles the fair probabilities.

### 8.2. Endpoint precision after arithmetic selection

Conditional on the first line of (28), (26) holds with the
same error at the selected integers. We may put the
exceptional actual survivors with $i_n<0$ in a separate
cemetery cell of unit weight. Here and below $c$ in (27)
can also depend on the chosen $\lambda<\ln(1/r)$.

To prove this, under the fair reference law retain counts
$J_n/n\le(1+p)/2$. For coefficient survivors they lie
in a fixed compact subinterval of $(0,1)$. Each positive
bridge, conditional on its count, costs at most a factor $n$
by rotation. CSP (35)–(38) therefore transfers the count
at every such endpoint with relative error $O(n^{-A_0})$.
This multiplication of the reference probabilities costs
$O(n^{-A_0})$ in the weighted norm by (7) at $r e^\lambda$
and at $r$. For larger counts the reference weighted tail
is exponentially small, by using any slightly larger
$\lambda'<\ln(1/r)$. Each individual word supplies at most
$1+|I|/(sQ2^n)$ integers since its output test selects one
class modulo $2^nQ$ and the input test is coprime to that
modulus. The resulting cost over the expected count per
word is at most $1+2^{cn}$. Reduce $c$ so the tail remains
exponentially small. The polynomial number of small sources
is negligible by (28). In fact $i_n<0$ on any extra actual
survivor with a nonpositive endpoint. Even assigning weight
$e^{\lambda n}$ to all small sources is harmless here since
$\ln(1/r)< H_2(p)\ln 2$ at $p=\log_3 2$.

## 9. Last steps and an increasing number of ternary digits

Here is a quantitative form of the reversed endpoint law.
There are two different questions, conditional on an exact
drop date or on survival through a date. We treat both.
In all formulas for measures below the norm is the sum of
absolute masses. All phase arguments are read modulo one.

### 9.1. Uniformity with respect to the height

There is a finite $K$ such that, for every $i\ge0$,
$$
 \begin{split}
 |\phi_i(t)|+|\psi_i(t)|&\ll(1+i)^K,\\
 n^{3/2}\Pr_p(\mathcal B_n,\ i_n=i)
  &=\phi_i(f_n)(1+C_n/n)+\psi_i(f_n)/n
                   +O((1+i)^K n^{-1-d}).                       \tag{31}
 \end{split}
$$
Here and in the rest of the proof one may increase $K$ a
finite number of times. To verify this, the constants in
(17) for $1/2\le |z|=R<1$ grow at most polynomially in
$1/(1-R)$. In (6), for $u\le j^{1/8}$ use the same Taylor
estimate with a polynomial in $1+u$ in the numerator of the
error. For $u>j^{1/8}$ bound the atom by $O(j^{-1/2})$,
including zero outside its support. Then $j^2\le u^{16}$
and the expanded terms too fit
$O(j^{-5/2}(1+u)^{18})$. Summing with $R^u$ costs a
polynomial. For the convolution bound in (7),
$$
    \sum_{j\ge1}\frac{v_j(R)}j
       \le\sum_{j\ge1}\frac1j\min(1,C(1-R)^{-1}j^{-1/2})
                  \le 2\ln(1/(1-R))+O(1).
$$
Thus even the exponential in that bound costs a polynomial,
using $k^{5/2}\le k^3$ in the exponential series. The
variation bounds for $A_z,B_z$ cost only polynomials since
$|\arg z|\le\pi$. All remaining estimates through (17)
use sums with fixed convergent majorants and finitely many
products of those constants. Apply the coefficient argument
of (26) at $R=1-1/(i+2)$ to obtain (31).

For reference the leading coefficient can also be written
$$
 \phi_i(t)=\kappa\sum_{j\ge0}\Pr_p(\mathcal B_j,\
                        J_j-pj<1+i-\{t\})\ \ge\ \kappa .         \tag{32}
$$
Indeed the heights in $P_j(z)$ differ by integers, and
$A_z(t-f_j)$ enumerates strictly positive remainders on
the required lattice. The index $j=0$ accounts for the
lower bound. The strict inequality is the right-hand
convention at a jump.

### 9.2. A fixed drop date

Use (27) at time $n+1$ and condition the counted integers on
$D=n+1$, with $1-p<t=f_n<1$. The state $V=T^n x$ is the
one just before the drop. Read the parities immediately
preceding $V$ in reverse, the latest first. The outgoing
bit of $V$ is already zero. For a reversed word $v$ of
length $l$ put
$$
 \begin{gathered}
 j_b=v_1+\cdots+v_b,\qquad t_b=\{t-bp\},\\
 y_b=1-t+bp-j_b,\qquad i_b=-\lfloor t-bp\rfloor-j_b,\qquad
 y_b=1-t_b+i_b,\\
 m_t(v)=p^{j_l}(1-p)^{l-j_l}\,
            \mathbf1_{\{y_b>0,\ 1\le b\le l\}},\qquad
 W_l(t)=\tfrac32\kappa\sum_{b=0}^{l-1}W(t-bp).
 \end{gathered}
$$
Set both expressions below to zero if $m_t(v)=0$. Otherwise put
$$
 \begin{aligned}
 A_{l,t}(v)&=m_t(v)\,\frac{\phi_{i_l}(t_l)}{\phi_0(t)},\\
 B_{l,t}(v)&=\frac{m_t(v)}{\phi_0(t)}
  \left[\psi_{i_l}(t_l)+
       \left(\frac{3l}{2}-W_l(t)-\frac{\psi_0(t)}{\phi_0(t)}\right)
                                                \phi_{i_l}(t_l)\right].
 \end{aligned}                                                \tag{33}
$$
For $l\le n^{1/3}$ the law on reversed words is
$$
       A_{l,t}(v)+\frac1n B_{l,t}(v)
                  +O\big(m_t(v)(1+l)^K n^{-1-d}\big)           \tag{34}
$$
in the coefficient model with the residue tests. At actual
integers one adds a measure of norm $O(\exp(-c_1n))$ for some
$c_1>0$. For every $t\in(1-p,1)$ the families in (33) are
consistent on restriction to shorter words. The first has
mass one, the signed second has mass zero.

To prove this first take the fair law conditioned on coefficient
drop. Fix the total at time $n$ and the last zero. The
conditional law of the prefix coincides with the tilted law
on $\mathcal B_n,\ i_n=0$. The probability of the reversed
word is exactly
$$
       m_t(v)\frac{\Pr_p(\mathcal B_{n-l},\ i_{n-l}=i_l)}
                          {\Pr_p(\mathcal B_n,\ i_n=0)}.          \tag{35}
$$
Use (31), (32), and sum (18) to get
$C_{n-l}-C_n=-W_l(t)+O(l/\sqrt n)$. Expand
$(n/(n-l))^{3/2}$ to first order. In the quotient use
$1+C_n/n=1+O(n^{-1/2-d})$ as a common factor. The remaining
errors are bounded by (34), since $i_l\le 1+l$ and $W$
is bounded. This proves (34) for fair words.

At integer sources fix the final $l+1$ bits and the total
on the free part of length $n-l$. In a nonempty cell the
free count has density $p+O((l+1)/n)$ and the free endpoint
is strictly positive. Use CSP (35)–(38) and the positive
bridge estimate with $A_0>2$. The relative error in each
such cell, hence also after normalization, is $O(n^{-A_0})$.
Equations (31)–(32) bound (35) by a polynomial in $1+l$
times $m_t(v)$. This gives (34) for coefficient drops.
The total exceptional contribution for actual drops follows
from the small-source bound and the exponential size in (29).

For consistency fix the lengths. First take limits in
(34) for fair words through phases approaching any $t$
from the right. All indicators at equality are then zero,
and the coefficients are right-continuous. This proves
consistency and unit mass for $A$. Subtract the resulting
identities at the actual phases and multiply by $n$.
The same argument proves the assertions for $B$. In
particular it does not require continuity through a jump.

### 9.3. Ternary cylinders at the stopping state

The last $l$ parity bits determine $V\bmod3^h$ as soon as
$j_l\ge h$. In fact
$$
                 V\equiv \sum_{b=1}^l v_b\,3^{j_{b-1}}2^{-b}
                       \pmod {3^h}.                            \tag{36}
$$
This follows by substituting the last $l$ affine steps,
with input term $3^{j_l}2^{-l} T^{n-l}x$.
For each $h\ge1$ define measures $\mathcal A_{h,t}$ and
$\mathcal D_{h,t}$ by summing (33) into these classes at
the first $l$ with $j_l=h$. This is an absolutely convergent
definition for both measures, including the signed one.
Indeed (31)–(33) bound their absolute word weights by
$C(1+l)^K$ times the independent $p$-bit weights. At
$l\ge 2h/p+2$ the probability of fewer than $h$ ones
through $l-1$ is exponentially small in $l$. The same
bound disposes of the unresolved words at any such truncation.
Thus the masses are one and zero, respectively, and
$\|\mathcal D_{h,t}\|\ll(1+h)^K$ by taking the truncation
at $\lceil2h/p\rceil+2$ and using consistency.

Take $0<d'<d$. There exists $\eta>0$ such that uniformly
over $1\le h\le n^\eta$, all allowed phases, intervals and
congruences in §9.2,
$$
 \left\|\mathcal L(V\bmod3^h\mid D=n+1)
       -\mathcal A_{h,t}-\frac{\mathcal D_{h,t}}{n}\right\|
                               \ll n^{-1-d'}.                  \tag{37}
$$
The population restrictions are implicit on the left.
To prove this, truncate at
$l=\lceil 2h/p+C_0\ln n\rceil+2$ with $C_0$ large. Sum
(34) at that length. Choose $\eta<1/3$ with $K\eta<d-d'$,
and absorb the exponentially small unresolved terms.
The terminal state after the drop is $V/2$, so multiplying
residues by $2^{-1}$ gives its law. This is a total variation
expansion. It does not give relative errors on every rare
ternary class.

### 9.4. Conditioning only on survival

Take $Q=1$ and keep the input class and interval of (27),
now at date $n$. Write $t=f_n$ and, for $j\ge0$,
$$
 u_j=\{t+jp\},\qquad
 a_j=\rho^j\,\frac{\Phi_r(u_j)}{\Phi_r(t)},\qquad
 b_j=a_j\sum_{k=1}^j L(u_k).
$$
Let $M_j=a_j-a_{j+1}$ and $N_j=b_j-b_{j+1}$. Use zero
measures in the next formula whenever $u_j\le1-p$.
The law of the pair
$(D-n-1,\ T^{D-1}x\bmod 3^h)$ conditional on $D>n$
is given on each $j\ge0$ by
$$
 M_j\,\mathcal A_{h,u_j}
      +\frac1n\big(N_j\mathcal A_{h,u_j}
                           +M_j\mathcal D_{h,u_j}\big)          \tag{38}
$$
with **summed** norm error $O(n^{-1-d'})$ for
$1\le h\le n^\eta$, decreasing $\eta$ if necessary.
Assign $D=\infty$ to a separate cemetery cell. Its probability
is included in the error.

Indeed, (28) applies uniformly through $n+C_1\ln n+1$ by
choosing $c$ small, and the remaining conditional tail is
$O(\rho^{\lfloor C_1\ln n\rfloor})$. From (4) the reference
survival ratio at $n+j$ equals
$a_j+b_j/n+O(\rho^j(j+1)^2 n^{-1-d})$ for this logarithmic
range. Take consecutive differences, use (37) at the new
date, and replace $1/(n+j)$ by $1/n$. The error from this
replacement and the product of corrections is
$O(n^{-2}(1+h)^K)$ after summation. The factor $(1+h)^K$
also suffices for the geometric tail of (38). Reduction
of $\eta$ and enlargement of $C_1$ absorb both. Forbidden
dates have zero coefficients by (19), (25) on the relevant
phases. This proves (38).

The use of $Q=1$ in this last statement avoids prescribing
future parities at the observation date. Even an observation
modulo two there could force or forbid the next descent.
