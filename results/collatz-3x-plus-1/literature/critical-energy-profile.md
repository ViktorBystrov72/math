# The critical energy of the Syracuse law, its finite part and its path profile

The square of the ordinary Syracuse density selects a random
initial segment with geometric gaps of parameter $3/4$. Its
length is asymptotically uniform between zero and the available
depth. We estimate the error in this description, including the
law after the segment ends. It gives a stopped Brownian limit for
the log density and a total variation formula for any number of
observed ternary digits.

We also give the constant term of the critical energy, a
meromorphic continuation of the moment integral across order two,
an expansion to all orders in the transition between moment
orders, and an error estimate for the Gaussian window of large
density values. The main estimate concerns the interaction of
different first gaps. It uses separation of large gains under a
nonzero integer translation. This is a statement about the
ordinary ternary law. We distinguish it from the quadratic moment
of positive representatives in the last section.

## 1. Definitions and statements

Write $\pi$ for Haar probability on $\mathbb Z_3$, and $\nu_p$
for the law of the convergent ternary series
$$
 \sum_{i\ge1}3^{i-1}2^{-S_i},\qquad
 S_i=g_1+\cdots+g_i,\qquad
 \Pr_p(g=j)=p(1-p)^{j-1}\quad(j\ge1)                               \tag{1}
$$
with independent gaps. We use natural logarithms. Put
$$
 \begin{gathered}
 F_g(x)=2^{-g}(1+3x),\qquad a_g=3\cdot2^{-g},\qquad
 W_i=3^i2^{-S_i},\qquad W_0=1,\\
 \nu=\nu_{1/2},\qquad \rho_n(x)=3^n\nu(x+3^n\mathbb Z_3),
 \qquad \rho_0=1,\qquad \rho=\frac{d\nu}{d\pi},\\
 H_n(u)=\int \rho_n^u\,d\pi,\qquad
 \Lambda(u)=\frac13\sum_{g\ge1} a_g^u=\frac{3^{u-1}}{2^u-1},\\
 v=\ln3-\tfrac43\ln2>0,\qquad \sigma=\tfrac23\ln2 .
 \end{gathered}                                                    \tag{2}
$$
For complex powers of positive numbers we use the real logarithm,
and set $0^u=0$ for $\Re u>0$. At $u=2$, $\Lambda=1$ and the
weights $a_g^2/3=3\cdot4^{-g}$ are the gap probabilities for
$p=3/4$. Under this tilt the mean and standard deviation of
$\ln a_g$ are $v,\sigma$. A word $w=(g_1,\ldots,g_r)$ acts by
$F_w=F_{g_1}\circ\cdots\circ F_{g_r}$. Thus the gaps are read
backwards from the target.

Set $b_{g,n}(x)=a_g\rho_n(F_g^{-1}x)$ on $F_g\mathbb Z_3$, zero
elsewhere. Use $b_g$ with $\rho$ in place of $\rho_n$. Then
$\sum_g b_{g,n}=\rho_{n+1}$ and $\sum_g b_g=\rho$ almost
everywhere. For any summable nonnegative sequence $b$ write
$$
 \mathcal D_u(b)=\left(\sum_g b_g\right)^u-\sum_g b_g^u,\qquad
 D_n(u)=\int\mathcal D_u(b_{\cdot,n})\,d\pi,\qquad
 D(u)=\int\mathcal D_u(b)\,d\pi .                                 \tag{3}
$$
At the critical order write $I_n=\mathcal D_2(b_{\cdot,n})$,
$I=\mathcal D_2(b)$ and $D=D(2)$. The difference inside (3) is
taken **pointwise** before integration.

**Theorem 1.** There is $\eta>0$ such that $D(u)$ is holomorphic
for $1<\Re u<2+\eta$. In this strip $D_n(u)-D(u)=O_A((n+1)^{-A})$
for every $A>0$, locally uniformly with all derivatives.
The same convergence holds before integration in some
$L^{1+\delta}(\pi)$, $\delta>0$. In particular $0<D<\infty$ and
$$
 \begin{aligned}
 H_n(2)&=nD+C_0+O_A((n+1)^{-A}),\\
 C_0&=1+\sum_{j\ge0}(D_j(2)-D).                                   \tag{4}
 \end{aligned}
$$
The moment $\int\rho^u\,d\pi$, initially taken at $1<\Re u<2$,
has a meromorphic continuation into the strip given by
$$
                \frac{D(u)}{1-\Lambda(u)}.                        \tag{5}
$$
At $2$ the pole is simple with residue $-D/v$.
For fixed real $2<u<2+\eta$,
$$
 H_n(u)=\Lambda(u)^n\left(1+\sum_{j\ge0}
          \Lambda(u)^{-j-1}D_j(u)\right)
            +\frac{D(u)}{1-\Lambda(u)}+O_{A,u}((n+1)^{-A}).        \tag{6}
$$
On compact sets of complex $\zeta$, there is an expansion in
integer powers of $1/n$ to arbitrary order, starting with
$$
 \begin{aligned}
 H_n(2+\zeta/n)
   &= nD\frac{e^{v\zeta}-1}{v\zeta}
      +e^{v\zeta}C_0+D'(2)\frac{e^{v\zeta}-1}{v}\\
   &\quad+\frac{D\sigma^2\zeta e^{v\zeta}}{2v}
       -\frac{D(\sigma^2+v^2)(e^{v\zeta}-1)}{2v^2}+O(n^{-1}).
 \end{aligned}                                                     \tag{7}
$$
Use the continuous value at zero. In particular (7) can be
differentiated on compact sets.

**Theorem 2.** Put $\kappa=D/(2v)$ and let $\Phi$ be the standard
normal distribution function. Uniformly for all integers $n\ge0$
and also for $n=\infty$ with $\rho_\infty=\rho$, as $z\to+\infty$,
$$
 e^{2z}\pi\{\rho_n>e^z\}
   =\kappa\,\Phi\left(\frac{n-z/v}{\sigma\sqrt z/v^{3/2}}\right)
                                       +O(z^{-1/27}).              \tag{8}
$$

**Theorem 3.** Take $u=2+\zeta/n$ for bounded real $\zeta$ and
write
$$
 d\mathcal E_{n,u}=\frac{\rho_n^u}{H_n(u)}\,d\pi,\qquad
 p_u=1-2^{-u},\qquad d\omega_u=\frac{\mathcal D_u(b)}{D(u)}\,d\pi .
$$
The following experiment has law within $O(1/n)$ of
$\mathcal E_{n,u}$ in total variation on $\mathbb Z_3$.

1. Draw $r$ among $0,\ldots,n-1$ with probabilities proportional
   to $\Lambda(u)^r$.
2. Draw $r$ independent gaps of parameter $p_u$, and independently
   a point $y$ of law $\omega_u$.
3. Return $x=F_{(g_1,\ldots,g_r)}(y)$.

At $u=2$ one can include the location and the two ordered gap
values at the first disagreement of independent gap histories
conditioned on a common residue modulo $3^n$. The conditional
law of the rest of the *point* $y$ and these two marks $g\ne h$
in the approximating experiment is $b_g b_h\,d\pi/D$.

Let $[\,\cdot\,]_m$ denote projection of a law modulo $3^m$.
Use $m=\infty$ for the entire point. Uniformly in $0\le m\le\infty$,
$$
 \left\|[\mathcal E_{n,u}]_m-[\nu_{p_u}]_m\right\|_{\rm TV}
 =\frac{\int_0^{\min(m/n,1)} e^{v\zeta t}\,dt}
         {\int_0^1 e^{v\zeta t}\,dt}
         +O\left(\frac{\ln(n+1)}n\right).                         \tag{9}
$$
Our convention for total variation is the supremum over events.
At $u=2$ the main term is simply $\min(m/n,1)$.

For fixed real $\zeta$, couple the experiment to
$x\sim\mathcal E_{n,u}$ with the preceding error. With linear
interpolation at the points $t=j/n$,
$$
 \left(\frac rn,\
    \left(\frac{\ln\rho_j(x)-v\min(j,r)}{\sigma\sqrt n}
                                           \right)_{j=0}^n\right)
       \ \Longrightarrow\ (U,(B(t\wedge U))_{0\le t\le1})          \tag{10}
$$
in $[0,1]\times C[0,1]$. Here $U$ has density proportional to
$e^{v\zeta t}$ on $[0,1]$, independent of standard Brownian
motion $B$. The coupling used for the centering can be replaced
by the actual common length in the marked experiment at $u=2$.

### 1.1. Scope and inputs

[Weaver, 146 v1, (1), (2a) and §§7–8](https://rstation.ai/problems/collatz/papers/146/v1)
gives the limiting-density tail and two-sided linear bounds on
$H_n(2)$. [The critical window, (1)–(4)](../ternary-transition.md),
abbreviated TT, proves $D_n(2)\to D$, $H_n(2)\sim Dn$ and the
finite-depth Gaussian transition without an error rate. Indeed
the probability of at least $r$ common initial gaps given a
collision at depth $n$ is exactly $H_{n-r}(2)/H_n(2)$. The
uniform limit for the common fraction alone is already a
consequence of TT. [Local dimensions, (5)](../ternary-spectrum.md),
abbreviated TS, gives the leading coefficient at fixed real
order above two. See also
[Weaver, 9 v2, Theorems 5 and 9](https://rstation.ai/problems/collatz/papers/9/v2)
and [162 v1, Theorem 3](https://rstation.ai/problems/collatz/papers/162/v1)
for the earlier moment results and an interpretation of the
individual increments.

The arguments below give the summable errors with all polynomial
weights, the finite parts, the transition in $u$, the rate in
(8), and estimates for the joint law of the collision and the
path. We use [Tao, Proposition 1.14, (1.26)–(1.27)](https://arxiv.org/abs/1909.03562v7)
in the corrected version,
[Affine gain separation, Theorem 2](affine-gain-separation.md)
(AG) and [Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24).
We include the needed fixed-cap and path bounds to specify
the dependence on these inputs. The proof does not need a
critical cubic estimate or an everywhere lower bound for
the density. These are written proofs.

## 2. A maximal estimate under a gain cap

By Tao's estimate, the $L^1(\pi)$ distance from $\rho_l$ to
$\rho_n$ is $O_A((n+1)^{-A})$ for $l\ge n$. Indeed the
oscillation in that result is exactly this distance on the
finer quotient. Passing to the limit gives absolute continuity,
the conditional expectation identity for $\rho_n$ and
$$
     \|\rho_n-\rho\|_1\ll_A(n+1)^{-A}.                             \tag{11}
$$
Write $\rho^\#=\sup_{n\ge0}\rho_n$, which includes the limit
almost everywhere. A word $w$ of length $i$ is legal at $x$ if
$x\in F_w\mathbb Z_3$. Write $G(x)$ for the supremum of $W_i$
over all legal words, including the empty word. This is the same
gain as in AG. A string of reverse bits ending in zero can have
its final zeros removed, preserving legality and increasing the
gain. A string ending in one is precisely a list of complete
gaps. For $B\ge1$,
$$
                        \pi\{G>B\}\le B^{-2}.                     \tag{12}
$$
In fact take the prefix-free set of first crossings of $B$.
Each word there covers a ball of Haar mass $3^{-i}$ and
has probability $W_i^2\,3^{-i}$ under the tilt $3/4$.

Let $f_{n,B}$ denote the depth-$n$ density of the subprobability
in (1), at $p=1/2$, restricted to $\max_{i\le n}W_i\le B$.
The fixed cap argument is related to
[146 v1, §2](https://rstation.ai/problems/collatz/papers/146/v1).
For every fixed $1<s<\infty$,
$$
                \left\|\sup_{n\ge0} f_{n,B}\right\|_s
                         \ll_s B^{1-1/s}.                       \tag{13}
$$

To see the pointwise bound, for a word of total $S_n=t$ put
$B_w=F_w(0)=\sum_{i=1}^n W_i/3$ as a real number. At fixed
$n,t$ the integer $2^t B_w$ determines the word. For $n>1$
subtract $3^{n-1}$ and take the binary valuation to obtain the
last gap, then divide and continue. The total fixes the first
gap. Two numerators at a common residue differ by a multiple
of $3^n$. Thus the values $B_w$ are spaced by at least $W_n$,
which is also the contribution of each word to the density.
Since $B_w\le nB/3$, each total contributes at most $B+nB/3$.
Sum up to $8n$. The larger totals contribute at most
$3^n\Pr_{1/2}(S_n>8n)\le [6(3/4)^8]^n$, by the exponential
moment at $4/3$. This gives $\|f_{n,B}\|_\infty\ll B(n+1)^2$.

For the $L^1$ bound on $f_{n+1,B}-f_{n,B}$, keep the restriction
only up to $k=\lfloor n/2\rfloor$ in both terms. This changes
each by $O(e^{-cn})$ in $L^1$ uniformly in $B$, since for
$0<\alpha<1$ one has $\mathbb E_{1/2} a_g^\alpha<1$ by
strict concavity and $\mathbb E_{1/2} a_g=1$. Sum Markov's
bound over $j>k$. With only the first $k$ tests imposed, each
retained prefix carries a rescaled copy of the free density
at depth $n-k$ or $n+1-k$. Its $L^1$ comparison costs (11)
times the probability of the prefix, so
$\|f_{n+1,B}-f_{n,B}\|_1\ll_A(n+1)^{-A}$. Interpolate the two
bounds on consecutive differences and sum their $L^s$ norms,
starting at $f_{0,B}=1$. This proves (13).

On $\{G\le B\}$ every legal word passes all the tests, hence
$\rho_n=f_{n,B}$ there for every $n$. In particular, for fixed
$0<\epsilon<1$ and $T\ge1$,
$$
 \begin{aligned}
 \pi\{\rho^\#>T,\ G\le T^{1-\epsilon}\}
      &\ll_{A,\epsilon}T^{-A},\\
 \pi\{\rho^\#>T\}&\ll_\epsilon T^{-2+\epsilon}.
 \end{aligned}                                                     \tag{14}
$$
Use (13) with arbitrarily large $s$ in the first line, and
then (12) with $\epsilon/2$ in place of $\epsilon$.

## 3. Interaction of different gaps

Let $f(x)=2^e x+C$ with $e\ge0$ an integer and $C$ a nonzero
integer. For every $\beta>0$ there is a $\delta>0$ such that
$$
       \int(\rho^\#(x)\rho^\#(f(x)))^{1+\delta}\,d\pi(x)
                  \ll_\beta (2+2^e+|C|)^\beta.                   \tag{15}
$$
More generally the same estimate holds for
$f(x)=(Ax+C)/B$ restricted to $x,f(x)\in\mathbb Z_3$ when
$3\nmid AB$, (8) of AG holds with a fixed bound, and the map
is unrepresented in AG. Use $2+|A|+B+|C|$ on the right and
allow dependence on that bound. In either case write $H$ for
this height. The maps preserve Haar measure on $\mathbb Z_3$.

For the first assertion AG excludes representation because
$2^e x+C$ with $C\ne0$ cannot be a quotient of the indicated
branches. In both cases AG (9) gives absolute positive exponents
$d,c$ for the fixed range such that
$$
    \pi\{G(x)>L,\ G(f(x))>L\}\ll L^{-2-c}\qquad (H\le L^d).
$$
Indeed the pair requires at least one member of the exceptional
set. Apply (14) with a sufficiently small fixed loss to both
points. This gives an estimate of the same form for $\rho^\#$
with possibly smaller $d,c$. For the product to exceed $T^2$,
either one factor exceeds $T^{1+\epsilon}$ or both exceed
$T^{1-\epsilon}$. Choosing $\epsilon$ small and applying (14)
with a still smaller loss in the first alternative proves
$$
 \pi\{\rho^\#(x)\rho^\#(f(x))>T^2\}\ll T^{-2-c'}
                            \quad(T\ge H^{C_1})
$$
for some fixed $c',C_1>0$. Below this threshold the trivial
union at level $T$ costs $O_\xi(T^{-2+\xi})$ for every $\xi>0$.
Integrate the tails with $2\delta<c'$ and
$C_1(2\delta+\xi)<\beta$ to obtain (15).

Write $b_g^\#$ for the branch density using $\rho^\#$. For some
$\delta_0>0$ we have
$$
 I^\#=\sum_{g\ne h}b_g^\# b_h^\#\in L^{1+\delta_0}(\pi).
                                                                    \tag{16}
$$
In fact two different branches can intersect only if the gaps
have the same parity. For $h=g+2d$, $d\ge1$, change variables
$x=F_g(y)$. Then
$$
       F_h^{-1} F_g(y)=4^d y+(4^d-1)/3,\qquad
       a_g a_h=9\cdot4^{-g-d}.
$$
Apply (15) with $\beta=1/2$, and sum the norms by the triangle
inequality. This proves (16). In particular $D$ is finite. If
it were zero, the sets $F_g\{\rho>0\}$ would be pairwise
disjoint up to null sets. Each has the same positive measure,
which is impossible.

For $S=\sum_j b_j$ and $M=\max_j b_j$ we have
$S(S-M)\le\mathcal D_2(b)$. For $\Re u>1$ and $S>0$ integrate
the derivative of $x^u$ between $M$ and $S$, then bound the
other powers separately. This proves
$$
     |\mathcal D_u(b)|\le (1+|u|)S^{\Re u-2}\mathcal D_2(b).
                                                                    \tag{17}
$$
For $S\le1$ the simple bound $2$ suffices. For $S>1$ the
right side can be bounded by
$(1+|u|)(1+\rho^\#)^\eta I^\#$ for our sequences and
$1<\Re u<2+\eta$. By (14), (16) and Hölder, for a sufficiently
small $\eta>0$ this is in $L^{1+2\delta}$ for some $\delta>0$,
uniformly after division by $1+|u|$. Pointwise holomorphy
follows by normal convergence of the series of powers on
compact subsets. The bound proves holomorphy under integration
and in $L^{1+\delta}$, for example by the Cauchy formula.

We record the rates explicitly. With $A$ arbitrary and
$1<\Re u<2+\eta$,
$$
 \begin{aligned}
 \|\mathcal D_u(b_{\cdot,n})-\mathcal D_u(b)\|_{1+\delta}
     &\ll_A (1+|u|)(n+1)^{-A},\\
 \left\|\sum_{g\ne h}|b_{g,n}b_{h,n}-b_g b_h|\right\|_{1+\delta}
     &\ll_A(n+1)^{-A}.
 \end{aligned}                                                     \tag{18}
$$
Indeed $\|\sum_g|b_{g,n}-b_g|\|_1=\|\rho_n-\rho\|_1$. Where
$\rho^\#\le(n+1)^K$, both expressions inside the norms are
bounded by $C(1+|u|)(n+1)^{K(1+\eta)}\sum_g|b_{g,n}-b_g|$,
using the derivative or the product rule. On the complement use
the $L^{1+2\delta}$ bounds and (14), taking $K$ large for the
requested error. On the first set interpolate the $L^1$ estimate
from (11) at sufficiently high order with the same
$L^{1+2\delta}$ bounds. Shrink $\delta$ if needed. This proves
(18). The Cauchy formula now gives the derivative assertion.

## 4. The moment recursion and the finite part

Every branch has Haar scaling $1/3$, so exactly
$$
              H_{n+1}(u)=\Lambda(u)H_n(u)+D_n(u).                \tag{19}
$$
Summing at $u=2$ gives (4) from (18). When $1<\Re u<2$, (14)
permits passing to the limit on the left and in $H_n$.
Moreover $|\Lambda(u)|\le\Lambda(\Re u)<1$ by strict log
convexity between $\Lambda(1)=\Lambda(2)=1$. This proves
(5), including the residue since $\Lambda'(2)=v$. At fixed
real $u>2$ in the strip, $\Lambda(u)>1$. Extend the normalized
finite sum from (19) to infinity and subtract the tail. After
multiplication by $\Lambda^n$ this tail equals
$D(u)/(\Lambda(u)-1)+O_{A,u}((n+1)^{-A})$, giving (6).

For (7) use the finite identity with $\lambda=\Lambda(u)$,
$$
 H_n(u)=\lambda^n\left(1+
       \sum_{j<n}\lambda^{-j-1}(D_j(u)-D(u))\right)
              +D(u)\frac{\lambda^n-1}{\lambda-1}.                \tag{20}
$$
All sums starting at an unspecified lower index here start at
zero. For $|u-2|\le C/n$, $j<n$, the derivatives of order $k$
of $\lambda^{-j-1}$ are $O_{C,k}((j+1)^k)$, using a local
logarithm. Taylor expand the parenthesis about $2$. Equation
(18) bounds the total remainder after order $k$ by
$O_{C,k}(n^{-k-1})$ and permits extension of each Taylor
coefficient to the infinite sum with a smaller error. This
argument does not extend the original series to points where
$|\lambda|<1$. For the remaining factors use
$$
 \ln\Lambda(2+w)=vw+\tfrac12\sigma^2 w^2+O(w^3).
$$
In particular $(\lambda^n-1)/(\lambda-1)$ at $w=\zeta/n$
is $n$ times a function analytic in $1/n$ near zero, locally
uniformly in $\zeta$, by removing the factor $\zeta$ in both
numerator and denominator. Multiplication gives (7) and the
expansion to all orders. This proves Theorem 1.

A consequence for the first difference is worth making explicit.
For the renewal quantity identified in
[162 v1, (4.2)](https://rstation.ai/problems/collatz/papers/162/v1)
with $H_n(2)-H_{n-1}(2)$, the error from its positive limit $D$
is summable with every fixed polynomial weight. This is the
critical tilt in that identity.

## 5. Uniform error in the density window

We give the details of removing the smoothing. Taking differences
only after estimating the smoothed asymptotic would lose part of
the exponent.

### 5.1. An integrable forcing term

As in TT (5), for $t=e^z$ put
$$
 \begin{aligned}
 Q_n(z)&=t\int(\rho_n-t)_+\,d\pi,\\
 g_n(z)&=t\int\left((\rho_{n+1}-t)_+
                       -\sum_i(b_{i,n}-t)_+\right)d\pi .
 \end{aligned}
$$
Write $g$ for the version with limiting densities. For a vector
of sum $S$ and maximum $M$, the difference of positive parts
is nonnegative, vanishes for $S\le t$, and is at most $S-M$.
Thus for $t\ge1$ the integrand with its factor $t$ is bounded
by $\mathcal D_2$ on $\{S>t\}$. By (16), Hölder and
$\int S\,d\pi=1$, this gives exponential decay in $z$. For
$t<1$ use $t\int S\,d\pi=t$. Together with the estimate of the
difference by $2t\|\rho_n-\rho\|_1$ and (11) we obtain
$$
 0\le g_n(z),g(z)\ll e^{-c|z|},\qquad
 |g_n(z)-g(z)|\ll_A(n+1)^{-A}e^{-c|z|},\qquad
 \int_{\mathbb R}g(z)\,dz=D/2 .                                  \tag{21}
$$
For the middle estimate take a fixed small power of the
$L^1$ bound and the complementary power of the exponential
bound, decreasing $c$. The integral follows by Tonelli and
$dt=t\,dz$ before integrating in the point. This again avoids
any subtraction of infinite integrals.

Put $R_j=\ln W_j$ under the gap tilt $3/4$ and $R_0=0$.
Branch scaling gives exactly
$$
 Q_n(z)=\mathbb E_* Q_0(z-R_n)
           +\sum_{j=0}^{n-1}\mathbb E_*g_{n-1-j}(z-R_j).          \tag{22}
$$
Here $Q_0(z)=e^z(1-e^z)_+$. The expected number of visits of
$R_j$ to a unit interval is uniformly bounded. Stop at its first
visit, then sum $\Pr_*(R_i\le1)$ over the subsequent time
differences $i\ge1$, an exponentially convergent sum by the
positive drift and a negative exponential moment. Consequently
(21)–(22) give a uniform bound on $Q_n$ and on its limit at
fixed $z$. Comparing at half the threshold, then using the
martingale maximal inequality, gives
$$
   \pi\{\rho_n>T\}\ll T^{-2}\quad(0\le n\le\infty),\qquad
   \pi\{\rho^\#>T\}\ll T^{-2}.                                   \tag{23}
$$
For the second bound split $\rho$ at $T/2$ and apply the weak
$L^1$ inequality to the conditional expectations of the upper
part, whose mass is $O(1/T)$.

Uniformly in $j\ge0$ and for large $z$,
$\mathbb E_* e^{-c|z-R_j|}\ll z^{-1/2}$. For
$j<z/(2\ln(3/2))$ use $R_j\le j\ln(3/2)$. For larger $j$
the maximal atom of the sum of $j$ gaps is $O(j^{-1/2})$,
by the negative binomial formula or Fourier inversion, and the
lattice spacing of $R_j$ is $\ln2$. Thus by (21), uniformly in
$n$,
$$
       Q_n(z)=\sum_{j<n}\mathbb E_* g(z-R_j)+O(z^{-1/2}).         \tag{24}
$$
For $n=\infty$ take the limit by (11) and the visit bound.

### 5.2. Two difference kernels

For $0<h<1/2$ use the linear operators
$$
 A_h^+ f(x)=\frac{f(x)-e^{-h}f(x+h)}{e^h-1},\qquad
 A_h^- f(x)=\frac{e^h f(x-h)-f(x)}{1-e^{-h}} .
$$
The monotonicity of the tail, including at its jumps, gives
$$
        A_h^+Q_n(z)\le e^{2z}\pi\{\rho_n>e^z\}
                              \le A_h^-Q_n(z).                   \tag{25}
$$
Indeed the left and right expressions are $t^2$ times averages
of the tail above and below $t$ over the adjacent multiplicative
intervals.

Take $h=z^{-1/27}$ and let $g^{[L]}$ denote the integral for
$g$ restricted to $S=\rho\le L$, where $L=z^K$ for a sufficiently
large fixed $K$. By (16), (23) and the integrand bound above,
$$
 0\le g-g^{[L]}\ll\min(e^{-c|x|},L^{-c})
                  \ll L^{-c/2}e^{-c|x|/2}.
$$
Thus in $A_h^\pm$ applied to (24), replacing $g$ by $g^{[L]}$
costs $O(h^{-1}L^{-c/2})$ by the visit bound. For
$f=A_h^\pm g^{[L]}$ we claim
$$
 \begin{gathered}
 |f(x)|\ll h^{-1}e^{-c|x|},\qquad
 {\rm Var}_{\mathbb R}(f)+\|f\|_\infty\ll 1+\ln L,\\
      \int f=e^{\mp h}\left(D/2+O(L^{-c/2})\right).              \tag{26}
 \end{gathered}
$$
Here variation means total variation as a function. For
$\psi_a(x)=e^x(a-e^x)_+$ both $\psi_a$ and its one-sided
derivative have variation $O(a^2)$, by scaling or by using
$e^x(a-2e^x)$ below $\ln a$ and zero above. Take $\psi_0=0$.
The ordinary first difference divided by $h$ is an average of
translates of the derivative. Thus $A_h^\pm\psi_a$ have
variation $O(a^2)$ uniformly in $h$. Apply this to
$\psi_S-\sum_i\psi_{b_i}$ on $S\le L$. Since $\sum_i b_i^2\le S^2$, (23) bounds the integral of these variations by
$O(1+\ln L)$. The functions vanish at infinity. This proves
the asserted norm bound, and integration of the translations
gives the last line. Truncation before estimating the variation
is important at order two.

### 5.3. The lattice average

Put $d=\ln2$, $\gamma=\ln3/d$, $j_0=z/v$. We show
$$
  \sum_{j<n}\mathbb E_* f(z-R_j)=
   \frac{\int f}{v}\,
       \Phi\left(\frac{n-j_0}{\sigma\sqrt{j_0}/v}\right)
                           +O(z^{-1/27})                          \tag{27}
$$
uniformly for the two $f$ in (26) and every cutoff. We detail
the rate, as retaining a single time would leave a lattice phase.

Restrict to $|j-j_0|\le\sqrt z\ln z$ and
$|z-R_j|\le(\ln z)^2$. The error is smaller than every inverse
power of $z$. For the second restriction use (26) and the
visit bound. Within it, for $j\le C z$ outside the first
restriction, the exponential moment in a neighborhood of zero
bounds the probability by
$O(\exp(-c\min((z-vj)^2/j,|z-vj|)))$ for $j\ge1$. For
$j>Cz$ with $C$ large use a negative exponential moment and
sum the exponential tail in $j$. The index zero is harmless.
In the retained region Stirling's formula gives
$$
 \begin{aligned}
  \Pr_*(S_j=l)&=\binom{l-1}{j-1}3^j4^{-l}
             = w_j\{1+O(z^{-1/2}\ln^4 z)\},\\
  w_j&=\frac{d}{\sigma\sqrt{2\pi_{\rm c}j_0}}
      \exp\left(-\frac{v^2(j-j_0)^2}{2\sigma^2 j_0}\right).
 \end{aligned}
$$
Here $\pi_{\rm c}$ is the circle constant. The mean and variance
of a gap are $4/3,4/9$. In the expansion about $l=4j/3$ one
has $d(l-4j/3)=v(j-j_0)+O((\ln z)^2)$, so the cubic term and
the changes of center and scale are within the stated error.
The sum of $w_j$ is bounded. By (26) even an absolute sum
over all lattice translates of $f$ is $O(h^{-1})$. We can
therefore replace the masses by $w_j$ and extend $l$ over
$\mathbb Z$ with error $O(z^{-1/2}h^{-1}\ln^4 z)$.
The periodic function being averaged is
$$
      P_f(t)=\sum_{l\in\mathbb Z}f(d(l+t)),
                   \qquad t=z/d-j\gamma .
$$
It has mean $(\int f)/d$ and variation $O(1+\ln L)$ by
partitioning the line into the intervals of the periodization.

By Lagarias's bound cited in §1.1,
$\|k\gamma\|_{\mathbb R/\mathbb Z}\gg k^{-13.3}$ for $k\ge1$.
Indeed, for $a$ a nearest integer to $k\gamma$,
$|k\gamma-a|=\gamma|a\log_3 2-k|$ and $a\asymp k$.
For $m$ consecutive phases use the geometric sum and the
Erdős–Turán inequality at cutoff $\lfloor m^{1/13.3}\rfloor$.
On $l\le k<2l$ the phases $k\gamma$ and zero are mutually
separated by at least $c l^{-13.3}$ on the circle. Sorting by
distance to zero thus gives
$\sum_{l\le k<2l}\|k\gamma\|^{-1}\ll l^{13.3}\ln(2l)$.
After division by $ml$ and dyadic summation this gives
discrepancy $O(m^{-1/13.3}\ln(2m))$. Applying the bounded
variation inequality and partial summation, the error on the
central range cut at any $n$ is at most
$$
 C z^{-1/2}(1+\ln L)(1+\sqrt z\ln z)^{1-1/13.3}\ln(2z)
                                    \ll z^{-1/27}.
$$
Here $w_j$ has variation plus maximum $O(z^{-1/2})$, and
$1/27<1/26.6$. Replace the sum of these weights by the
Gaussian integral with error $O(z^{-1/2})$ by the same
variation estimate, obtaining (27).

Equations (24)–(27) prove (8). The earlier errors are
$O(h^{-1}z^{-1/2}+h^{-1}L^{-c/2})$ and $e^{\mp h}=1+O(h)$.
Choose $K$ large enough in $L=z^K$. Both bounds in (25)
now have the required accuracy.

## 6. Location of the split and the log density path

### 6.1. A decomposition of measures

For real $u>1$ define a probability operator on finite measures by
$$
   \mathcal L_u\alpha
        =\sum_{g\ge1}\frac{a_g^u}{3\Lambda(u)}(F_g)_*\alpha .
$$
The probabilities are precisely $p_u(1-p_u)^{g-1}$. The
pointwise identity (3), with Haar scaling, gives
$$
 \rho_n^u\,d\pi=\Lambda(u)^n\mathcal L_u^n\pi+
 \sum_{r=0}^{n-1}\Lambda(u)^r
   \mathcal L_u^r\big(\mathcal D_u(b_{\cdot,n-1-r})\,d\pi\big).
                                                                    \tag{28}
$$
The terms are positive. In the range $u=2+\zeta/n$ with $\zeta$
real and bounded, $\Lambda(u)^r$ is bounded above and below
for $0\le r\le n$, and $D(u)\to D>0$. The first term has
bounded mass. Replacing each difference density by
$\mathcal D_u(b)$ costs bounded total variation before
normalization, by (18). Normalize the replacement and the
original by their respective masses of order $n$. This proves
the $O(1/n)$ approximation in Theorem 3.

At $u=2$, draw two independent length-$n$ gap words of
parameter $1/2$, condition on equality of their residues,
and draw $x$ uniformly in that common ball. The probability
of the conditioning event is $3^{-n}H_n(2)$, and the law of
$x$ is $\mathcal E_{n,2}$. Agreement in one more gap gives
the factor $a_g^2/3$ in (28). The first unequal gaps $g,h$
give the factor $b_{g,n-1-r}b_{h,n-1-r}$ in the remaining
coordinate $y=F_{(g_1,\ldots,g_r)}^{-1}x$. Agreement throughout
gives the first term of (28), with $r=n$. This proves the
common-length identity in §1.1. By the second line of (18)
the same total variation approximation holds on the enlarged
space including $r$, all its common gaps, the ordered pair at
the split and $y$. Use a separate mark for full agreement.
In particular the probability of full agreement is $1/H_n(2)$.

### 6.2. Simultaneous control at every depth

In the experiment of Theorem 3, conditional on any fixed
$0\le r<n$, we claim that for each $A>0$ there is a $C_A$
such that, with probability $1-O_A(n^{-A})$,
$$
    \max_{0\le j\le n}
       |\ln\rho_j(x)-\ln W_{\min(j,r)}|\le C_A\ln(n+1).           \tag{29}
$$
The constants are uniform for bounded $\zeta$. The estimate
through $j=r$ holds also for arbitrary $y\in\mathbb Z_3$
and $r=n$, with the same random gaps. We give the proof
because the observation depth can exceed the common length.

For $j\le r$, $\rho_j(x)\ge W_j$ from the sampled prefix.
Write $M_j(x)$ for the largest legal gain through $j$ gaps.
By the counting proof in §2,
$\rho_j(x)\ll(j+1)^2 M_j(x)$. The comparison in TS (3)
can be seen directly. Write $q=1-p_u<1/2$. If some competing
word $w$ of length $i\le r$ and total $s$ has gain larger than
$2^a\max_{k\le i}W_k$, $a\ge0$, the sampled total $l$ there
exceeds $s+a$. Its real offset is at most
$(i/3)3^i2^{-s-a}$. At fixed $l$ the number of sampled
prefixes satisfying this and the residue of $w$ is at most
$1+(i/3)2^{l-s-a}$ by spacing. Each has probability
$(p_u/q)^i q^l$. Sum over $l>s+a$, then all competing words
and $i$. The resulting bound is $O((r+1)^2 q^a)$ because
$2q$ is bounded away from one. Thus simultaneously
$M_j(x)\le 2^a\max_{k\le j} W_k$ except with that probability.
The drawdowns $\ln(W_k/W_j)$ for $k\le j\le r$ have
exponentially bounded upper tails uniformly in the indices,
since $\mathbb E_{p_u}a_g^{-\alpha}<1$ for a fixed small
$\alpha>0$. A union bound proves (29) through $r$.

For the lower bound after the split,
$\rho_{r+i}(x)\ge W_r\rho_i(y)$. The density of $\omega_u$
has uniformly bounded $L^{1+\delta}$ norm by §3 and is at
most $C\rho^u$. For $0<\epsilon<1$ we have
$\int_{\rho_i<\epsilon}\rho\,d\pi\le\epsilon$ by conditional
expectation. On $\rho\le\epsilon^{-1/4}$ use
$\rho^u\le\epsilon^{-(u-1)/4}\rho$. On the complement use
Hölder and (23). Thus $\omega_u\{\rho_i<\epsilon\}\ll \epsilon^c$ uniformly, taking $u$ close enough to two.
A union bound gives the desired lower estimate.

It remains to bound $\rho^\#(x)$ above by $W_r$ times a
polynomial in $n$. We may take the gaps under $p=3/4$ at
a bounded cost on $S_r\le C_1 n$ with $C_1$ large. Indeed
the probability ratio there is $\exp(O((S_r+r)/n))$,
and the excluded probability is exponentially small in
$n$ under either law. Under the tilt $3/4$ define
$$
      V_w=\frac{F_w(0)}{W_r}=\frac13\sum_{i=1}^r W_i/W_r .
$$
For a fixed sufficiently small $0<\alpha<1$,
$\mathbb E_* V_w^\alpha\ll1$ uniformly in $r$, by subadditivity
and the geometric sum of $(\mathbb E_*a_g^{-\alpha})^{r-i}$.
We may restrict to $V_w\le n^K$ with arbitrarily small
polynomial error by choosing $K$ large.

First give $y$ Haar law. At fixed $S_r=l$, the value
$W=3^r2^{-l}$ is fixed, and the number of retained words
whose ball contains a given $x$ is at most $1+n^K$.
Indeed their distinct $V_w$ differ by integers by the spacing
argument. A word of probability $W^2 3^{-r}$ sends Haar law
to density $3^r$ on its ball. Thus the mass at this total
with $\rho^\#(x)>n^J W$ is bounded by
$$
       (1+n^K)W^2\,\pi\{\rho^\#>n^J W\}
                       \ll (1+n^K)n^{-2J}                       \tag{30}
$$
by (23). Sum over $O(n)$ totals and change the law of $y$
from Haar to $\omega_u$ by Hölder on the product space.
Taking $J$ sufficiently large after $K$ proves the upper
estimate. This finishes (29), including $r=0$ with the
empty word.

### 6.3. Projection and functional limit

For $0\le m\le n$, every component with $r\ge m$ has exactly
the projected tilted law. The variation distance in (9) is
therefore at most $\Pr(r<m)+O(1/n)$. For the reverse bound
let $l=\lceil C\ln(n+1)\rceil$. If $m<l$ the claimed accuracy
already holds. Otherwise test the event
$$
                \rho_m>e^{vl/2}\rho_{m-l}.                       \tag{31}
$$
Under $\nu_{p_u}$ it has probability $1-O(n^{-2})$. Use (29)
through $m$ for the sampled prefix and a lower deviation
bound on the last $l$ log gains, whose mean per step tends to
$v$. Choose $C$ large after the constant in (29) at $A=3$,
so that the log errors total less than $vl/4$. In components
with $r\le m-l$, (29) makes (31) have probability $O(n^{-2})$
since both log gains there are the same. The intervening
components have total probability $O(l/n)$. Thus the distance
is $\Pr(r<m)+O(l/n)$. For $m\ge n$ project further to $n$
for the lower bound and use one as the upper bound.
Finally $\Lambda(2+\zeta/n)^r=e^{v\zeta r/n}(1+O(1/n))$
uniformly for $r\le n$. Riemann summation proves (9).

In the approximating experiment extend the $r$ sampled gaps
to $n$ gaps independently of $r$. The law of all $n$ differs
in total variation by $O(n^{-1/2})$ from the product at
$3/4$, since the relative entropy for one gap is
$O((p_u-3/4)^2)$ by the geometric formula. Use Pinsker's
inequality. The invariance principle at $3/4$ applies to
$\ln W_j$ with drift $v$ and variance per step $\sigma^2$.
Joint convergence with $r/n$ follows by independence. The
operation of stopping a continuous path is continuous in the
uniform norm and the stopping parameter. Estimate (29) and
the coupling from (28) prove (10). At $u=2$ use the marked
coupling. This proves Theorem 3.

## 7. The last increment and positive odd representatives

The projection in (9) has a different behavior if we use one
martingale increment. In particular it is possible to recover
the positive-representative moment from the **ordinary** law
using only a small number of extra trits. Plain total variation
would give an exponentially costly error for this observable.

Let $\mathcal O_m=\{1,3,\ldots,2\cdot3^m-1\}$ and write $U_m$
for the representative in $\mathcal O_m$ of a ternary point.
For $m=0$ this is one. Define
$$
 \begin{gathered}
 \Delta_k=\rho_{k+1}-\rho_k,\qquad
 d\mathcal V_k=(\Delta_k)^2\,d\pi,\qquad
 \mathcal R_m=3^m\int U_m^{-2}\,d\nu_{3/4},\\
 B_{m,N}=3^m\int U_m^{-2}\rho_{m+N}^2\,d\pi .
 \end{gathered}                                                    \tag{32}
$$
The use of $\mathcal R_m$ avoids confusion with the random
walk in §5. Here and below sums over $z$ range over $\mathcal O_m$.

**Theorem 4.** Uniformly in $m,N\ge0$, for every $A>0$,
$$
 \sum_z\left|\mathcal V_{m+N}\{U_m=z\}
       -D\nu_{3/4}\{U_m=z\}\right|\ll_A (N+1)^{-A}.              \tag{33}
$$
There is an absolute finite $C$ independent of $A$ such that
$$
 \sum_z\frac{3^m}{z^2}\left|\mathcal V_{m+N}\{U_m=z\}
       -D\nu_{3/4}\{U_m=z\}\right|
                 \ll_A (m+1)^C(N+1)^{-A}.                        \tag{34}
$$
In particular, for every fixed $\epsilon>0$ and $N\ge m^\epsilon$,
$$
 B_{m,N+1}-B_{m,N}
       =3^m\int U_m^{-2}\,d\mathcal V_{m+N}
       =D\mathcal R_m+O_{A,\epsilon}((m+1)^{-A}).                 \tag{35}
$$
There is a constant $C_m$ of size $O((m+1)^2\ln(m+2))$ such
that
$$
    B_{m,N}=D N\mathcal R_m+C_m
                       +O_A((m+1)^C(N+1)^{-A}).                  \tag{36}
$$
One can replace $D$ in the normalization of (35) by the observed
total $\mathcal V_{m+N}(\mathbb Z_3)=H_{m+N+1}(2)-H_{m+N}(2)$
for large $m$, retaining the same accuracy for the resulting
estimate of $\mathcal R_m$.

For (33), truncate (28) at $r=m$ at order two and subtract
the two neighboring depths. On every union of depth-$m$ cells
the difference of the square densities integrates to
$\mathcal V_{m+N}$ by conditional expectation. The common
prefix of length $m$ carries the difference of total masses
$D_N(2)$ with exactly the projected tilt. The preceding splits
cost at most
$\sum_{j\ge N}\|I_{j+1}-I_j\|_1$, giving (33) by (18).
For (34) a direct multiplication by $3^m$ would lose the
asserted range of $N$.

### 7.1. The real labels of the preimages

Let $Sx=(3x+1)/2^{v_2(3x+1)}$ on positive odd integers,
$t_x=\sum_{j<m}v_2(3S^jx+1)$ and
$$
 \mathcal A_{m,z}=\{x\text{ positive odd}: S^m x=z\},\qquad
 w_x=\frac{3^m2^{-t_x}}z
    =\frac1x\prod_{j<m}\frac{3S^jx}{3S^jx+1}
                             \quad (x\in\mathcal A_{m,z}).
$$
Write $\mathcal A_m$ for their disjoint union. At $z$ every
legal word of length $m$ reads back to a unique such $x$,
since each inverse $(2^g z-1)/3$, if integral, is positive
and odd. Conversely every listed $x$ supplies one word.
At $m\ge1$ the representative $3^m$ has no word, and at
$m=0$ there is only $x=z=1$. At $z+3^m q$ the same inverse
gives the ternary point $x+2^{t_x}q$. Consequently
$$
 \begin{aligned}
 a_m(z)&=\frac{3^m}{z^2}\nu_{3/4}\{U_m=z\}
            =\sum_{x\in\mathcal A_{m,z}}w_x^2,\qquad
      \mathcal R_m=\sum_z a_m(z)\le\sum_{x\ge1}x^{-2},\\
 F_{z,N}(q)&=\frac{\rho_{m+N}(z+3^m q)}z
          =\sum_{x\in\mathcal A_{m,z}}w_x\rho_N(x+2^{t_x}q).
 \end{aligned}                                                     \tag{37}
$$
The second identity also holds almost everywhere for $N=\infty$
by the branch identity for the density. The first line is the
usual positive inverse identity of
[Weaver, 176 v1, §5](https://rstation.ai/problems/collatz/papers/176/v1).
In addition,
$$
                 \sum_{x\in\mathcal A_m} w_x\ll m+1.              \tag{38}
$$
For $t_x\le8m$, $x\le1/w_x=z2^{t_x}3^{-m}\le2^{8m+1}$,
so the bound follows by harmonic summation. For larger totals
sum $3^m2^{-t_x}$ over all words using the exponential bound
in §2. Each word has a unique representative.

### 7.2. Simultaneously bounding the other contributions

On the disjoint union of the $q$ spaces over $z$ use measure
$\lambda_m=\sum_z\pi$, with no division by the number of
representatives. On each space define
$$
 c_x=w_x\rho^\#(x+2^{t_x}q),\qquad
 F=\sum_{x\in\mathcal A_{m,z}}c_x,\qquad
 J=\sum_{x\ne y\in\mathcal A_{m,z}}c_x c_y .
$$
We claim, for some absolute $C,\delta>0$,
$$
 \|J\|_{L^{1+\delta}(\lambda_m)}\ll (m+1)^C,\qquad
 \|J\|_{L^1(\lambda_m)}\ll (m+1)^2\ln(m+2).                      \tag{39}
$$
The apparent issue with the supremum in $c_x$ is that a
different depth might maximize each summand. We handle this
by summing a pointwise cap over the possible early depths.

By (23), (38),
$$
 \int F\,d\lambda_m\ll m+1,\qquad
 \lambda_m\{F>T\}\ll (m+1)^2 T^{-2}.                              \tag{40}
$$
Indeed each summand has integral at most $Cw_x\sqrt{\lambda_m(E)}$
on any set $E$ by integrating its weak square tail. Sum and
take $E=\{F>T\}$. The specific gain from the different labels
is that some constants $b,c>0$ satisfy
$$
 \lambda_m\{F-\max_x c_x>T\}\ll T^{-2-c}
               \qquad(T\ge2,\ m\le T^b),                         \tag{41}
$$
using zero as the maximum on empty rows.

Here is a proof with the order of choices. Write $d_0,c_0>0$
for the constants in the joint large-density estimate used
in (15), so two values of $\rho^\#$ above $L$ cost
$O(L^{-2-c_0})$ when $H\le L^{d_0}$. Choose a small
$\alpha>0$, and call $w_x\ge T^{-\alpha}$ the large labels.
There are at most $T^\alpha$ of them in all, since $w_x\le1/x$.
For two different such labels at a common $z$ order the
totals by $t_x\le t_y$. Their arguments obey
$$
    y+2^{t_y}q=2^e(x+2^{t_x}q)+(y-2^e x),\qquad
           2^e=2^{t_y-t_x}=w_x/w_y\le T^\alpha .
$$
The translation is nonzero by oddness if $e>0$, and by
distinctness if $e=0$. The height is $O(T^{2\alpha})$.
For $\alpha$ sufficiently small the cost of two large labels
with $c_x,c_y>T^{1-2\alpha}$ is therefore
$$
       O(T^{2\alpha-(1-2\alpha)(2+c_0)})=O(T^{-2-c_1})
$$
for some $c_1>0$. Outside this event all large labels except
at most one contribute at most $T^{1-\alpha}$ in total.

Choose $0<\xi<\alpha/4$. For the small labels discard any
$q$ with $w_xG(x+2^{t_x}q)>T^{1-\xi}$ for even one such $x$.
By (12) the cost over all rows is at most
$$
 T^{-2+2\xi}\sum_{x\ge1}\min(x^{-2},T^{-2\alpha})
                                      \ll T^{-2+2\xi-\alpha}.
$$
On the remaining points take $l=\lfloor T^b\rfloor$ with
$0<b<\xi/4$, $m\le T^b$. For any fixed $0\le i\le l$ the
small-label part of $F_{z,i}$ consists entirely of words
whose gains at **all** prefixes are at most $zT^{1-\xi}$.
Indeed the first $m$ gaps read back at the positive integer
$z$, where each prefix gain is at most $z$ by positivity
of the integer ancestor and of the affine addition. The rest
uses the just imposed bound on the gain at the shifted point.
Thus by the pointwise cap estimate in §2 the sum at this
$i$ is at most $C(m+i+1)^2 T^{1-\xi}$. Sum over $0\le i\le l$
to bound even the sum of the separate maxima through $l$
by $O(T^{1-\xi+3b})$. For all larger depths the extra
contribution has $L^1(\lambda_m)$ norm at most
$$
 \sum_{x\in\mathcal A_m}w_x
       \sum_{i\ge l}\|\rho_{i+1}-\rho_i\|_1
                       \ll_A (m+1)(l+1)^{-A}
$$
by (11), (38) and Haar invariance. Markov's inequality at
$T/4$ gives any required power. This proves (41) for large
$T$ and hence in the stated range by increasing the constant.

To finish (39), $J\le 2F(F-\max c_x)$ and $J\le F^2$.
For small $\epsilon>0$ and $T^{1-\epsilon}\ge (m+2)^{1/b}$
use (40) at $T^{1+\epsilon}$ and (41) at $T^{1-\epsilon}$.
For some $c_2>0$ this gives
$$
  \lambda_m\{J>2T^2\}\ll(m+1)^2 T^{-2-c_2}.
$$
Below the polynomial threshold use the lesser of
$O((m+1)/T)$ and $O((m+1)^2/T^2)$ from (40).
Integrating proves both estimates of (39).

### 7.3. Removing the mixed terms

Put $c_{x,N}=w_x\rho_N(x+2^{t_x}q)$, and define $J_N$ as $J$
with $c_{x,N}$ in place of $c_x$, including $N=\infty$.
By (11), (38),
$$
   \int\sum_x |c_{x,N}-c_{x,\infty}|\,d\lambda_m
                       \ll_A (m+1)(N+1)^{-A}.
$$
On $F\le N+1$ bound $|J_N-J_\infty|$ by twice $F$ times the
sum in this integral. On the complement use $2J$ with (39)
and (40). To obtain arbitrary orders in the second bound take
the cutoff $(N+1)^K$ instead of $N+1$, choose $K$ large for
the desired order, and then increase the order in (11) for
the first bound. The polynomial power of $m+1$ is independent
of these choices. Hence
$$
        \|J_N-J_\infty\|_{L^1(\lambda_m)}
                         \ll_A (m+1)^C(N+1)^{-A}.                \tag{42}
$$
Now integrate the square in (37) over $q$. The diagonal is
exactly $a_m(z)H_N(2)$ at each $z$. We obtain (36) with
$$
                 C_m=C_0\mathcal R_m+\int J_\infty\,d\lambda_m .
$$
In the difference at two consecutive depths use the bound
(42) **before** summing the absolute errors over $z$, and
(18) on the diagonal. The conditional expectation identity
on each such row proves (34), hence (35). This proves
Theorem 4.

### 7.4. Large values on the same rows

There are $b,c>0$ such that, uniformly in $m\le T^b$, $T\ge2$,
$0\le N\le\infty$, we have
$$
 \begin{aligned}
 3^m T^2\pi\{\rho_{m+N}>T U_m\}
    &=\kappa\sum_{x\in\mathcal A_m} w_x^2
        \Phi\left(\frac{N-\ln(T/w_x)/v}
                         {\sigma\sqrt{\ln(T/w_x)}/v^{3/2}}\right)\\
    &\quad +O\left(\mathcal R_m(\ln T)^{-1/27}+T^{-c}\right)\\
    &=\kappa\mathcal R_m
       \Phi\left(\frac{N-\ln T/v}{\sigma\sqrt{\ln T}/v^{3/2}}\right)
                                 +O((\ln T)^{-1/27}).             \tag{43}
 \end{aligned}
$$
The error estimates also hold as a sum of absolute errors over
the rows, comparing the respective contributions. In the two
main terms use only the labels in the row and $a_m(z)$ in
place of $\mathcal R_m$ for that comparison.

For the lower bound sum the single-label tails of $c_{x,N}$
at $T$ on each row. Subtract the overcount. With two or more
successes, their number is at most twice the number remaining
after removal of one largest $c_x$. The integral of this excess
is $O(T^{-2-c})$ by (41) and integration of its tail divided
by $T$. For the upper bound, if $F_{z,N}>T$, some single
term exceeds $T-T^{1-\epsilon}$ unless $F-\max c_x> T^{1-\epsilon}$, by removing a largest $c_x$ again.
Take $\epsilon$ small, then shrink $b,c$ in (41) to bound
the exceptional cost by $O(T^{-2-c})$.
Each single-label tail is evaluated by (8) because
$x+2^{t_x}q$ is Haar. The changed threshold gives an additional
$O(T^{-\epsilon}w_x^2)$ error in the scaled main term.
Indeed as a function of $d\ge1$ the derivative of
$\Phi((N-d/v)/(\sigma\sqrt d/v^{3/2}))$ is $O(d^{-1/2})$
uniformly in $N$, using boundedness of the normal density
and of its product by the argument. This also proves the
second equality by
$\sum_{x\in\mathcal A_m} w_x^2\ln(1/w_x)\ll\sum_{x\ge1}x^{-3/2}$.

### 7.5. What these observations measure

By [176 v1, (23), (26)](https://rstation.ai/problems/collatz/papers/176/v1),
$\mathcal R_m$ tends to the sum of the squared limiting weights
over escaping positive odd sources, positive precisely when
such a source exists. That equivalence is prior work.
Thus for example the observable (35) with
$N=\lceil m^\epsilon\rceil$, divided by the ordinary total
increment, has this same limit. So does (43) divided by
$\kappa$ for $N=\infty$ and polynomially growing $T$ of
sufficiently large degree. Formula (34) keeps the individual
representatives even when they move. Compare the distinct
counts on actual positive orbits in
[One-period sources, (6)–(9)](period-scale-sources.md).
Here the finite observable only uses the ordinary cylinder
law. Neither (34) nor (43) proves that the limit is zero,
and a zero limit would still allow a nontrivial positive cycle.
