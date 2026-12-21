# Sharp fluctuations in the number of corrected Syracuse heights

The sum over divergent odd sources in Weaver's tilted moment
has a boundary value at every $1+i\tau$ with $\tau\ne0$. If
there is any such source, the boundary values have peaks at
least quadratic in frequency. We determine the exact upper
growth exponent, recover the values from finite ternary laws
and give a sharp two-sided discrepancy estimate for the
counting function. The same conclusions hold unconditionally
for the corrected heights on first arrivals at 1.

The discrepancy has a simple arithmetic scale. Write
$\gamma=\log_2 3$, let $\|u\|$ denote distance to a nearest
integer and put
$$
       \mathcal E_c(t)=\sup_{q\ge1,\ q\in\mathbb Z}
                             \frac{\exp(-ct\|q\gamma\|^2)}q .
                                                                    \tag{1}
$$
The local maximal relative error at log height $t$ is bounded
above and below by this function with two fixed positive
values of $c$. In particular it is always at least of order
$t^{-1/2}$. The lower bound uses the discreteness of the
signed measure driving a renewal equation.

## 1. Heights and statements

Let $\mathcal O$ be the positive odd integers and set
$$
 g(x)=v_2(3x+1),\qquad Sx=(3x+1)2^{-g(x)},\qquad
 t_j(x)=\sum_{i<j}g(S^i x),\qquad
 f_j(x)=\prod_{i<j}\frac{3S^ix}{3S^ix+1}.
$$
Indices start at zero. Write $f_\infty=\lim_j f_j$.
For the shortcut map $T(2v)=v,\ T(2v+1)=3v+2$ and the ordinary
positive map $C(2v)=v,\ C(2v+1)=6v+4$ one has
$S^j x=T^{t_j(x)}x=C^{t_j(x)+j}x$. Intervening values are at
least the next odd state. Initial halvings reach an odd state
and every cycle contains an odd state. Thus escape and
periodicity agree between the three conventions. Any unbounded
positive trajectory tends to infinity since repetition would
force eventual periodicity.

We consider two cases first.

* On the set $\mathcal A$ of escaping odd starts take
  $\Phi(x)=x/f_\infty(x)$. In this case put
  $b=\lim_{X\to\infty}(2/\ln X)\sum_{x\in\mathcal O,\ x\le X}f_\infty(x)/x$.
* On the set $\mathcal A$ of odd starts reaching 1 take
  $\Phi(x)=x/f_j(x)=2^{t_j(x)}/3^j$ with $j$ the first arrival,
  including time zero. In this case no escape assumption is
  involved.

In either case define
$$
 \begin{gathered}
 Z(s)=\sum_{x\in\mathcal A}\Phi(x)^{-s}\quad(\Re s>1),\qquad
 M(t)=2^{-t}\#\{x\in\mathcal A:\Phi(x)\le 2^t\},\\
 d=2-\gamma,\qquad D=d\ln2=\ln(4/3),\qquad
 \Lambda(s)=\frac{3^{s-1}}{2^s-1}.
 \end{gathered}                                                     \tag{2}
$$
Thus the first $Z$ is exactly the series in
[Weaver, 176 v1, (23)–(24)](https://rstation.ai/problems/collatz/papers/176/v1)
on the real axis. Let $\mu$ be the irrationality exponent of
$\gamma$, namely the supremum of $\nu$ for which
$|\gamma-p/q|<q^{-\nu}$ infinitely often, $q\ge1$. Put
$\omega=\mu-1$. Then $1\le\omega<\infty$ by rational
approximation and, for example,
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24)
applied to $1/\gamma$.

**Theorem 1.** In both cases the function
$$
                  F(s)=(1-\Lambda(s))Z(s)                         \tag{3}
$$
has continuous derivatives of every order up to $\Re s=1$,
bounded on every strip $1\le\Re s\le L<\infty$. On that line it is the
Fourier transform of a finite signed **atomic** measure on
log heights, with finite absolute moments of all orders.
Set $c_0=F(1)/D$. On escape $c_0=b/2$ and $c_0>0$ if there
is any escaping start. On first arrivals at 1,
$$
             c_0=\frac{E(1)}{4D}>0,\qquad
 E(1)=\lim_{j\to\infty}3^j\Pr_{1/2}(Y_j=1\bmod3^j),              \tag{4}
$$
where $Y_j$ is the ordinary Syracuse residue defined in §6.
In both cases $Z(s)-c_0/(s-1)$ has continuous derivatives of
all orders up to the boundary, locally there. We use boundary
values from the right throughout.

Suppose $c_0>0$. Then for all large $t$ and some $c,C>0$,
$$
 \boxed{\quad \mathcal E_C(t)\ \ll\
        \sup_{0\le u\le2}|M(t+u)-c_0|\ \ll\ \mathcal E_c(t).\quad} \tag{5}
$$
In particular $M(t)\to c_0$. For every $\rho\ge1$,
$$
     M(t)-c_0=O(t^{-1/(2\rho)})
        \quad\Longleftrightarrow\quad
                \inf_{q\ge1} q^\rho\|q\gamma\|>0.                 \tag{6}
$$
The little-oh version holds with $q^\rho\|q\gamma\|\to\infty$.
Thus the supremum of the exponents of power decay in $t$ is
exactly $1/(2\omega)$, including the endpoint precisely as
in (6). If $L(t)$ denotes the supremum in (5), then
$$
   \liminf_{t\to\infty}\frac{-\ln L(t)}{\ln t}=\frac1{2\omega},
   \qquad
   \limsup_{t\to\infty}\frac{-\ln L(t)}{\ln t}=\frac12 .           \tag{7}
$$

**Theorem 2.** Put $V(T)=\sup_{1\le|\tau|\le T}|Z(1+i\tau)|$.
When $c_0>0$ there are $c,C>0$ such that for large $T$,
$$
 \max_{1\le q\le cT}\|q\gamma\|^{-2}\ \ll V(T)\ll\
                   \max_{1\le q\le CT}\|q\gamma\|^{-2}.           \tag{8}
$$
Consequently
$$
       \liminf_{T\to\infty}\frac{\ln V(T)}{\ln T}=2,\qquad
       \limsup_{T\to\infty}\frac{\ln V(T)}{\ln T}=2\omega .
                                                                    \tag{9}
$$
In particular $Z(1+i\tau)=o(|\tau|^2)$ as $|\tau|\to\infty$
in the escaping case if and only if there is no positive
escape. Formula (29) below gives this test using only limits
of finite ternary data. There is no upper bound of this strength
in the proof. An additional positive cycle would make no
contribution to the escaping series.

### 1.1. A larger class of heights

We prove (3), (5)–(9) for a general set
$\mathcal A\subseteq\mathcal O$ and heights $\Phi(x)$ on it.
Assume for some $K<\infty$ and $\delta>0$ that
$$
 \begin{gathered}
 x\le\Phi(x)\le Kx,\qquad
 V\subseteq\mathcal O,\qquad \sum_{x\in V} x^{-1+\delta}<\infty,\\
 x\notin V\quad\Longrightarrow\quad
 \begin{cases}
     x\in\mathcal A\ \Longleftrightarrow\ Sx\in\mathcal A,\\
     \Phi(x)=2^{g(x)}\Phi(Sx)/3\quad(x\in\mathcal A).
 \end{cases}
 \end{gathered}                                                     \tag{10}
$$
The lower bound and the sharp rates require $c_0>0$.
In general $c_0\ge0$, and $M(t)=c_0+O(\mathcal E_c(t))$.

To check the two examples, the reciprocal sum on any simple
odd segment is bounded absolutely. In an octave $[2^l,2^{l+1})$,
take $j=\lfloor l/2\rfloor$ shortcuts. At most $O(2^l e^{-cj})$
starts have more than $3j/5$ odd departures by the parity
bijection and binomial tail. Other images are bounded by
$2^{l+1-j}3^{3j/5}+(3/2)^j$. They are distinct on a simple
shortcut path except for at most $j$ terminal indices. Inserting
the even states between distinct odd sites preserves simplicity,
since a repeated even state repeats the next odd one.
As $3\gamma/5<1$, there is a power saving in the octave.
Here the parity bijection follows by induction since adding
$2^j$ preserves the first $j$ parities and changes the endpoint
by a power of three. This is the simple segment
argument of [Valbuena](https://doi.org/10.5281/zenodo.23025885)
and 176 §5.1. It gives a uniform positive lower bound for the
products through a first visit or on escape, and $f_\infty=0$
on a path eventually periodic by the loss per lap.
The height recursion follows from the first step. Use
$V=\varnothing$ on escape and $V=\{1\}$ for first arrivals.
The same proof permits first arrivals in any set $V$ satisfying
(10), with $\Phi(x)=x/f_j(x)$ through the first entry.

### 1.2. Inputs and comparisons

Our dynamical averaging input is
[Integer clocks, (34a)](../integer-clocks.md) (IC) with the
single modulus 3. The scalar renewal equation for bounded
functions of the input and small divisors is in
[Entrance densities, §§2–4](../density-rate.md) (DR).
[Last record, §3](../rational-restart.md) (RR) uses a
Gaussian average of an irrational rotation for a joint law.
The real terminal coordinate and the natural measure on it
are treated in [All dates, (20)](../all-dates.md),
[Rank layers, §7](../rank-layers.md) and
[175 v1](https://rstation.ai/problems/collatz/papers/175/v1).
Those natural samples use an interval in the original start.
Here we cut off the corrected height itself. That distinction
allows both total variation of the signed error on log heights
and its use in lower bounds.

The limit of $(s-1)Z(s)$ on the real axis in the escaping
case is 176 (24). We also obtain it here by partial summation.
The phase measures in
[Weaver's supplement to post 93, rev. 2, §§3–6](https://rstation.ai/api/v1/comments/_g51rkPiOsuGdiQo/attachment?revision=2)
are weighted by the inverse **square** of the height or start,
and rotation is sampled in a stopped occupation clock.
The series here is on the line of real part one, and (5)
estimates an ordinary sharp threshold in the heights.
The function $\Lambda$ also occurs in
[The critical energy](critical-energy-profile.md), where
the order of an integral of the ordinary density is varied.
The series in (2) is over positive integers.

## 2. The signed measure on log heights

Write $\delta_u$ for the unit mass at $u$ and define locally
finite measures
$$
 \eta=\sum_{x\in\mathcal A}\frac1{\Phi(x)}\delta_{\log_2\Phi(x)},
 \qquad
 C_j=\sum_{x\in\mathcal A}
      \frac{\mathbf1_{x\equiv j\bmod3}-1/3}{\Phi(x)}
                                      \delta_{\log_2\Phi(x)}
                                \quad(0\le j\le2).               \tag{11}
$$
The measure $\eta$ has bounded mass on every unit interval by
(10). In the total variation $|C_j|$ we first combine the terms
at each common height and then take the absolute values.

**Lemma 1.** For every $A>0$, $\int(1+|u|)^A\,d|C_j|(u)<\infty$.

**Proof.** On $2^l\le x<2^{l+1}$ let $p=\lfloor c l\rfloor$
for a sufficiently small fixed $c>0$. Omit starts visiting $V$
at an odd date $i$ with $t_i\le p$. For $v=S^i x\in V$ on
such a visit one has $v\ge2^{l-p}$. Their reciprocal mass is at most
$$
       2^{-l}\sum_{i=0}^p\sum_{v\in V\cap[2^{l-p},\,2^{l+1+p}]}
            \#\{x\text{ in the octave}:S^i x=v,\ t_i\le p\}
                  \ll 2^{3p}\,2^{-\delta(l-p)} .                \tag{12}
$$
Indeed $T^k x\le2^k x$ on positive integers, and for a fixed
$v$ at most $\sum_{k\le p}2^k$ reverse binary words are possible
over all dates. Bounding the number of targets by the upper
endpoint times the reciprocal sum gives (12).

On the remaining odd starts the label
$$
       \mathcal L_p(x)=(\min(v_2(x),p),J_p(x),T^p x)
$$
determines membership and the exact height when present.
Here $J_p$ counts odd departures in $p$ shortcuts. If $T^p x$
is even, continue its halvings to the next odd point $y$,
using $a=v_2(T^p x)$ additional steps. Otherwise put
$y=T^p x$, $a=0$. Then $y=S^{J_p}x$ and (10) gives
$\Phi(x)=2^{p+a}3^{-J_p}\Phi(y)$, with membership read at $y$.
One may use this formula on all labels, clipping the test to
a bounded range on omitted starts.

IC (34a) says that for any interval of length $H$ and any
$|G|\le1$ on these labels, the absolute value of
$$
 \sum_{x\text{ in the interval}}
            (\mathbf1_{x\equiv j\bmod3}-1/3)G(\mathcal L_p(x))
$$
is $O_A(Hp^{-A}+2^p)$. The first coordinate allows restricting
to odd starts. Test with any bounded function of the height
of modulus at most one times $2^l/\Phi(x)$, zero on nonmembers.
By (12) the total variation of the octave contribution to
$C_j$ is $O_A((1+l)^{-A})$. Its support lies in
$[l,l+1+\log_2 K]$. Summing with spare powers proves the lemma.
$\square$

Put $P=\sum_{g\ge1}2^{-g}\delta_{g-\gamma}$ and
$\sigma=\eta-P*\eta$. The mean of $P$ is $d$ and its variance
is two. For $Sy=x$ the possible predecessors are
$y=(2^g x-1)/3$, one for each $g\ge1$ with
$x\equiv(-1)^g\bmod3$. Consequently
$$
 \begin{aligned}
 \sigma
 &=\sum_{g\ge1}3\cdot2^{-g}\delta_{g-\gamma}*C_{(-1)^g\bmod3}
      +R_V,\\
 R_V
 &=\sum_{y\in V}
    \left(\frac{\mathbf1_{y\in\mathcal A}}{\Phi(y)}
                        \delta_{\log_2\Phi(y)}
      -\frac{3\cdot2^{-g(y)}\mathbf1_{Sy\in\mathcal A}}{\Phi(Sy)}
                     \delta_{\log_2\Phi(Sy)+g(y)-\gamma}\right).
 \end{aligned}                                                     \tag{13}
$$
Terms with indicator zero are omitted. The predicted height
in the second term is between $y+1/3$ and $K(y+1/3)$.
It follows from (10) and Lemma 1 that $\sigma$ is a finite
signed atomic measure with all absolute moments and support
bounded on the left. Taking transforms gives
$$
        F(s)=\int 2^{-(s-1)u}\,d\sigma(u),\qquad \Re s\ge1,       \tag{14}
$$
where equality with (3) is initially on the open half-plane.
Indeed $\sum_{g\ge1}2^{-g}2^{-(s-1)(g-\gamma)}=\Lambda(s)$.
The derivatives extend continuously to the line by domination.
At $s=1$ we have $\Lambda'(1)=-D$. On the rest of the line
$|\Lambda|\le1$ and equality in the triangle inequality with
$\Lambda=1$ would require both $\tau\ln2$ and $\tau\ln3$ to
be integral multiples of $2\pi$, which is impossible.
Subtracting $F(1)/(D(s-1))$ therefore gives the asserted
boundary regularity, by Taylor expansion with integral remainder.

### 2.1. The constant for a first visit

For first visits to a fixed odd $v$ use $\Phi(x)=v2^{t_j(x)}/3^j$
at the first date $j$. Let $\eta_j^*$ be the part of $\eta$
with this date. Then
$$
      \sigma(\mathbb R)=\lim_{j\to\infty}\|\eta_j^*\|
       =
       \begin{cases}
        E(v)/v,&v\text{ nonperiodic},\\
        (1-3^r2^{-t_r(v)})E(v)/v,&v\text{ of least period }r.
       \end{cases}                                                 \tag{15}
$$
Here $E(v)$ is as in (4) at $v$. For the first equality one
can keep the date as an extra discrete label in Lemma 1,
because on the retained starts it is $J_p$ plus the first date
at $y$. Thus (13) holds with the date on the left, increasing
it by one in the predecessor terms, with variation summable
over **all** dates. The left side at date $j$ is
$\eta_j^*-P*\eta_{j-1}^*$, with $\eta_{-1}^*=0$.
Taking total masses telescopes. For the second equality,
the reciprocal mass at date $j$ without the first-visit
condition is the ordinary ternary density at $v$ divided by
$v$, by inverse gaps. In the periodic case subtract precisely
the visits at date $j-r$ times the lap gain, since an earlier
visit entails one at that date. This gives (15) by
[Everywhere trace, Theorem 1](../ternary-envelope.md) and
[Rational traces, Theorem 1](../ternary-rationals.md).
In particular $0<E(v)<\infty$ at positive odd units, and at
$v=1$ the lap gain is $3/4$. This proves (4).

For an escaping odd unit $v$ the contribution of its entire
predecessor set to the escaping count is the first-visit
count with the heights multiplied by $\Phi(v)/v$. Thus, once
the limit for $M$ is proved, it gives
$c_0\ge E(v)/(D\Phi(v))>0$. A nonunit escaping start produces
an escaping unit in one step. Also the limit for $M$ gives
$\sum_{\Phi(x)\le X}1/\Phi(x)=c_0\ln X+o(\ln X)$ by partial
summation. Replacing this cutoff by $x\le X$ costs $O(1)$
by (10). This proves $b=2c_0$ directly, agreeing with 176 (24).

## 3. Resolving the renewal equation on a unit interval

Let $U=\sum_{j\ge0}P^{*j}$ and
$K_0(v)=2^{-v}\mathbf1_{v\ge0}$. Put
$$
   G_t(j)=\sqrt{\frac{d}{4\pi t}}\,
          \exp\left(-\frac{d^3(j-t/d)^2}{4t}\right),\qquad
   B(v)=2^{1-\{v\}}\quad(\{v\}\in[0,1)).
$$
We will use the uniform estimates
$$
 \begin{aligned}
  \sup_{a\in\mathbb R}U([a,a+1])&<\infty,\\
  (K_0*U)(t)&=\sum_{j\in\mathbb Z}G_t(j)B(t+j\gamma)
                                      +O(t^{-1/2})\quad(t\ge1).
 \end{aligned}                                                     \tag{16}
$$
The value $B(0)=2$ keeps the closed upper endpoint of the
height test.

Here are details of the Gaussian approximation. For a sum
of $j\ge1$ ordinary gaps the probability at integer $l$ is
$p_j(l)=2^{-l}\binom{l-1}{j-1}$ for $l\ge j$, zero otherwise.
The corresponding position for $P^{*j}$ is $l-j\gamma$.
Uniformly in $l$, with $v=(l-2j)/\sqrt j$,
$$
   \left|p_j(l)-\frac1{\sqrt{4\pi j}}e^{-v^2/4}\right|
            \ll j^{-1}(1+|v|^3)e^{-c v^2}+e^{-c j}.              \tag{17}
$$
Indeed at $|l-2j|\le c_1j$ write the binomial coefficient as
$(j/l)\binom l j$. Stirling gives the prefactor
$(4\pi j)^{-1/2}(1+O(j^{-1}+|v|/\sqrt j))$ and the entropy
exponent $-v^2/4+O(|v|^3/\sqrt j)$. Choose $c_1$ small and
apply the mean value bound to the exponential. Outside this
range use the geometric exponential moment, which gives even
$O(e^{-c(j+|l-2j|)})$ for the probability. This last bound
also applies for any fixed positive relative deviation, with
the constant adjusted.

For $t\ge1$ only $t/(2d)\le j\le2t/d$ are needed up to an
exponentially small error for $U$ on $[t,t+1]$. The other
indices use the last tail estimate. On the central range
sum (17) at the at most two permitted totals per index,
using $v=(t-dj+O(1))/\sqrt j$. This gives bounded mass.
On intervals to the left of 1 the large indices give a
summable geometric tail by positive drift. This proves the
first assertion in (16).

For the second, sum at
$l=\lfloor t+j\gamma\rfloor-k$, $k\ge0$, with weights
$2^{-k-\{t+j\gamma\}}$. Terms $k>\sqrt t$ cost
$O(2^{-\sqrt t})$ by the first assertion. For each remaining
$k$ the same central range of $j$ suffices, up to exponentially
small errors for large $t$. Replace $p_j(l)$ by $G_t(j)$.
The summed absolute error is $O((1+k)t^{-1/2})$.
In fact (17) costs $O(t^{-1/2})$, by summing the Gaussian with
a polynomial factor in $|j-t/d|/\sqrt t$ and using $k\le\sqrt t$.
Moving $l$ by at most $k+1$ to $t+j\gamma$ in the Gaussian
costs $O((1+k)t^{-1/2})$ by differentiation in its center.
Replacing the variance parameter $j$ by $t/d$ in the prefactor
and in the denominator of the exponent costs $O(t^{-1/2})$
by the same estimate with relative change $O(|j-t/d|/t)$.
The new Gaussian can be extended to all integer indices.
Summing the geometric weights proves (16).

Iterating $\eta=P*\eta+\sigma$ now gives $\eta=U*\sigma$ on
bounded intervals. Indeed the remainder $P^{*j}*\eta$ tends
to zero there by positive drift, bounded mass per unit interval
and the lower bound on the support of $\eta$. The convolution
with $|\sigma|$ is locally finite by (16). Since $M=K_0*\eta$,
we obtain, uniformly for $0\le u\le2$,
$$
 \begin{aligned}
 M(t+u)&=\Psi_t(t+u)+O(t^{-1/2}),\\
 \Psi_t(v)&=\sum_{j\in\mathbb Z}G_t(j)
                     \int B(v+j\gamma-y)\,d\sigma(y).
 \end{aligned}                                                     \tag{18}
$$
To justify keeping the same $t$ in all Gaussian weights,
first restrict to $|y|\le t/2$ using (16) and the moments of
$|\sigma|$. The sum of the absolute values of the derivatives
of $G_a(j)$ in $a$ is $O(t^{-1/2})$ for $t/3\le a\le2t$ by
the Gaussian formula. Integration against $(2+|y|)\,d|\sigma|$
pays for the change. The remaining tails are of arbitrary
inverse order. In particular the error in (18) is uniform
even at jumps of the original count.

## 4. Upper and lower bounds for the sharp count

On the circle use $\widehat f(k)=\int_0^1 f(v)e^{-2\pi ikv}\,dv$
and $\widehat\sigma(k)=\int e^{-2\pi iky}\,d\sigma(y)$.
The Fourier coefficients of (18) are
$$
 \begin{aligned}
 \widehat\Psi_t(k)&=\frac{\widehat\sigma(k)}{\ln2+2\pi i k}
                            \sum_j G_t(j)e^{2\pi i k\gamma j},\\
 \sum_jG_t(j)e^{2\pi ik\gamma j}
   &=\frac1d\sum_{l\in\mathbb Z}
       e^{-4\pi^2t(k\gamma-l)^2/d^3}\,
       e^{2\pi i(k\gamma-l)t/d}.
 \end{aligned}                                                     \tag{19}
$$
The first formula integrates $B$ directly. The second is
Poisson summation of a Gaussian. At zero this gives
$c_0+O(e^{-ct})$ for the mean of $\Psi_t$. For every $k$
the Gaussian sum has modulus at most
$C_1 e^{-c_1 t\|k\gamma\|^2}$. When $\|k\gamma\|\le1/4$ its
modulus is at least $c_2 e^{-C_2 t\|k\gamma\|^2}$ for large
$t$, since the nearest term dominates all the rest.

### 4.1. Upper bound

Apply the Erdős–Turán discrepancy inequality to the positive
measure $\sum_jG_t(j)\delta_{\{j\gamma\}}$, whose total mass
is bounded. The error when integrating any translate of $B$
against this measure instead of its mean multiple of Haar is
at most a constant times the interval discrepancy, by bounded
variation. This comparison includes all choices of interval
endpoints by taking one-sided limits. Thus for any integer
$L\ge1$ the error in $\Psi_t$ from its mean is
$$
             \ll \frac1L+\sum_{k=1}^L
                        \frac{e^{-c_1t\|k\gamma\|^2}}k,           \tag{20}
$$
with the variation mass of $\sigma$ absorbed in the constant.

Let $E=\mathcal E_c(t)$ with $0<c<c_1/2$.
Then $E\to0$ by irrationality and $E\gg t^{-1/2}$ by
Dirichlet approximation with denominator at most
$\lceil\sqrt t\rceil$. Take $L=\lfloor1/(4E)\rfloor$.
For $a\le k<2a$ with dyadic $a\le L$, the points $\{k\gamma\}$
and zero have mutual circular distances at least
$$
              \delta_a=\left(\frac{\ln(1/(2aE))}{ct}\right)^{1/2}
$$
by applying (1) also to all nonzero differences. On each side
of zero the successive distances from zero are at least
$j\delta_a$ for the $j$-th point. Therefore the contribution
of this block is at most
$C a^{-1}(2aE)^{c_1/c}$ by summing the Gaussian. The block
bounds sum geometrically to $O(E)$. This proves the upper
bound in (5) by (18), in particular convergence and $c_0\ge0$.

### 4.2. A lower bound from individual atoms

Suppose $c_0>0$. First we show that for every large $t$ the
interval $[t+1/2,t+3/2)$ contains an atom of $\eta$ of mass
$\gg t^{-1/2}$. Its total mass is bounded below because
$M(t+u)\to c_0$, for example by counting the heights between
$t+3/5$ and $t+7/5$ in the log coordinate. Approximate $\sigma$
in variation by finitely many atoms. By the first estimate of
(16), their convolution with $U$ approximates $\eta$ in
variation on this interval to any fixed accuracy uniformly
in $t$. For these fixed atoms restrict the summation in $U$
to $|j-t/d|\le A\sqrt t$. From (17) and its tail bound the
omitted mass on the interval can be made arbitrarily small
by a fixed large $A$ for all large $t$. Each retained
translate of $P^{*j}$ has at most one point in the half-open
interval. Thus a set of $O(\sqrt t)$ points carries positive
mass bounded away from zero, proving the assertion. At that
atom the jump of $M$ equals its mass in $\eta$. Both sides
of the jump are available in the two-unit window, so
$$
                        L(t)\gg t^{-1/2}.                         \tag{21}
$$
In particular there are at least $c_3 2^t/\sqrt t$ different
starts of **one and the same corrected height** in this range.

For every integer $q\ge1$ there exists $1\le a\le A_0$ with
$$
                  |\widehat\sigma(aq)|\ge F(1)/2 ,               \tag{22}
$$
where $A_0$ is fixed. Indeed retain finitely many atoms with
variation error less than $F(1)/8$. Some bounded positive
multiple of the vector of their phases times $q$ has every
coordinate as close to an integer as needed, by partition of
the finite-dimensional torus into fixed small cubes and
subtraction of two multiples in the same cube. Their weighted
sum then approximates $F(1)$ as claimed, also for signed
weights.

For $\|q\gamma\|\le1/(4A_0)$ apply (19) at $k=aq$ and use
(18) on a full period. This gives
$$
       L(t)+C_4 t^{-1/2}
                  \gg q^{-1}e^{-C_5 t\|q\gamma\|^2}.
$$
The added term is absorbed by (21), which also suffices at
the remaining $q$ since the exponential is then uniformly
small. Taking the supremum proves (5).

### 4.3. The exponents

If $q^\rho\|q\gamma\|\ge a>0$ then (1) is
$O_{a,c,\rho}(t^{-1/(2\rho)})$ by maximizing
$q^{-1}\exp(-c a^2 t/q^{2\rho})$. If the product tends to
infinity, first discard a fixed finite range of $q$ at
exponential cost and then take $a$ arbitrarily large.
Conversely apply the lower bound in (5) at
$t=\|q\gamma\|^{-2}$ along any sequence with
$\|q\gamma\|\to0$. This proves (6) and its little-oh version,
hence the liminf assertion in (7). For the limsup use (21)
and take $Q$ through successive denominators of convergents
of $\gamma$. For $1\le q<Q$, $\|q\gamma\|\ge1/(2Q)$ by
best approximation and the preceding convergent. Taking
$t=C Q^2\ln Q$ with $C$ large, (1) in the upper bound of
(5) is $O(1/Q)$. This proves (7).

## 5. Boundary growth

For $|\tau|\ge1$, let $k$ be a nearest integer to
$\tau\ln2/(2\pi)$. Then
$$
  |1-\Lambda(1+i\tau)|\ge1-\Re\Lambda(1+i\tau)
     \gg \left\|\frac{\tau\ln2}{2\pi}\right\|^2+
         \left\|\frac{\tau\ln3}{2\pi}\right\|^2
     \gg \|k\gamma\|^2 .                                         \tag{23}
$$
Indeed use the terms $g=1,2$ in the transform of $P$ and take
integer linear combinations of their phases. The range $k=0$
is compact away from zero. Boundedness of (14) proves the upper
bound in (8).

For the converse take $q$ with $\|q\gamma\|$ sufficiently
small, and $k=aq$ from (22). Write
$\varepsilon=k\gamma-l$ for a nearest integer $l$.
At
$$
 \tau_0=2\pi k/\ln2,\qquad
        \tau_*=\tau_0+2\pi\varepsilon/D
$$
we have
$$
 \Lambda(1+i\tau_*)=
   \mathbb E\exp\big(-2\pi i\varepsilon(g-2)/d\big)
       =1-4\pi^2\varepsilon^2/d^2+O(|\varepsilon|^3),             \tag{24}
$$
where $g$ has the ordinary gap law. In fact the phase at
$\tau_0$ is $2\pi\varepsilon$ modulo $2\pi$ and the adjustment
removes its mean. The first absolute moment in (14) gives
$F(1+i\tau_*)=\widehat\sigma(k)+O(|\varepsilon|)$, bounded away
from zero. Hence $|Z(1+i\tau_*)|\gg\|q\gamma\|^{-2}$. Taking
$q\le cT$ with smallest distance, with $c$ small in terms
of $A_0$, proves (8). The small-distance condition holds for
all large $T$. Dirichlet approximation gives $V(T)\gg T^2$.
Taking $CT<Q$ just below successive convergent denominators
in the upper bound gives $V(T)\ll T^2$ along a sequence.
The limsup follows from the definition of $\omega$, proving
(9).

In fact, uniformly for $v$ in a fixed bounded real interval,
as $\varepsilon\to0$ with the above choice of $k$,
$$
   \varepsilon^2 Z(1+i(\tau_*+v\varepsilon^2))
       =\frac{\widehat\sigma(k)}{4\pi^2/d^2+iDv}
                      +O(|\varepsilon|).                        \tag{25}
$$
This follows by the same Taylor expansion and the bounded
first derivative of $F$. The shift of the center in (24)
is needed for a quadratic small divisor.

## 6. Reading the boundary values from finite tilted laws

In this section take the escaping case. Let
$\mathcal O_m=\{1,3,\ldots,2\cdot3^m-1\}$. A word of $m$ gaps
has totals $s_j=g_1+\cdots+g_j$ and
$$
        Y_m=\sum_{j=1}^m3^{j-1}2^{-s_j}\pmod{3^m}.
$$
At gap probabilities $2^{-g}$ this is the ordinary law in (4).
For $z\equiv Y_m$ in $\mathcal O_m$, let $x_w(z)$ be the last
state obtained by successively taking $(2^{g_i}z'-1)/3$ from
the current state $z'$, starting at $z$. The congruence makes
all steps integral. They remain odd and positive. This gives
exactly the sources with $S^m x=z$, once each, and
$$
       \Phi_m(x)=x/f_m(x)=z2^{s_m}/3^m.
$$
We use $\Phi_m(x)=x/f_m(x)$ for every positive odd $x$, even
outside this test. For $m=0$ the test takes just $z=1$ and
the empty word. The sum of the $s$-th powers of the legal
one-step gains is
$$
 L_s(x)=\sum_{\substack{g\ge1\\2^g x\equiv1\bmod3}}
                     (3\cdot2^{-g})^s
       =\frac{3^s}{4^s-1}
          \big(\mathbf1_{x\equiv1\bmod3}
                  +2^s\mathbf1_{x\equiv2\bmod3}\big).
$$
Its average over the three classes is $\Lambda(s)$. Define
the finite-depth expression
$$
 F_m(s)=\sum_{z\in\mathcal O_m}
    \sum_{\substack{|w|=m\\Y_m=z\bmod3^m}}
       \left(\frac{3^m 2^{-s_m}}z\right)^s
                       (L_s(x_w(z))-\Lambda(s)).                 \tag{26}
$$
At $s=2$ the uncolored factors in this formula give precisely
the normalized quadratic weights of 176 (26), with gap
probabilities $3\cdot4^{-g}$ and multiplier $3^m$ outside
the probabilities. All the quantities in (26) at fixed $m$
are obtained from finite geometric sums. In fact $Y_m$ and
the final color modulo three at the chosen $z$ are determined
by the powers of two modulo $3^{m+1}$, so each gap may be
grouped by its class modulo the order of two there.

For every nonnegative integer $a$,
$$
                 F_m^{(a)}(s)\longrightarrow F^{(a)}(s)          \tag{27}
$$
locally uniformly on $\Re s\ge1$. To see this, write the sums
as sums on original starts using the inversion just given.
For each fixed $x$ its descendant eventually lies in the
first period, since $S^m x\le2^m x$. The height tends to
$\Phi(x)$ on escape and to infinity otherwise. All derivatives
of $\Phi_m(x)^{-s}$ on the half-plane are bounded in modulus
by $(\ln\Phi_m(x))^a/\Phi_m(x)$ at order $a$.

For a uniform tail estimate, take odd starts in
$[2^l,2^{l+1})$ and $p=\lfloor l/4\rfloor$. If $m\ge p$,
$\mathcal L_p$ determines both $\Phi_m$ and the first-period
test by continuing from the next odd state as in Lemma 1.
The bound just obtained is $O_a((1+l)^a2^{-l})$ on this
octave. Use IC (34a) with the three colors, also after each
differentiation since the color average of
$L_s^{(i)}-\Lambda^{(i)}$ vanishes. This costs every inverse
power of $1+l$.

If $m<p$, membership in the first period requires
$t_m(x)\ge l$, because $S^m x\ge 3^m2^{-t_m(x)}x$.
Thus $J_l(x)\le m<l/4$ and an exponentially small fraction
qualifies by the parity bijection. These two bounds prove,
for every $A>0$ and all $m$, uniformly on $1\le\Re s\le L$
for each fixed finite $L$,
$$
 \left|\sum_{\substack{2^l\le x<2^{l+1}\\x\in\mathcal O\\
                                      S^m x\in\mathcal O_m}}
      \partial_s^a\{\Phi_m(x)^{-s}(L_s(x)-\Lambda(s))\}\right|
                       \ll_{a,A,L}(1+l)^{-A}.                      \tag{28}
$$
The strip restriction keeps $L_s$ and $\Lambda(s)$ and their
derivatives bounded, independently of the imaginary part.
The limiting sum is (14) by (13) with no exceptions. This
proves (27). In particular
$$
     \boxed{\displaystyle
       Z(1+i\tau)=\lim_{m\to\infty}
          \frac{F_m(1+i\tau)}{1-\Lambda(1+i\tau)}
                                  \qquad (\tau\ne0).}             \tag{29}
$$
The order of limits matters. The result supplies no effective
uniform time for the limit at all heights or frequencies.
Eliminating the color before passage to the boundary would
lose (28).

## 7. How many starts give exactly the same height?

We include a local result for the atoms used in (21). Its
constants use the classes modulo the additive group
$\mathbb Z+\gamma\mathbb Z$ in the log coordinate. In ordinary
coordinates two heights are in the same class if their ratio
is $2^a3^b$ for some integers $a,b$. Membership of one escaping
component implies membership of one class, by (10) with
$V=\varnothing$. We need no converse.

Assume (10) and $c_0>0$. Let $\mathcal C$ run over the countably
many cosets meeting the support atoms of $\eta$ or $\sigma$.
Define
$$
 m_{\mathcal C}=\sigma(\mathcal C),\qquad
 p_{\mathcal C}=\frac{m_{\mathcal C}}{F(1)},\qquad
 \varphi(v)=\sqrt{\frac{d^3}{4\pi}}e^{-d^3v^2/4}.
$$
The masses $m_{\mathcal C}$ are nonnegative. Indeed convolution
by $P$ preserves the cosets. Restrict the equation
$\eta=U*\sigma$ to one coset and use (18)–(20) on its measure.
The normalized count on this coset tends to $m_{\mathcal C}/D$.
The $p_{\mathcal C}$ sum to one, and for first arrivals at 1
there is only one occupied coset.

Let $I_t=[t,t+1)$ and use the reciprocal probability
$$
            P_t(u)=\eta(\{u\})/\eta(I_t),\qquad u\in I_t .
$$
It selects a **height** with multiplicity of the original
odd starts and weight $2^{-u}$ per start. For each coset
choose one representative $y_{\mathcal C}$ in log coordinates.
There is exactly one point
$u_{\mathcal C,j}=y_{\mathcal C}+l-j\gamma\in I_t$ for each
$j\in\mathbb Z$ using an integer $l$. These points are all
distinct.

**Theorem 3.** On this countable array we have
$$
 \begin{gathered}
 W_t(\mathcal C,j)=
       p_{\mathcal C}t^{-1/2}\varphi((j-t/d)/\sqrt t),\\
 \left\|P_t(u_{\mathcal C,j})-W_t(\mathcal C,j)\right\|_1+
   \sqrt t\left\|P_t(u_{\mathcal C,j})-W_t(\mathcal C,j)\right\|_\infty
                                  \longrightarrow0.              \tag{30}
 \end{gathered}
$$
The norms are on the pair of indices. Hence
$$
 \begin{aligned}
 \sqrt t\,\max_{u\in I_t}P_t(u)
       &\longrightarrow \varphi(0)\max_{\mathcal C}p_{\mathcal C},\\
 t^{(s-1)/2}\sum_{u\in I_t}P_t(u)^s
       &\longrightarrow \left(\int_{\mathbb R}\varphi^s\right)
                          \sum_{\mathcal C}p_{\mathcal C}^s
                                      \qquad(s>1),\\
 H(P_t)-\tfrac12\ln t
       &\longrightarrow H((p_{\mathcal C})_{\mathcal C})
                               +\tfrac12\ln(4\pi e/d^3).
 \end{aligned}                                                     \tag{31}
$$
Here $H$ is Shannon entropy with natural logarithms.
For uniform sampling of the starts in this height octave,
write $P_t^{\rm unif}$ for the resulting probability on heights.
Then (31) holds with additional factors
$\max_{0\le v\le1}w(v)$ and $\int_0^1 w(v)^s\,dv$ on the
first two right sides, respectively, and with the additional
summand $-\int_0^1 w(v)\ln w(v)\,dv$ on the last, where
$w(v)=(\ln2)2^v$. In particular the largest number of starts
of a single height in $[2^t,2^{t+1})$ is asymptotic to
$$
       \frac{2^t}{\sqrt t}\,2\varphi(0)
                              \max_{\mathcal C}m_{\mathcal C}/d . \tag{32}
$$

**Proof.** First $\eta(I_t)\to F(1)/d$. In fact the mass of
$U$ on a half-open interval $[a,a+1)$ tends to $1/d$ by (17)
with one permitted integer per index, followed by (19) at zero.
Use boundedness in (16) and dominated convergence.

Consider a single atom of $\sigma$ at
$y=y_{\mathcal C}+l_0-j_0\gamma$. Its contribution before
multiplying by its mass to $u_{\mathcal C,j}$ is the probability
at the single total for step $j-j_0$, or zero for negative
step. Step zero uses a point mass at zero. For fixed $y$ the
sum of the absolute errors in replacing this array by $G_t(j)$
is $O_y(t^{-1/2})$, and the maximum error is $O_y(t^{-1})$.
This is (17) with the bounded shift of the target interval
and of the index, using the derivative estimates in §3.
For every real $a$ the largest atom of $U$ on $[a,a+1)$ is
$O((1+\max(0,a))^{-1/2})$, since by irrationality a given
point can occur at only one step, and (17) and its tails
give this bound. Therefore atoms of $\sigma$ at $y\le t/2$
have uniformly bounded cost per unit variation in the two
norms of (30), by (16) as well. The rest cost at most
$O(1+\sqrt t)$ per unit variation and have mass of every
inverse order. Approximation by a fixed finite set of atoms,
then exhaustion, proves (30) upon normalization.

The first two assertions of (31) follow by Riemann sums and
the uniform scaled bound in (30). For the entropy we give
the required uniform integrability argument. The absolute
atom masses $a_y=|\sigma(\{y\})|$ satisfy
$$
                 \sum_y a_y(1+\ln_+^2(1/a_y))<\infty .           \tag{33}
$$
Indeed they have all moments in $y$, and their number in
$[l,l+1)$ is $O(2^l)$ for $l\ge0$, directly from
$\sigma=\eta-P*\eta$ and $\Phi(x)\ge x$. In the term shifted
by $g-\gamma$ sum $O(2^{l-g+\gamma+1})$ over feasible $g$.
On masses below $2^{-2l}$ use monotonicity of
$x(2+\ln_+(1/x))^2$, and on larger masses bound the log by
$O(1+l)$. The same argument gives finite entropy of the
coset law by grouping the absolute masses and using
$0\le m_{\mathcal C}\le|\sigma|(\mathcal C)$.

For $y$ in the support of $\sigma$ write $b_j$ for
$P^{*j}(I_t-y)$ at nonnegative $j$. Then
$$
       \sum_j b_j\left(1+\ln_+^2\frac1{\sqrt t\, b_j}\right)
                                          \ll1\qquad(t\ge1) .    \tag{34}
$$
Terms with zero mass are taken as zero. For the log term use
$x\ln_+^2(1/x)\ll\sqrt x$ and
$\sum_j\sqrt{b_j}\ll(1+\max(0,t-y))^{1/4}$ by summing the
square roots of the Gaussian bound in (17) and the exponential
tails. This suffices as $y$ is bounded below. For the constant
term use (16).

On $I_t$ dominate $\eta$ by the sum of the contributions
$a_y b_j$, each at one point. Apply the increasing function
$x(2+\ln_+(1/(\sqrt t\,x)))^2$ to each atom. It is subadditive
because its ratio to $x$ decreases. Thus (33)–(34) give a
uniform bound on the $P_t$ expectation of
$\ln_+^2(1/(\sqrt t\,P_t))$. Positive logarithms of
$\sqrt t\,P_t$ are bounded above by (30). One may now pass
to the expectation of $-\ln(\sqrt t\,P_t)$ by first clipping
the log at fixed large bounds. For a clipped log the product
with the mass is Lipschitz in the mass with a constant uniform
in $t$, and (30) permits the Gaussian replacement.
Taking Riemann sums, then removing the clipping, gives the
entropy of the coset law plus the differential entropy of
$\varphi$. This proves (31).

For uniform sampling multiply the masses by $2^{u-t}$ and
renormalize. For each fixed coset the fractional coordinate
$u_{\mathcal C,j}-t$ is uniformly distributed on $[0,1)$
under the Gaussian sum, jointly with the limiting real
coordinate $(j-t/d)/\sqrt t$. Indeed for a bounded interval
of the real coordinate, sums of the nonzero circle modes
over the corresponding consecutive indices are bounded
by a geometric sum before weighting. Partial summation
and division by $\sqrt t$ give convergence uniformly in the
initial phase. Approximation and Gaussian tails give the
product law, also for bounded functions with only endpoint
jumps in the fractional coordinate. Thus the normalizing
factor tends to $1/\ln2$. This proves the stated multipliers
for the powers and the entropy adjustment. The bounded
reweighting preserves uniform integrability. For the maximum
one uses the upper bound $2\ln2$ and, in a coset of maximal
mass, indices with scaled coordinate arbitrarily close to zero
and fractional coordinate arbitrarily close to one from below.
The joint law guarantees such indices for all large $t$.
Finally the total number in the octave is asymptotic to
$c_0 2^t$, which gives (32). $\square$

### 7.1. Powers just below one

For the two examples of §1, under $c_0>0$, the power formula
of (31) and its uniform version hold also for
$$
                          0.9374496<s<1.                          \tag{35}
$$
This extension alone uses
[Harmonic weights at first contact, (3)](harmonic-meeting-layers.md).
With the elementary counting variant in §3.1 of that paper
the lower endpoint becomes the binary entropy of $1/\gamma$.

Indeed let $V_*$ consist of one forward ray per escaping
component in the escape case, or just the fixed point 1 in the
first-arrival case. The map $S$ is injective on $V_*$, which is
forward invariant. On a first contact with $V_*$ at $y$ after
$r$ odd steps and $l$ divisions we have
$\Phi(x)=2^l3^{-r}\Phi(y)$. Thus the unmarked weight
$L_{y,r,l}(\mathbb R)$ of the cited formula, multiplied by
$y/\Phi(y)\le1$, gives the corresponding part of $\eta$.
Convolving in $l$ with one ordinary gap and increasing $r$
by one gives exactly the corresponding part of $P*\eta$,
including when $y=1$. Group the differences by log height
and use subadditivity of the $s$-th power. This gives
$$
        \sum_y |\sigma(\{y\})|^s<\infty,\qquad
        \sum_{\mathcal C}p_{\mathcal C}^s<\infty ,               \tag{36}
$$
where $y$ in the first sum now ranges over log heights.

In the notation of (34), summing the Gaussian estimate and
the tails of (17) gives
$\sum_j b_j^s\ll_s(1+\max(0,t-y))^{(1-s)/2}$.
The contribution per unit $s$-th power of mass to the scaled
sum in (31) is therefore bounded uniformly, since $y$ is
bounded below. For finitely many fixed atoms the replacement
by their Gaussian arrays has scaled sum of $s$-th powers of
absolute errors tending to zero. On $|j-t/d|\le A\sqrt t$
use the maximum error $O_y(t^{-1})$ proved above. On the
complement use (17) and then let $A$ increase. Now exhaust
the atoms using (36) and subadditivity for the remaining
errors. This proves the extension, including the bounded
reweighting by $2^{u-t}$.

### 7.2. Keeping each escaping component separate

An escaping component is a class for physical intersection of
the forward orbits, with no condition on either clock. There
is a stronger version of (30)–(36) on escape. The index
$\mathcal C$ can run over escaping components, with separate
copies of a height whenever several components give that
height. Give each copy just its own starts. In this version
the probabilities, maximum and entropy describe exact
synchronization with both clocks fixed.

To prove this, retain the component label in (11). It is known
from the future state $y$ in the proof of Lemma 1. Arbitrary
tests on the joint label and height are allowed there, so the
variation estimate holds **summed** over all components. Keep
this label in (13), (18) and the norm estimates of §7. The bound
on the number of atoms for (33) is unchanged, since each start
has only one label. The grouping in (36) also keeps the label.
All log heights within a fixed component lie in one coset.
Indeed if $S^i x=S^j x'$ then
$$
            \frac{\Phi(x)}{\Phi(x')}=
                     2^{t_i(x)-t_j(x')}3^{j-i}.                 \tag{37}
$$
The ratio is one precisely when $i=j$ and the two division
counts agree. Conversely any such meeting gives equality.
This proves the assertion even if component representatives
have log heights in coincident cosets.

Write $Z_{\mathcal C},F_{\mathcal C},\sigma_{\mathcal C}$
for the restrictions from (2), (3), (13), and let
$y_{\mathcal C}$ be the log height of one start per component.
For $k\ge1$ and $\|k\gamma\|\to0$ we have
$$
 \sum_{\mathcal C}\left|
     e^{2\pi i k y_{\mathcal C}}\widehat\sigma_{\mathcal C}(k)
                            -m_{\mathcal C}\right|\to0 .         \tag{38}
$$
Each fixed atom obeys this convergence by (37), and the sum
of the absolute masses is finite. Each nonempty component
has $m_{\mathcal C}>0$ by §2.1. In particular for a single
component one always takes $k=q$ in (24)–(25) for sufficiently
small $\|q\gamma\|$. The asymptotic peak for that component has
modulus $m_{\mathcal C}d^2/(4\pi^2\|q\gamma\|^2)$. Even before
choosing a multiple in (22), the **sum of the moduli** over
components has the same asymptotic with $F(1)$ in place of
$m_{\mathcal C}$. Indeed the first absolute moments used in
(24) are also summable over the labels. This last conclusion
allows cancellation in the unmarked complex sum.
