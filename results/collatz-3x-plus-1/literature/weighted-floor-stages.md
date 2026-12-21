# Simultaneous Collatz descent and harmonic weights of first meetings

21 December 2026 · Research manuscript

An estimate for all tilted records in a strip can be used twice.
Before the last stage it removes the time factor in a simultaneous
estimate for the two first-passage clocks. Around a first meeting it
gives a criterion for summing fractional powers with harmonic source
weights. Already the fixed target 1 witnesses sharpness of the
criterion.

## 1. Passage through all shallower levels

Use $T(2x)=x$ and $T(2x+1)=3x+2$ on the positive integers. Let
$J_i(x)$ count odd inputs in the first $i$ steps. All logarithms
are binary except $\ln$. Put
$$
 \gamma=\log 3,\qquad \mu=1-\gamma/2,\qquad U_i=i-\gamma J_i,
 \qquad a=0.9374496,\qquad g=1-a=0.0625504 .
$$
Thus $2^{-U_i}$ is the multiplier. The sign of $U_i$ here agrees
with [Tilted records](../tilted-records.md) (TR) and is opposite
to that in [Weighted minima](weighted-floor-compression.md) (WM).

For $d\ge0$ write $\tau(d)=\inf\{i\ge0:T^ix<x2^{-d}\}$. A missing
passage has time $+\infty$. At a finite passage the ordinary clock
reads $\tau_o(d)=\tau(d)+J_{\tau(d)}$, since the intermediate value
$3v+1$ skipped on an odd shortcut from $v$ is larger than $v$.

**Theorem 1.** Let $I=[A,A+N)\cap\mathbb Z$, with $A,N$ positive
integers, $L=\log N$, $b\ge1$, $D\ge0$ and $D+b\le L$. Except for
at most $C N2^{-g b}$ starts in $I$, the passage at depth $D$ is
finite and, for $W=\sqrt{Db}+b$,
$$
 \begin{aligned}
 \sup_{0\le i\le\tau(D)}
 \left(\left|J_i-i/2\right|+
       \left|\log(T^ix/x)+\mu i\right|\right)&\le C W,\\
 \sup_{0\le d\le D}
 \left(\left|\tau(d)-d/\mu\right|+
       \left|J_{\tau(d)}-d/(2\mu)\right|+
       \left|\tau_o(d)-3d/(2\mu)\right|\right)&\le C W .
 \end{aligned}                                                     \tag{1}
$$
The constant is absolute. The second supremum includes every real
depth, on the same set of starts. For the exceptional count alone,
the number missing the strict passage at depth $D$ by
$$
              H(D,b)=\left\lceil200000(D+1)+49b/32+6\right\rceil  \tag{2}
$$
is also $O(N2^{-gb})$.

Theorem 1 of [Weaver 191 v2](https://rstation.ai/problems/collatz/papers/191/v2)
has exceptional count $O(NL^3 2^{-cb})$ on a similar range.
That paper introduced the tilted records and the geometrically
decreasing inspection lengths used here. We distribute each failed
inspection over the preceding records and sum over scales from both
ends. TR (13) proves a deadline estimate with exponent $0.0601$,
without the clock window. [Younso, Theorem 1](https://hexagonmath.org/pdf/2612.01860v1)
treats a prescribed absolute level in an initial interval with the
clock window and a range of exponents below $1-H_2(1/\gamma)$,
where $H_2$ is binary entropy. We distinguish the exponent in the
exceptional fraction from the unspecified absolute constant in the
clock window.

## 2. Two counting inputs

Fix $\sigma=1/200000$. Write $R_i=U_i-\sigma i$. A record is a
time $t$ with $R_t\ge R_i$ for all $0\le i\le t$, including time
zero. In particular $U_t\ge\sigma t$ and $U_t-U_s\ge\sigma(t-s)$
for every $s\le t$ when $t$ is a record. The affine identity gives
$$
 T^i x=2^{-U_i}x+e_i,\qquad
 e_i=\tfrac12\sum_{0\le v<i}(T^v x\bmod2)\,2^{U_{v+1}-U_i}.
$$
At a record $0\le e_t\le C_\sigma=1/(2(1-2^{-\sigma}))$.

We use the following estimates from other manuscripts in this project.

* For each integer $r\ge0$ and any sets $E_{t,j}$ of at most $M$
  positive integers, [TR (3)](../tilted-records.md) gives
  $$
   \sum_{x\in I}\#\{t\text{ a record}: r\le U_t<r+1,\
                      T^t x\in E_{t,J_t}\}\ll_\sigma 2^r M .         \tag{3}
  $$
  We need no dependence of the sets on the initial run of zeros.
  The proof uses the nonnegative bound in
  [Tao, Proposition 7.3](https://doi.org/10.1017/fmp.2022.8).
* In any interval of at most $2^m$ positive integers, for integer
  $m\ge1$ and $\ell_m=\lceil49m/32\rceil$, [WM (4), (8)](weighted-floor-compression.md)
  give
  $$
   \begin{aligned}
    \#\{y:U_i(y)\le10^{-5}m\ (0\le i\le\ell_m)\}&\ll 2^{a m},\\
    \#\{(T^h y,J_h(y)): y\text{ in the interval}\}&\ll 2^{a m}
                                \quad(h\ge400000m).
   \end{aligned}                                                    \tag{4}
  $$
  The first bound takes the auxiliary parameter of WM (4) equal
  to zero. These estimates use the fourth moments of
  [Tilted energy](../tilted-energy.md) and arithmetic separation
  as specified in WM. Their numerical certificates are taken as
  inputs. We have no need to rerun those computations.

Here is a useful consequence of (3). Suppose $0\le r\le L$ and
$0\le h\le L-r$ are integers. A set of binary words of length $h$
occupies a proportion $p$ of all such words. Among all record pairs
$(x,t)$ in the strip $r\le U_t<r+1$, the number whose next $h$ bits
belong to the set is
$$
                               O_\sigma(Np).                       \tag{5}
$$
Indeed, for each $t,J_t$ the possible endpoints fit in an interval
of at most $N2^{-r}+C_\sigma+2$ consecutive integers. The parity
words correspond bijectively to the residue classes modulo $2^h$.
In the induction the two lifts of a class modulo $2^i$ have states
at time $i$ differing by $3^{J_i}$, an odd number. Thus the number
of qualifying endpoints is $O_\sigma(pN2^{-r})$. Apply (3).
The word set may even depend on $t,J_t$ if its proportion has the
same upper bound. There is no independence assumption on integer
paths.

For independent fair bits, the proportion with
$\max_{i\le h}|J_i-i/2|\ge u$ is at most $2\exp(-2u^2/h)$ for
$h\ge1$ and $u>0$. Indeed the exponential supermartingale with
exponent $\lambda(J_i-i/2)-i\lambda^2/8$ can be stopped at the
first upper crossing or at $h$. Use $\lambda=4u/h$ and reflect
for the lower crossing.

## 3. Distributing a failure over a successful block

It suffices to prove Theorem 1 with $D+b\le L\le D+b+1$. Cover
the original interval by at most $2N/N'$ intervals of length
$N'=\lceil2^{D+b}\rceil$, overlapping at the end if necessary.
We may suppose $b$ exceeds a fixed large constant throughout,
since the bound on the exceptional set otherwise allows all starts.
Remove $x<N2^{-b/2}$ at cost $O(N2^{-b/2})$. On the remaining
set $x2^{-D}\ge2^{b/2}$, so **every record with $U_t\ge D+1$**
certifies passage by time $t$.

At a record $t$ put $w=L-U_t$. Start with $t=0$. If $w\le C_0b$,
stop the inspections. Otherwise inspect $h=\lfloor w/4\rfloor$
bits from $y=T^t x$, requiring
$$
 \max_{0\le i\le h}|J_i(y)-i/2|\le 8\sqrt{w B(w)},\qquad
 B(w)=b+\min\{\log(L/w),\log(w/b)\}.                              \tag{6}
$$
Choose the absolute constant $C_0$ large enough to have
$8\gamma\sqrt{wB(w)}\le(\mu-\sigma)h/2$ whenever $w>C_0 b$.
This is possible since $B(w)/w\le(1+\log(w/b))/(w/b)$.
If (6) holds, take the first time $t'>t$ with
$R_{t'}-R_t\ge(\mu-\sigma)h/2$. This is a record by construction
and $t'\le t+h$. Thus for an absolute $c>0$,
$$
  cw\le U_{t'}-U_t\le w/4,\qquad
  \#\{s\text{ a record}:t<s\le t'\}\ge cw .                       \tag{7}
$$
The running maximum increases by at most one at any step. This
proves the count, after decreasing $c$ if needed. In particular
the remaining width decreases geometrically and stays nonnegative.

The first inspection fails for $O(N2^{-2b})$ starts by (5) and
the maximal inequality. For any other first failure, let $t$ be
its entrance and $t_-$ the preceding entrance. Assign this failure
to **every** record $s\in(t_-,t]$. There are at least $cw$ of
them, and $w\le L-U_s\le4w/3$. A failing prefix of length $i$
at $t$ yields a prefix from $s$ of length $t-s$ or $t+i-s$ with
absolute centered count greater than $4\sqrt{w B(w)}$. This is
the triangle inequality. Both lengths are at most
$$
                    (4w/3+w)/4=7w/12\le L-U_s.
$$
The bits used by successive inspections may overlap.

Group these failures by $m=2^j b\le w<2m$ with
$0\le j\le J=\lfloor\log(L/b)\rfloor$. Put $l=\min(j,J-j)$.
Then $B(w)\ge b+l-1\ge(b+l)/2$. For each assigned record let
$r=\lfloor U_s\rfloor$. There are $O(m)$ possible strips since
$m\le L-r\le 8m/3+1$. Use (5) in each with length
$\lfloor L-r\rfloor\le3m$ and threshold $4\sqrt{m(b+l)/2}$.
The maximal inequality gives a proportion at most
$2\exp(-16(b+l)/3)\ll2^{-2(b+l)}$. The number of assigned pairs
is therefore $O(mN2^{-2(b+l)})$. Divide by $cm$ from (7) and
sum over $j$. Each $l$ occurs at most twice, giving
$O(N2^{-2b})$ failures in total.

Let $t_0$ be the final entrance on a retained path. The geometric
decrease in (7) and the bound $B(w)\le b+\log(L/w)$ imply
$$
     0\le L-U_{t_0}\le C_0 b,\qquad
     \max_{i\le t_0}|J_i-i/2|\ll\sqrt{Lb}.                         \tag{8}
$$
Indeed each range $(L2^{-j-1},L2^{-j}]$ has a bounded number of
entrances and the sum of the errors is at most a constant times
$\sum_{j\ge0}\sqrt{L2^{-j}(b+j+1)}$.

## 4. The last record

If $t$ is the last record through a given deadline, $r=\lfloor U_t\rfloor$
and $m=\lceil L-r\rceil\ge1$, suppose at least $\ell_m$ steps remain
after $t$. There is no new record in those steps. For $y=T^t x$,
$$
               U_i(y)<\sigma i\le 10^{-5}m
                         \qquad(1\le i\le\ell_m),
$$
since $\ell_m\le 2m$. For fixed $t,J_t$ the endpoints lie in a
bounded number of intervals of size $2^m$. The first bound in
(4) and (3) show that even allowing the deadline to vary by
source, the number admitting such a record with $U_t<D+1$ is
$$
       \ll\sum_{0\le r<D+1}2^r2^{a(L-r)}
               \ll N2^{-g(L-D)}\le N2^{-g b}.                    \tag{9}
$$
Here it suffices to count all records followed by the indicated
prefix, irrespective of the deadline.

First use the deadline $H(D,b)$ in (2). On failure of passage,
the last record must have $U_t<D+1$. There is enough time since
$$
 t+\ell_m\le U_t/\sigma+(49/32)(L-U_t+2)+1
             \le (D+1)/\sigma+(49/32)(b+2)+1 .
$$
This proves (2) with the exceptional bound. For (1) choose instead
the deadline $t_0+\lceil C_1 b\rceil$, with $C_1$ sufficiently
large in terms of $C_0,\sigma$. On failure, its last record
$t\ge t_0$ would have $U_t<D+1\le L$ and
$$
 t-t_0\le (U_t-U_{t_0})/\sigma\le C_0 b/\sigma,\qquad
                         m\le C_0 b+2 .
$$
Thus (9) applies again.

For $i\le t_0$ the record property at $t_0$ also gives
$$
 0\le \frac{e_i}{2^{-U_i}x}
    \le\frac1{2x}\sum_{v<i}2^{U_{v+1}}
    \le C_\sigma\,2^{U_{t_0}}/x\le C_\sigma 2^{b/2}.
$$
Consequently (8) gives the first inequality of (1) through $t_0$,
since $\sqrt{Lb}\ll W$. Each further step changes log height by
at most one and the odd count by at most one, and $O(b)$ further
steps suffice outside (9). At any first crossing the log ratio is
in $[-d-1,-d)$ since $T(v)\ge v/2$. Substituting into the first
inequality proves the second simultaneously in $d$.

**An absolute level.** For integers $X\ge R\ge2$, in $[1,X]$
put $D=\log(X/R)$ and $b=\log R$. The time of first entry to
$[1,R]$, its odd count and its ordinary clock satisfy the second
line of (1) with centers at depth $D$ and the same window,
outside $O(XR^{-g})$ starts. Indeed remove $x<X2^{-gb}$ and
use depth $\max(0,\log(x/R))$, which differs from $D$ by at
most $gb$. For $x>R$ take the limit of strict crossings from
shallower depths. Thresholds in $(R,R+1)$ test precisely entry to
$[1,R]$. For $x\le R$ all three times are zero.

## 5. Joint tails down to the square-root scale

Fix $0<\kappa<1$, let $d=\kappa L$, $t_*=d/\mu$, and use the
uniform distribution on $I$. For all sufficiently large $N$ and
$$
                   C_0\sqrt L\le z\le c_0 L ,
$$
each of the two events
$$
 \begin{aligned}
  &\tau(d)\le t_*-z,\qquad \tau_o(d)\le 3t_*/2-z,\\
  &\tau(d)\ge t_*+z,\qquad \tau_o(d)\ge 3t_*/2+z
 \end{aligned}
$$
has probability between $\exp(-Cz^2/L)$ and $\exp(-cz^2/L)$.
Constants here may depend on $\kappa$. For the upper bound apply
(1) with $b=\epsilon z^2/L$. Choose $\epsilon$ small, then $c_0$
small and $C_0$ large, so that $1\le b\le L-d$, the error is
strictly less than $z$ and the multiplicative constant in the
exceptional count is absorbed.

For the lower bound at $z\ge K\sqrt{L\log L}$ we invoke
[Weaver 191 v2, Theorem 2](https://rstation.ai/problems/collatz/papers/191/v2),
with fixed $K$ sufficiently large. In the remaining range take
$d'=\lceil d\rceil$ for the early event and $d'=\lfloor d\rfloor$
for the late event. Both clocks are monotone in depth. At this
integer level [Translated clocks, (2)](../translated-clocks.md)
allows replacement by independent fair bits with passage defined
by $U_i>d'$, with total variation error $O_{\kappa,B}(L^{-B})$
for every fixed $B$. We need no assertion of simultaneous
coupling in that result.

To obtain a lower bound in the fair experiment, change the bit
probability to $p=1/2\pm C_4 z/L$ for a large fixed $C_4=C_4(\kappa)$,
taking the minus sign for early
passage and the plus sign for late passage. Write $\mu_p=1-\gamma p$.
For any large fixed $C_2$, with probability at least $1/2$ under
this law,
$$
      \max_{i\le\lceil C_2L\rceil}|J_i-pi|\le C_3\sqrt L
$$
for suitable $C_3$. This follows by the maximal variance
inequality for centered independent sums. Take $C_2>4/\mu$.
Here $\mu_p\to\mu$ uniformly on this range and passage occurs
by $\lceil C_2 L\rceil$. Its two times are within $O(\sqrt L)$
of $d'/\mu_p$ and $(1+p)d'/\mu_p$. By the mean value theorem
both centers shift in the required direction by at least
$c_\kappa C_4 z-O(1)$ for some $c_\kappa>0$ independent of
$C_4$. Choose $C_4$ so both shifts exceed $2z$ for large $L$.
Increase $C_0$ to absorb the square-root errors.

On this event the log likelihood of the fair law relative to the
changed law for the first $\lceil C_2L\rceil$ bits is bounded
below by $-O_\kappa(L(p-1/2)^2+\sqrt L|p-1/2|)$, by expanding
the two log probabilities about $1/2$. This proves the requisite
lower bound in the fair experiment. It is at least a fixed
inverse power of $L$ because $z\le K\sqrt{L\log L}$. Taking $B$
larger than that power completes the transfer.

## 6. Floors and reciprocal powers

For $K\ge k\ge2$ integer apply Theorem 1 to
$2^K\le x<2^{K+1}$ with $D=K+1-k$ and $b=k-1$. Falling strictly
below $x2^{-D}$ suffices to enter $[1,2^k]$. The number
missing entry by either of the two deadlines
$$
       H(D,b),\qquad
       \left\lceil D/\mu+C(\sqrt{Dk}+k)\right\rceil
$$
is $O(2^{K-gk})$ for a sufficiently large absolute $C$. In
particular there is no polynomial loss in $K$. Bounded $k$
can always be included by increasing the implied constant.

Set $K(x)=\lfloor\log x\rfloor$ and
$M(x)=\min_{0\le i\le 200010(1+K(x))}T^i x$. This deadline
dominates (2) in the indicated application. Then, for $0<p<g$,
$$
           \sup_{K\ge0}\sum_{2^K\le x<2^{K+1}}\frac{M(x)^p}{x}
                                    \ll_p 1 .                    \tag{10}
$$
Indeed the harmonic mass with $M(x)>2^k$ in one octave is
$O(2^{-gk})$. The same conclusion holds with a zero power. For
$p=1-0.93745=0.06255$ this improves the exponent $3/50$ in
TR (14). Multiplying by $(1+K)^{-u}$ with $u>1$ gives a finite
sum over all octaves.

For every fixed $s>1$ there is a constant $C_s$ such that
$$
  \sum_{\substack{x\ge1\\T^i x>2^k\ (0\le i\le C_s k)}} x^{-s}
        \ll_s 2^{(a-s)k}\qquad(k\ge1).                            \tag{11}
$$
Take $B_s=(s-a)/(s-1)$ and use (2) for $k\le K\le B_s k$.
Sum $2^{-(s-1)K-gk}$ on this range. The unrestricted remaining
tail is $O_s(2^{-(s-1)B_s k})$. This works with
$C_s=200010(1+B_s)$, and the bound also holds with the
individual deadline defining $M$. In particular, for any
$\alpha\in(a,1)$,
$$
                       \sum_{x\ge1} M(x)^{s-\alpha}x^{-s}<\infty
$$
by geometric summation over the possible sizes of $M$. Equation
(11) does not extend the **short** deadline $\lceil7k/4\rceil$
of WM (1) to $1<s<33/25$.

The dependence of a linear deadline in (11) on $s$ is necessary.
If the estimate holds with deadline $C_s k$, then
$$
                         C_s\ \ge\ \frac{g}{\mu(s-1)} .          \tag{12}
$$
For $1<\lambda<B_s$, take $K=\lfloor\lambda k\rfloor$ and
apply (1) on that octave with $D=K-k-1$ and $b=\sqrt{k}$.
For all large $k$ this is allowed. Any entry to $[1,2^k]$
requires strict passage below $x2^{-D}$, and this takes at
least $(\lambda-1)k/\mu-o(k)$ steps for a proportion tending
to one. If $C_s<(\lambda-1)/\mu$, the left side of (11) is
$\gg_s 2^{-(s-1)K}$, too large. Let $\lambda$ tend to $B_s$.

In fact the least possible coefficient, interpreted as an infimum,
is
$$
                   \frac{g}{\mu(s-1)}+O(1)
                     \qquad\text{as }s\downarrow1.              \tag{13}
$$
To see this put $\rho=(s-1)/g$, $d=K-k$, and $u=k-\rho d$.
For $u<1$ use the unrestricted tail, which is admissible with
an $s$-dependent constant. For $u\ge1$ take $D=d+1$ and
$b=\min(k-1,2u)$ in (1), assuming $k\ge2$. Relative to the
desired bound in (11), the contribution of each exceptional
set is at most
$$
      O\big(2^{-g(b-u)}\big)
             =O\big(2^{-g\min(\rho d-1,u)}\big).
$$
This sums to $O_s(1)$ by the two geometric series from opposite
ends. For the time bound put $v=k/\rho-d\ge0$. Then $u=\rho v$,
$du\le kv$, $u\le k$. The time in (1) is at most
$$
 \frac{k}{\mu\rho}-\frac{v}{\mu}
                 +O(1+\sqrt{kv}+k)\le\frac{k}{\mu\rho}+O(k)
$$
by completing the square in $\sqrt v$. This proves (13).

## 7. The harmonic endpoint for first meetings

Write $\mathcal O$ for the positive odd integers and
$Sx=\operatorname{oddpart}(3x+1)$. At each depth $j\ge0$ take
$E_j\subseteq\mathcal O$ on which every $S^i$, $i\ge0$, is
injective. For odd $x$ label its first $j$ with $S^jx\in E_j$
by $F(x)=(j,S^jx)$. Omit starts with no label. In particular
$E_j=S^jV$ gives the meetings of WM when all iterates are
injective on $V$. See [First meetings](first-meeting-weights.md)
for the elementary bounds and the first-failure argument for
powers $s>1$.

**Theorem 2.** Let $a<q<1$ and let $f$ be a finite-valued
nonnegative nonincreasing sequence on the nonnegative integers.
Put
$$
      m_e(f)=\sum_{x\in\mathcal O:\,F(x)=e}\frac{f(K(x))}{x}.
$$
Then, uniformly in the schedule,
$$
                \sum_e m_e(f)^q\ll_q \sum_{k\ge0} f(k)^q .       \tag{14}
$$
For the single schedule $E_j=\{1\}$ for all $j$ the reverse
inequality holds up to a constant. In particular
$f(k)=(1+k)^{-u}$, $u\ge0$, gives a finite uniform bound
exactly when $uq>1$. The criterion concerns the weight for
each $q$ in the stated range. We do not claim optimality of
the lower limit $a$ for that range.

### 7.1. A label seen near a record

Fix a start in the octave $2^K\le x<2^{K+1}$, $K\ge1$.
Let $n$ be the shortcut time of its first label, so that
$T^n x=S^j x$ is odd and $J_n=j$. This time is the sum of
the first $j$ valuations $v_2(3S^i x+1)$, with the empty sum at $j=0$.
We assign a record to this start and write $r=\lfloor U_t\rfloor$,
$m=K-r$ for the assigned record $t$. We will have $0\le r\le K$
and
$$
              J_t\le t\le (K+1)/\sigma,\qquad
                   y=T^t x\le2^{m+1}+C_\sigma .                 \tag{15}
$$
The key is to assign the **end** of a short gap between records
and the **beginning** of a long gap.

Let $s$ be the last record at or before $n$ with $U_s<K$.
It exists since zero is a record. Put
$m_-=K-\lfloor U_s\rfloor\ge1$.

1. If $s=n$, assign $t=s$ as a short gap of length zero.
2. If $s<n$ and there is no next record through $s+\ell_{m_-}$,
   assign $t=s$ as a long gap. This includes the case where
   there is no further record ever.
3. Otherwise assign the next record $t>s$. We have
   $t-s\le\ell_{m_-}$ and $U_t-U_s\le1+\sigma\ell_{m_-}$,
   since $R$ stays below $R_s$ in between.
   As $U_s<K-m_-+1$ and $\ell_{m_-}\le2m_-$, this gives
   $U_t<K+2-(1-2\sigma)m_-<K+1$ when $m_-\ge2$.
   When $m_-=1$, either $t=s+1$, or $t=s+2$ and the first
   bit is odd since $s+1$ is not a record. In both cases
   $U_t-U_s\le1$. This proves (15).

In case 3, if $t\le n$, then $U_t\ge K$ by the choice of $s$.
Call this a terminal assignment. We have $m=0$ and the pair
$(J_t,y)$ determines the label. Indeed
$S^{J_t}x=\operatorname{oddpart}(y)$ and the label occurs at
that depth or later. Otherwise $t>n$ and we call this a short gap.
For both kinds of short gap $m_-\ll m+1$ by the same difference
estimate, so
$$
                        0\le J_t-j\ll m+1.                       \tag{16}
$$

### 7.2. Two bounds for each remaining width

For a fixed $m$ denote by $\mathcal X_{K,m}$ the labelled starts
of octave $K$ assigned that width. We claim
$$
 \begin{aligned}
     \sum_{x\in\mathcal X_{K,m}}\frac1x
                          &\ll (1+m)^2 2^{-g m},\\
 \#\bigcup_{1\le K\le H} F(\mathcal X_{K,m})
                          &\ll H(1+m)^2 2^{a m}\qquad(H\ge1).
 \end{aligned}                                                     \tag{17}
$$
Terminal assignments give these bounds directly, since $m=0$
and there are $O(H)$ pairs $(J_t,y)$ for $1\le K\le H$. For a long gap use the first
bound in (4) on $y$ in (15), since $U_i(y)<\sigma i$ through
$\ell_m$. For each $K$, (3) gives $O(2^{K-m}2^{am})$ starts.
For the second line of (17), across **all** these octaves there
are only $O(2^{am})$ possible values of $y$, by the same bound in
(4) on the same initial interval. The $O(H)$ choices of $J_t$
suffice to recover the first label from $y$, since no label has
occurred at any earlier odd depth. This does not require a bound
on the waiting time to the label.

For a short gap put $l=J_t-j$. The odd part of $y$ belongs to
$S^l E_j$. All iterates of $S$ are injective on this set. For
any set $Z$ with this property the number of its members up to
$2^{m+1}+C_\sigma$ is $O(2^{am})$. Indeed at a common shortcut
time $h\ge400000(m+c_\sigma)$, with $c_\sigma$ a large fixed
integer, each pair in the second line of (4) determines the
iterate at the recorded odd depth and thus at most one element
of $Z$. Use width $2^{m+c_\sigma}$.

For fixed $t,J_t$, (16) permits $O(1+m)$ choices for $l$. Each
possible odd part permits $O(1+m)$ choices for its power of two
in (15). Thus the moving sets in (3) have cardinality
$O((1+m)^2 2^{am})$, proving the first line. For the second
line allow all $J_t\le(H+1)/\sigma$. Given $J_t,l$ and the
odd part, the target at $j=J_t-l$ is unique by injectivity.
This proves (17), including $m=0$.

### 7.3. Summation and a sharp example

Group octaves $H\le K<2H$ for $H=1,2,4,\ldots$. Fix $m$ and
write $M_e$ for the mass in (14) from this group and width only.
By (17), concavity gives
$$
 \sum_e M_e^q
 \le (\#\{e:M_e>0\})^{1-q}\Big(\sum_e M_e\Big)^q
 \ll H(1+m)^2 2^{(a-q)m} f(H)^q .                                \tag{18}
$$
Sum over $m$ and $H$ by subadditivity, using
$\sum_H H f(H)^q\ll\sum_k f(k)^q$ by monotonicity. Octave zero
contains just 1. This proves (14).

For the reverse bound use [Integer clocks, (13)](../integer-clocks.md)
at endpoint 5. We state exactly the needed part. For every sufficiently
large $r$ there are positive odd $x$ with $S^r x=5$ and
$$
 D_r(x)=\sum_{i<r}v_2(3S^i x+1)\le 2r+C_*+r^{3/4},\qquad
                   \sum_x 3^r 2^{-D_r(x)}\ge c_*>0              \tag{19}
$$
where the sum is over such starts. Indeed the legal inverse words
in that estimate have these total lengths, give distinct starts and
contribute exactly the displayed weights. The positive additive
term in the forward map gives $3^r2^{-D_r(x)}x\le5$. In particular
$K(x)\le C r$ for a fixed integer $C$ and $\sum_x1/x\ge c_*/5$.
Since $S5=1$ and $S1=1$, these starts first hit 1 at depth $r+1$.
Their labels are distinct for different $r$, so the left side of
(14) is at least a constant times
$f(0)^q+\sum_{r\ge r_*} f(Cr)^q$, using the start 1 separately.
This controls the whole series on the right by monotonicity.
The argument also applies to divergent series by truncation.

In particular, writing $m_e(s)=\sum_{F(x)=e}x^{-s}$ for $s>1$,
for each fixed $a<\alpha<1$ we obtain
$$
             \sup_{(E_j)}\sum_e m_e(s)^{\alpha/s}
                  \asymp_\alpha (s-1)^{-1}
                     \qquad(s\downarrow1).                       \tag{20}
$$
Use $f(k)=2^{-(s-1)k}$, which gives weights comparable to $x^{-s}$
for $s$ close to one. The constants above are uniform for
$q=\alpha/s$ in any compact subinterval of $(a,1)$.

### 7.4. Other powers and weighted targets

For all $s>1$, (11) and the second bound of (4) also give the
following result, which includes the schedule argument in
[First meetings, (27)](first-meeting-weights.md). Give each
$(j,y)$ a weight $0\le\omega(j,y)\le1$. Replace injectivity by
$$
  \sup_{z\in\mathcal O}
   \sum_{y\in E_j:\, S^r y=z}\omega(j,y)\le C(1+j+r)^B
                          \qquad(j,r\ge0)
$$
with fixed $C,B\ge0$. For each $a<\alpha<1$,
$$
                 \sum_e\omega(e)m_e(s)^{\alpha/s}
                                \ll_{s,\alpha,C,B}1 .             \tag{21}
$$
Indeed when a start enters $[1,2^k]$ by $C_s k$, its odd part
there is reached after at most $C_s k$ odd steps. Apply the second
line of (4) from that odd part at time $400000 k$. The initial
odd count and the pair in (4) fix a depth $d=O_s(k)$ and the
state there. Each group permits at most $C(d+1)^{B+1}$ total
weight of first labels up to that depth and at most one unit
of weight afterwards, by the common future. Thus the total
weight of labels meeting this entry condition for at least one
source is $O_{s,C,B}((1+k)^{B+2}2^{ak})$. For all other labels,
(11) bounds the total mass. Consequently the weight of labels
with mass greater than $2^{-sk}$ is also
$O_{s,C,B}((1+k)^{B+2}2^{ak})$. Summing over the mass ranges
$(2^{-s(k+1)},2^{-sk}]$ proves (21), since $\alpha>a$ and the
total mass is finite. This proof uses the longer deadline of
(11). The simple-trajectory consequences of WM (10)–(11) now
hold throughout $s>1$ with any such $\alpha$.

### 7.5. Preimage weights at the harmonic endpoint

The argument of §7.2 also gives a weighted version of (14).
The polynomial case and the weighted use of (3) were suggested
by the author of [First meetings](first-meeting-weights.md).
Suppose $0\le\omega\le1$ and for every $\eta>0$,
$$
  \sup_{j\ge0,\ z\in\mathcal O}
   \sum_{y\in E_j:\, S^r y=z}\omega(j,y)\le C_\eta 2^{\eta r}
                              \qquad(r\ge0).                     \tag{22}
$$
Thus the growth in the number of future steps may be subexponential,
uniformly in the target depth. Then
$$
                   \sum_e\omega(e)m_e(f)^q\ll \sum_k f(k)^q
                         \qquad(a<q<1),                          \tag{23}
$$
with dependence on $q$ and (22). This includes the bound
$C(1+r)^B$. The separate assertion (21) allows growth with $j$.

Indeed (3) is valid with the indicator of $E_{t,J_t}$ replaced
by any nonnegative $A_{t,J_t}(T^t x)$ with
$\sum_y A_{t,j}(y)\le M$ for every $t,j$. To see this, for
each $t,j$ select one endpoint of maximum multiplicity in the
strip. By (3) with singleton sets the sum of those maxima is
$O(2^r)$. This proves the weighted assertion.

Give each start the weight of its first label, and count distinct
labels with their weights as well. Long gaps and terminal assignments
in (17) then cost no more than before. For a short gap and
$l=J_t-j$ define
$$
          W_{j,l}(z)=\sum_{u\in E_j:\, S^l u=z}\omega(j,u).
$$
For each fixed $j,l$ with $0\le l\ll 1+m$ and any $\epsilon>0$,
$$
         \sum_{z\in\mathcal O:\ z\le 2^{m+1}+C_\sigma}
                    W_{j,l}(z)\ll_\epsilon 2^{(a+\epsilon)m}.
$$
Use the same common time $h$ as in §7.2. On each pair
$(T^h z,J_h(z))$ in (4) all contributing $u$ have a common
image after $l+J_h(z)=O(1+m)$ steps. Each $u$ determines one
$z$. Apply (22) with $\eta$ small in terms of $\epsilon$.
For fixed $t,J_t$ sum $W_{J_t-l,l}(\operatorname{oddpart}(y))$
over allowed $l$ as the majorant $A_{t,J_t}(y)$, restricting $y$
by (15). The powers of two and the choices of $l$ cost
$O((1+m)^2)$. This proves the weighted first line of (17) with
$g-\epsilon$. Summing the same bound for the possible $J_t$
gives the weighted second line with $a+\epsilon$. Weighted
concavity in (18) gives the exponent $a+\epsilon-q$, still
negative for sufficiently small $\epsilon$. This proves (23).

These estimates allow additional positive cycles and escaping
orbits. They do not prove that either exists or that every
positive trajectory reaches 1.
