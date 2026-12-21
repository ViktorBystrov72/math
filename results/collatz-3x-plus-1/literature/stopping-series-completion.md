# Natural boundaries for all polynomial stopping laws

21 December 2026 · Research manuscript

This paper completes the classification in
[Polynomial stopping series](polynomial-stopping-series.md) (PS).
We use its definitions, theorems and equation numbers. In
particular $T$ is the shortcut Collatz map, $\alpha=\log_3 2$,
$J_k$ counts odd departures,
$\sigma=\inf\{k\ge1:J_k-\alpha k<0\}$ and $\Sigma=\{\sigma=\infty\}$.
The input is $P(m)$ with $m$ Haar uniform in $\mathbb Z_2$.

**Theorem.** For every nonconstant $P\in\mathbb Z_2[X]$, the two series
$$
 F_P(z)=\sum_{k\ge1}\Pr(\sigma=k)z^k,\qquad
 S_P(z)=\sum_{k\ge0}\Pr(\sigma>k)z^k
$$
are polynomials if $P(\mathbb Z_2)\cap\Sigma$ is empty.
Otherwise they have a common finite radius and its circle is a
natural boundary, including for meromorphic continuation.
The radius is exactly the one in PS Theorem 2, without (17).

The new case allows an arbitrary nonrational critical value
whose path returns infinitely often to bounded heights. A large
normalized coefficient forces the rotated profile of PS (3)
in a local limit. Bounded coefficients give an additional
term coming from a finite set of possible inputs to a walk.
Two pasts producing the same observations on a domain of
analytic continuation have identical future observations.
An arithmetic constraint on differences of walk populations
would then make an irrational rotation predictable from a
fixed number of symbols.

## 1. Remaining case and two-sided limits

By PS §§4–7 we need only consider a regular witness and at
least one active critical point for which (17) fails. Write
$$
 p=p_0<\alpha,\quad q=1-p,\quad \beta=\ln(p/q),\quad
 R=R(p)=2p^\alpha q^{1-\alpha}=2^{1/d}<R_*,\qquad d\ge20 .
 \tag{1}
$$
Every active local degree $d_i$ is at most $d$, by PS (16).
There is at least one equal to $d$. Set
$$
 b_k=\lfloor\alpha k\rfloor,\qquad t_k=\{\alpha k\},\qquad
 \eta_k=b_k-b_{k-1},\qquad a_k=R^k\Pr(\sigma=k).
 \tag{2}
$$
Thus $b_k$ here is an integer count. Extend $a_k$ by zero
for $k\le0$. We have $\eta_k=1$ precisely at $t_k<\alpha$.

First we may assume $a_k=O(1+k)$ on the positive indices.
Indeed if $a_k/k$ is unbounded, take a subsequence on which it
tends to infinity. Then $(1-u)F_P(uR)\to\infty$ along
$u=1-1/k$. For each integer $l$, PS (6), (20), (22) and (24)
give along this sequence
$$
 \frac{F_P(uR e^{2\pi i l\alpha})}{F_P(uR)}
           \longrightarrow L_l(p)/L_0(p)\ne0 .                    \tag{3}
$$
To check this, a prescribed prefix either crosses or has a
free continuation from height $h$. Crossings inside the last
prescribed block and free continuations from any bounded
range of $h$ contribute $O_h(1/(1-u))$ in absolute value,
using $R^{d_i}\le2$ and PS (20) at each shell. The finitely
many other elementary terms obey the same estimate. On the
remaining pieces, apply the change of measure at the parameter
$p'$ with $R(p')=uR$. The oscillating exponent of the total
date gives just the phase of the final overshoot by PS (6).
The expectations multiplying the nonnegative weights in PS (20)
are uniformly close to $L_l(p)$ for all sufficiently high
initial heights and $u$ close to one, by PS (22). Their
counterparts at $l=0$ are bounded below by one. This proves
(3) by sending the height cutoff to infinity. It gives dense
singularities.

Assume for contradiction that the series $\sum a_k z^k$ has
analytic continuation across some open arc $I$ of the unit
circle. A meromorphic extension through one point would give
such an arc by shrinking and avoiding isolated poles. We
record two consequences of the argument in PS §4.3, related
to the right limits of [Breuer and Simon](https://arxiv.org/abs/1002.0823).

* Suppose $K\to\infty$, $M=M_K\ge1$ and
  $|a_{K+s}|/M\le C(1+|s|)^2$ for all integral $s$. Every
  pointwise limit $c_s$ of $a_{K+s}/M$ on $\mathbb Z$ gives
  a distribution $\sum_{s\in\mathbb Z}c_s e^{isv}$ vanishing
  on $I$. Indeed the original coefficients are polynomially
  bounded. The boundary distribution on $I$ is a smooth
  function there, by radial approximation. Multiplication by
  $e^{-iKv}/M$ tends to zero on smooth tests supported on
  $I$, and the bound passes the limit through the Fourier
  sum. Any translate or bounded pointwise limit of translates
  of a bounded such sequence has the same vanishing property.
* Two such bounded sequences agreeing at all negative indices
  agree everywhere. Apply the Cauchy kernel to the difference
  as in PS §4.3. The negative coefficients vanish, so the
  Cauchy integral is zero outside the circle and generates
  the nonnegative coefficients inside. Its distributional
  support misses $I$, so the two expressions continue to
  each other through that arc.

In the unbounded case take $k'\to\infty$ with $a_{k'}\to\infty$
and maximize $a_j/(1+|j-k'|)^2$ in $j$ at $K$. The maximum
exists by the linear bound, $M=a_K\to\infty$, $K\to\infty$,
and the triangle inequality gives the required estimate with
$C=1$. In the bounded case take $M=1$ with arbitrary $K\to\infty$.

## 2. The large-height part

Use the disjoint parameter pieces of PS §4.1. We may refine a
regular piece if necessary so every prescribed prefix has
positive length. For each length $L$ there are at most a
bounded number of live pieces. One with $J$ prescribed ones,
height $h=J-\alpha L>0$ and mass $\mu$ has weight
$$
                w=\mu R^L e^{\beta h}.
$$
Its contribution to $a_k$ for $v=k-L\ge1$ is
$$
 w e^{\beta t_k}\,d_v(j)\,Q_{v,j}(t_k),\qquad j=b_k-J,
 \qquad d_v(j)=\binom vj p^j q^{v-j},
 \tag{4}
$$
where the expression is zero for $j\notin[0,v]$. Here
$Q_{v,j}(t)$ is the probability that
$Z_i=\alpha i-B_i>t$ for all $1\le i\le v$, under
$\Pr_p$ given $B_v=j$. Equation (4) follows from PS (6) and
the reversed tail test PS (11).

If $v\to\infty$ and $j/v\to p$, then
$$
 \sup_{0\le t<1}
 \left|Q_{v,j}(t)-\Pr_p\{\inf_{i\ge1} Z_i>t\}\right|\to0 .
 \tag{5}
$$
For any fixed number of bits the hypergeometric bridge
converges in total variation to independent bits of parameter
$p$. The remaining tests starting from index $i_0$ cost
$O(e^{-c i_0})$, uniformly when $j/v\le(p+\alpha)/2$,
by the upper-tail bound for sampling without replacement and
its independent version. Indeed for $r>0$ the first $i$ draws
from the bridge satisfy
$\mathbb E e^{r B_i}\le(1+(j/v)(e^r-1))^i$ by expanding the
product, since any $l$ specified draws have joint success
probability at most $(j/v)^l$. A small fixed $r$ bounds
$\Pr(B_i\ge\alpha i-1)$ as asserted.

For any live piece, with a constant uniform in $K,M,L,h$,
$$
                w/M\ll (1+|K-L|+h)^3.                            \tag{6}
$$
In fact the contribution summed over dates from $L+1$ through
$L+\lceil C'(h+1)\rceil$ is at least $w/2$ for $C'$ large.
Use PS (6), Wald's identity
$\mathbb E_p\tau_h\le(h+\alpha)/(\alpha-p)$ and Markov's
inequality. The bound on $a_{K+s}/M$ proves (6).

For $M=1$ and globally bounded $a_k$, the preceding argument
also gives $w\ll 1+h$. On a live shell of local degree $d$
the quantity $\mu R^L$ is bounded below by a fixed positive
number because its length is $L=w_i+dl+r_i$ and its mass is
$2^{-l-1}$, with fixed $w_i,r_i$ for that critical point.
Consequently $h$ is bounded on all these live shells. In the
bounded case separate out **all** sufficiently late shells
of degree $d$, including their prescribed crossings.
In the unbounded case separate out none. Write $a^{\rm rem}$
for the remaining normalized coefficients.

After taking a subsequence the values $W_p(t_{K+s})$ from
PS (3) have limits $W_s$ for all integral $s$. We claim that,
possibly along a further subsequence, there is a constant
$A\ge0$ such that
$$
                  a^{\rm rem}_{K+s}/M\longrightarrow A W_s
                          \qquad(s\in\mathbb Z).
 \tag{7}
$$
At a prescribed crossing the date is $w_i+d_i l+O(1)$.
Such contributions at a date are bounded and, for $d_i<d$,
tend to zero. They disappear in (7), by the separation or
division by $M$. For fixed $U$, live pieces with $K-L<U$
also disappear on any fixed finite list of offsets $s$.
For a nonzero contribution, $-s<K-L$ and
$h\le\alpha(K+s-L)$. These pieces have bounded height,
and the same argument applies to $\mu R^L$.

Set $u=K-L\ge U$ and call a remaining live piece central if
$$
               |h-(\alpha-p)u|\le u^{2/3}.
$$
For a fixed offset $s$ the noncentral pieces with a nonzero
contribution have $h\le\alpha(u+s)$ and
$|b_{K+s}-J-p(u+s)|\ge u^{2/3}/2$ for large $U$. The binomial
tail bound in (4), (6), and the bounded number per length
show that their total divided by $M$ is at most
$C_s\sum_{u\ge U}(1+u)^3e^{-c u^{1/3}}$.

For a central piece put $j=b_K-J$. Uniformly on these pieces
as $U\to\infty$,
$$
 j/u=p+O(u^{-1/3}),\qquad
 \frac{d_{u+s}(j+b_{K+s}-b_K)}{d_u(j)}=1+o_s(1).
$$
The second estimate follows by ratios of consecutive factorials,
since both changes of integer indices are bounded and $p$ is
interior to $(0,1)$. By (4)–(5) its normalized contribution
at $K+s$ is
$$
              (w/M)d_u(j)\left(W_p(t_{K+s})+o_s(1)\right).
$$
The sum $A_{K,U}$ of $(w/M)d_u(j)$ over these central pieces
is bounded uniformly for large $U$. Use the estimate at $K$
or $K+1$, whichever has $t<\alpha$, where the phase is bounded
below by PS §3.1. Both normalized coefficients are bounded.
Choose a subsequence along which $A_{K,U}$ converges at each
fixed large integral $U$. The limiting values are nonincreasing
in $U$. Let $A$ be their limit as $U\to\infty$. These estimates
prove (7), in the order of limits $K\to\infty$, then $U\to\infty$.

### 2.1. The phase depends continuously on the past mask

Pass also to the limits of $\eta_{K+s}$ at every integral
$s$. We use the same symbol $\eta_s$ for the limiting mask.
It has
$$
 \left|\sum_{i=t-l+1}^{t}\eta_i-\alpha l\right|\le1
                    \qquad(l\ge1).
 \tag{8}
$$
For each $s$, the value $W_s$ is a continuous function of
the mask through time $s$, in the product topology. Indeed
before passage to the limit,
$$
 b_i-b_{i-l}=\lfloor\alpha l\rfloor+
                  \mathbf1_{\{t_i<\{\alpha l\}\}}.
 \tag{9}
$$
The first $L$ comparisons determine $t_i$ up to an error
tending uniformly to zero as $L\to\infty$, by density of
the phase thresholds. The comparison for each $l$ fixes
exactly the strict test at that threshold, including any
one-sided choice in a limit. By PS (14), with
$\lambda_p=\Pr_p(\inf_{i\ge1}Z_i>0)$, we have
$$
 W_p(t_i)=\lambda_p e^{\beta t_i}
      \sum_{l\ge1}\Pr_p(\tau_0=l)\,\mathbf1_{\{t_i<\{\alpha l\}\}}.
$$
The tail tends uniformly to zero. This proves continuity in
the stated sense. In particular $W_s>0$ exactly at $\eta_s=1$,
with a uniform positive lower bound there. Each element in
the closure of translates has these same properties.

The sequence $W_s$ alone cannot give a distribution vanishing
on a nonempty open arc. To see this, take a subsequence with
$t_K\to t\in[0,1]$. At continuity points of the periodic
version of $W_p$ we have $W_s=W_p(\{t+\alpha s\})$.
At jumps the values can be one-sided limits. Their effect on
averages over $s=0,\ldots,N-1$ tends to zero. Indeed the
function has bounded variation, and these phases are all
distinct, so the sum of possible changes is bounded by the
total variation. Therefore for every integer $l$,
$$
 \lim_{N\to\infty}\frac1N\sum_{s=0}^{N-1}W_s e^{2\pi i l\alpha s}
     =e^{-2\pi i lt}\int_0^1 W_p(x)e^{2\pi i lx}\,dx\ne0
 \tag{10}
$$
by PS (15). If a smooth multiplier supported in the arc makes
the distribution zero, convolution of its Fourier coefficients
with the sequence gives zero. Absolute summability allows
taking each average (10) through that convolution. It gives
(10) times the value of the multiplier at $2\pi l\alpha$.
Choose such a point inside the arc and a multiplier nonzero
there, a contradiction.

This proves the unbounded case. Indeed when $M=a_K\to\infty$,
nothing was separated, and (7) at $s=0$ forces $A>0$. The
first consequence in §1 contradicts (10).

## 3. Bounded coefficients and finite inputs

We now have $M=1$. All sufficiently late shells of local
degree $d$ at the active critical points of that degree
were separated in §2. The free continuations in this family
have initial heights bounded by a constant. Write
$\rho_i=i\bmod d$ with $0\le\rho_i<d$. We encode the
separated pieces as polynomials $I_i(z)$.

* For a crossing at date $i$ inside the prescribed block,
  add the scalar $\mu R^i$ to $I_i$.
* For a surviving block ending at date $i$ with count $J$,
  add $\mu R^i z^{J-b_i}$ to $I_i$.

The possible polynomials belong to a finite set. Their degrees
are bounded by some $H_0$, since $J-b_i=h+t_i$, and their
coefficients are in
$$
                     (R^{\rho_i}/2)\mathbb Z_{\ge0}.
 \tag{11}
$$
Indeed $i=w_j+dl+s$ with a fixed nonnegative $w_j$ at each
critical point, a positive $s\le r_j$ and shell mass
$\mu=2^{-l-1}$. Thus $\mu R^i=R^{\rho_i}2^{\lfloor i/d\rfloor-l-1}$.
There are boundedly many contributions per date. Gaps
between nonzero input polynomials are bounded at all late
times, since a single active point of degree $d$ contributes
at one such date for every late $l$.

Let $a=R/2$. Write $D_i(z)$ for the surviving masses of these
pieces at date $i$, multiplied by $R^i$, with the mass at
count $J$ attached to $z^{J-b_i}$. It has zero constant term.
Write $c_i$ for their normalized crossing mass at that date.
With zero inputs and states before the first selected date,
$$
        c_i+D_i(z)=a z^{-\eta_i}(1+z)D_{i-1}(z)+I_i(z).
 \tag{12}
$$
Indeed each free bit gives the two successors with factor
$a$, and the new constant coefficient records precisely
a crossing at that step. In particular $c_i=0$ if $\eta_i=0$
at these sufficiently late dates.

Use $v=\alpha/(1-\alpha)>1$ and the norm
$\|D\|_v=\sum_{j\ge1}|D_j|v^j$ for the coefficients of a
series with zero constant. In (12), multiplication followed by
removing the constant term has norm at most
$a(1+v)v^{-\eta_i}$. The same bound applies if the constant
is retained with weight one. The product of these bounds over
any $l$ consecutive dates is at most
$$
                   v\left(\frac{R}{R_*}\right)^l,
 \tag{13}
$$
by (8) and $a(1+v)v^{-\alpha}=R/R_*$. Thus states are bounded,
say by $C$, and are continuous functions of the triples
$(\rho_i,\eta_i,I_i)$ through their date. Contributions from
more than $l$ dates back cost $O((R/R_*)^l)$. These assertions
hold on bi-infinite sequences of triples obtained as limits of
translates. There the unique bounded states are obtained by the
same recursion from an arbitrarily distant zero past.

Take the limit in (7) and pass to a further subsequence on
which the triples converge on every finite window. Let
$\mathcal X$ be the closure of all translates of this limiting
sequence of triples. It is compact, with shifts in both
directions. For any member of $\mathcal X$ the total
observations
$$
                              o_i=c_i+A W_i                       \tag{14}
$$
give a distribution vanishing on $I$. In fact this holds on
the original limit by (7), (12) and §1. It passes to the
closure by continuity from (9), (13), and boundedness. The
constant $A$ is the same throughout this family. Formula (8)
and the bound on gaps between nonzero inputs also persist.

We may suppose throughout $\mathcal X$ that
$$
                        o_i>0\quad\Longleftrightarrow\quad \eta_i=1 .
 \tag{15}
$$
Here are details. It holds immediately if $A>0$. Otherwise,
if some member has no live inputs at all, consider its
observation sequence and the closure of its translates. They
take values in a finite set, since they consist of the constant
inputs alone by (13). These sequences have nonzero terms
with bounded gaps. By §1 equality on every negative date
forces equality on the next date. Compactness and finiteness
of the alphabet then imply that a fixed finite number of
preceding observations determine the next. Otherwise take
pairs agreeing ever farther into the past and disagreeing
at the current date and pass to limits. Such finite memory
forces eventual periodicity. A nonzero observation would
then occur on an entire infinite arithmetic progression.
This is impossible since $\eta_i=1$ cannot hold on such a
progression. Every limiting mask arises by irrational
rotation up to endpoint choices, and each progression visits
the interior of the zero interval.

If every member has a live input somewhere, compactness and
translation imply a common bound on gaps between live inputs.
At a date $i$ with $\eta_i=1$, take a live input at $i-l$
with $l$ sufficiently large, of degree $j\in[1,H_0]$ in
that input. By (8) the integer $e=\sum_{s=i-l+1}^i\eta_s-j$
lies in $[0,l-1]$. Following $e$ ones by $l-e$ zeros from
this level reaches level zero exactly at date $i$. During
the ones the level cannot decrease, and just before the
last zero it is one. This proves (15) in the last remaining
case.

## 4. A discrete bound on differences

Take two members of $\mathcal X$ with equal residue clocks
$\rho_i$ and equal observations on the negative dates. By
§1 they have equal observations everywhere. Thus (15) makes
the masks identical. The phases in (14) now coincide by (9),
so the separated observations $c_i$ are equal as well.
Let $E_i=D_i-D'_i$, $J_i^*=I_i-I'_i$. The difference of
(12) gives
$$
 E_i=a z^{-\eta_i}(1+z)E_{i-1}+J_i^*,\qquad
 E_i=a^{-1} z^{\eta_{i+1}}(1+z)^{-1}(E_{i+1}-J_{i+1}^*).
 \tag{16}
$$
Use the second equality as formal power series. For each degree
only finitely many terms contribute when it is iterated
toward the future, since
$B_l=\sum_{s=i+1}^{i+l}\eta_s\to\infty$ by (8). Hence
$$
 E_i=-\sum_{l\ge1} (2/R)^l z^{B_l}(1+z)^{-l}J_{i+l}^* .
 \tag{17}
$$
The coefficients of $(1+z)^{-l}$ are integers. By (11) and
$R^d=2$, every coefficient on the right belongs to
$(R^{\rho_i}/2)\mathbb Z$, because
$$
 (2/R)^l R^{\rho_{i+l}}
       = R^{\rho_i}2^{\,l-\lfloor(\rho_i+l)/d\rfloor},
      \qquad l-\lfloor(\rho_i+l)/d\rfloor\ge0 .
$$
On the other hand $\|E_i\|_v\le2C$. There are only finitely
many such series, all polynomials. Denote by $\mathcal G_j$
the finite set of all zero-constant series of norm at most
$2C$ with coefficients in $(R^j/2)\mathbb Z$.
We have shown
$$
                E_i\in\mathcal G_{\rho_i}\qquad(i\in\mathbb Z).
 \tag{18}
$$

## 5. Why a fixed finite past would predict the rotation

We prove that some $L$ has the following property. Any two
members of $\mathcal X$ agreeing on the triples from $-L$
through $-1$ must have the same entire future mask.
Suppose otherwise and choose pairs with $L\to\infty$ and
different future masks. Their residue clocks agree everywhere.

For each pair start a trial difference at $G_{-1}=0$.
Move forward from $i=0$. Require first that the masks agree
there. If so, form
$$
       U_i=a z^{-\eta_i}(1+z)G_{i-1}+I_i-I'_i .
 \tag{19}
$$
Require $U_i\in\mathcal G_{\rho_i}$, in particular a zero
constant term. On success set $G_i=U_i$ and continue. There
is a finite first failure date $j\ge0$ since the masks
eventually differ. Set also $G_i=0$ for $-L\le i<-1$.

Throughout the common past and the successful dates, (13)
shows that the actual state difference is close to the trial
one, with
$$
 \|(D_i-D'_i)-G_i\|_v+|c_i-c'_i|
      \ll (R/R_*)^{L+i+1}\qquad(-L\le i<j).
 \tag{20}
$$
Indeed the trial can start with zero at $-L-1$ and stays zero
on the common past. Its constant differences vanish there and
on every successful date. The error propagates by precisely
the linear part of (12), dropping constants at each step.
The product estimate applies also to the output of the last
step with its constant retained.

Translate the pair to put its first failure at zero and take
a convergent subsequence in $\mathcal X^2$. At every fixed
negative date the limiting masks agree and the separated
outputs agree by (20). The limiting phases agree there by
the past dependence in (9). Consequently the observations
(14) agree throughout the negative dates. By §4 the masks
now agree everywhere and the actual limiting difference lies
in (18) at every date.

At the new date $-1$ the trial difference lies in a finite
set and by (20) converges to the actual limiting difference.
It is therefore eventually equal to that value. The triples
at the new date zero likewise stabilize, with identical mask
and residue in the two sequences. Thus (19) there eventually
equals the actual limiting difference at zero, by the first
part of (16). This belongs to the required finite set. It is
impossible that the date was a failure.

We conclude that the $L$ in question exists. There are only
finitely many blocks of $L$ triples. Thus only finitely many
one-sided future masks occur among all shifts of any member
of $\mathcal X$. Two of them at different nonnegative dates
must coincide, giving eventual periodicity. This contradicts
the irrational limiting frequency $\alpha$ in (8). Hence
there is no arc of analytic continuation. The identity
$1-F_P=(1-z)S_P$ finishes the proof.

The result concerns the law of a first coefficient crossing.
For an ordinary integer polynomial tending to positive infinity
its individual coefficients are also natural densities for
the first actual strict decrease, as in PS §1. The argument
does not decide eventual arrival at 1 for any exceptional
positive integer.
