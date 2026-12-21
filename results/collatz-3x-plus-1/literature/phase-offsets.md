# First visits at shifted thresholds

21 December 2026 · Research manuscript

There is an exact limiting constant, possibly infinite, for the largest
sharp-clock mass before the first repetition. The phase function for
this constant counts only **one** traversal of a cycle. For all offsets
outside a set of Hausdorff dimension zero we also get a logarithmic
upper bound, simultaneously at every date and every dyadic scale.
This does not settle the existence of escapes or of further cycles.

We use [Sharp loss clocks](sharp-loss-clocks.md) (SC)
and [Phase visits](phase-visits.md) (PV). SC supplies the sharp test,
a uniform local estimate at the last prefix record, the inverse trace
and the limit for the unrestricted maximum. PV separates two counts
at the first repetition. Here we identify the limiting constant for
the first count and control the exceptional offsets for its growth.
We use only a packing exponent strictly below one.

## 1. Conventions and statements

Write $\log=\log_2$, $\gamma=\log 3$, $d=2-\gamma$. On the positive
odd integers let
$$
 g(x)=v_2(3x+1),\quad Sx=(3x+1)2^{-g(x)},\quad
 T_j(x)=\sum_{i=0}^{j-1}g(S^ix),\quad
 f_j(x)=\prod_{i=0}^{j-1}\frac{3S^ix}{3S^ix+1},\quad
 \Phi_j(x)=x/f_j(x)=2^{T_j(x)}3^{-j}S^jx .
$$
Use $x$ odd and positive throughout. Put
$$
 \alpha_z=\log(1+1/(3z)),\qquad
 J_z=[\log z,\log(z+1/3))\pmod1,\qquad
 b_z(v)=2^{-\{v-\log z\}}{\bf1}_{J_z}(v)
$$
on the circle $\mathbb T=\mathbb R/\mathbb Z$ with normalized length.
Write $r(u)=\inf\{j\ge1:S^ju\in\{u,\ldots,S^{j-1}u\}\}$, with
$\inf\varnothing=\infty$. For $t\ge1$ let
$$
 B^0_n(t,z)=2^{-t}\#\{x:S^nx=z,\quad n<r(x),\quad
                 \Phi_n(x)\le 2^t<\Phi_{n+1}(x)\},\qquad
 P_0(t)=\sup_{n\ge0}\sum_z B^0_n(t,z).                       \tag{1}
$$
Dropping $n<r(x)$ gives $B_n(t,z)$ and $P(t)$. At $n=0$ at most
one $x$ contributes. The integer $n$ is the number of odd steps.
There is no upper cutoff on $n$.

For independent gaps $G_i$ with $\Pr(G_i=l)=2^{-l}$, $l\ge1$, let
$$
 E(z)=\lim_{m\to\infty}3^m\Pr\left(
 \sum_{i=1}^m 3^{i-1}2^{-(G_1+\cdots+G_i)}\equiv z\bmod 3^m\right)
$$
be the trace of SC (3). Put $a_z=E(z)/z$. For a cycle $C$ of $S$ write
$\lambda_C=\prod_{z\in C}(1+1/(3z))^{-1}$. Include $\{1\}$.
Define
$$
 a^0_z=\begin{cases}
 a_z & z\text{ nonperiodic},\\
 (1-\lambda_C)a_z & z\in C,
 \end{cases}
 \qquad K_0(v)=\sum_z a^0_z b_z(v),\qquad
 G_*=\sqrt{d/(4\pi)}.                                         \tag{2}
$$

**Theorem 1.** In the extended nonnegative reals,
$$
              \lim_{t\to\infty}\sqrt t\,P_0(t)
                        =G_*\sup_{v\in\mathbb T}K_0(v).         \tag{3}
$$
The supremum equals the essential supremum. A single escaping orbit
makes the right side infinite by SC §5.2. We make no converse claim
in the presence of infinitely many cycles.

**Theorem 2.** There are constants $D,C_1,C_2>0$ such that for every
$T\ge2$, $Y\ge2$ one can remove at most $C_1T^D$ arcs of length
at most $1/Y$ each from $\mathbb T$. For every $t\in[T,2T]$ whose
fractional part has not been removed,
$$
                     \sqrt t\,P_0(t)\le C_2(1+\log Y).         \tag{4}
$$
In particular,
$$
 \dim_{\rm H}\left\{w\in[0,1):
  \sup_{l\ge1,\ l\in\mathbb Z}
  \frac{\sqrt{l+w}\,P_0(l+w)}{\log(l+2)}=\infty\right\}=0.     \tag{5}
$$
Here and below we use dimension zero for the empty set. For some
$C,c>0$ the nonnegative function
$$
 R(w)=\sup_{l\ge1,\ l\in\mathbb Z}
   \left(\sqrt{l+w}\,P_0(l+w)-C\log(l+2)\right)_+
 \quad\text{satisfies}\quad
                  \int_0^1 e^{c R(w)}\,dw<\infty .             \tag{6}
$$
If there are only finitely many cycles, (4)–(6) hold for $P$
as well, with constants allowed to depend on the cycles, by PV (5).
The offset $w=0$ need not lie outside the exceptional set. The
exceptional sets in SC (31) refer to the **limiting function** at
a fixed phase. Here the effective phase is $t+n\gamma$, varying
with the date, and we are estimating a maximum of finite counts.

## 2. The cut and the uniform estimate

Use the record parameter $\beta=\gamma/(1-\sigma)<2$ of SC and PV,
with $\sigma>0$ rational and sufficiently small. Write
$$
 \mathcal D_j=\{u:\ u\text{ positive odd},\ 3\nmid u,\
                       T_i(u)<\beta i\ (1\le i\le j)\},\qquad
 \mathcal U_v=\bigcup_{j\ge0}\{u\in\mathcal D_j:v\in J_{S^ju}\}.
$$
We will use the following consequences of PV (2), (12), (16).
For some $a<1$, $0<\delta<1-a$ we have
$$
 \begin{split}
 &\#\{j<r(u): S^ju\le X\}\ll X^a,\qquad
             \#\{z\le X:z\text{ periodic}\}\ll X^a,\\
 &\sum_{j<r(u)}\alpha_{S^ju}\ll1,\qquad
 \#\{0\le j<r(u):j\in I,\ v\in J_{S^ju}\}\ll(1+|I|)^{1/2},\\
 &\sup_v\sum_{u\in\mathcal U_v}u^{-1+\delta}<\infty .
 \end{split}                                                     \tag{7}
$$
Here $X\ge1$ and $I$ is any bounded interval. The correction sum
follows by summing the first bound on octaves. For the square root
bound the finite irrationality measure of $\gamma$ suffices.

For $n\ge1$ take $k$ maximizing $T_i(x)-\beta i$ over $1\le i\le n$
and put $j=n-k$, $u=S^kx$, $z=S^ju$, $v=t+n\gamma\bmod 1$. Then
$u\in\mathcal D_j$. Write $F_{k,s}(u)$ for $3^k2^{-s}$ times
the number of integral inverse words of length $k$ at $u$ of gap
total $s$ whose proper nonempty initial sums are strictly above
the line of slope $\beta$. Gaps are positive and read backwards
from $u$. Let $h(u)$ be the positive bounded weight in SC (11).
By SC (11)–(12) we have
$$
 \begin{split}
 a_z&=\sum_{j\ge0}\ \sum_{\substack{u\in\mathcal D_j\\ S^ju=z}}
                                      h(u)f_j(u)/u,\\
 B_n(t,z)&=b_z(v)\sum_{0\le j<n}
       \sum_{\substack{u\in\mathcal D_j\\ S^ju=z}}
          \frac{f_j(u)}{u}
          F_{n-j,\lfloor t+(n-j)\gamma-\log\Phi_j(u)\rfloor}(u).
 \end{split}                                                     \tag{8}
$$
The lower endpoint of $J_z$ is included, the upper one excluded.

Put $G_t(k)=G_* t^{-1/2}\exp(-d^3(k-t/d)^2/(4t))$,
$L_t(k)=(1+|k-t/d|/\sqrt t)^{-4}$ and $W(u)=(1+\log u)^8/u$.
By SC (16), for $k\ge1$, $y\ge0$,
$$
 \left|F_{k,\lfloor t+k\gamma-y\rfloor}(u)-G_t(k)h(u)\right|
                       \ll t^{-1}(1+y)^8 L_t(k).                  \tag{9}
$$
At $y=\log\Phi_j(u)$, multiplying by $f_j(u)/u$ makes the error
$O(t^{-1} L_t(k)W(u) f_j(u)^{1/2})$. The corresponding summand of
the count is bounded by
$$
                C t^{-1/2} L_t(k) W(u) f_j(u)^{1/2}.             \tag{10}
$$

## 3. Removing a repeat across the cut

Keeping only $j<r(u)$ in (8) is necessary. It can still count
prefixes which have visited the last site before reaching $u$.
Write $\widetilde a_z,\widetilde B_n(t,z)$ for the two sums
restricted this way. Define
$$
 \mathcal A_n(t,z)=b_z(v)\sum_{0\le j<n}G_t(n-j)
       \sum_{\substack{u\in\mathcal D_j,\ j<r(u)\\ S^ju=z}}
                                 \frac{h(u)f_j(u)}{u}.
$$
Uniformly in $n\ge1$ we get
$$
      \sum_z|\widetilde B_n(t,z)-\mathcal A_n(t,z)|
                                  \ll t^{-3/4}.                  \tag{11}
$$
Indeed for each $u\in\mathcal U_v$ split $k=n-j$ into consecutive
blocks of length $\sqrt t$ from $t/d$ on either side. At most
$O(t^{1/4})$ eligible $j$ occur per block by (7). Sum the decaying
block weights in (9), then sum $W$ by (7).

For $z$ on a cycle of length $p=p(z)$ set
$$
 \mathcal L_i(z)=
     \{w\in\mathcal D_i:\ S^i w=z,\quad w\notin\mathcal D_{i+p}\}.
$$
Use empty sums at nonperiodic $z$. Then
$$
       g_z^*:=\widetilde a_z-a^0_z
          =\sum_{i\ge0}\ \sum_{w\in\mathcal L_i(z)}
                       \frac{h(w) f_{i+p}(w)}{w}\ \ge0.           \tag{12}
$$
In fact any repeated state in a segment forces an earlier visit
to its last state. For periodic $z$ the discarded terms of $a_z$
are exactly the terms with $j=i+p$, $S^i w=z$ and
$w\in\mathcal D_{i+p}$. On the other hand $\lambda_C a_z$ uses
the same weight $h(w)f_{i+p}(w)/w$ on all of $\mathcal D_i$ with
$S^iw=z$. Subtraction gives (12), since the record tests are nested.

Here is the useful consequence of **losing** the record test.
For such a $w$ there exists $i<l\le i+p$ with $T_l(w)>\beta l$.
There are no ties. Thus, with $\epsilon=\beta-\gamma>0$,
$$
 \frac{f_{i+p}(w)}w\le\frac{f_l(w)}w
      =\frac{2^{l\gamma-T_l(w)}}{S^l w}
      \le 2^{-\epsilon(i+1)},\qquad
 \frac{f_{i+p}(w)}w\le\frac1w .                                  \tag{13}
$$
In particular, for some $\eta>0$,
$$
 \sup_v\sum_{\substack{z>Z\\v\in J_z}}\sum_i
      \sum_{w\in\mathcal L_i(z)}
          \frac{f_{i+p}(w)}{w}(1+\log\Phi_{i+p}(w))^8
                                       \ll Z^{-\eta}\quad(Z\ge1). \tag{14}
$$
The sum without the height cutoff is also bounded. Indeed
$1/\Phi_{i+p}=f_{i+p}/w$, so absorption of the logarithm and
interpolation in (13) bound each term by
$C w^{-1+\delta/2}2^{-\epsilon\delta(i+1)/4}$. For a fixed $i,w$
there is only one $z$, and $w\in\mathcal U_v$. Also
$z=S^iw\le2^i w$. If $z>Z$ then $w>\sqrt Z$ or $i>(\log Z)/2$.
Use (7) and the geometric sum. No bound on the period in terms
of a smallest element is used.

The same subtraction works on the finite date count. For a periodic
$z$ and $n>p$, set $k'=n-p-i$ in the following sum:
$$
 \widetilde B_n(t,z)-B^0_n(t,z)
  =b_z(v)\sum_{0\le i<n-p}\sum_{w\in\mathcal L_i(z)}
       \frac{f_{i+p}(w)}{w}
       F_{k',\lfloor t+k'\gamma-\log\Phi_{i+p}(w)\rfloor}(w).
                                                                  \tag{15}
$$
To see this, first count all repeats, equivalently $S^{n-p}x=z$.
The threshold at the earlier visit is $t+\log\lambda_C$ by PV (18).
The phase is unchanged because $p\gamma-\log\lambda_C$ is an integer.
Equation (8) at the earlier visit is a counting identity even if
that shifted threshold is below one. After multiplication by
$\lambda_C$ it gives the right side with $w\in\mathcal D_i$ and
$S^iw=z$. The repeats removed by the test $j<r(u)$ in (8) are
precisely the terms with $w\in\mathcal D_{i+p}$ on this list. The original maximizer then survives the last lap. Their subtraction
gives (15). For $n<p$ or nonperiodic $z$ the difference vanishes.
At $n=p$ the only possible repeat starts at $x=z\le2^t$. Summed over
all such $z$ it costs $O(2^{-(1-a)t})$ by (7).

Replace $F$ in (15) by $G_t(k')h$ with error $O(t^{-1})$ summed
over $z$ by (9) and (14). In the resulting sum one may replace
$G_t(n-p-i)$, taken as zero for $n\le p+i$, by $G_t(n)$ with
summed error $o(t^{-1/2})$ uniformly in $n$. In detail, discard
large $z$ by (14) and then large $i$ by the geometric bound in its
proof. For the finitely many remaining pairs $(z,i)$ the shift is
bounded, the derivative of the Gaussian is $O(t^{-1})$, and where
$n\le p+i$ the unshifted term is exponentially small. Equations
(11)–(12) give the uniform identity
$$
 \sup_{n\ge1}\sum_z
   \left|B^0_n(t,z)-\mathcal A_n(t,z)+G_t(n)b_z(t+n\gamma)g_z^*\right|
                                           =o(t^{-1/2}).          \tag{16}
$$
The period appears only in the bounded shifts after a height
truncation. This explains the use of (13) before passing to limits.

## 4. Proof of Theorem 1

For each fixed $z$, absolute summability in (8) allows the same
bounded-shift argument for $\mathcal A_n$ with tail indexed by $j$.
Consequently, uniformly in $n$,
$$
          B^0_n(t,z)=G_t(n)b_z(t+n\gamma)a_z^0+o_z(t^{-1/2}).    \tag{17}
$$
This also follows directly by subtracting PV (18) from PV (19).
For an upper bound, keep $z\le Z$ in (17). At $z>Z$ use (16),
drop its nonpositive correction in the approximation to $B^0_n$,
and bound every Gaussian in $\mathcal A_n$ by $G_*/\sqrt t$.
The excess over the corresponding sum with $a_z^0$ is at most
$O(Z^{-\eta})$ after scaling by $\sqrt t$, by (12)–(14).
Thus for finite $\sup K_0$ the limsup is at most $G_*\sup K_0$
on sending $Z\to\infty$.

For the lower bound, take a finite set of targets and an interval
of phases on which their sum exceeds any prescribed level strictly
below $\sup K_0$. This is possible by positivity and right continuity
of finite sums, which also gives equality of the two suprema.
Irrational rotation visits that interval in any sufficiently long
block of consecutive dates, uniformly in the initial phase. Use
$|n-t/d|\le t^{1/4}$ in (17) to get the lower bound, even for
infinite supremum. This proves (3).

As in SC (31), $K_0$ itself has an exponential moment. Indeed let
$N_u(v)$ count $j<r(u)$ with $v\in J_{S^j u}$. We have
$K_0(v)\le\sum_z b_z(v)\widetilde a_z \ll\sup_u u^{-\delta}N_u(v)$ by (7), (8) and (12). Each octave
contains at most one such visit because the intervals
$[z,z+1/3)$ in an octave are disjoint and stay in that octave.
Thus $N_u>m$ forces a visit in octave $l\ge\lfloor m\rfloor$,
covered by $O(2^{al})$ arcs of length $O(2^{-l})$ for each such
$l$. Summing over $l$ and then over $u$ with $m=M u^\delta$ gives
an exponentially small tail in $M\ge1$. This step includes first
visits to periodic targets regardless of how many cycles there are.

## 5. Proof of Theorem 2

Let $T\le t\le2T$. In the upper bound (10) for (1) we only need
$j<r(u)$. Choose a constant $C_0>4/d$ and let $L=\lceil C_0 T\rceil$.
After multiplying by $\sqrt t$ the contribution of $k>L$ is
$O(T^{-1})$ by summing $L_t(k)\ll T^2/k^4$ and using (7). For any
$A>2/\delta$ the part with $u>T^A$ costs $O(T^{1/2-A\delta/2})$,
using $\sum_k L_t(k)\ll\sqrt T$ and (7). These estimates hold at
each $n$ with its own phase. The date zero costs $O(\sqrt t\,2^{-t})$.

For fixed $n,u$ the remaining terms have $j=n-k$ in an interval of
length at most $L$ and $v=t+n\gamma\in J_{S^j u}$. Among sites
$S^j u\le Y$ there are at most $1+\lfloor\log Y\rfloor$ visits.
It remains to cover the offsets that permit **two** visits above
$Y$ for some $n,u$ in the retained ranges.

Write $z_i=S^iu$ and let $\Delta_l=\lceil l\gamma\rceil-l\gamma$.
Fix $c_0,\rho>0$ with $\Delta_l\ge c_0 l^{-\rho}$ as in PV (11).
If $j<j'<r(u)$ give two such visits then $j'-j\le L$ and, by
PV (10),
$$
             D_j(u,L):=\sum_{\substack{j\le i\le j+L\\i<r(u)}}
                    \alpha_{z_i}\ \ge\ \Delta_{j'-j}
                                  \ge c_0 L^{-\rho}.             \tag{18}
$$
Indeed $(j'-j)\gamma+\sum_{i=j}^{j'-1}\alpha_{z_i} +\{v-\log z_{j'}\}-\{v-\log z_j\}$ is an integer and its correction
to $(j'-j)\gamma$ is strictly positive. By (7),
$$
           \sum_{0\le j<r(u)}D_j(u,L)\ll L+1 .
$$
It follows that for each $u$ at most $O(T^{1+\rho})$ indices $j$
can be the first member of such a pair. This list is independent
of the phase, of the threshold in the prescribed band, and of the
date $n$, which might be arbitrarily large.

For each listed index with $z_j>Y$ and each $1\le k\le L$ remove
the arc
$$
                  J_{z_j}-(j+k)\gamma\pmod1.                   \tag{19}
$$
Its length is $\alpha_{z_j}<1/Y$. Counting $u\le T^A$ gives (4)
with $D=A+2+\rho$. Outside these arcs each retained $u$ contributes
at most one high visit and $O(1+\log Y)$ low visits at each date.
Sum (10) over $u$ by (7). In particular, the proof does not take
a union bound over an unbounded set of dates.

For (5) take $T=2^m$ and $Y=T^B$. For every $s>0$ take $B>D/s$.
The sum over $m\ge1$ of the $s$-costs of these covers is finite.
Outside their limsup, (4) gives a finite bound for the ratio in
(5), including the finitely many initial integers. Finally take
$Y=T^{D+1}2^q$ for real $q\ge0$. The union over all $m\ge1$
has length $O(2^{-q})$. Outside it the excess in (6), with $C$
large enough, is $O(1+q)$ uniformly in $l$, proving (6).
All the suprema defining the exceptional sets are over countable
families of Borel functions.
