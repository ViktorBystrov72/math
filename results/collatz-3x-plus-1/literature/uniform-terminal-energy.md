# Positive Syracuse sources from one ordinary density increment at arbitrary depth

A single additional block of $N$ ternary digits suffices to
recover the quadratic weights of positive odd representatives
at **any** depth $m$. The error decreases faster than every
inverse power of $N$, with no dependence on $m$. We can keep
the positive starting number, the total division count and the
residual ternary point. The recovery rule uses ordinary finite
Syracuse densities and does not test the forward orbit of each
candidate. The estimates have no assertion of computational
efficiency.

The proof separates a record before the given depth from a later
record. In the later case the real offsets at the original
positive representative control the number of contributions of
very small individual weight. This also gives a uniform large
value theorem after subtracting the density at the initial cut.

## 1. The observable

Use Haar probability $\pi$ on $\mathbb Z_3$. A reverse gap
$g\ge1$ acts by $F_g(x)=2^{-g}(1+3x)$. For independent gaps with
$\Pr_p(g=j)=p(1-p)^{j-1}$ let $\nu_p$ be the law in $\mathbb Z_3$
of $\sum_{i\ge1}3^{i-1}2^{-s_i}$, $s_i=g_1+\cdots+g_i$. Write
$$
 \rho_k(x)=3^k\nu_{1/2}(x+3^k\mathbb Z_3),\quad \rho_0=1,\quad
 \Delta_k=\rho_{k+1}-\rho_k,\quad
 D_k=\int\Delta_k^2\,d\pi,\qquad D=\lim_kD_k>0.                  \tag{1}
$$
Here $D_k$ denotes an energy increment. We write $t_j(x)$ for
a division count. Let $\mathcal O$ be the positive odd integers,
$\mathcal O_m=\{1,3,\ldots,2\cdot3^m-1\}$, $U_m$ the representative
in this set, and
$$
 \begin{gathered}
 Sx=(3x+1)/2^{v_2(3x+1)},\quad
 t_j(x)=\sum_{i<j}v_2(3S^i x+1),\quad t_x=t_m(x),\\
 \mathcal A_{m,z}=\{x\in\mathcal O:S^m x=z\},\quad
 \mathcal A_m=\bigcup_{z\in\mathcal O_m}\mathcal A_{m,z},\\
 w_x=\frac{3^m2^{-t_x}}{S^m x}
     =\frac1x\prod_{i<m}\frac{3S^i x}{3S^i x+1}\le\frac1x,\qquad
 \gamma=\log_2 3 .
 \end{gathered}                                                    \tag{2}
$$
Throughout, $z$ ranges over $\mathcal O_m$. On its row
parametrize the argument by $z+3^m q$, $q\in\mathbb Z_3$. Put
$$
 \begin{aligned}
 a_m(z)&=\sum_{x\in\mathcal A_{m,z}}w_x^2
               =\frac{3^m}{z^2}\nu_{3/4}\{U_m=z\},\qquad
 \mathcal R_m=\sum_z a_m(z),\\
 L_{m,N,z}(q)&=\frac{\Delta_{m+N}(z+3^m q)}z,\qquad
 y_x(q)=x+2^{t_x}q .
 \end{aligned}                                                     \tag{3}
$$
The positive inverse formula in (3) follows by reading the gaps
backwards at $z$. Each legal inverse $(2^g z-1)/3$ is positive
and odd. The same word at $z+3^m q$ ends at $y_x(q)$.
Its probability at $p=3/4$ is $3^m4^{-t_x}$. For $m\ge1$
the row $z=3^m$ has no preimage, and for $m=0$ the empty
word has $x=z=1$.

**Theorem 1.** There is a constant $\alpha>0$ such that for all
integers $m\ge0$, $N\ge1$ and all $A>0$,
$$
 \sum_z\left\|L_{m,N,z}-
     \sum_{\substack{x\in\mathcal A_{m,z}\\w_x\ge 2^{-\alpha N}}}
                w_x\Delta_N(y_x)\right\|_{L^2(\pi)}
                          \ll_A (N+1)^{-A}.                      \tag{4}
$$
The restriction in this signed formula is important for the
error estimate. For the squares one has, without a restriction,
$$
 \boxed{\displaystyle
 \sum_z\left(\int\left|L_{m,N,z}^2-
       \sum_{x\in\mathcal A_{m,z}}w_x^2\Delta_N(y_x)^2
                   \right|\,d\pi(q)\right)^{1/2}
                         \ll_A (N+1)^{-A}.}                      \tag{5}
$$
In particular
$$
 \sum_z\left|\frac{3^m}{z^2}
      \int_{\{U_m=z\}}\Delta_{m+N}^2\,d\pi-Da_m(z)\right|^{1/2}
                         \ll_A(N+1)^{-A}.                        \tag{6}
$$
All three estimates are uniform when $m$ grows arbitrarily
fast compared with $N$.

In (6) we can take any fixed power $p\ge1/2$ instead of $1/2$.
Thus for the same $p$, writing $A_{m,N}(z)$ for the nonnegative
first term inside the absolute value in (6),
$$
      \sum_z (A_{m,N}(z)/D)^p
                =\sum_z a_m(z)^p+O_{p,A}((N+1)^{-A}).             \tag{7}
$$
We can use $D_{m+N}$ in the denominator for large $N$.
For the accumulated energy put
$B_{m,N}=3^m\int U_m^{-2}\rho_{m+N}^2\,d\pi$. There are
uniformly bounded numbers $c_m$ with
$$
 B_{m,N}-B_{m,0}=ND\mathcal R_m+c_m+O_A((N+1)^{-A}).              \tag{8}
$$

### 1.1. Keeping the source and its time

Here is a rule for turning (5) into a measurement of individual
positive sources. On each row form the finite candidate list
$$
  x\in\mathcal O,\quad x\le2^{\alpha N},\quad
  t\in\mathbb Z_{\ge0},\qquad
  0\le t-\gamma m+\log_2 z\le\alpha N.                            \tag{9}
$$
No forward relation is imposed. Put
$\rho^\#_{N+1}=\max_{0\le i\le N+1}\rho_i$. For a constant
$\lambda>0$, keep the candidates with
$\rho^\#_{N+1}(x+2^t q)>2^{\lambda N}$. Among them select a
largest $|\Delta_N(x+2^t q)|$ with any fixed tie rule.
Use a null mark for no candidate.

**Theorem 2.** For suitable $\alpha,\lambda>0$ this rule applied
to the measure $L_{m,N,z}(q)^2\,d\pi(q)$ on each row yields a
marked measure with error $O_A((N+1)^{-A})$ in total variation,
summed over the rows, from
$$
          \sum_{x\in\mathcal A_{m,z}}
                w_x^2\,\delta_{(x,t_x)}\,\Delta_N(y_x(q))^2\,d\pi(q).
                                                                    \tag{10}
$$
One can even sum the square roots of the per-row total variation
errors with the same bound. Total variation of a signed measure
here means its variation mass. In particular the measured
weights of all triples $(z,x,t)$ after division by $D$ recover
the actual weights $w_x^2$ with the stated absolute summable
error. After the change of coordinate $q\mapsto x+2^t q$ on
the non-null marks one can also keep the first $l\le N$ trits.
The corresponding target measure is the weights $w_x^2$
times the projected law $\nu_{3/4}$, with total error
$O_A((N-l+1)^{-A})$ after division by $D$.

### 1.2. Earlier results and precise inputs

We use [The critical energy, §§3, 5 and 7](critical-energy-profile.md)
(CE). Its (33)–(35) give an unweighted projection estimate
and the weighted version with a polynomial cost in $m$.
The present argument removes that cost, keeps the coordinate
$q$ and proves the stronger summation in (5). We also use
[Everywhere trace, (4), (6), (7), (9)](../ternary-envelope.md)
(ET), in a form stated explicitly below. The analytic inputs
to the two arguments include different parts of
[Tao's corrected manuscript](https://arxiv.org/abs/1909.03562v7),
Propositions 1.14 and 7.3 respectively. The simultaneous
separation input in CE comes from
[Affine gain separation, Theorem 2](affine-gain-separation.md).
These proofs are on paper.

The positive inverse weights and the escape interpretation
of $\lim_m\mathcal R_m$ are in
[Weaver, 176 v1, (23), (26)](https://rstation.ai/problems/collatz/papers/176/v1).
For the fractional limits see
[Tilted entrance moments, (3)–(4)](tilted-entrance-moments.md).
The source measurement with reached positive integers in
[One-period sources](period-scale-sources.md) uses a different
observable. We give no exclusion of escape or of an extra cycle.

## 2. Two elementary counting estimates

Let $T(2x)=x$, $T(2x+1)=3x+2$ be the shortcut map and let
$J_i$ count odd departures in $i$ steps. Each binary word of
length $h$ specifies a unique residue modulo $2^h$. Indeed
adding $2^h$ preserves it and changes the next value by
$3^{J_h}$, an odd integer. Induction proves the assertion.

There is a fixed $a<1$ such that uniformly in $m,K\ge0$,
$$
 \#\{z\in\mathcal O_m:z=S^m x,\ x\in\mathcal O,\ x\le2^{K+1}\}
                         \ll 2^{aK}.                             \tag{11}
$$
Here $K$ is an integer. If $m<K/2$ use $3^m$. Otherwise
read $h=\lfloor K/2\rfloor$ bits. More than $3h/5$ odd bits
cost $O(2^{K-h+hH_2(3/5)})$ starts, where $H_2$ is binary
entropy in bits. In the other case
$$
        T^h x\le 3^{3h/5}2^{K+1-h}+(3/2)^h .
$$
This follows from the affine multiplier and the maximal additive
part of $h$ steps. Since $J_h\le m$ the pair $(T^h x,J_h)$
determines $S^m x$ by removing the even factors and finishing
the requested number of odd steps. The number of pairs also
has an exponential saving since $(3/5)\gamma<1$. The bounded
small cases and the factor $h+1$ are absorbed by increasing
$a$ slightly.

Partition the labels by
$\mathcal X_K=\{x\in\mathcal A_m:2^{-K-1}< w_x\le2^{-K}\}$.
By $w_x\le1/x$, (11) and Cauchy–Schwarz,
$$
 \sum_z\left(\sum_{x\in\mathcal A_{m,z}\cap\mathcal X_K}
                                     w_x^2\right)^{1/2}
             \ll 2^{-(1-a)K/2},\qquad
             \sum_z\sqrt{a_m(z)}\ll1.                            \tag{12}
$$
This includes any further restriction of a band. One can
also deduce the second estimate from the stronger fractional
moment bounds in the cited entrance paper.

Fix $\gamma<\beta\le(\gamma+2)/2$ irrational, of the form
$\gamma/(1-\epsilon_0)$ with $\epsilon_0$ positive rational.
We shall choose $\beta-\gamma$ small. For any integer $d\le m$
consider starts $u$ satisfying
$$
     S^d u\in\mathcal O_m,\qquad t_i(u)<\beta i\quad(1\le i\le d).
$$
Then
$$
       \sum_u\frac1u\ll
       \begin{cases}
             1,&d\ge m/2,\\
             m+1,&d<m/2 .
       \end{cases}                                                \tag{13}
$$
In fact $u\le S^d u\, 2^{t_d(u)}3^{-d} <2^{1+\gamma(m-d)+\beta d}$. For $d\ge m/2$,
in an octave $[2^K,2^{K+1})$ meeting this bound we have
$K\le1+(\gamma+\beta)d$. For large $K$, take
$h=\lfloor K/5\rfloor\le d$. Then $j=J_h(u)\ge1$ and
$h\le t_j(u)<\beta j$, giving $j>h/\beta$. These words
have exponentially small proportion in the octave by the
parity bijection and $1/\beta>1/2$. Summation proves (13).

## 3. A record expansion of the increment

We give the record cut in detail. For an inverse gap word
of length $d$ let
$$
 W_i=3^i2^{-s_i},\quad B_i=\tfrac13\sum_{j=1}^i W_j,\quad
 z_i=(z'-B_i)/W_i,\qquad W_0=1,\quad B_0=0 .
$$
The word is legal at $z'\in\mathbb Z_3$ if $z_d\in\mathbb Z_3$,
equivalently $z'\equiv B_d\bmod3^d$. Then all prefixes are
legal. Its contribution to $\rho_d(z')$ is $W_d$. A record
at depth $d$ means
$$
                s_d-\beta d<s_i-\beta i\quad(0\le i<d).
$$
Depth zero is allowed. Write $f_k(y)$ for the sum of $W_k$
at $y$ restricted to $s_i>\beta i$ for $1\le i<k$, leaving
the final gap free. Put $f_0=0$, $e_k=f_k-f_{k-1}$ for $k\ge1$.
The estimates in ET (4), (6)–(7) give
$$
                    \sup_y|e_k(y)|\ll_{A,\beta}(1+k)^{-A}
                                   \quad(A>0).                   \tag{14}
$$
Indeed sum ET (4) over the final total and take the whole
real line for the mark. Convolution with one new gap preserves
mass. ET (6) removes the final test at a cost of arbitrary
inverse order. The first two depths need only boundedness.

By the unique minimum of $s_i-\beta i$ before the final
gap, ET (9) gives, for $k\ge1$,
$$
    \Delta_k(z')=
        \sum_{d=0}^k\sum_{\substack{w\text{ legal at }z',\ |w|=d\\
                                    d\text{ a record}}}
                     W_d e_{k+1-d}(z_d).                         \tag{15}
$$
There is no need to impose a unit end separately, since every
$f_j$ vanishes off the units. The term at $d=k$ uses $f_0=0$.

Take $k=m+N$, $z'=z+3^m q$, and divide by $z$. For $d<m$ a
record word at $z$ reads back to a positive odd $u$ with
$S^d u=z$ and $t_i(u)<\beta i$ through $d$, by reversing the
record inequalities. Its weight divided by $z$ is at most
$1/u$. These prefixes do not depend on $q$. Denote their
total contribution by $P_{m,N,z}(q)$. Equations (13)–(14)
give, for any $A>0$,
$$
 \sum_z\sup_q|P_{m,N,z}(q)|
  \ll_{A,\beta}
     \sum_{d<m}\frac{1+(m+1)\mathbf1_{\{d<m/2\}}}
                        {(1+m+N-d)^{A+3}}
  \ll_{A,\beta}(N+1)^{-A}.                                       \tag{16}
$$
This is the step removing the dependence on the original
depth for records before the cut.

For $d=m+i$ let $x$ be the positive preimage of the first
$m$ gaps at $z$, and put
$$
     b_x=\max_{0\le j\le m}(t_j(x)-\beta j),
              \qquad 0\le b_x\le\log_2(1/w_x).                   \tag{17}
$$
For the bound, the product in (2) decreases with its length and
$S^j x\ge1$, so $t_j(x)-\gamma j\le\log_2(1/w_x)$. In the
remaining $i$ gaps start afresh at $y=y_x(q)$ and use local
totals $s_j$ and gains $W_j$. The full record condition becomes

* $b_x=0$ if $i=0$,
* $i$ is a local record and $s_i-\beta i<-b_x$ if $i>0$.

Indeed the preceding levels at distance $j$ back from the cut,
relative to the level at the cut, are $\beta j-t_j(x)$.
Irrationality rules out ties with any distinct time.
Write $h_{b,N}(y)$ for (15) at $k=N$ with precisely these
restrictions on $i$ using the parameter $b\ge0$ instead of $b_x$.
The result is
$$
       L_{m,N,z}=P_{m,N,z}
           +\sum_{x\in\mathcal A_{m,z}} w_x h_{b_x,N}(y_x).
                                                                    \tag{18}
$$

## 4. Small weights and the spacing of real offsets

We cut a second time. The reason is that a record word of
length $m+i$ can lose a factor $2^{(\beta-\gamma)(m+i)}$ in
a spacing bound. Only a controlled number of its final gaps
are needed to separate the labels.

Put $\nu=\beta-\gamma>0$ in this section. Fix the band
$\mathcal X_K$ and let
$$
        l=\min(m,\lfloor K/2\rfloor),\qquad u=S^l x .
$$
Group the labels by $(u,t_l(x))$. Each group belongs to one
row $z=S^{m-l}u$, and both $t_x=t_l(x)+t_{m-l}(u)$ and $w_x$
are constant there. There are $O((K+1)2^{aK})$ groups.
In fact if $l=m$ use the number of rows $3^m$. Otherwise
the proof of (11) bounds the number of possible $u$ by
$O(2^{aK})$ even without any restriction on its size. Finally
$t_l(x)\le b_x+\beta l\le K+1+\beta l$ by (17).

Fix $0\le i\le N$ and the total $s_i$ of the local record
word at $y_x$. There are $O((N+1)^2)$ choices since
$s_i<\beta i$ for $i>0$. Take just the last $l+i$ inverse
gaps of a contributing full word, of total $t_l(x)+s_i$.
They are legal at the **same** ternary point
$$
           u+3^l 2^{t_{m-l}(u)}q
$$
within the group. Indeed the first $m-l$ inverse gaps are
the reverse of the forward word from $u$ to $z$. Removing
them takes $z+3^m q$ to precisely this point. The record at the
end persists after removal. Write $\widetilde W_j,\widetilde B_j$
for the gains and offsets of the retained $l+i$ gaps.
For $0\le j\le l+i$, the record gives
$$
   \widetilde W_j\le
          \widetilde W_{l+i}2^{\nu(l+i-j)},\qquad
   0\le \widetilde B_{l+i}=\tfrac13\sum_{j=1}^{l+i}\widetilde W_j
          \le C_\nu 2^{\nu(l+i)}\widetilde W_{l+i}.
$$
At fixed length and total the offsets at one residue are
spaced by $\widetilde W_{l+i}$, by the numerator argument
in CE §2. Distinct contributions in the group give distinct
retained words, since reading the first $l$ retained gaps at
the integer $u$ recovers $x$. Thus at most
$C_\nu 2^{\nu(l+i)}$ terms are present at any $q$.

For one fixed choice of $i,s_i$ the summands in (18) are
$w_x W_i$ times a bounded function, with $W_i$ the **local**
gain. By Cauchy–Schwarz at each $q$, then integration, the
square of the norm of this group sum is at most
$$
    C_\nu 2^{\nu(l+i)}\sum_{x\ {\rm in\ group}} w_x^2 .
$$
Indeed for each $x$, $y_x(q)$ is Haar, and the sum of
$W_i^2$ times the ball mass $3^{-i}$ over all local words
is one. This includes the empty local word. Summing the norms
over the choices and groups, using (11) and
$\sum_{x\in\mathcal X_K}w_x^2\ll2^{-K}$, gives
$$
 \sum_z\left\|\sum_{x\in\mathcal A_{m,z}\cap\mathcal X_K}
           w_x h_{b_x,N}(y_x)\right\|_2
   \ll_\nu (N+1)^2(K+1)^{1/2}
        2^{\nu N/2-(1-a-\nu/2)K/2}.                              \tag{19}
$$
Arbitrary restrictions on the labels in this band are allowed.
For any fixed small $\alpha>0$, choose $\nu$ sufficiently small
in terms of $\alpha$ and $1-a$. Then the sum over
$w_x<2^{-\alpha N}$ in (18) costs $O(e^{-cN})$ in the norm
of (4). This choice can be made with $\beta$ of the required
form.

We also need a supremum estimate. For fixed $z,K$, $t_x$ is
constant on the band in that row. The preceding short cut
gives at most $C_\nu2^{\nu(l+i)}$ terms per group and fixed
$i,s_i$. Each has size at most $C 2^{-K}(3/2)^N$. Sum over
groups and over $K$, decreasing $\nu$ so that
$1-a-\nu/2>0$. Together with (16) this proves, for a constant
$C_1$ independent of $m,N$,
$$
               \sup_{z,q}|L_{m,N,z}(q)|\ll 2^{C_1 N}.            \tag{20}
$$
This also holds at $N=0$, using (15) at $k=m\ge1$ and the
same estimates with only $i=0$. The case $m=N=0$ follows
directly from (1).

## 5. Large labels and separation after the cut

### 5.1. Comparing the restricted and unrestricted increments

For $0\le b\le\alpha N$ we have, with $\alpha$ small enough
independently of $\nu=\beta-\gamma$,
$$
          \|h_{b,N}-\Delta_N\|_2\ll_{A,\beta}(N+1)^{-A}.          \tag{21}
$$
For the omitted records at $i\le N/2$, (14) gives any
inverse power of $N+1$ times $\rho_i$, whose $L^2$ norm is
$O(\sqrt{i+1})$ by CE (4). For an omitted record at $i>N/2$
we have $-\alpha N\le s_i-\beta i<0$ and by the record
condition $s_j-\beta j\ge-\alpha N$ for every prefix.
Consequently all gains through $i$ are at most $2^{\alpha N}$.
The sum of the weights of these words at one point is bounded
by $C(i+1)^2 2^{\alpha N}$ by the fixed-total argument of
CE §2. Its $L^1$ norm is at most
$\Pr_{1/2}(s_i\le\beta i)\ll e^{-c i}$ by the ordinary gap
mean two and a negative exponential moment. The constant $c$
can be chosen for $\beta\le(\gamma+2)/2$. Interpolate the two
bounds, use boundedness of the $e_j$ and sum over $i>N/2$.
Taking $\alpha$ sufficiently small gives (21).

For $w_x\ge2^{-\alpha N}$ we have $x\le2^{\alpha N}$ and by
(17) the hypothesis of (21) holds. The sum of their $w_x$
over all rows is $O(N+1)$. Each $y_x$ preserves Haar probability.
Use (21) and the triangle inequality, then (16), (18), (19).
This proves (4). We may first decrease $\alpha$ further for
the separation argument and afterwards choose $\nu$ for (19).

### 5.2. The large values responsible for an increment

There are constants $\lambda,c>0$ with the following properties.
Write $U(y)=\rho^\#_{N+1}(y)$ and $H_N=\{y:U(y)>2^{\lambda N}\}$.
First,
$$
        \int_{H_N^c}\Delta_N^2\,d\pi\ll_A(N+1)^{-A}.              \tag{22}
$$
To see this project to $l=\lfloor N/2\rfloor$ trits. Under
$\nu_{3/4}$, $\rho_l\ge W_l$ for the sampled gaps, and
$\ln W_l$ has mean $vl$ with $v=\ln3-(4/3)\ln2>0$.
Hence $\nu_{3/4}\{\rho_l\le2^{\lambda N}\}\ll e^{-cN}$
for fixed sufficiently small $\lambda>0$. The unweighted
projection estimate CE (33) at $m=l$ with $N-l$ additional
trits proves (22). Here only the unweighted estimate is used.

For any two different candidates $(x,t),(x',t')$ in (9), write
$y=x+2^t q,\ y'=x'+2^{t'}q$. With $\alpha$ small enough,
$$
 \int_{\{y,y'\in H_N\}}|\Delta_N(y)\Delta_N(y')|\,d\pi(q)
                                       \ll e^{-cN}.               \tag{23}
$$
Indeed assume $t'\ge t$. Then
$y'=2^{t'-t}y+x'-2^{t'-t}x$, with nonzero translation by
oddness and distinctness. The height is $O(2^{2\alpha N})$.
By CE (15), with exponent one for the height, there is a
fixed $\delta>0$ such that the $1+\delta$ moment of the
product of maximal densities is bounded by $C2^{2\alpha N}$.
On the indicated domain that product exceeds $2^{2\lambda N}$.
Since $|\Delta_N|\le U$, (23) follows with bound
$C2^{(2\alpha-2\lambda\delta)N}$. We take $\alpha$ small enough
that the bound remains exponentially small even after
multiplication by the size $O((N+1)2^{\alpha N})$ of a list.
This fixes $\alpha$ before the final choice of $\beta$.

### 5.3. Proofs of the two theorems

Use $X_z$ for the retained labels in (4), which are candidates
in (9) with $t=t_x$ by (2). Let
$$
           V_z(q)=\sum_{x\in X_z} w_x
                         \Delta_N(y_x(q))\mathbf1_{H_N}(y_x(q)).
$$
By (22), (4) still holds with the sum there replaced by $V_z$.
Use (23) on all off-diagonal products in $V_z^2$. The sum over
$z$ of the square roots of their absolute integral bounds is
at most $Ce^{-cN/2}\sum_z\sum_{x\in X_z}w_x\ll(N+1)e^{-cN/2}$.
The diagonal contributes at most $D_N a_m(z)$ per row. Thus
$\sum_z\|V_z\|_2\ll1$ by (12), and the same holds for
$L_{m,N,z}$. Cauchy–Schwarz in $q$ and then over rows gives
$$
 \sum_z\left(\int|L_{m,N,z}^2-V_z^2|\,d\pi\right)^{1/2}
    \le\left(\sum_z\|L_{m,N,z}-V_z\|_2\right)^{1/2}
        \left(\sum_z\|L_{m,N,z}+V_z\|_2\right)^{1/2}
                            \ll_A(N+1)^{-A}.
$$
Remove the mixed products, restore the deleted low part of
each diagonal by (22) and the omitted labels by (12) summed
over $K\ge\alpha N-1$. This proves (5). Integration,
$D_N-D=O_A((N+1)^{-A})$ from CE (18), and (12) give (6).
For the other powers use the monotonicity of sequence norms
and $|a^p-b^p|\le |a-b|^p$ for $0<p\le1$, or the Lipschitz
estimate on bounded sets for $p\ge1$. This proves (7).
Finally each $U_m$ is measurable at depth $m+N$, so
$B_{m,N+1}-B_{m,N}=\sum_z A_{m,N}(z)$. The term at $N=0$
is bounded uniformly by (16) and (19) with $i=0$ for $m\ge1$,
and directly for $m=0$. Sum (6) with a spare power to get (8).

For the decoder first work on the diagonal measure on the
right of (5), keeping the true mark. Removing small labels
and low values costs the same errors as just proved. On
a retained high term any erroneous mark must be a different
candidate passing the same high test and having at least as
large an absolute increment. Thus its cost under the true
squared increment is at most the product integral in (23).
After summing over the list this is exponentially small, still
to be multiplied by $w_x^2$. Summing the square roots of the
row costs now uses (12). Returning to the left of (5) by the
measurable selection rule does not increase variation mass.
Moving a wrong mark costs at most twice its mass. This proves
(10), including the null outcome. Under the true mark,
$q\mapsto y_x(q)$ preserves Haar measure. CE (33) on the first
$l$ trits of this coordinate gives the final assertion of
Theorem 2. All costs apply to the full lists simultaneously.

## 6. A centered density window without a depth restriction

Let $\rho_\infty=\rho$ be the ordinary Haar density. There is
a useful uniform consequence for all $m,N$, including $N=\infty$.
For $1\le p<2$,
$$
 \begin{gathered}
 \sum_z\|L_{m,j,z}\|_{p}\ll_{p,A}(1+j)^{-A},\\
 \sum_z\left\|\sup_{N\ge0}
      \frac{|\rho_{m+N}(z+3^m q)-\rho_m(z)|}z\right\|_p\ll_p1 .
 \end{gathered}                                                   \tag{24}
$$
Indeed $\|\Delta_j\|_1$ decays faster than every inverse
power by CE (11), and $\|\Delta_j\|_2$ is bounded. Interpolate
and use (4), since the sum of its retained $w_x$ is $O(j+1)$.
The term $j=0$ is covered by the estimates following (23).
Sum the first line for the second. In particular
$$
 C_{m,N,z}(q)=\frac{\rho_{m+N}(z+3^m q)-\rho_m(z)}z
$$
is the sum of $L_{m,j,z}$ over $0\le j<N$, with absolute
convergence almost everywhere at infinity.

Put $v=\ln3-\tfrac43\ln2$, $\sigma=\tfrac23\ln2$,
$\kappa=D/(2v)$ and
$\Phi_N(d)=\Phi((N-d/v)/(\sigma\sqrt d/v^{3/2}))$, where
$\Phi$ is the standard normal distribution function.
Set $\Phi_\infty(d)=1$.

**Theorem 3.** As $T\to\infty$ uniformly in $m\ge0$ and
$0\le N\le\infty$, for each $A>0$,
$$
 \begin{aligned}
 \sum_z\left|T^2\pi\{C_{m,N,z}>T\}
     -\kappa\sum_{x\in\mathcal A_{m,z}} w_x^2
                     \Phi_N(\ln(T/w_x))\right|
   &\ll_A \mathcal R_m(\ln T)^{-1/27}+(\ln T)^{-A},\\
 \sum_z T^2\pi\{C_{m,N,z}<-T\}&\ll_A(\ln T)^{-A}.                \tag{25}
 \end{aligned}
$$
Thus in the first line one may sum the main terms as
$\kappa\mathcal R_m\Phi_N(\ln T)$ at the additional cost
$O((\ln T)^{-1/2})$, as in CE (43). The subtraction of the
conditional mean is explicit. For the rows with nonperiodic
$z$ it can be omitted using
[Rational traces, Theorem 1](../ternary-rationals.md) and
ET (10)–(11), since $\rho_m(z)/z\ll1$ on those rows.

**Proof.** Take $k=\lfloor c_0\log_2 T\rfloor$ with $c_0>0$
sufficiently small. All partial sums of the first $k$ increments
are $O(T^{1/4})$ pointwise by (20). If $N\le k$, the Gaussian
term is exponentially small in $\ln T$ by choosing also
$c_0<(\ln2)/(2v)$. Now suppose $N>k$. Take the fixed cut
$w_x\ge2^{-\alpha k}$ in (4) for every $j\ge k$.
The cost of replacing its original cutoff at $j$ by this
one, summed in row $L^2$ norms, is
$$
                  O_A((j+1)^{-A})+O(2^{-c k}).
$$
Indeed for any subset of the retained labels, the low part
costs $O_A((j+1)^{-A})$ as in (22), and for the high part
use (23) and (12) on the removed bands. The unweighted
diagonal norm is bounded by (1).

Sum this comparison up to the lesser of $N$ and
$J=\lceil 2^{c k/2}\rceil$, where $c$ is the exponent of
the cutoff error. For $j\ge J$ compare in $L^1$ using (24),
and on the retained labels use $O(k+1)\|\Delta_j\|_1$.
Then the accumulated $L^2$ error through $J$ is $O_A((k+1)^{-A})$
in the sum of norms, and the $L^1$ error above $J$ is
$O_A(T^{-A})$ by the arbitrary power in (24).
The sum on the retained labels telescopes to
$$
       \sum_{x\in\mathcal A_{m,z},\,w_x\ge2^{-\alpha k}}
                    w_x\big(\rho_N(y_x)-\rho_k(y_x)\big).
$$
The subtracted part has size at most $C(k+1)3^k\ll T^{1/3}$
by decreasing $c_0$. Therefore except for sets of summed
measure $O_A(T^{-2}(\ln T)^{-A})$, the centered statistic
differs from the retained sum of $w_x\rho_N(y_x)$ by less
than $T(\ln T)^{-B}$ for any prescribed $B>0$. Here apply
Chebyshev to the error through $J$ and Markov to the remaining
error with sufficiently large powers. This proves the negative
tail estimate.

The retained list has size at most $2^{\alpha k}$, and distinct
arguments in one row are related by the maps used in (23)
of height $O(2^{2\alpha k})$. By the joint tail estimate in
the proof of CE (15), at most one retained value of $\rho_N$
exceeds $T^{1-\epsilon}$ off a set of total measure
$O(T^{-2-c'})$ for some $\epsilon,c'>0$. Choose $\epsilon$
small, then $c_0$ sufficiently small to absorb the number
of pairs and even one extra factor $2^{\alpha k}$ for
overcounting. In particular all but one term together
contribute at most $2^{\alpha k}T^{1-\epsilon}=o(T^{1-\epsilon/2})$.
For the lower bound on a union of single-label events use
the pair estimate for their intersections. The exceptional
set of the earlier Chebyshev comparison is subtracted once
from the union. For the upper bound sum the single-label
probabilities. The thresholds are $T(1+O((\ln T)^{-B}))$.
Apply CE (8) at each threshold divided by $w_x$.
The Gaussian main term changes by $O(w_x^2(\ln T)^{-B})$
in the scaled probability, by the uniform derivative bound
in CE §7.4. The sum of omitted $w_x^2$ is exponentially
small in $k$ by (12). This proves (25). $\square$

## 7. A fixed number of extra trits, including zero

We now let $m\to\infty$ while keeping $N\ge0$ fixed. A
positive odd trajectory is called escaping if it tends to
infinity. An unbounded positive trajectory is escaping since
a repeated state forces eventual periodicity. On escaping
starts use the equivalence relation of meeting at the same
odd depth. Write $\mathscr B$ for the set of classes and
$\mathcal S B$ for the class of $Sx$ when $x\in B$. This is
a bijection. Injectivity follows by adding one step. Every
class has a member prime to three, since after one step the
trajectory is on units and one can take a unit predecessor
of that later point in the same class. More explicitly for
any positive odd unit $y$, some $g\ge1$ makes $(2^g y-1)/3$
a positive odd unit, by the order of two modulo nine.
This also gives surjectivity.

For $x\in B$ write
$$
 G_+(x)=\lim_{m\to\infty}w_x,\qquad
 H(B)=\sum_{x\in B}G_+(x).
$$
The dependence of $w_x$ on $m$ is as in (2). We have
$G_+(x)>0$ on escaping starts. Indeed the number of points
of a simple forward orbit in an octave $[2^K,2^{K+1})$ is
$O(2^{aK})$ by the image count in the proof of (11), since
the shortcut iterates on an escaping orbit are injective.
Hence the sum of reciprocal states is bounded and the
product in (2) stays positive. The limit is zero on an
eventually periodic start by the loss per lap. This argument
is also in [176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1)
and [Valbuena](https://doi.org/10.5281/zenodo.23025885).

For each $B$ fix $r_B\in B$ and let $e_x$ be the eventual
constant $t_m(x)-t_m(r_B)$ for $x\in B$. This difference is
constant once the two paths meet. Define
$$
     Z_{B,N}(q)=\sum_{x\in B} G_+(x)\Delta_N(x+2^{e_x}q).
                                                                    \tag{26}
$$
The powers of two here are ternary units even at negative
exponents. Changing the reference rotates the $q$ coordinate
by such a unit. Below we prove $0<H(B)<\infty$, so (26)
converges uniformly for fixed $N$.

**Theorem 4.** For every fixed $N\ge0$ and every $p\ge1$,
$$
 \begin{aligned}
 \lim_{m\to\infty}\sum_z\|L_{m,N,z}\|_2^p
       &=\sum_{B\in\mathscr B}\|Z_{B,N}\|_2^p,\\
 \lim_{m\to\infty}\sum_z
       \left|\frac{\Delta_{m+N}(z)}z\right|^p
       &=\sum_{B\in\mathscr B}|H(\mathcal S^{-1}B)-H(B)|^p .
 \end{aligned}                                                     \tag{27}
$$
Both limits are finite, positive exactly when there is positive
escape. In particular the second limit is independent of $N$.
These assertions need no growth rate on an escaping orbit.
For the first limit at $p=2$, (6) gives the additional estimate
$$
        \sum_B\|Z_{B,N}\|_2^2
                =D\sum_{x\ {\rm escaping}}G_+(x)^2
                                    +O_A((N+1)^{-A}).             \tag{28}
$$
The sum on the right is over positive odd starts.

The signed increment along an individual escaping ray and its
obstruction to uniform cancellation occur in
[Persistent signed imbalance, (1)–(4)](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/escape-forces-a-persistent-signed-ternary-layer-imbalance/README.md).
See also [Large signed first-hit imbalances](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/large-signed-first-hit-imbalances-track-bounded-sources/README.md)
and [Harmonic weights, §7](harmonic-meeting-layers.md).
Here we give convergence with summation over all moving
representatives, including the dependence on the residual
coordinate, and compare the resulting energy with the
quadratic weights.

### 7.1. The limit on one class

Let $z_m=S^m r_B$. It belongs to $\mathcal O_m$ for all
large $m$, since $Sx\le2x$. Put $U(x)=xG_+(x)$ on escaping
starts. Then $U(z_m)\to1$ by the tail of the convergent
reciprocal sum. On $S^m x=z_m$,
$w_x=G_+(x)/U(z_m)$, and all such $x$ belong to $B$.
The sets of these starts increase to $B$. By the branch identity
$$
      \frac{\rho_m(z_m)}{z_m}
             =\frac1{U(z_m)}\sum_{S^m x=z_m}G_+(x).
$$
The left side is bounded uniformly by ET (10)–(11) and
[Rational traces, Theorem 1](../ternary-rationals.md) at
nonperiodic positive integers. In particular $H(B)<\infty$.
The same inverse formula with the argument shifted, as in
CE (37), gives uniformly for all $q$,
$$
  L_{m,N,z_m}(2^{-t_m(r_B)}q)\ \longrightarrow\ Z_{B,N}(q).
                                                                    \tag{29}
$$
Indeed the difference of the two depths has the unrestricted
sum in (4) over all these starts as an exact formula, and
the shift exponent on each is already $e_x$. The bound
$|\Delta_N|\le3^{N+1}$ suffices for fixed $N$.

At $q=0$ apply the same scalar argument with a reference
in $\mathcal S^{-N} B$. Its descendant at time $m+N$ is
$z_m$ eventually. Hence
$$
      Z_{B,N}(0)=H(\mathcal S^{-N-1} B)-H(\mathcal S^{-N}B).
                                                                    \tag{30}
$$
Some such difference is nonzero if there is an escaping
component. In fact $H(\mathcal S^jB)\to0$ as $j\to\infty$
by the negative-offset limit of
[Harmonic weights, §7.2](harmonic-meeting-layers.md). In that
notation the class of $S^j r_B$ has offset $-j$ after taking
a unit reference on the ray. One can also see the decay
directly, as follows.

Take $V=\{S^j r_B:j\ge0\}$. The distinct positive odd $u$
such that for some $d\ge0$,
$$
                   S^d u\in V,\qquad t_i(u)<\beta i\quad(i\le d,\ i>0)
$$
have summable reciprocals. In an octave of index $K$ put
$h=\lfloor K/2\rfloor$. If $t_d(u)\ge h$ with $h\ge1$,
the argument of (13) at time $h$ gives an exponentially
small fraction. Otherwise the triple $(T^h u,J_h(u),d)$
fixes the point $S^d u$ because $S$ is injective on $V$.
The pairs in this triple number $O(2^{aK})$ by (11)'s proof.
Fix also $t_d(u)$, with these two time choices costing
$O((K+1)^2)$. At this target the inverse words of length
$d$ are records, so the same spacing argument as in §4
gives at most $C_\nu 2^{\nu d}$ possibilities. Thus there
is an exponential saving by decreasing $\nu$ so that
$a+\nu/2<1$. This proves summability.

Now use ET (9)–(10) on $\rho_m(S^{m+j}r_B)/S^{m+j}r_B$.
It is bounded by a constant times the sum of $1/u$ over the
just listed starts hitting $S^{m+j}r_B$ at some $d<m$.
Each can occur at most once by nonrepetition. A fixed $u$
entering $V$ at time $r$ at $S^k r_B$ cannot do this for
$j\ge k-r$ since the required time is $r+m+j-k$.
Consequently this bound tends to zero uniformly in $m$
as $j\to\infty$. Taking $m\to\infty$ first proves the
asserted negative-offset limit.

### 7.2. Exhaustion, including the rows with no persistent label

For fixed $N$, all the norms in (27) may be controlled by
$\sum_z\sup_q |L_{m,N,z}(q)|$. At this fixed depth the supremum
is at most $3^{(N+1)/2}$ times the $L^2$ norm, since each
function is constant on cells of depth $N+1$ in $q$.
We show that outside finitely many rows $S^m r_B$ this sum
has arbitrarily small upper limit, with the finite set of
classes chosen independently of $m$.

For the part $d\ge m$ in (15), the bands $K>K_0$ contribute
arbitrarily little by (19) at fixed $N$. The remaining
$x\le2^{K_0+1}$ form a finite set. Those that are eventually
periodic drop below all retained bands, since $w_x\to0$.
Each of the others is eventually in the row of its class.
This argument works also at $N=0$.

For $d<m$ first discard $m-d>R$, at a uniformly small cost
as $R\to\infty$ by the sum in (16). For each remaining
$r=m-d\in[1,R]$ we have $d\ge m/2$ eventually. By the
octave proof of (13) the contribution of $u>Y$ to that
sum tends uniformly to zero as $Y\to\infty$. Each remaining
$u$ has coefficient at most $3^d2^{-t_d(u)}/S^d u$, which
tends to zero on eventual periodicity. If $3\mid u$ its
term vanishes, since the lifted end is $u$ modulo three.
For an escaping unit $u$, fix a positive odd ancestor $x$
with $S^r x=u$, possible by the unit inverse construction.
The corresponding row $S^d u$ is exactly $S^m x$.
Only finitely many classes are required.

Each finite selection of distinct classes has distinct
representatives at late times. The preceding bounds and
(29) now prove (27) by exhaustion, with (30) and the
bijection of classes for the second formula. Positivity
also follows for the first formula since the values at zero
persist on one full cell for fixed $N$. For (28) take the
limit in (6), using the summable bound $w_x^2\le x^{-2}$
in (3). This completes the proof.
