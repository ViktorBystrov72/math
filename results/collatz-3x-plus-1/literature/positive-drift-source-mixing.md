# Relative equidistribution of Collatz sources with positive drift

21 December 2026 · Research manuscript

For a biased binary parity word of length $n$ let $X_n$ be its source
residue modulo $2^n$. We bound a **sum of absolute conditional Fourier
coefficients**, allowing a common arbitrary odd multiplier and all
nonzero rational factors of small height with odd denominator. At each
fixed positive drift this gives a relative estimate for every interval
of length at least $2^{-n^\beta}$ on the circle, for any $\beta<1$.
One can keep the order of the first and last bits, the total count of
ones and even the counts in all adjacent pairs. The estimates apply to
small positive representatives and to individual arithmetic progressions
of odd difference. They do not decide the fate of any prescribed
positive integer.

## 1. Statements

Write $T(2x)=x,\ T(2x+1)=3x+2$. Thus $T$ includes the forced halving
after each $3x+1$ in the ordinary positive problem. Inserting these
states recovers the ordinary orbit. For a positive odd start the return
map to odd integers also deletes the remaining halvings before the next
odd state. The omitted states are no smaller than that next odd state.
Cycles correspond and escape to infinity is equivalent for these maps.

Let $B_i$, $0\le i<n$, be independent with $\Pr(B_i=1)=p$. Put
$$
 \gamma=\log_2 3,\qquad 1/\gamma<p<1,\qquad
 J_i=\sum_{0\le l<i}B_l,\qquad
 X_n=-\sum_{0\le i<n}B_i2^i3^{-1-J_i}\pmod{2^n}.                  \tag{1}
$$
Here $J_i$ counts the ones strictly before position $i$. The residue
$X_n$ is exactly the set of integer sources with these $n$ successive
parities under $T$. Indeed a prescribed step requires the stated
parity, and the remaining map on that parity class is affine with odd
slope in the quotient variable. Induction, or clearing the denominator
in the iterated affine formula, gives (1) and uniqueness. The real
linear multiplier is $3^{J_n}2^{-n}$, so that the mean logarithmic
gain per bit is $p\gamma-1>0$ in base two. At $p=3/4$ the gaps to
successive ones have mass $3\cdot4^{-g}$ for $g\ge1$.

Fix $0<\beta<\chi<\zeta\le1$. Form the disjoint pairs starting at
even $i$ with $i+2\le n$. The record $\mathcal R$ retains the sum of
each pair with
$$
                  n^\chi\le n-i\le n^\zeta/2                    \tag{2}
$$
and the individual bits everywhere else, including a possible last
singleton. One may replace $\mathcal R$ by any coarser record.
Write $e(y)=\exp(2\pi\mathrm i y)$ and let
$$
 \mathcal F(L)=\{a/b\in\mathbb Q:0<|a|\le2^L,\
      1\le b\le 2^L,\ b\text{ odd},\ \gcd(a,b)=1\}.
$$
These fractions act modulo $2^n$. A unit $u$ can be any odd residue
modulo $2^n$, with no height condition.

**Theorem 1.** There are effective $c,C>0$ such that uniformly in $u$,
for $n\ge3$,
$$
 \sum_{d\in\mathcal F(n^\beta)}
 \mathbb E\left|\mathbb E\left[e(udX_n/2^n)\mid\mathcal R\right]\right|
       \le C\exp\{-c(\ln n)^2\ln\ln n\}.                          \tag{3}
$$
The constants can be taken uniform for $p$ in any fixed compact
subinterval of $(1/\gamma,1)$. In (3) the logarithm $\ln$ is natural.
All other logarithms below are to base two except where indicated.

**Corollary 2.** Let $0<\rho<\beta$, and let $Z=[uX_n+v]_{2^n}/2^n$,
with brackets giving the least nonnegative representative. Then
$$
 \mathbb E\sup_{|I|\ge 2^{-n^\rho}}
 \left|\frac{\Pr(Z\in I\mid\mathcal R)}{|I|}-1\right|
       \le C\exp\{-c(\ln n)^2\ln\ln n\}.                          \tag{4}
$$
Here $I$ ranges over circle intervals, with any convention at the
ends. The integer $v$ may vary arbitrarily with the record. The unit
may be selected from a prescribed list of polynomial size after
seeing the record. The same conclusions about (3) and (4) hold on
conditioning further on any record event of probability at least
$n^{-A}$, for fixed $A$, with possibly different constants. For
example one may prescribe an exact total $J_n$ within a fixed
multiple of $\sqrt{n\ln n}$ of $pn$.

The error in (4) is measured in expectation over the record. In
particular a set of records of exponentially small probability need
not have small relative error. Section 7 gives the corresponding
count for simultaneous restrictions on integers in progressions,
and a version with larger frequency cutoffs.

### 1.1. Earlier work and the distinction in (3)

The parity parametrization and mixed-pair argument have a long
history. For the source recurrence, sparse descriptions of carries,
a bound on the number of large coefficients and an energy estimate
averaged over progressions, see
[Weaver, 42 v1, §§2–7](https://rstation.ai/problems/collatz/papers/42/v1),
in particular (W3). The factor dividing the sum in the average
matters when an interval is exponentially short. For conditional
equidistribution on critical excursions see
[91 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/91/v1),
with a small-numerator range for **individual** frequencies.
[111 v1](https://rstation.ai/problems/collatz/papers/111/v1) and
[117 v1](https://rstation.ai/problems/collatz/papers/117/v1)
consider prescribed run durations and the binary precision of the
endpoint, respectively. The upper concentration result of
[110 v1](https://rstation.ai/problems/collatz/papers/110/v1)
uses stopped words and higher moments. The resonance problems in
[95 v2](https://rstation.ai/problems/collatz/papers/95/v2) and
[101 v2](https://rstation.ai/problems/collatz/papers/101/v2)
concern other laws. In particular our strictly positive drift will
be essential in two separate estimates.

For the single-character approach via chains of congruences, see
[Tao, §7](https://arxiv.org/abs/1909.03562v7),
[267 v2, §§2–3](https://rstation.ai/problems/collatz/papers/267/v2),
[279 v2, §§4–5](https://rstation.ai/problems/collatz/papers/279/v2)
and [283 v2, §§3–5](https://rstation.ai/problems/collatz/papers/283/v2).
The latter two give the order of decay appearing on the right of
(3) for individual characters of other laws. We use the rounding
and determinant method of
[174 v1, §4](https://rstation.ai/problems/collatz/papers/174/v1)
and 283 v2 with the roles of the two finite places interchanged.
We include the details because our chain is built out of **different
pairs of frequencies on possibly different words in different
windows**. A common product of small integers makes this possible.
The point of the chain is to force enough windows in which a short
description determines the frequency itself. We then count those
frequencies jointly.

## 2. Phases and charges

Fix a frequency $h=ud$. For the initial position $i$ of a pair put
$r=n-i$ and take
$$
 z_i=[h3^{-1-J_i}]^{\rm cen}_{2^r},\qquad x_i=z_i/2^r,\qquad
 a_i=J_{i+2}-J_i,
$$
where centered representatives are in $[-2^{r-1},2^{r-1})$.
The exact integer carries $c_i$ satisfy
$$
   3^{a_i}z_{i+2}=z_i+2^{r-2}c_i,\qquad
   3^{a_i}x_{i+2}=4x_i+c_i,\qquad |c_i|\le6.                    \tag{5}
$$
We only use the recurrence away from the terminal position. Call
the vertex at $i$ charged if $|x_i|>1/14$. If neither end is charged,
then $|c_i|\le13/14$, so $c_i=0$.

Given the record, the orientations of mixed pairs in (2) are
independent fair choices. Exchanging $10$ and $01$ changes the
source by $\pm2^i3^{-1-J_i}$ modulo $2^n$, leaving all later
coefficients in (1) fixed. The conditional modulus in (3) is
therefore
$$
     F_h=\prod_{i\ {\rm in}\ (2)}
       f_i,\qquad
     f_i=|\cos(\pi x_i)|^{\mathbf1_{\{a_i=1\}}},                 \tag{6}
$$
where the factor is one if $a_i\ne1$. The charge at $i$ is known
before reading that pair. Consequently for any deterministic
subset of pairs, starting from any history before the subset,
$$
    \mathbb E\left[\prod f_i\ ;\ W\ge g\right]\le\theta^g,\qquad
    \theta=1-2p(1-p)(1-\cos(\pi/14))<1,                         \tag{7}
$$
where $W$ counts the charged vertices at the starts of the chosen
pairs. Indeed multiply each factor by $\theta^{-1}$ on a charge
and use successive conditional expectations. In (7) the future
bits have their product law. We will use an exact total in the
arithmetic argument and will **drop** that restriction when using
(7).

Consider an interval of $w$ consecutive bits with paired endpoints,
starting at $i=n-r$. Its description consists of
$$
 A=1+J_i,\qquad b=1+J_{i+w},\qquad
 (l,c_l,J_l)\quad(i\le l<i+w,\ l\text{ even},\ c_l\ne0).          \tag{8}
$$
With $A,b$ and these entries fixed, (5) telescopes to
$$
 3^{b-A}z_{i+w}
   =z_i+\sum_l 2^{n-l-2}3^{1+J_l-A}c_l.                         \tag{9}
$$
In particular the internal orders on the zero-carry pieces need
not be specified. With at most $m$ nonzero carries the number of
descriptions is bounded by $n^{C(m+1)}$ for an absolute $C$.

## 3. Windows which determine a frequency

Set $L=n^\beta$ and $a=p\gamma>1$. Fix an integer $q$ so large that
$1+2/q<a$, choose $\nu>0$ with
$$
                     a(1-\nu)>1+1/q,
$$
and then choose $\eta>0$ sufficiently small in terms of this margin
and $p$. Let $K$ be a multiple of $q$ with $4q\le K\le\ln\ln n$,
to be specified below. A band of width parameter $w$ consists of
$K$ windows as in (8), each of length $w$, with initial remaining
lengths
$$
     r=(K+K/q-t)w+(n\bmod2),\qquad 0\le t<K.                      \tag{10}
$$
Use even widths $w=2\lceil n^\chi\rceil[4(q+1)]^l$ for $l\ge0$
as long as $(K+K/q+2)w\le n^\zeta/2$. Each window may be enlarged
by $w$ bits on **each** side, still in (2). The enlarged bands are
disjoint. The number $J$ of bands satisfies
$c_0\ln n\le J\le C_0\ln n$ for all sufficiently large $n$.

For a fixed total $N=J_n$ call a path regular if at the start and
end of every window in these bands
$$
      |A-(1+N-pr)|,\ |b-(1+N-p(r-w))|\le\eta w.                 \tag{11}
$$
These are ordinary suffix estimates before conditioning on any
total. Each suffix has length at most $2Kw$, so the unconditional
probability of an irregular path is at most
$$
                         CKJ\exp(-c n^\chi/K).                  \tag{12}
$$
This can be paid even after multiplying by $|\mathcal F(L)|$.

For fixed $N,u$ say a window separates if its description (8)
determines which $d\in\mathcal F(L)\cup\{0\}$ gave rise to it on
any regular path of that total. The paths used to test uniqueness
can be different. On such a window every nonzero frequency has a
nonzero carry on every regular path, by comparison with zero on
the same path.

**Lemma 3.** Except in at most $\exp(C_1K)$ bands, at least $\nu K$
of the $K$ windows separate. The constant $C_1$ is effective and
independent of $u,N,K,n$. The threshold for $n$ is effective.

### 3.1. The common product

Fix a band with $s>(1-\nu)K$ nonseparating windows and order the
latter by decreasing remaining length $r_1>\cdots>r_s$. In each,
choose a failure of uniqueness and write its positive difference
of rational factors as $D_i/E_i$, where $D_i,E_i$ are positive
integers, $E_i$ is odd and both are at most $2^{2L+1}$. Here and
below the subscript $i$ in the chain indexes the selected windows.
Let $A_i,b_i$ be the common endpoints in (8). Subtracting (9) for
the two paths shows that the difference of their initial centered
residues is $3^{b_i-A_i}v_i$, where $v_i$ is the corresponding
difference of the terminal residues. Thus
$$
 3^{b_i} E_i v_i\equiv uD_i\pmod{2^{r_i}},\qquad
 |v_i|\le 2^{r_i}3^{-(b_i-A_i)}.                                 \tag{13}
$$
In particular $v_i\ne0$. All these differences may involve
unrelated frequencies and unrelated paths. Put
$$
 P=\prod_{i=1}^s D_i,\qquad u_i=E_i v_iP/D_i,\qquad
 W_i=3^{b_i-b_1}u_i,\qquad M_0=K(2L+1).
$$
By (11), $b_{i+1}-b_i=p(r_i-r_{i+1})+O(2\eta w)$, with absolute
error at most $2\eta w$. It is positive. We have
$$
 \begin{aligned}
 3^{b_i}u_i&\equiv uP\pmod{2^{r_i}},&
 \log_2|u_i|&\le r_i-aw+2\gamma\eta w+M_0,\\
 v_2(W_i)&=v_2(P)\le M_0<r_s,&
 W_{i+1}-W_i&=3^{b_i-b_1}2^{r_{i+1}}C_i,\qquad C_i\in\mathbb Z.
 \end{aligned}                                                    \tag{14}
$$
The difference formula follows by canceling the odd factor
$3^{b_i}$ in the congruence for $3^{b_{i+1}-b_i}u_{i+1}-u_i$.
Writing $\Delta_i=r_i-r_{i+1}\ge w$, we get
$$
 \log_2\max(1,|C_i|)
 \le a(\Delta_i-w)+4\gamma\eta w+M_0+1.                          \tag{15}
$$
Indeed the two logarithmic costs after division by $2^{r_{i+1}}$
are bounded by $a(\Delta_i-w)+4\gamma\eta w+M_0$ and
$\Delta_i-aw+2\gamma\eta w+M_0$. Here the first use of $a>1$
is to bound the second by the first.

The product estimate we need is
$$
 \begin{aligned}
 \log_2\left(|W_1|3^{-(b_s-b_1)}
                  \prod_{i<s}\max(1,|C_i|)\right)
 &\le r_1-asw+4\gamma K\eta w+K(M_0+1)\\
 &\le -c_1Kw.                                                     \tag{16}
 \end{aligned}
$$
For the first line use (11) at the two extreme endpoints, (14),
(15) and $\sum\Delta_i=r_1-r_s$. The second uses the choice of
$\nu$ and then $\eta$, (10), and $K L=o(w)$ uniformly. The strict
margin is the other essential use of positive drift.

### 3.2. A vector with separated ternary valuations

Use the nonzero entries of
$$
            (W_1-W_2,\ W_2-W_3,\ \ldots,\ W_{s-1}-W_s,\ W_s)
                                                                  \tag{17}
$$
in this order. Its sum is $W_1$. The exact ternary valuations of
the differences with $C_i\ne0$ lie in
$$
          [b_i-b_1,\ b_{i+1}-b_1-pw/2].                          \tag{18}
$$
Indeed $v_3(C_i)\le\log_2|C_i|/\gamma$, so (15) and (11) give
the upper endpoint when $6\eta w+(M_0+1)/\gamma\le pw/2$.
The final entry has valuation at least $b_s-b_1$. This is the
reason to use (17) in the indicated order. In particular the
valuations of successive retained entries increase by at least
$pw/2$, even if some differences vanish.

Divide every entry by $2^{v_2(P)}3^e$, where $e$ is the smallest
ternary valuation in (17). This is an integer division by (14).
Denote the resulting vector by $x$ of dimension $d\le K$, its
sum by $S$ and its height by $H=\max_i|x_i|$. Write
$$
       x_j=g_j3^{V_j}2^{B_j},\quad V_j=v_3(x_j),\quad
       B_j=r_{i+1}-v_2(P)\ \text{for the difference at }i,
       \qquad B_d=0.
$$
Thus $V_1=0<V_2<\cdots<V_d$ when $d\ge2$, and $B_j$ decrease.
All $g_j$ are nonzero integers. Their moduli are at most $|C_i|$
for the differences and $|u_s|$ for the last entry. Since
$|S|/H\le |W_1|/|W_s|$, (16) gives
$$
 \frac{|S|\prod_j|g_j|}{H}\le2^{-c_1Kw},\qquad
 c_1Kw\le\log_2 H\le C_2Kw.                                     \tag{19}
$$
The lower bound follows from integrality and the upper bound from
(11), (14) and (17). In particular $d\ge2$. There is a fixed
$0<\vartheta\le1/2$ with $|S|\prod|g_j|\le H^{1-\vartheta}$.
Every difference of two distinct valuations in increasing order
is at least $pw/2$ and at most $C_2Kw$.

### 3.3. Quantitative subspaces and separated scales

Here are details of the input and its uniformity. We use Evertse
and Ferretti in [Evertse, *On the quantitative Subspace Theorem*,
(2.3), (2.4), Theorem 2.1](https://arxiv.org/abs/1008.2268).
In dimension $d\ge2$ over $\mathbb Q$ use at $\infty,2,3$ bases
of forms chosen from the coordinates and their sum, of determinant
$\pm1$. Suppose their bounds are $H^{c_{j,v}}$, with local maximum
exponent $1,0,0$ respectively and total sum of exponents at most
$-\delta$, $0<\delta\le1$. For integer vectors $H=\max_j|x_j|\ge d^{2d/\delta}$, the solutions belong to at most
$$
 10^9\,2^{2d}d^{14}\delta^{-3}
   \ln(3\delta^{-1}(d+1))\,
   \ln(\delta^{-1}\ln(3(d+1)))
$$
proper rational subspaces for each such system. The coefficient
degree and height bounds and the local constants are one, the
number of forms is at most $d+1$, and the height used in that
theorem is the displayed $H$ for these integer vectors.

To see that only $\exp(O_\vartheta(d))$ systems are needed, let
$\lambda=\log_2 H,\ m=\lceil 16d/\vartheta\rceil$, and round to
$$
 \alpha_j=\lfloor m\gamma V_j/\lambda\rfloor,\quad
 \beta_j=\lfloor mB_j/\lambda\rfloor,\quad
 t_j=\lceil m\log_2|g_j|/\lambda\rceil,\quad
 t_S=\lceil m\log_2|S|/\lambda\rceil .
$$
Choose $l$ with $|x_l|=H$. The first two lists are monotone in
$[0,m]$ and the last $d+1$ nonnegative integers sum to at most
$m+d+1$. Counting monotone lists and compositions, including $l$,
gives at most
$d\binom{m+d}{d}^2\binom{m+2d+2}{d+1}$ possibilities. At $3,2$
use the coordinate forms with exponents $-\alpha_j/m,-\beta_j/m$.
At infinity use the sum with exponent $t_S/m$ and the coordinates
other than $l$ with exponents
$\min(1,(\alpha_j+\beta_j+t_j+2)/m)$. These bounds all hold.
Their total exponent is at most
$$
 \frac{\log_2(|S|\prod_j|g_j|)-\lambda}{\lambda}
           +\frac{3d}{m}\ \le\ -3\vartheta/4.
$$
Indeed the two rounded terms for $l$ cost at most $2/m$ in
estimating $-(\alpha_l+\beta_l)/m$, and the identity for $|x_l|$
recovers its cofactor. The finite maxima are zero. As
$|S|\le H^{1-\vartheta}\le H/2$, some other coordinate has size
at least $H/(2d)$. Raise the largest infinite exponent to one,
using at most $\log_2(2d)/\lambda\le\vartheta/4$ by (19).
All thresholds, including $H\ge d^{4d/\vartheta}$, hold uniformly
for large $n$. Thus we can take $\delta=\vartheta/2$.

Finally split the band indices into $O(\ln(2K))$ residue classes
so that widths in the same class differ by a factor greater than
$2C_2K/p$ when distinct. In any dimension $d$, vectors from $d$
distinct such widths are independent. Order the rows by increasing
width. For columns $j<j'$ the difference $V_{j'}-V_j$ in a later
row is strictly greater than the corresponding difference in an
earlier row, by (18)–(19). Swapping an increasing pair in a
determinant permutation strictly decreases its ternary valuation.
The reverse permutation is the unique term of minimum valuation,
so the determinant is nonzero. Each proper subspace therefore
accounts for at most $d-1$ of these bands. Summing over the systems,
dimensions and classes proves Lemma 3.

For a qualitative alternative with $K$ fixed, apply
[Evertse (1984), Theorem 2, (13)–(14)](https://www.numdam.org/item/CM_1984__53_2_225_0/)
to $x$ with both sets of places equal to $\{\infty,2,3\}$.
Strictly increasing ternary valuations exclude every vanishing
nonempty subsum. Both finite local maxima are one, so the product
of the parts prime to six of the entries and of their sum is
$\gg_{K,\varepsilon}H^{1-\varepsilon}$. This contradicts (19)
for $\varepsilon<\vartheta$ at large height. The quantitative
argument is needed here to let $K$ grow effectively.

## 4. A forced carry costs a power of the window length

The next estimate concerns one of the windows of length $w$, with
its two buffers of length $w$. We give the argument to keep track
of what can be frozen. Write $I$ for the window, $\widetilde I$
for its enlargement, and take the product (6) over pairs starting
in $\widetilde I$ only.

**Lemma 4.** Uniformly in the history before $\widetilde I$ and
in the frequency,
$$
 \mathbb E\left[\prod_{i\in\widetilde I}f_i\ ;\
                 c_j\ne0\text{ for some }j\in I\right]\le Cw^{-c_2}.
                                                                    \tag{20}
$$
Products and carry indices are over pair starts.

**Proof.** By (7) it suffices to estimate the probability of the
event in (20) together with at most $\epsilon\ln w$ charges in
$\widetilde I$, for a small fixed $\epsilon>0$. In the interior,
each nonzero carry touches a charge, so at most $2\epsilon\ln w$
such carries occur, apart from a possible carry on the last pair.
Take a carry in $I$ and look from the beginning of the left buffer
up to it. There is a zero-carry run of length at least
$w/(2\epsilon\ln w+1)-2$ bits ending immediately before some
nonzero carry at $j$ at or before the chosen one. Starting at the
left buffer boundary, mark the even grid of spacing
$G=2\lceil w^{4/5}/2\rceil$ bits. For large $w$ some marked $i$
in that run has $j-i\ge G$.

We may discard an event of probability $O(w^{-2})$ on which either

* for some grid point and such $j$ with $j-i\ge G$,
  $\gamma(J_j-J_i)<(1+(p\gamma-1)/2)(j-i)$, or
* for some possible $j$ at or before the end of $I$,
  $J_{j+t}-J_j<pt/2$, where $t=2\lceil A_0\ln w\rceil$.

Here $A_0$ is sufficiently large in terms of $p$. Use the binomial
lower-tail bound and a union bound, with no conditions on where
the carries occur. We have $t<w$ and may require $3^{pt/2-2}>4w$.
The right buffer supplies the $t$ bits. Put $b=J_j-J_i$.
Zero carries imply $3^b z_j=z_i$ and
$|x_j|\le 2^{-1-(p\gamma-1)(j-i)/2}$. Now $c_j\ne0$ cannot be
divisible by $3^{a_j}$, since
$|4x_j+c_j|\le 3^{a_j}/2$ and $|4x_j|<1/2$.
The first equation in (5) forces $z_j\ne0$ and
$$
             v_3(z_j)=v_3(c_j)<a_j,\qquad
             b=v_3(z_i)-v_3(c_j).                                \tag{21}
$$

For a fixed grid point condition on all the history up to $i$,
so $z_i$ is now known. A short description for the next part
records the nonzero carries at offsets $l=0,2,\ldots,t-2$
from $j$, including their values, and the numbers
$J_{j+l}-J_j$ at those offsets. There are at most $w^{1/20}$
descriptions for large $w$ on taking $\epsilon$ sufficiently
small. Indeed with $m$ recorded entries there are at most
$\binom{t}{m}12^m\binom{t+m}{m}$ possibilities, using monotonicity
of the counts. Sum this for $m\le 2\epsilon\ln w+1$, and use
$\binom{t+m}{m}\le(\mathrm e(t+m)/m)^m$ for $m\ge1$.

The description determines $b$ by (21) and hence $z_j=z_i/3^b$.
It also determines the integer
$$
        Q=\sum_l2^{t-l-2}3^{J_{j+l}-J_j}c_{j+l}.
$$
All terms after the first are divisible by $3^{a_j}$. Thus
$v_3(Q)=v_3(c_j)\le1$. Applying (9) starting at $j$ gives
$$
        z_i/3^b+2^{n-j-t}Q\equiv0\pmod{3^{\lfloor pt/2\rfloor}}. \tag{22}
$$
After cancellation of $3^{v_3(c_j)}$, this fixes $j$ uniquely in
the enlarged interval. Indeed the order of $2$ modulo $3^d$ is
$2\cdot3^{d-1}$ for $d\ge1$, by the binomial expansion giving
$v_3(4^{3^h}-1)=h+1$ and reduction modulo three. The remaining
order exceeds $3w$ by our choice of $t$. There is at most one
candidate, even though its location was not given in the description.

For this fixed candidate, the binomial maximum atom bound gives
$$
          \Pr(J_j-J_i=b\mid\text{history up to }i)
             \le C(j-i)^{-1/2}\le Cw^{-2/5}.
$$
We estimate the event by this one equality, without conditioning
on the description or the zero-carry assumption. Summing the
result over $O(w^{1/5})$ grid points and at most $w^{1/20}$
descriptions costs $O(w^{-3/20})$. Together with (7) this proves
(20). $\square$

## 5. Summing over frequencies

Take $K=q\lfloor c_3\ln\ln n/q\rfloor$ with $c_3>0$ small enough
that $\exp(C_1K)\le(\ln n)^{1/2}$. For a fixed total $N$ and unit
$u$, at least $\nu KJ/2$ windows separate by Lemma 3. Select at
least a third of these with disjoint enlargements, by using one
of the three residue classes of window positions in each band.
On a regular path of total $N$ every selected window has a
nonzero carry for each $d\ne0$ in our list. Thus for each $h=ud$
$$
 \mathbb E[F_h\ ;\ \text{regular},\ J_n=N]
        \le\prod_{\rm selected} Cw^{-c_2}
        \le \exp(-c_4 KJ\ln n).                                  \tag{23}
$$
In taking the product we dropped both regularity and the total,
retaining the necessary carry tests in deterministic windows.
Successive conditional expectations in reverse order give the
first bound, since each factor in (20) uses no bits after its
enlargement. The remaining factors of (6) are bounded by one.

We still have many more frequencies than the reciprocal of (23).
Let $g(h)$ be the minimum number of charges in (2) on regular
paths of total $N$, omitting this total if there are no such paths.
By (7) the left side of (23) is also at most $\theta^{g(h)}$.
For each frequency with $g(h)\le g$, choose a witnessing path.
The sum of the numbers of nonzero carries over the separating
windows on this path is at most $2g$, since their pairs are
disjoint and both endpoints lie in (2). Thus some separating
window has at most $4g/(\nu KJ)$ nonzero carries. Its position
and (8) identify the frequency. Consequently
$$
 \#\{d\in\mathcal F(L):g(ud)\le g\}
        \le \exp\{C_4(1+g/(KJ))\ln n\}.                          \tag{24}
$$
This uses descriptions across different paths, which is why
separation in Lemma 3 was defined across all regular paths.
The formula counts rational factors directly. They are distinct
modulo $2^n$ for large $n$ since the nonzero numerator of a
difference has modulus at most $2^{2L+1}$.

Taking the geometric mean of the two bounds in (23) and (7) and
grouping by the integer $g(h)$, we obtain
$$
 \begin{aligned}
 \sum_d \mathbb E[F_{ud}\ ;\ \text{regular},\ J_n=N]
 &\le n^{C_4}\exp(-c_4KJ\ln n/2)
      \sum_{g\ge0}\exp\left[
          \left(\frac{C_4\ln n}{KJ}+\tfrac12\ln\theta\right)g
                           \right].
 \end{aligned}                                                    \tag{25}
$$
The series is bounded because $KJ/\ln n\to\infty$. Sum over
$n+1$ totals and add (12) times $|\mathcal F(L)|\le 2^{2L+1}$.
This proves (3). Coarsening the record follows by conditional
Jensen. All concentration and counting bounds can use the
extreme parameters of a fixed compact drift range.

## 6. Relative interval error

Let $H=\lfloor 2^{n^\beta}\rfloor$, take the Fejér kernel
$K_H(t)=H^{-1}|\sum_{l=0}^{H-1} e(lt)|^2$ of integral one and
let $\varepsilon=H^{-1/3}$. Its integral outside
$\|t\|\le\varepsilon$ is $O((H\varepsilon)^{-1})$ by the
geometric sum. Convolve the indicators of the outer and inner
$\varepsilon$ adjustments of $I$ with $K_H$, adding the tail to
the upper bound and subtracting it from the lower bound. These
bound every endpoint convention, with a full circle or empty
interval where necessary. The constant terms differ from $|I|$
by $O(\varepsilon)$ and all nonconstant coefficients have modulus
at most $|I|+2\varepsilon$. Writing
$A(u)=\sum_{l=1}^{H}|\mathbb E[e(luX_n/2^n)\mid\mathcal R]|$,
we have pathwise, for any translate and any length,
$$
 \left|\Pr(Z\in I\mid\mathcal R)-|I|\right|
      \le C\{\varepsilon+(|I|+2\varepsilon)A(u)\}.                \tag{26}
$$
In the absolute value on the left the inner expression is the
conditional probability minus the interval length. Divide by
$|I|\ge 2^{-n^\rho}$ and use (3). The cost of a list of units is
at most the sum of their expected $A(u)$, and an event determined
by the record costs at most its reciprocal probability. Stirling's
bounds give the asserted cost for prescribing a central total.
This proves Corollary 2.

## 7. Integer counts and larger cutoffs

### 7.1. Simultaneous classes of odd difference

Let $Q$ be any positive odd integer. For each $0\le a<Q$ let
$I_a$ be a real interval of length at most $M$, chosen using
the record. Write
$$
 C_a=\#\{x\in I_a\cap\mathbb Z:
       x\equiv X_n\pmod{2^n},\ x\equiv a\pmod Q\}.
$$
For any fixed $Q$ the same random error $A(Q^{-1})$ controls all
the residue classes:
$$
 \sum_{a=0}^{Q-1}
 \left|\mathbb E(C_a\mid\mathcal R)-\frac{|I_a|}{Q2^n}\right|
 \le C\left\{\frac{M}{2^n}A(Q^{-1})
                    +Q\varepsilon(1+A(Q^{-1}))\right\}.          \tag{27}
$$
Indeed write $x=a+Qt$. The allowed $t$ have a single residue
$Q^{-1}(X_n-a)\pmod{2^n}$. For a half-open interval, remove the
complete periods of length $2^n$ in the $t$ variable and apply
(26) to the remainder. For other endpoint conventions use (26)
also at length zero. The estimate before summing uses
$|I_a|/(Q2^n)$ in the first term instead of $M/2^n$.
The sum of absolute errors permits arbitrary tests or weights
of modulus at most one on the classes and on the record.

For example if $Q2^n/M\le 2^{n^\rho}$ with $\rho<\beta$, the
expected right side of (27) is
$$
            \ll (M/2^n)\exp(-c(\ln n)^2\ln\ln n).                 \tag{28}
$$
No factor $Q$ multiplies the main Fourier error. One may use
any interval in the positive integers and condition on an exact
central total as in Corollary 2. More generally for $J_n=j$ with
$j/n$ in a fixed compact part of $(1/\gamma,1)$ use $p=j/n$.
Each word with $j$ ones then has the same conditional probability
and the total costs only $O(\sqrt n)$. For a single interval $I$
and one residue $a\bmod Q$ with $Q2^n/|I|\le 2^{n^\rho}$ this gives
the uniform asymptotic
$$
 \#\{x\in I\cap\mathbb Z:x\equiv a\pmod Q,\ J_n(x)=j\}
   =\frac{|I|}{Q2^n}\binom nj
       \bigl(1+O(\exp(-c(\ln n)^2\ln\ln n))\bigr).               \tag{29}
$$
Here $J_n(x)$ counts odd departures in $n$ shortcut steps. The
same relative count for any record event of conditional probability
at least $n^{-A}$ has the corresponding conditional probability as
an additional factor. The constants in (29) are uniform over $Q$
and $a$. This follows by bounding the error for each $Q$ separately.

### 7.2. Approaching linear precision

There is an effective $A>0$ depending only on the compact drift
range such that for sufficiently large $n$ we may put
$$
      m=n\exp(-A\ln n/\ln\ln n),\qquad
      L=n\exp(-2A\ln n/\ln\ln n).                                \tag{30}
$$
Use (2) with $m\le n-i\le n/2$. Then (3) holds with $\mathcal F(L)$
and right side $C\exp(-c(\ln n)^2)$. Consequently (4), (28), (29)
hold with the same change of rate and with $n^\rho$ replaced by
$L/4$.

Indeed start at width $2\lceil m\rceil$. Now $K L=o(m)$ and
$\ln w\ge(\ln n)/2$ uniformly. The exceptional probability
$CKJ\exp(-cm/K)$ still absorbs all frequencies. The constants
in (16)–(20) and the choice of $c_3$ are unchanged. For all
large $n$,
$$
 J\ge \frac{A\ln n}{2\ln(4(q+1))\ln\ln n}.
$$
Choose $A$ so large that $C_4\ln n/(KJ)\le-\ln\theta/4$ in (25).
This proves the assertion, using $\varepsilon=\lfloor2^L\rfloor^{-1/3}$
in (26). The result still uses a sublinear number of bits of
precision. In particular it gives no relative estimate for a
singleton source.

### 7.3. Scope for high targets

At $p=3/4$ equation (27) permits tests on a fixed initial stretch
of the parity history together with many ternary digits of the
positive source, by taking $Q$ a power of three. It also permits
the observation time $n$ to exceed $\log_2 M$ by a growing amount.
These two freedoms are useful when removing duplicates among
high positive targets. An arbitrary test on the entire history
is outside the scope of (27), and testing an individual small
positive starting point would require a further argument.

## 8. Two refinements

### 8.1. Arbitrarily prescribed ends

All estimates (3), (4), (26)–(28), including the cutoffs (30),
are uniform under prescribing any particular initial and final
strings outside the middle range. More precisely, prescribe the
first $s$ and last $t$ bits with
$$
        s\le n-n^\zeta/2,\qquad t\le n^\chi                       \tag{31}
$$
and take the product law on the rest. For (30) use $s\le n/2$,
$t\le m$. This assertion includes prescribed strings of arbitrarily
small original probability. Use the same record (2) on the free
pairs. None of the prescribed bits meets the enlarged bands used
in the proof for large $n$. If a boundary cuts a pair of (2),
retain that whole pair and simply omit it from (6) and from the
charge count. Coarsening is again permissible.

Indeed in (11) use $N=J_{n-t}$ and replace $pr,p(r-w)$ by
$p(r-t),p(r-w-t)$, respectively. The counts in the suffixes
being estimated now only use free bits. Their lengths do not
increase, the differences in (11)–(16) are unchanged, and
(7), (20) on the enlarged bands hold for the remaining product
law. At most $n+1$ values of $N$ are needed. All postprocessing
in §§5–7 is uniform. In particular when estimating the error
for any prescribed set of terminal strings one may multiply
the unconditional error bound by the probability of that set.

### 8.2. A stronger rate using an additional interval theorem

Assume the varying-system estimate of
[Counting exceptional scales, Theorem 1 and §5.1](flag-intervals.md),
denoted here by FI. This extra research input is separate from
the proof of Theorem 1 above. Then in (3), (4), (28), (29) the
error bound improves to
$$
   C\exp\{-c(\ln n)^2(\ln n/\ln\ln n)^{1/5}\}.                   \tag{32}
$$
Also in (30) one can replace $\ln n/\ln\ln n$ in both exponents
by $(\ln n)^{5/6}(\ln\ln n)^{1/6}$, retaining the error
$C\exp(-c(\ln n)^2)$. Both improvements include §8.1.

Here are the precise substitutions. Allow $4q\le K\le\ln n$
a multiple of $q$ in §§3–5. The estimates through (19) use
only $K L=o(w)$, the suffix bounds and the geometric placement
of the bands, all still available. At $2,3$ use the coordinate
forms of the integer vector $x$ in (17) after the indicated
division, and at infinity replace a largest coordinate by
the sum. Take the actual binary logarithms of their local norms
as raw bounds. Their total satisfies
$$
 P_{\rm raw}\le
   \log_2\left(\frac{|S|\prod_j|g_j|}{H}\right)\le-c_1Kw.        \tag{33}
$$
In fact $|x_j|\,|x_j|_2\,|x_j|_3\le |g_j|$. None of the local
values is zero. The sum of the three ranges is at most $C_5Kw$
by (19) and integrality. Here $C_5$ is fixed for all bands.
With $Q=2^{C_5Kw}$ subtract each local mean and divide by
$C_5Kw$. As in FI (19) the twisted height is at most
$2^{P_{\rm raw}/d}\le Q^{-\lambda}$ with $\lambda=c_1/(C_5K)$.
The FI coefficient parameter is one. The vector lies outside
the exceptional subspace by the coordinate-and-sum case stated
in FI §1, since (18) excludes every nonempty vanishing subsum.

Use FI with dimension bound $K$, allowing actual dimension
$d\le K$ and including the initial range of $\ln Q$. Distinct
band widths give distinct indices $\lfloor\log_2\ln Q\rfloor$.
Thus the number of exceptional bands in Lemma 3 is at most
$O(K^5\ln(2K))$ simultaneously for all the data at this $K$.
For (32) use $K$ a sufficiently small constant times
$(\ln n/\ln\ln n)^{1/5}$ rounded down to a multiple of $q$.
Then at least half the bands remain and (25) gives (32).
For the second assertion take $K$ of order
$(\ln n/\ln\ln n)^{1/6}$ and $A$ sufficiently large in the
modified (30). Now $J\gg A(\ln n)^{5/6}(\ln\ln n)^{1/6}$,
so at least half the bands remain and $KJ/\ln n$ is large
enough in (25).
