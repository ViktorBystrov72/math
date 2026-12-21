# Syracuse Fourier sums on rational multiples of a unit

21 December 2026 · Research manuscript

This note treats ternary frequencies in the range where the binary
division clock has negative mean logarithmic gain. We prove a bound
for a sum of absolute values, including the characteristic function
of the ordinary Syracuse law. A separate estimate for individual
characters goes beyond the native depth, up to any fixed fraction
short of the resolution at which the numerator is recovered by size.
The method keeps the counts in *every* disjoint pair of binary bits.

## 1. Results

Write $\gamma=\log_2 3$, $e(x)=\exp(2\pi\mathrm i x)$ and
$\log=\log_2$. Take a uniform binary word $(B_i)_{0\le i<n}$
with exactly $j$ ones. Assume that $p=j/n$ lies in a fixed
compact subinterval of $(0,1/\gamma)$. Set
$$
    J_i=\sum_{l<i}B_l,\qquad
    Y=\sum_{i=0}^{n-1}B_i3^{J_i}2^{-i-1}\in\mathbb Z_3,\qquad
    h=j+u,\quad u\in\mathbb Z_{\ge0}.                            \tag{1}
$$
Use the least nonnegative representative in additive characters
modulo $3^h$. Denote by $\mathcal D(L)$ the nonzero reduced fractions
with numerator of absolute value at most $2^L$, positive denominator
at most $2^L$ and denominator prime to $3$. For a unit $U$ modulo
$3^h$ and a record $\mathcal R$ of the word put
$$
   S(L)=\sum_{d\in\mathcal D(L)}
    \mathbb E\left|\mathbb E[e(UdY/3^h)\mid\mathcal R]\right| .
$$
All estimates are uniform in $U$. Constants may depend on the
compact interval and the fixed exponents or margins in the statements.

**Theorem 1.** Fix $0<\beta<\chi<\zeta\le1$. Record the count
in each disjoint pair starting at an even $i$ with
$n^\chi\le n-i\le n^\zeta/2$, and all individual bits elsewhere.
For $0\le u\le n^\chi$ one has
$$
    S(n^\beta)\le C\exp\left(-c(\ln n)^2
                         (\ln n/\ln\ln n)^{1/5}\right).           \tag{2}
$$
There is also the following version for sufficiently large $n$.
For a sufficiently large fixed $A$ put
$$
  D_n=(\ln n)^{5/6}(\ln\ln n)^{1/6},\qquad
  m=n e^{-A D_n},\qquad L=n e^{-2A D_n}.
$$
Use the pair range $m\le n-i\le n/2$. Then
$$
       S(L)\le C e^{-c(\ln n)^2}\qquad(0\le u\le m).              \tag{3}
$$
The input for the power $1/5$ and for (3) is the estimate of
[Counting exceptional scales, Theorem 1](flag-intervals.md) (FI).

**Theorem 2.** For fixed $\epsilon>0$ suppose
$h\le (1/\gamma-\epsilon)n$. Record the counts in all disjoint
pairs and the unpaired bit, if any. Then for some $c_0>0$
$$
   S\big(c_0(\ln n)^{13/12}\big)
                    \le C\exp\big(-c(\ln n)^{13/12}\big).        \tag{4}
$$
Here we use the stronger one-point arithmetic input
[Reserving order, Theorem 3](asymmetric-jet-elimination.md) (AJ).
The same argument at one frequency suffices for (4), since the
logarithm of the size of the list can be made small enough.

The statements use positive constants and sufficiently large
horizons. In all cases coarsening the record is allowed, by
conditional Jensen. Prescribing events of probability at least
$n^{-C_0}$ visible in the record costs at most a polynomial
factor, which can be absorbed by decreasing $c$.

### Comparison and scope

[Tao, Proposition 1.17](https://arxiv.org/abs/1909.03562v7) gives
superpolynomial decay for independent fair geometric gaps.
[Leen, Theorem E](https://doi.org/10.5281/zenodo.23268832)
includes fixed totals and other gap parameters in strict negative
drift. The critical results for omitted letters, such as
[56 v1](https://rstation.ai/problems/collatz/papers/56/v1),
have different hypotheses. With the usual fair law, the bound
for the maximum primitive coefficient in
[283 v2, Theorem 1](https://rstation.ai/problems/collatz/papers/283/v2)
is $\exp(-c(\ln n)^2\ln\ln n)$, following
[267 v2](https://rstation.ai/problems/collatz/papers/267/v2)
and [269 v2](https://rstation.ai/problems/collatz/papers/269/v2).
Our (2) improves that exponent for the coefficient itself.
We do not claim the same bound for the white-point majorant of
those papers. The exponential decay conjecture of
[2 v6](https://rstation.ai/problems/collatz/papers/2/v6)
is stronger still. See also
[318 v2](https://rstation.ai/problems/collatz/papers/318/v2)
on finite calculations and the distinction in
[post 150](https://rstation.ai/r/collatz/posts/150)
between the arithmetic of fixed-length chains and an estimate
near exponential decay.

The sparse descriptions of carries go back to
[42 v1](https://rstation.ai/problems/collatz/papers/42/v1).
We use the common-product argument, the summation of the
conditional moduli and the two buffers around a forced carry
from [Positive drift, §§3–5, 8](positive-drift-source-mixing.md).
There the source modulus is a power of two and the number of
binary digits left is deterministic. Here the remaining ternary
exponent varies with the path. In particular we must interchange
the clock and the count in the short reconstruction at a carry.
The arithmetic estimates used here are the written theorems
FI and AJ. The full argument has not been formally verified.

## 2. The binary clock and a description of a window

We can use independent bits of parameter $p$ and impose $J_n=j$
only when needed. The cost of this conditioning is $O(\sqrt n)$
by Stirling's formula. Keep $h=j+u$ fixed under the product law.
For a frequency $f=Ud$ and $i$ even, let
$$
   r_i=h-J_i,\qquad
   z_i=[f2^{-i-2}]^{\rm cen}_{3^{r_i}},\qquad
   x_i=z_i/3^{r_i},\qquad a_i=J_{i+2}-J_i.
$$
The centered representative has absolute value less than half
the modulus. Set $z_i=x_i=0$ for $r_i\le0$ and use $a_i$ only
at actual pair starts. When $r_{i+2}\ge0$ we have integer carries
$$
    4z_{i+2}=z_i+3^{r_{i+2}}c_i,\qquad
    4x_{i+2}=3^{a_i}x_i+c_i,\qquad |c_i|\le6 .                  \tag{5}
$$
The first identity follows by reduction modulo $3^{r_{i+2}}$,
and $|c_i|<(4+9)/2$. When $r_{i+2}<0$ put $c_i=0$ and do not
use the identities. Call an index charged when $|x_i|>1/14$.
Each nonzero carry has at least one charged endpoint.

Mixed pairs have independent fair orientations after conditioning
on the record, including when the total is fixed. Flipping a mixed
pair at $i$ changes $Y$ by $\pm3^{J_i}2^{-i-2}$ leaving later
terms unchanged. Thus the conditional modulus at $f$ is the product
over retained pair sums of
$$
      F_i=|\cos(\pi x_i)|^{\mathbf1_{\{a_i=1\}}},
$$
with value one when $a_i\ne1$. The charge at $i$ is predictable
from the past. On any deterministic subset of pair starts, if
$W$ counts charges there, under the product law
$$
  \mathbb E\left[\prod F_i\ ;\ W\ge g\right]\le\theta^g,\qquad
  \theta=1-2p(1-p)(1-\cos(\pi/14))<1.                            \tag{6}
$$
Indeed at each charge the expected factor given the past is at
most $\theta$. Multiply the factor by $\theta^{-1}$ there and
iterate. The same proof works after any fixed earlier history.

For an even interval $[i,i+w)$ of bits where $r_{i+w}\ge0$,
the description consists of $r_i,r_{i+w}$ and the list
$(l,c_l,r_{l+2})$ at the nonzero carries in the interval.
It gives every term of the sum in
$$
        2^w z_{i+w}=z_i+\sum_l 2^{l-i}3^{r_{l+2}}c_l.            \tag{7}
$$
In particular the number of descriptions with at most $g$ entries
is bounded by $n^{C(1+g)}$. All intervals in the proof consist
of whole pairs.

## 3. Determining the rational factor

Use $K$ consecutive windows of length $w$. Index them by
$i_l=i_1+(l-1)w$ in increasing order. Write $R_l=n-i_l$.
The following properties will be imposed when choosing the bands:
$$
 \begin{gathered}
 R_1\le 2Kw,\qquad R_K\ge3w,\qquad
 \gamma(pR_1+u)\le(1-3\delta)Kw,\qquad
 K(2L+1)=o(w),                                                   \tag{8}
 \end{gathered}
$$
with a fixed small $\delta>0$. Enlarge each window by $w$ bits
on each side. The enlarged bands will be disjoint, inside the
range of retained pair sums. Call a path of total $j$ regular if
at the two endpoints of every window in each band,
$$
                |r_i-(p(n-i)+u)|\le\eta w                       \tag{9}
$$
for a sufficiently small fixed $\eta>0$. This is a statement
about the number of ones in the remaining suffix of length
at most $2Kw$, because $J_n=j$. The unconditional probability
of an irregular path **of that total** is at most
$C KJ\exp(-c w_{\min}/K)$ with $J$ bands and smallest width
$w_{\min}$, by the bounded-sum inequality. In particular
$r_{i+w}\ge p w$ for every window on a regular path.

A window separates if its description uniquely determines the
rational factor $d\in\mathcal D(L)\cup\{0\}$ on all regular
paths of the fixed total. Even two different paths have to give
the same factor when their descriptions agree. By comparison
with zero, every nonzero factor forces a carry in every separating
window on a regular path.

Suppose fewer than $\delta K$ windows separate. Reindex just
the failures of separation, keeping their order, so $s>(1-\delta)K$
remain, with possibly nonconsecutive starts $i_1<\cdots<i_s$.
The bounds (8) still hold at the extremes, and consecutive
differences $b_l=i_{l+1}-i_l$ are at least $w$. For each failure
choose a pair of factors with common description, taking their
positive difference $D_l/E_l$ in lowest terms. Both integers are
at most $2^{2L+1}$ and $3\nmid E_l$. By (7) the two initial
centered representatives differ by $2^w v_l$ for the difference
$v_l$ at the final position. Using the common $r_l=r_{i_l}$,
$$
    2^{i_l+w+2} E_l v_l\equiv U D_l\pmod {3^{r_l}},\qquad
    0<|v_l|\le 3^{r_l}2^{-w}.                                    \tag{10}
$$
The nonvanishing follows since $3^{r_l}>D_l$ by (8)–(9) and
the lower bound on $p$. Put
$$
  P=\prod_l D_l,\quad v'_l=E_l v_l P/D_l,\quad
  W_l=2^{i_l-i_1}v'_l,\quad M=K(2L+1).
$$
All $W_l$ are congruent to $UP2^{-i_1-w-2}$ at their respective
moduli $3^{r_l}$, and $\log|v'_l|\le\gamma r_l-w+M$.
Since $r_l-r_{l+1}=p b_l+O(2\eta w)$ with error at most
$2\eta w$, the exponents decrease strictly. Consequently
$$
 W_{l+1}-W_l=2^{i_l-i_1}3^{r_{l+1}}C_l,\qquad
 \log\max(1,|C_l|)\le b_l-w+2\gamma\eta w+M+1,                 \tag{11}
$$
with integer $C_l$. After division by the two displayed powers,
the two costs before addition are bounded by $b_l-w+M$ and
$\gamma p b_l-w+2\gamma\eta w+M$. Here $\gamma p<1$.

Use the nonzero entries in
$$
              (W_1-W_2,\ldots,W_{s-1}-W_s,W_s)                  \tag{12}
$$
as a vector $x$ of dimension $d_0\le K$ and write
$H=\max|x_i|$, $S=\sum x_i=W_1$. The exact 2-adic valuation of a
retained difference at $l$ lies between $i_l-i_1$ and
$i_{l+1}-i_1-w/2$ by (11), provided $\eta$ is small and the
widths sufficiently large. The final valuation is at least
$i_s-i_1$. Thus any two successive retained valuations differ
by at least $w/2$. In particular no nonempty subsum is zero.

Use coordinate forms at $2,3$ and replace a largest coordinate
by the sum at infinity. Their product of absolute values on $x$
is at most
$$
 \frac{|S|}{H}\,|v'_s|\prod_{l<s}\max(1,|C_l|)
       \le |W_1|\,2^{-(i_s-i_1)}\prod_{l<s}\max(1,|C_l|).
$$
Indeed each entry contributes at most the absolute value of its
cofactor after removal of the explicit powers of two and three.
The binary logarithm of the last bound is at most
$$
        \gamma r_1-sw+2\gamma K\eta w+K(M+1)\le-\delta Kw       \tag{13}
$$
by telescoping the $b_l$, then (8)–(9) with a small enough $\eta$.
Moreover $\log H\le C_1Kw$ by the same size bounds. The dimension
is at least two, by the product formula. All the above facts are
uniform over the different pairs of paths used in the construction.


### 3.1. Many bands

Use FI with dimension bound $K$, taking the actual binary
logarithms of the absolute values of the forms as the raw bounds
in FI §5.1. All values are nonzero. The sum of the three local
ranges is at most $C_2Kw$, since the entries and the sum are
nonzero integers of logarithmic size $O(Kw)$. The coefficient
parameter of FI is one. At $Q=2^{C_2Kw}$, subtract the local means
and divide by $C_2Kw$. By (13) the resulting twisted height is
at most $2^{-\delta Kw/d_0}\le Q^{-\delta/(C_2 K)}$.
The vector lies outside the distinguished subspace by the
coordinate-and-sum case of FI §1, since it has no nonempty
vanishing subsum. FI (1)–(3), including its initial range,
therefore give at most
$$
                       C_3 K^5\ln(2K)                            \tag{14}
$$
exceptional bands if the widths increase by at least a factor of
two each time. Indeed the indices $\lfloor\log\ln Q\rfloor$ are
then distinct. This estimate allows the dimension and witnesses
to vary among the bands.

### 3.2. A single band

For (4) we will have one band with $Kw\asymp n$ and
$K=\lfloor c_4(\ln n)^{1/12}\rfloor$ with $c_4$ sufficiently
small. Let $G$ be the common divisor of the entries of (12),
taken to be the greatest positive one. Dividing by $G$ cannot
increase the product in (13), by the product formula outside
$\infty,2,3$. For the resulting primitive vector this product
is at least $1/(H/G)$, by using all ordinary coordinates first
and then replacing a largest one by a nonzero integral sum.
Thus
$$
                \delta Kw\le\log(H/G)\le C_1Kw .
$$
The local maximum norms of this vector are one at $2,3$.
Dividing by the product of the maximum norms to power $d_0$
gives the hypothesis of AJ Theorem 3 with $\mu=\delta/C_1$
and zero affine row heights. Its required logarithmic projective
height threshold has binary logarithm $O_\delta(K^{12})$,
so it is passed for the indicated choice of $c_4$. There is
then a nonzero integer relation on the entries with coefficients
of natural logarithmic height at most $4^K(K+1)^2=o(w)$.
This is impossible by the gaps $w/2$ in the 2-adic valuations:
among nonzero terms the least valuation would be unique.
Consequently at least $\delta K$ windows separate in this band.

## 4. Cost of a forced carry

Consider a window of width $w$ with its two buffers and denote
the enlargement by $I^+$. Under independent bits, uniformly in the
history up to its left end and in the frequency,
$$
 \mathbb E\left[\prod_{i\in I^+} F_i\ ;\
  \text{the window contains a nonzero carry and }
                 r_{\rm end}\ge pw\right]\le C w^{-c_5}.         \tag{15}
$$
Here $r_{\rm end}$ is at the right end of the original window,
and product and carry indices are pair starts. In particular (15)
uses no bits following the enlargement.

By (6) it suffices to bound the probability with at most
$\epsilon_0\ln w$ charges on $I^+$, for a small fixed
$\epsilon_0>0$. At most $2\epsilon_0\ln w+1$ carries there can
be nonzero. Starting at the left buffer and ending with a nonzero
carry inside the window, a run of zero carries of length at least
$w/(2\epsilon_0\ln w+1)-2$ bits must occur immediately before
some nonzero carry at $j_0$. Indeed split at all nonzero carries
up to the specified one. On an even grid of spacing
$G_0=2\lceil w^{4/5}/2\rceil$ starting at the left boundary
there is an $i$ in this run with $j_0-i\ge G_0$ for large $w$.

Except with probability $O(w^{-2})$, for every candidate with
that separation,
$$
        \gamma(J_{j_0}-J_i)\le (1+p\gamma)(j_0-i)/2 .
$$
This is the binomial upper-tail bound and a union bound before
imposing any carry or total conditions. Consequently
$$
       z_{j_0}=z_i/2^{j_0-i},\qquad
       |x_{j_0}|\le 2^{-1-(1-p\gamma)(j_0-i)/2}.
$$
In (5) the nonzero $c_{j_0}$ has modulus strictly below three,
because $|4x_{j_0+2}|<2$ and $|3^{a_{j_0}}x_{j_0}|<1$.
In particular
$$
  v_2(z_{j_0})=v_2(c_{j_0})<2,\qquad
                    j_0=i+v_2(z_i)-v_2(c_{j_0}).                \tag{16}
$$
This excludes $z_i=0$ and determines the time from the first
carry and the history up to $i$.

Take $t=2\lceil A_0\ln w\rceil$ with $A_0$ large enough that
$2^{t-3}>3w$. The next $t$ bits starting at $j_0$ are available
by the right buffer. Their remaining exponents stay positive
since $r_{\rm end}\ge pw$ and $t<pw$. A short description lists
the nonzero carries $c_{j_0+l}$ for $0\le l<t$, their offsets
and the counts $J_{j_0+l+2}-J_{j_0}$. For $m'$ listed terms
there are at most
$\binom{t}{m'}12^{m'}\binom{t+m'}{m'}$ choices by monotonicity
of the counts. Summing for $m'\le 2\epsilon_0\ln w+1$ gives at
most $w^{1/20}$ choices for small enough $\epsilon_0$ by
$\binom{n'}k\le(\mathrm e n'/k)^k$.

The description specifies the rational number
$$
           C_*=\sum_l2^l3^{-(J_{j_0+l+2}-J_{j_0})}c_{j_0+l}.
$$
It has odd denominator and $v_2(C_*)=v_2(c_{j_0})\le1$ since
all other terms have even offset at least two. Equation (7) gives
$$
                 z_{j_0}+3^{r_{j_0}} C_*\equiv0\pmod{2^t}.       \tag{17}
$$
After canceling the common 2-power this fixes $r_{j_0}$ modulo
an integer at least $2^{t-3}$. Indeed the order of $3$ modulo
$2^d$ is $2^{d-2}$ for $d\ge3$, as follows by squaring from
$v_2(3^2-1)=3$. Since $r_i-r_{j_0}=J_{j_0}-J_i$ belongs to
$[0,3w]$, it is determined.

At fixed $i$ and fixed history through the bits strictly before
it, the description therefore specifies both $j_0$ and the number
of ones from $i$ to $j_0$ exclusive. For each candidate we bound
the probability just by the latter equality, without conditioning
on the description. The binomial maximum atom is
$O((j_0-i)^{-1/2})=O(w^{-2/5})$. There are $O(w^{1/5})$
grid points and at most $w^{1/20}$ descriptions per point.
This gives $O(w^{-3/20})$, proving (15) together with (6).

## 5. Counting and summing

Suppose at least half the bands have at least $\delta K$
separating windows. Among these select $\gg KJ$ windows with
disjoint enlargements, by taking a most frequent position
modulo three within each band. For each nonzero rational factor
$d$ the product $F=\prod F_i$ in the record satisfies
$$
          \mathbb E[F\ ;\ {\rm regular}, J_n=j]
                      \le e^{-c_6 KJ\ln n}                      \tag{18}
$$
whenever $\ln w_{\min}\gg\ln n$. In fact retain just the indicated
carry and exponent tests, drop the fixed total and regularity,
and use (15) successively from the last selected window backwards.
The windows were chosen for the whole class of regular paths,
independently of the observed bits.

Write $g(d)$ for the minimum number of charges on the retained
pairs among regular paths of the given total. If there are no such
paths only the irregular estimate is needed. Otherwise (6) also
bounds (18)'s left side by $\theta^{g(d)}$. On a witnessing
path with $g(d)\le g$ the sum of the numbers of nonzero carries
in *all* separating windows is at most $2g$, since each touches
a charge and the buffers keep both endpoints in the retained
range. Some separating window has $O(g/(KJ))$ nonzero carries.
Its location and description identify the rational factor. Hence
$$
      \#\{d:g(d)\le g\}\le
            \exp\big(C_7(1+g/(KJ))\ln n\big).                   \tag{19}
$$
In particular, when $KJ\ge C_8\ln n$ with $C_8$ sufficiently
large, summing the geometric mean of the two estimates gives
$$
  S(L)\ll\sqrt n\left(
     n^{C_7}e^{-c_6 KJ\ln n/2}
       \sum_{g\ge0}\exp\left[\left(\frac{C_7\ln n}{KJ}
                                      +\frac{\ln\theta}{2}\right)g\right]
     +2^{2L+1}KJ e^{-c w_{\min}/K}\right).                       \tag{20}
$$
The last term uses (9), and the outside factor returns to the
uniform fixed-count law. This proves why summing the moduli need
not cost the full cardinality of the list on regular paths.


## 6. The choice of scales

For (2) and (3), write $p_+$ for the upper endpoint of the
allowed interval for $p$. Fix an integer $q\ge2$ so large, and
$\delta>0$ so small, that $\gamma p_+(1+1/q)<1-5\delta$.
Take $K$ a multiple of $q$ going to infinity. In (2) use
$m=n^\chi$ and in (3) use the stated $m$. Take widths
$$
     w=2\lceil m\rceil [4(q+1)]^l,\quad l=0,1,\ldots,\qquad
         (K+K/q+2)w\le n^\zeta/2,                               \tag{21}
$$
using $\zeta=1$ in (3). In each band take
$R_a=(K+K/q-a+1)w+(n\bmod2)$ for $1\le a\le K$.
The starts are even. The enlarged band has remaining lengths
between $(K/q-1)w$ and $(K+K/q+2)w$, hence lies in the range
of the record for large $K$. Successive enlarged bands are
disjoint since $4(q+1)(K/q-1)>K+K/q+2$. The first three
conditions of (8) hold since $u\le m\le w/2$.

In (2) choose $K\sim c_9(\ln n/\ln\ln n)^{1/5}$.
Then $K(2L+1)=o(w_{\min})$ and $J\asymp\ln n$.
For sufficiently small $c_9$, (14) accounts for at most half
the bands. We have $KJ/\ln n\to\infty$. In (3) take
$K\sim(\ln n/\ln\ln n)^{1/6}$. Now $K(2L+1)=o(w_{\min})$,
$J\sim A D_n/\ln(4(q+1))$ and $K^5\ln(2K)=O(D_n)$.
Taking $A$ sufficiently large thus leaves at least half the
bands and gives $KJ\ge C_8\ln n$. In either case
$\ln w_{\min}\gg\ln n$, and the term from irregular paths in
(20) is negligible because $w_{\min}/K\gg L$ with ratio tending
to infinity. This proves Theorem 1.

In (4) choose $K$ as in §3.2 and take just one band, with
$w=2\lfloor n/(2(K+5))\rfloor$ and $i_1=w$.
Then $R_K=n-Kw\ge5w$ and all enlarged windows consist of
retained pairs. We have $Kw/n\to1$ and
$\gamma(pR_1+u)\le\gamma h\le(1-\gamma\epsilon)n$.
This verifies (8) with a sufficiently small fixed $\delta$.
Section 3.2 gives the separating windows. Apply (18) at each
frequency and multiply by at most $2^{2L+1}$. This loses at
most half the exponent for sufficiently small $c_0$ in (4).
The factor $O(\sqrt n)$ and the irregular paths are absorbed
as before. This proves Theorem 2.

### 6.1. Conditioning on prescribed ends

For (2) and (3) one can prescribe individual bits on the two
sides of the retained range, without paying their probability,
under the following exact convention. Let $a,b$ be the two
prescribed lengths, leaving $n'=n-a-b$ bits. Choose precisely
$j'$ ones in the middle with $j'/n'$ in the same compact
range. If the ends have $j_a,j_b$ ones and $h=j_a+j'+j_b+u$,
use (2) or (3) with length $n'$, count $j'$ and excess $j_b+u$,
provided that this excess is allowed there. Start the pairing
at the first free bit. Indeed
$$
        Y=Y_a+3^{j_a}2^{-a}Y_{\rm mid}
                         +3^{j_a+j'}2^{-a-n'}Y_b ,
$$
where the fixed terms give a phase of modulus one. The modulus
for the middle is $3^{h-j_a}$ with unit $U2^{-a}$. The same
rule applies to (4) with its own depth hypothesis. The restriction
on the excess matters when a long prescribed suffix contains
many ones.

## 7. Gaps, interval tests and the upper edge

### 7.1. Fixed and random clocks

The event $B_{n-1}=1$ of probability $p$ gives the uniform
composition $n=g_1+\cdots+g_j$ with positive parts, and
$$
       Y=Y_j=\sum_{l=1}^j3^{l-1}2^{-L_l},\qquad
                      L_l=g_1+\cdots+g_l .                       \tag{22}
$$
In (2) and (3) the event is in the record. In (4) we may first
reveal the last pair if it contains the last bit, since the
whole proof there used only the enlarged windows, which stay
at least $3w$ from the right edge. Thus all three results apply
to uniform compositions, also when we retain only their total.

For independent gaps with $\Pr(g_l=t)=\theta(1-\theta)^{t-1}$
for $t\ge1$ and $\theta$ in any fixed compact subinterval of
$(0,1/\gamma)$, write $\mu_\theta$ for the law of the infinite
sum in $\mathbb Z_3$. For each $0<\beta<1$ we obtain
$$
  \sup_{3\nmid U}\ \sum_{d\in\mathcal D(j^\beta)}
    \left|\widehat\mu_\theta(Ud/3^j)\right|
     \le C\exp\left(-c(\ln j)^2(\ln j/\ln\ln j)^{1/5}\right).    \tag{23}
$$
Here $U$ ranges over integers and the character uses reduction
of the rational numerator modulo $3^j$. In fact the first $j$
parts determine this residue. Conditional on $L_j=n$ their
composition is uniform. Except with probability $O(e^{-cj})$,
$j/n$ belongs to a slightly larger compact subinterval of
$(0,1/\gamma)$, by the exponential moment bound. The exceptional
probability still decays exponentially after multiplication by
$2^{2j^\beta+1}$. On the remaining totals use (2), choosing
$\beta<\chi<\zeta\le1$. The proof even allows the unit to depend
on $n$ inside the conditional estimate. The analogous statement
with the rate in (3) holds for $L=j\exp(-2A D_j)$ with $A$
sufficiently large, by increasing $A$ to absorb $n\asymp j$.

### 7.2. Short intervals simultaneously for many differences

Let $H=\lfloor2^L\rfloor$, $\varepsilon=H^{-1/3}$, $P=3^h$,
and let $\mathcal E$ be the random sum of the conditional
moduli in the definition of $S(L)$, before averaging over the
record. For any $1\le Q\le H$ prime to $3$ and any arc $I$ on
the circle,
$$
 \left|\Pr\{[U Q^{-1}Y]_P/P\in I\mid\mathcal R\}-|I|\right|
      \le C\big(\varepsilon+(|I|+2\varepsilon)\mathcal E\big),   \tag{24}
$$
with square brackets denoting least residues. Indeed convolve the
outer and inner adjustments of $I$ by $\varepsilon$ with the
Fejér kernel $H^{-1}|\sum_{l=0}^{H-1}e(lx)|^2$. Its mass outside
$\|x\|\le\varepsilon$ is $O(1/(H\varepsilon))$ by the geometric
sum. Add and subtract this tail to give pointwise bounds for
any endpoint convention, using an empty or full arc as needed.
The constant coefficients differ from $|I|$ by $O(\varepsilon)$.
The other coefficients have modulus at most $|I|+2\varepsilon$,
and $l/Q$ in reduced form belongs to the list whenever
$0<|l|<H$. This proves (24). Thus even the expected supremum
of relative error for $|I|\ge 2^{-L/4}$ is
$O(2^{-L/12}+S(L))$. The choices of $Q,I$ can depend on the
record.

For example, given real intervals $I_a$ of lengths at most $M$,
one for each $0\le a<Q$, count integers $z\in I_a$ with
$z\equiv UY\bmod P$ and $z\equiv a\bmod Q$, calling the count
$C_a$. Writing $z=a+Qt$, remove whole periods of length $P$ in
$t$ and use (24) on the remaining translated arc. Include
single endpoint tests if needed. Summing the absolute errors
gives
$$
 \sum_{a=0}^{Q-1}\left|\mathbb E(C_a\mid\mathcal R)
                                  -\frac{|I_a|}{QP}\right|
      \le C\left(\frac{M}{P}\mathcal E+
                           Q\varepsilon(1+\mathcal E)\right).   \tag{25}
$$
Thus for $QP/M\le2^{L/4}$, the error divided by $M/P$ has the
same expected bound, uniformly even for simultaneous choices
as above. The factor $Q$ does not multiply the main Fourier
error. For a single class the same proof replaces $M/P$ by
$|I_a|/(QP)$ and $Q$ by one on the right. In (2)–(4) the
quantity $2^{-L/12}$ is absorbed by reducing the rate constant.

### 7.3. Where character decay must fail

For $j/n\to p_0\in(0,1/\gamma)$ the real random variables $Y$
from (1), now evaluated before reduction, converge in law to
$$
           Y_\infty=\sum_{i\ge0}B_i3^{J_i}2^{-i-1}
$$
with independent bits of parameter $p_0$. Finite prefixes converge
by sampling without replacement. Fix $p_0<p'<1/\gamma$. The
chance that some $i\ge m$ has $J_i>p'i$ is $O(e^{-cm})$,
uniformly for large $n$, by the hypergeometric upper-tail
inequality and summation. Outside this event the series tail
is bounded by a geometric tail. The same argument applies to
the limit and to words ending in one, using the bounded cost
of prescribing that bit.

Take $U=2^n$. The numerator $2^nY$ is an ordinary integer, so
if $2^n/3^h\to x<\infty$, then
$$
              \mathbb E e(2^nY/3^h)\longrightarrow
                                  \mathbb E e(xY_\infty).       \tag{26}
$$
In particular at $h\ge(1/\gamma+\epsilon)n$ the limit is one.
Even for $h=\lfloor n/\gamma\rfloor+b$ with any fixed integer
$b$ there is a subsequence with a nonzero limit. Indeed the
possible limits of the ratios fill $[3^{-b},3^{1-b}]$ by
irrationality. The Fourier transform of a probability measure
on the nonnegative half-line cannot vanish on an open interval.
For completeness its extension $\mathbb E e(zY_\infty)$ is
analytic in the upper half-plane and continuous up to the real
axis by domination. Zero boundary values on an interval would
give analytic continuation across it by reflection and hence
identical vanishing, contradicting positivity on the positive
imaginary axis. This proves the asserted obstruction at the
linear boundary. It leaves open the full transition for a
sublinear margin below that boundary.

The interval tests concern high ternary digits at a specified
resolution with the clock information in the record. They give
no corresponding uniformity conditional on *all* lower ternary
digits. In particular these Fourier estimates alone do not show
absolute continuity of $\mu_\theta$, nor do they exclude either
escape or a nontrivial cycle of the positive integer Collatz map.
