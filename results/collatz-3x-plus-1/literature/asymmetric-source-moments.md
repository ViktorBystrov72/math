# Final odd counts and asymmetric Fourier moments for Collatz sources

21 December 2026 · Research manuscript

Write $T(2x)=x$, $T(2x+1)=3x+2$, let $J_i(x)$ count the odd inputs before time $i$ and put
$$
 \gamma=\log_2 3,\quad \alpha=1/\gamma,\quad
 U_i(x)=\gamma J_i(x)-i,\quad \delta=10^{-5}.
$$
Logarithms are binary unless marked otherwise. The ordinary map $C$ takes the step $3x+1$ on odd inputs and halves on even ones. Its first $i+J_i$ steps give exactly $T^i x$. On odd inputs $Sx$ denotes the odd part of $3x+1$. Between consecutive odd states the deleted values are at least the next odd state. Thus these changes of clocks preserve escape to infinity and the positive cycles up to the inserted even states.

## 1. Three counts

Let $k$ be a positive integer, $h,a,t$ nonnegative integers with $h+a+t=O(k)$. Start with at most $2^{k+a+t}$ consecutive terms of a positive arithmetic progression of difference $3^h$. Prescribe an arbitrary parity word at positions $[0,a)$ and another at $[a+K,a+K+t)$. In between, measure $J_i,U_i$ starting afresh at $y=T^a x$.

**Theorem 1.** The following bounds on the number of original starts are uniform in the progression and both prescribed words. A constant may depend on the fixed upper bound on $(h+a+t)/k$.

| $K$ | Test on the middle word | Upper bound |
|---|---|---|
| $\lceil4k/3\rceil$ | $U_K\ge-\delta k$ | $O(2^{0.93799 k})$ |
| $\lfloor11k/10\rfloor$ | $U_K\ge-\delta k$ | $O(2^{0.94543 k})$ |
| $\lceil3k/2\rceil$ | $\lvert U_i\rvert\le\delta k$ for $0\le i\le K$ | $O(2^{0.9346 k})$ |

In the third row it is enough to impose the lower bound for all $i$ and the upper bound at the three rounded ends $i=\lfloor jK/3\rfloor$, $j=1,2,3$. All exponents allow a strict decrease. The first two tests use only the final odd count. In particular, a deep earlier fall followed by recovery is included.

Here is a consequence for actual values. In the first two rows set $j_0=\lfloor\alpha K\rfloor$ and let $\varepsilon=10^{-6}$. Apart from at most the same number of starts,
$$
 \begin{aligned}
 T^{K+d}y&< 2^{-\varepsilon k}y,\\
 C^{K+j_0+d}y&< 2^{-\varepsilon k}y,\\
 S^{j_0+d}y&< 2^{-\varepsilon k}y\qquad(y\text{ odd}),
 \end{aligned}
 \qquad d\in\mathbb Z,\quad |d|\le\varepsilon k .                 \tag{1}
$$
These are simultaneous assertions at the indicated dates, including when the ordinary trajectory has arrived at 1 earlier. We continue iterating at 1.

**Theorem 2.** For $0\le b\le k/5$ integral take at most $2^{k+b}$ consecutive terms of any positive progression of difference $3^h$, $h=O(k)$. Then
$$
 \#\{x: U_i(x)\ge-b-\delta k,\ 0\le i\le\lceil49k/32\rceil+b\}
                      \ll 2^{0.937425 k+1.379 b}.                 \tag{2}
$$
In particular for an interval of at most $2^k$ consecutive positive integers and any common time $l\ge400000k$,
$$
                    \#\{(T^l x,J_l(x))\}\ll 2^{0.937425 k}.      \tag{3}
$$
Both (2) and (3) have strict slack in the main exponent. Section 7 gives the absolute-floor version. The exponent of $b$ in (2) is relevant to the range of reciprocal powers.

The two counting theorems also hold with $h+a+t$ in Theorem 1 or $h$ in Theorem 2 at most $c k(\ln k)^{1/4}$ for a sufficiently small absolute $c>0$, using the quantitative arithmetic input specified in §3. None of these estimates rules out a single unbounded trajectory or an additional cycle.

### Comparison

* [Weaver 28 v3, §8.3, (R17)](https://rstation.ai/problems/collatz/papers/28/v3) already counts large final odd counts without a survival hypothesis. [93 v1](https://rstation.ai/problems/collatz/papers/93/v1), [110 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/110/v1) and [266 v1, §§3–5](https://rstation.ai/problems/collatz/papers/266/v1) include the explicit halving tradeoffs. At $k+\lfloor k/10\rfloor$ the comparison power is $H_2(\alpha)-1/251=0.9459\ldots$, where $H_2$ is binary entropy.
* [Tilted compression](../tilted-compression.md), TC, and [Tilted energy](../tilted-energy.md), TE, supply the height, arithmetic and binary fourth moments used below. At $\lceil4k/3\rceil$ TE Theorem 1 gives exponent $0.938$ with a barrier on every prefix. Its other row has the later deadline $\lceil43k/32\rceil$. The proof below selects equal heights **from the right** and separates the sampling points of the Fourier sum. This permits general real moments and absorbs both prescribed ends.
* [Weighted minima](weighted-floor-compression.md), WM, (4) and (8) give $0.9374496$ for the prefix and common-time applications. We use distinct orders on the first and last pieces. For the weighted result we obtain the smaller main exponent in a narrower range of powers. We make no claim to improve every parameter simultaneously.

## 2. The two coordinates of a word

For a word of $K$ bits with $J$ ones at positions $0\le p_1<\cdots<p_J<K$ put
$$
 B=\sum_{j=1}^J 3^{J-j}2^{p_j},\qquad
                  2^K T^K y=3^J y+B .                           \tag{4}
$$
The identity holds on its parity class by induction. Each word gives exactly one class modulo $2^K$, since extending an admissible class by one bit either keeps its representative or adds $2^K$, changing the output by an odd number. Write $[\,\cdot\,]_m$ for least residues. For $H'\ge0$ integral consider the two points modulo one
$$
 X=\frac{[-3^{-(J+H')}B]_{2^{K+t}}}{2^{K+t}},\qquad
 Y=\frac{[2^{-(K+t)}B]_{3^{J+H'}}}{3^{J+H'}} .                   \tag{5}
$$
Use zero for a coordinate of denominator one. By the Chinese remainder theorem
$$
 Y-X=\frac{B}{2^{K+t}3^{J+H'}}\pmod1,\qquad
 0\le B\le 2^{K-J}(3^J-2^J).
$$
For the bound move every one as far right as possible. Thus for $J\ge q-O(1)$ an arc test of length $O(2^{-q})$ on either point reduces to an arc test of that order on $X$. This works separately at each fixed $J$, with the arc allowed to vary with $J$.

For Theorem 1 first impose the initial $a$ bits. The original progression index then has one residue modulo $2^a$ and the resulting values $y$ form at most $2^{k+t}$ consecutive terms of a progression $y_0+3^{H'}i$, where $H'=h+J_a(x)$ is fixed. The last $t$ bits amount to $T^K y\equiv z_0\bmod 2^t$ for a fixed $z_0$. At fixed middle count $J$, (4) gives
$$
 i\equiv 3^{-(J+H')}(2^K z_0-3^J y_0-B)\pmod {2^{K+t}} .
$$
Hence at $q=K-k>0$ each word gives at most one original start. Dividing by the modulus gives a prescribed arc for $X$ of length at most $2^{-q}$. For (2) replace $k$ here by $k+b$ and take $a=t=0$. We can group by a time $K$ selected from the word itself.

For a piece $[s,e)$ write $B_{s,e}$ for (4) with positions counted afresh and set
$$
 H=H(s,e)=\max_{s\le i\le e}\{i-s+\gamma(J_e-J_i)\}
          =\gamma J_e-s-\min_{s\le i\le e} U_i .                 \tag{6}
$$
We have $e-s\le H\le\gamma(e-s)$, $H\ge\gamma(J_e-J_s)$ and $0\le B_{s,e}\le K2^H$. From (4) its contribution to $X$, modulo one, is $cB_{s,e}$ with
$$
 m=K+t-s,\qquad n=J_e+H',\qquad
                   c=\frac{[-3^{-n}]_{2^m}}{2^m}.               \tag{7}
$$
Only the counts at the endpoint and in the piece are needed to specify its coefficient and its own numerator rule.

## 3. Separation in the frequency variable

Put $\mathrm e(x)=\exp(2\pi i x)$. For a trigonometric polynomial $F$ of degree at most $K2^H$, $K=O(k)$, set
$$
 \mathcal N_p(F,c,q)=
 \left(2^{-q}\sum_{|j|\le 2^q}|F(cj)|^p\right)^{1/p}.
$$
The $L^p$ norms below use probability measure on the circle or the indicated finite grid. We use fixed $2\le p<\infty$.

**Lemma 3.** Suppose $q,H=O(k)$, $q,m,n$ nonnegative integers, $m\ge1$, $m+n=O(k)$, and put $L=\min(q,m,\gamma n,H)$. For each fixed $\eta>0$ and sufficiently large $k$,
$$
 \mathcal N_p(F,c,q)
       \ll_p (1+K)^{1/p}2^{(H-L+\eta k)/p}\|F\|_{L^p(\mathbb T)} . \tag{8}
$$
If $m\le q$ we can always use
$$
       \mathcal N_p(F,c,q)\le 3^{1/p}\|F\|_{L^p(2^{-m}\mathbb Z/\mathbb Z)} .
                                                                     \tag{9}
$$
The same grid bound with a bounded constant holds if $m-q$ is bounded above. With [Asymmetric jet elimination](asymmetric-jet-elimination.md), AJ Theorem 3, (8) holds for $m+n\le c_\eta k(\ln k)^{1/4}$ with $c_\eta>0$ sufficiently small.

**Proof.** For $L>\eta k$ split the indices into consecutive groups of length $\lfloor 2^{L-\eta k}\rfloor$, with a possible shorter end. Within a group distinct points are separated by more than $2^{-L}$ in circle distance. Otherwise take an index difference $0<|j|<2^{L-\eta k}$ and a centered integer $v$ with
$$
              2^m u-3^n v=j,\qquad |v|\le 2^{m-L} .
$$
For $x=2^m u$, $y=3^n v$ both coordinates are nonzero since $|j|<\min(2^m,3^n)$. But
$$
 \mathcal D(x,y)=|x-y|\min(|x|,|y|)|xy|_2 |xy|_3
                  \le |j|\,|v|\,2^{-m}<2^{-\eta k}.              \tag{10}
$$
At $m+n=O(k)$ this is impossible by the Subspace Theorem as used in TC §3. In detail, take the difference and the smaller coordinate at infinity, and both coordinates at 2 and 3. The size is $2^{O(k)}$, so the exponentially small product forces finitely many rational lines. On an integral multiple of a fixed primitive point the product never decreases and the nonzero primitive products on those lines have a positive minimum. [Effective grid separation, Lemma 1](effective-grid-separation.md) also suffices in this range.

For the larger range take the primitive point of natural log height $h_0$. The product on it is at most the left side of (10) and at least $e^{-h_0}$ by $|xy|_2|xy|_3\ge1/|xy|$ applied to primitive coordinates. Hence
$$
          \eta k\ln2<h_0\le C(m+n+1).
$$
The normalized product in AJ is at most $\exp(-2h_0-\eta k\ln2)$. Take $\mu=\eta k\ln2/h_0$. We have $0<\mu<1$ and $\ln\mathcal A_0(2,\mu)\ll\mu^{-4}$ in AJ (3). Choosing $c_\eta$ sufficiently small makes $\mathcal A_0(2,\mu)< k^{1/2}$ for large $k$. The rows have height zero. The resulting bounded-height relation is impossible since its primitive coefficients have the same height $h_0$. This argument uses the written Theorem 3, beyond the partial formal verification of its jet input.

On arcs of radius $2^{-L-2}$ around the separated points, bound the value of $|F|^p$ at the center by its arc average plus the integral of its absolute derivative on the arc. The arcs in each group are disjoint. By Hölder and the trigonometric Bernstein inequality,
$$
              \int |(|F|^p)'|\le 2\pi p K 2^H\|F\|_p^p .
$$
Consequently the sum for one group is $O_p((1+K)2^H)\|F\|_p^p$. There are $O(2^{q-L+\eta k})$ groups. For $L\le\eta k$ use singleton groups and the same bound. Finally the numerator of $c$ is odd, so when $m\le q$ the points run through each grid point at most $2\cdot2^{q-m}+1$ times. This gives (9). $\square$

Group words by the finitely many endpoints, one maximizing cut in (6) on each piece and counts at those indices. The number of groups is polynomial in $k$. Fix any exterior bits for now. Enlarge each nonempty group to the product of its projections on the pieces, retaining its arc condition. The bounds on $B_{s,e}$ and the coefficients (7) are unchanged on the projections. With arbitrary nonnegative weights $w(\xi)$ on each piece define
$$
     F_i(x)=\sum_{\xi\ \text{in projection }i}
                        w(\xi)\,\mathrm e(B_{s_i,e_i}(\xi)x).
$$
For orders $p_i\ge2$ with $\sum_i1/p_i=1$, the total product weight of tuples passing an arc condition of length $O(2^{-q})$ is at most
$$
                         O(1)\prod_i \mathcal N_{p_i}(F_i,c_i,q). \tag{11}
$$
Indeed cover the arc by boundedly many translates of $[-2^{-q-1},2^{-q-1}]$. On this interval the squared modulus of $2^{-q}\sum_{0\le j<2^q}\mathrm e(jx)$ is at least $4/\pi^2$. Its Fourier coefficients are supported on $|j|<2^q$ and at most $2^{-q}$. Expand, take absolute values, and apply Hölder. In particular there is no rounding of each individual point and no integrality restriction on the orders.

## 4. Binary moments at real orders

Write
$$
 D_p(z)=\left(\frac{(1+z)^p+|1-z|^p}{2}\right)^{1/p},
                     \qquad z\ge0 .
$$
Consider a projected family of words of length $l$ with a common number of ones, and a weight $z_i$ at each one in position $i$ and 1 at zeros. For its polynomial above,
$$
        \|F\|_p\le\prod_{0\le i<l} D_p(z_i)                       \tag{12}
$$
on the circle and on every grid in (9) with $m\ge l$.

For the proof split according to the first bit. With $j$ ones in all this gives
$$
           F(x)=A(2x)+z_0\,\mathrm e(3^{j-1}x)B'(2x)
$$
when $j\ge1$. If $j=0$ the second term is absent. Pair $x$ with $x+1/2$, which reverses the sign of the second term. For two complex numbers of moduli $u,v$ the average of the two $p$-th powers of the absolute sum and difference is at most
$$
                G(u,v)=\tfrac12((u+v)^p+|u-v|^p).
$$
This follows by convexity in the cosine of the angle. The function $G(U^{1/p},V^{1/p})$ is nondecreasing in each variable, homogeneous of degree 1 and concave. In fact, for $f(t)=G(1,t)$ one has
$$
 tf''(t)-(p-1)f'(t)=
 \frac{p(p-1)}2\big(|1-t|^{p-2}-(1+t)^{p-2}\big)\le0.
$$
For $p=2$ take the linear case directly. This proves concavity of $V\mapsto f(V^{1/p})$ and then of its perspective, with continuity at the endpoints. Jensen's inequality gives $\|F\|_p^p\le G(\|A\|_p,z_0\|B'\|_p)$, with the grid shortened by one digit in the grid version. Induction proves (12), including empty branches.

For $p=4$ and weights constant on a bounded number of intervals we may replace $D_4(z)$ on a whole interval by the block price $D_b^{\rm TE}(z)$ of TE (6), up to a constant for incomplete blocks. Indeed the circle integral requires equality of the two sums of numerators, and the grid average congruence modulo $2^m$. Either implies congruence modulo $2^l$. TE (7) uses only this latter congruence after the arithmetic step. Its enlargement of the family keeps the common exponent parameter and uses nonnegative weights. At each complete block the four odd units left from previous bits permute the characters independently, so Hölder bounds the weighted contribution even with the incoming carry fixed. This justifies the block price on arbitrary projections. We will also use log convexity of the norms in $1/p$ between 4 and 6.

## 5. Placing all pieces from the end

For $r=4$ or $11$ take the corresponding first or second row of Theorem 1. Put $R=\gamma J_K$ and
$$
        H_0=(K-\delta k)/r,\quad q=K-k,\quad R\ge rH_0 .
$$
We have $q\ge H_0$ for large $k$ even with the floor in the second row. Work backwards from $K$. Take $r$ consecutive pieces by moving the left endpoint of each as far left as possible subject to $H\le H_0$. Each piece has length at most $H_0$, and $rH_0<K$ leaves room to test one additional bit each time. Extending on the left preserves all earlier candidates in (6) with one added to their values, and the one new candidate is at most $H+\gamma$. Thus $H_0-\gamma<H\le H_0$ on each piece.

The point of the direction of selection is that at every right endpoint $e$,
$$
 \gamma J_e=R-\gamma(J_K-J_e)
               \ge R-\sum_{\text{pieces to the right}}H
               \ge H_0.                                        \tag{13}
$$
This proves the ternary requirement in (8) even if $U_i$ went far below zero. If $m\ge q$ then $L=H$. Otherwise use (9), since $m\ge e-s$. We can therefore use the moment estimates of §4 at a loss of at most $\eta k+O(\log k)$ bits in (11), for any fixed $\eta>0$. In the larger arithmetic range we fix $\eta$ below the strict slack of the final inequalities before choosing $c$.

Use order $r$ on each piece. Let $P(z)$ be the log moment price per bit at weight $z$ from §4. For parameters $z>1,\tau>0$ put
$$
 v=z3^\tau,\qquad r_z=\log_3 z,\qquad
 M=\max\{\log(1+z),P(z)+\tau,P(v)\}.
$$
Assign weight $z$ to ones before the maximizing cut $i$ of the piece, $v$ afterwards, and $z$ on the exterior bits. Summing the exterior choices costs at most $1+z$ per bit. The common weight removed on a piece beyond the base $z$ contributes $-\tau\gamma(J_e-J_i)=-\tau H+\tau(i-s)$ in the logarithm. Hence for each group, now summed over exterior bits, the log count is at most
$$
 \begin{aligned}
 MK-r_z R-\tau\sum H+\eta k+O(\log k)
 &\le (M-r_z-\tau)K+\delta(r_z+\tau)k+\eta k+O(\log k).
 \end{aligned}                                                    \tag{14}
$$
All tests on the word are used only to estimate the projected factors or to remove the original weight.

Take $\tau=1/r$ and the following upper bounds before the $\eta k+O(\log k)$ loss.

| $r$ | $z$ | $P$ | Upper $M$ | Upper coefficient of $k$ |
|---|---|---|---|---|
| 4 | $1.4823$ | $\log D_{18}^{\rm TE}$ | $1.3117463266$ | $0.93798046$ |
| 11 | $1.6264$ | $\log D_{11}$ | $1.393086674$ | $0.94541735$ |

The first line uses TE §4 including $r_z\ge0.3582655497$. The second follows from (12). For the last row of Theorem 1 take the three equal lengths up to rounding, at order $3$, with $z=1.555$ on all three. Here $H\le e-s+2\delta k$, $\gamma n\ge e-\delta k$, $m\ge e-s$ and $q\ge e-s-O(1)$. For the middle and final pieces the lower bound on $\gamma n$ already exceeds $e-s$ for large $k$. On the first piece, (6) gives $H-\gamma n\le\delta k$. Thus $H-L\le 2\delta k+O(1)$ on all three. The log count divided by $k$ is at most
$$
       \tfrac32(\log D_3(z)-r_z)+\delta(2+r_z)
                         +\eta+o(1)<0.9346                      \tag{15}
$$
for small fixed $\eta$. The number of groups is polynomial. This proves the arc bounds and Theorem 1 for counts.

### Actual values at three clocks

There are at most $2^{0.9k}$ starts with $y<2^{0.9k}$ by the injectivity of the progression after imposing its first bits. For all others use
$$
 0\le T^i y-2^{U_i}y\le (3/2)^{J_i}-1.                           \tag{16}
$$
This follows by induction using the two affine branches. For the shortcut date in (1) take $i=K+d$. For the ordinary date take the least $i$ with $i+J_i\ge K+j_0+d$. The desired value is either $T^i y$ or $2T^i y$, since the crossing can overshoot by one only at an odd step. For the odd date take $i=\sum_{l<j_0+d}v_2(3S^l y+1)$, so $J_i=j_0+d$. In all three cases the error in (16), even doubled, is at most $2^{0.8k}$ for large $k$. Indeed $J_i\le K+\varepsilon k$, $J_i\le(K+j_0+\varepsilon k+1)/2$ and $J_i\le j_0+\varepsilon k$ respectively. A failure of (1) therefore implies $U_i\ge-\varepsilon k-O(1)$.

In the shortcut case $U_K\ge U_i-|d|$. At either of the other two clocks, if $i\le K$ then $J_K\ge J_i\ge j_0-\varepsilon k$, giving $U_K\ge-\gamma\varepsilon k-O(1)$. If $i>K$, at the ordinary clock we have $J_i\le j_0+\varepsilon k+1$, and the same is true at the odd clock. Hence $i\le K+(\gamma+1)\varepsilon k+O(1)$ and
$$
      U_K\ge U_i-(\gamma-1)(i-K)\ge -\gamma^2\varepsilon k-O(1).
$$
For large $k$ every such failure is in the same final-count event of Theorem 1. This proves (1) without a union loss.

## 6. A different order on the first piece

In (2) put $k'=k+b$, $s=b+\lceil\delta k\rceil$. As in TE §3.2 and WM §2, partition $[s,k')$ into three pieces with heights equal up to $O(1)$. Indeed, interpolate $J$ linearly and extend it constantly to the left of $s$. Given the right endpoint, height increases strictly and continuously as the left endpoint moves left, with length between $H/\gamma$ and $H$. Three successive extensions to a common height depend continuously on that height, and reach $s$ for some choice by the intermediate value theorem. Round the inner endpoints. The bounded slopes give bounded changes in the heights. With $q$ the ceiling of their maximum and $K=k'+q$ we have
$$
       (1-\delta)k/3-O(1)\le q\le\gamma k/3+O(1),
                      \qquad K\le \lceil49k/32\rceil+b .          \tag{17}
$$
The last inequality holds for large $k$. For each of the first three pieces (6) and the barrier give $\gamma J_e\ge H$. Also $m\ge q$. For the last piece $[k',K)$ we have $m=q$. Thus (8)–(9) again cost at most $\eta k+O(\log k)$ bits in (11). The use of $K$ depending on the start costs only a polynomial factor. Later bits are immaterial.

Choose the four reciprocal orders in (11) to be
$$
      (5,6,6,7)/24 .
$$
Use
$$
 z=4672/3125,\quad \tau=15/64,\quad u=1.6,\quad w=1.8509,\quad
 r_y=\log_3 y,\quad M=1.3035131248 .
$$
The middle two pieces use $z$ before the cut and $z3^\tau$ from the cut, with TE block length 18. TE §4 gives both log prices at most $M$ after adding $\tau$ to the first. The last piece uses $z$ throughout, with price $P_4=\log D_{24/7}(z)$.

Use $u$ on the exterior bits $[0,s)$ and up to the first maximizing cut, and $w$ from that cut through the end $e_1$ of the first piece. At $24/5$ the norm is bounded by the geometric mean of the norms at $4$ and $6$. Define
$$
 \begin{aligned}
 P_u&=\tfrac12(\log D_4(u)+\log D_6(u)),\\
 P_w&=\tfrac12(\log D_{12}^{\rm TE}(w)+\log D_6(w)).
 \end{aligned}
$$
The weight choices are justified by the following strict inequalities, including the direction in the last line:
$$
 \begin{aligned}
  P_u+r_w-r_u&<1.303301<M,\qquad P_w<1.303497<M,\\
  P_4&<1.029036334,\qquad r_w>0.5604088117,\\
  P_4-r_w-2\tau&<-0.000122477 .
 \end{aligned}                                                    \tag{18}
$$

Remove the weight $z^{J_K}$ on the whole word, the factor $(u/z)^{J_{e_1}}$ on the initial part, the additional $(w/u)$ per one after the first cut in the first piece, and $3^\tau$ on each of the two middle suffixes. The third factor contributes
$$
  -(r_w-r_u)H_1+(r_w-r_u)(i_1-s)
$$
to the log bound, where $i_1$ is the first cut. The last term is paid by the first inequality of (18). The second factor contributes at most $-(r_u-r_z)H_1$ since $\gamma J_{e_1}\ge H_1$ and $u>z$. Thus the first piece saves $(r_w-r_z)H_1$ in all. The two middle pieces save $\tau H_i$ each as in (14). Since $\gamma J_K\ge k+q-\delta k$, and all three heights are $q+O(1)$, the resulting log count is at most
$$
 \begin{aligned}
  &(k'-s)M+s\log(1+u)+qP_4-r_z(k+q-\delta k)\\
  &\hspace{25mm}-(r_w-r_z+2\tau)q+\eta k+O(\log k)\\
  &\le (M-r_z)k+b\log(1+u)+(P_4-r_w-2\tau)q\\
  &\hspace{25mm}+\delta k\big(r_z+\log(1+u)-M\big)+\eta k+O(\log k).
 \end{aligned}                                                    \tag{19}
$$
Use the lower bound on $q$ from (17). The coefficient of $k$ before the $\eta$ loss is less than $0.93742132$, and $\log(1+u)<1.379$. This proves (2).

## 7. From the prefix estimate to distinct labels and weighted minima

For clarity we give the transfers, which are the arguments of WM §§3–4. For (3) set $b=0$ in (2), $h=0$, and work by induction on $k$. Count the starts passing the barrier directly. Group the rest by the first $i\le\lceil49k/32\rceil$ with $U_i<-\delta k$ and by $J_i$. By (16) and the common multiplier, each group's images fit into a consecutive interval of at most
$$
            2^{(1-\delta)k}+(3/2)^{\lceil49k/32\rceil}+2
               \le 2^{k_1},\qquad k_1=\lfloor(1-\delta/2)k\rfloor
$$
integers for large $k$. This uses $(49/32)\log(3/2)<1-\delta/2$. We have $l-i\ge400000k_1$, and adding back the group's fixed clock preserves the number of distinct labels. Thus by induction the $O(k^2)$ terms together cost at most half the proposed bound for large $k$. Increase its constant to cover the direct term and the small initial range. This argument is for consecutive intervals.

Put $L_k=\lceil7k/4\rceil$. For every fixed $p\ge1.38$,
$$
   \sum_{\substack{x\ge1\\ T^i x>2^k\ (0\le i\le L_k)}} x^{-p}
                     \ll_p 2^{(0.937425-p)k}.                    \tag{20}
$$
Indeed, in $[2^{k+b},2^{k+b+1})$ the successive multiplicative corrections on odd steps are $1+1/(3T^i x)$, whose product is at most $\exp(L_k/(3\cdot2^k))$. Thus $U_i\ge-b-2$ for large $k$. For $b\le k/5$ use (2), since $\lceil49k/32\rceil+b\le L_k$. This gives a convergent geometric sum in $b$. For $b>k/5$ the unrestricted sum is $O_p(2^{6(1-p)k/5})$, which is smaller. In particular, the same proof with a slightly smaller main exponent gives
$$
 \sum_{x\ge1} x^{-p}
   \left(\min_{0\le i\le L_{\lfloor\log x\rfloor}}T^i x\right)^{p-0.937425}
                         <\infty.                                \tag{21}
$$
Split the minima into dyadic intervals and use the smaller exponent in (20), as well as $\sum x^{-p}<\infty$ at the initial floor.

For sets $V$ of odd integers on which every $S^j$ is injective, write $m_{v,j}(p)$ for the sum of $x^{-p}$ over odd starts meeting $v\in V$ at the earliest common depth $j$ as in WM Theorem 2. Then
$$
                \sum_{v,j}m_{v,j}(p)^{0.937425/p}\ll_p1
                           \qquad(p\ge1.38).                     \tag{22}
$$
In fact starts visiting the floor by $L_k$ have $S^n x=y\le2^k$ for some $n\le L_k$. Group by $n$ and the label of $y$ in (3) at $l=400000k$. At depth $d=n+J_l(y)$ all their odd states agree. Up to $d$ the possible $v$ is unique by injectivity of $S^d$ on $V$, and there are $O(k)$ possible dates. Later there is just one shared continuation and hence at most one further first label. For the other starts use (20). With some $\nu<0.937425$ we have at most $O_p((k+1)^2 2^{\nu k})$ labels of mass greater than $2^{-pk}$. Summing the resulting dyadic bounds proves (22).

The [arithmetic check](checks/check_asymmetric_source.py) below the manuscript verifies the strict comparisons on fixed parameters. The two block estimates of length 18 are the existing rational certificates of TE §4. The only extra block estimate, at length 12, uses the same recursion and a single integer polynomial square. The test is independent of any search over Collatz starts. The original linear ranges in the two theorems require only the qualitative separation theorem and the indicated moment estimates.
