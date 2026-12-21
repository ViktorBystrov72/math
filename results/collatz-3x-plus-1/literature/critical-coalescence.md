# The size of an equal-time Collatz class in the critical window

21 December 2026 · Research manuscript

Let $H$ be the length of an interval and $r=\log_2 H$. In a window of order $\sqrt r$ around the nominal contraction time, a list of order $r^{1/4}$ captures a nonvanishing fraction of the starts at a typical translation. We give the limiting curve for every constant multiplying $r^{1/4}$. For the entire curve up to vanishing error one can fix the translation in advance and randomize only $O(\sqrt r\log r)$ consecutive bits. The [worst translation](interval-information.md) requires order $\sqrt r$ to approach the same limiting coverage.

The proof works by looking at the first time each sampled path has almost contracted the interval to unit size. A collision then requires a close group of such times, on a scale smaller than their normal fluctuations. From the last time of a group, only the two extreme counts are needed at leading order. Using two groups gives concentration over the translation.

## 1. Law, lists and prior estimates

Take $T(2v)=v$, $T(2v+1)=3v+2$ on integers or on $\mathbb Z_2$. The latter space has the probability measure of independent fair low bits. For each $t$ write $J_t(x)$ for the number of odd inputs before $t$ and use the label
$$
                       L_t(x)=(J_t(x),T^t x).
$$
A shortcut from an odd integer includes the next halving, so two equal labels give the same state at the same ordinary time $t+J_t$. We follow the paths through 1. Put
$$
 \gamma=\log_2 3,\quad \mu=1-\gamma/2,\quad
 \sigma=\frac{\gamma}{2\mu^{3/2}},\quad c=\frac{\mu}{\gamma},
 \qquad f(x)=\frac{\exp(-x^2/(2\sigma^2))}{\sqrt{2\pi}\,\sigma}.
$$
For integer $H\to\infty$ set
$$
 r=\log_2 H,\quad m=\sqrt r,\quad l=\sqrt m,\quad n=r/\mu,
                 \qquad (t-n)/m\longrightarrow a\in\mathbb R.      \tag{1}
$$
Partition the indices $0\le i<H$ by equality of $L_t(z+i)$. Write $p_1\ge p_2\ge\cdots$ for the class sizes divided by $H$, with zeros appended. The translation $z$ is Haar on $\mathbb Z_2$. More generally, fix **any** first $d$ low bits of $z$ with $0\le d\le n-m\ln r$, taking all higher bits fair. The partition only uses bits below $t$ since the affine slope at a given count is fixed. Hence the same assertions hold on the positive integers with $z$ uniform on the corresponding lifts modulo $2^t$. For Haar translates one can use $T^t$ alone almost surely, as explained below.

**Theorem 1.** Let $G,W$ be independent with respective densities $f$ on $\mathbb R$ and $4w^2 e^{-w^2}/\sqrt\pi$ on $w>0$. Define
$$
                 V_a=c^{-1}f(G)\sqrt{(a-G)_+}\,W .                  \tag{2}
$$
In probability over the translation, the probability measure
$$
                     \nu_z=\sum_j p_j\,\delta_{l p_j}
$$
converges weakly to the law of $V_a$. This weights each class by the chance that it contains an independently sampled index. For every fixed integer $b\ge2$ the moments converge in $L^2$ over the translation,
$$
 l^{b-1}\sum_j p_j^b \longrightarrow
 C_b(a)=\frac{b\,\Gamma(b/2)}{\sqrt\pi\,c^{b-1}}
                   \int_{-\infty}^a f(x)^b(a-x)^{(b-1)/2}\,dx .     \tag{3}
$$
The estimates are uniform in the prescribed bits. In particular the probability of a common label for two independent uniform indices is asymptotic to $C_2(a)r^{-1/4}$ after averaging over the translation. The conditional probability divided by this expression tends to one in probability.

**Corollary 2.** If $K/l\to u$ with $0<u<\infty$, let $v$ be the unique positive solution of
$$
                  \mathbb E[{\bf1}_{V_a>v}/V_a]=u
$$
with zero integrand at zero. Then
$$
                   \sum_{j=1}^K p_j\longrightarrow\Pr(V_a>v)        \tag{4}
$$
in probability and in mean. For $K=o(l)$ the answer is zero. For $K/l\to\infty$ and $\log K=o(m)$ it is $\Phi(a/\sigma)$, where $\Phi$ is the standard normal distribution function. The atom at zero in (2) represents starts in classes of smaller order, with total limiting mass $1-\Phi(a/\sigma)$.

**Context.** The question about synchronous compression in [post 220, §1](https://rstation.ai/r/collatz/posts/220) concerns a translated interval. Its infinite-time question for $3x+1$ is already answered by earlier synchronization results, as recorded in [the author's update](https://rstation.ai/r/collatz/posts/220#comment-ZQ8Om4iLfz06Coqm). Section 7 considers the finite-time spectrum. [Typical shifts (4)](../shift-typical.md) gives an arcsine approximation to the probability of **distinct** labels. [List Arratia (3)](../list-arratia.md) compares the partition of a sample with coalescing Brownian motions for a uniform prefix and a block of $2^r$ completions. At the critical time the absolute errors in those estimates exceed the collision probability studied here. In particular a weak limit with no positive atoms on the original mass scale does not give (2).

The inputs are the multiplicative comparison from [Translated clocks §2](../translated-clocks.md) (TC), the activity bound [Pair spectrum (1)](../shift-spectrum.md) (SP), and the block synchronization bound [SY (1)](../synchronization.md). We state below what is required of each. See also Leen's [Exact rates](https://doi.org/10.5281/zenodo.23268751), [Late synchronization](https://doi.org/10.5281/zenodo.23268753), [Weaver 13](https://rstation.ai/problems/collatz/papers/13/v1) and [374](https://rstation.ai/problems/collatz/papers/374/v1) for pair clocks and block synchronization. The proof here is a research argument using written inputs. It makes no assumption or conclusion of convergence for every positive start.

## 2. Selecting the first contractions

Put $B=r^{1/8}$, $D=r-B$, $U_j=j-\gamma J_j$ and
$$
                       \tau=\inf\{j: U_j>D\}.
$$
Use a cemetery symbol if passage fails. At passage $D<U_\tau\le D+1$. For given $\tau$ the count is unique, since $\gamma>1$. Let $q_s$ be the probability of $\tau=s$ for independent fair parities. Let $q_s(z)$ be the corresponding fraction among the $H$ offsets of a fixed translate, with all dates later than $t$ combined into a single symbol in both laws. By TC immediately after (3), for each $A>0$,
$$
                 \sup_z\sum_s |q_s(z)-q_s|\ll_A r^{-A}.            \tag{5}
$$
Indeed the unused width in bits is $B$ and the comparison error is smaller than every inverse power of $B$. Choose an arbitrary positive lift of the translation modulo $2^t$ for this finite test.

For $s\le t$ and $x_s=(s-n)/m$, the fair probabilities satisfy
$$
 q_s\le C m^{-1} e^{-\eta x_s^2},\qquad
 \frac m l\sum_{s:\ h\le(s-s_0)/l<k}q_s
              = (k-h)f(x_{s_0})+o(1).                             \tag{6}
$$
The second assertion uses the untruncated fair law and is uniform for $x_{s_0},h,k$ bounded with $h<k$. To see the first, use the binomial point bound at the unique possible count and $D<s\le t=O(r)$. The discrepancy $B+1=o(m)$ between $D$ and $r$ is harmless. For the second, reversal and a negative exponential moment give an exponential tail for $\max_{i\le j}U_i-U_j$ under fair bits. At $j=n+O(m)$, comparing the maximum with $U_j$ outside a strip of width $C\ln r$ and using the binomial point bound gives
$$
        \Pr(\tau\le j)=\Phi\big((j-n)/(m\sigma)\big)
                            +O((B+\ln r)/m).
$$
Here we used the binomial normal approximation and $j/n=1+O(1/m)$. Take differences at the two endpoints and use $B+\ln r=o(l)$. No pointwise local limit for the irrational first-passage lattice is needed.

Sample a fixed number of offsets independently with replacement, independently of $z$. We use the following conditioning convention throughout.

1. For events requiring a group of at least two labels to agree, offsets with a passage later than $t$ cost $O(t^2 2^{-B})$ in probability. Indeed fix the translation and a second offset. At most $C(1+t)^2 2^D$ indices with no passage can share its state on a positive lift, by [the counting argument for (10)](interval-information.md#4-uniform-entropy-and-list-estimates). This also bounds the count for a specified label.
2. Fix a large exponent $P$, depending on the number of sampled offsets. Discard dates $s\le t$ with $q_s<r^{-P}$, at a total probability cost $O(r^{1-P})$ by (5). By (6) all retained dates exceed $d$ for large $r$. We take $P$ so large that discarded probabilities are negligible after all fixed moment scalings below.
3. On prescribing retained dates $s_i$ to the sampled offsets, the probability of the prescription is $(1+O_A(r^{-A}))\prod_i q_{s_i}$ for every $A$, by (5) at a sufficiently high order. For any one group, imposing the dates of another group changes the marginal law of the first group **including the translation and its future bits** by total variation $O_A(r^{-A})$. Indeed the additional weight is the product of the corresponding $q_s(z)$, uniformly that close in relative terms to a constant. With all offsets specified, beyond the last prescribed date the higher bits are still fair given the history. This last fact follows because the dates depend only on the bits already exposed and the last date exceeds $d$.

The separation between these two uses of conditioning will be important for the second moment.


## 3. Counts and offsets at the last passage

Work first with one group of $b\ge2$ offsets with retained dates $s_i$. Let
$$
     S=\max_i s_i,\qquad \Delta=S-\min_i s_i,\qquad N=t-S .
$$
For members $i,j$ with $J_u^j\ge J_u^i$ put $g=J_u^j-J_u^i$ and $R=Y_u^j-3^g Y_u^i$ where $Y_u^i=T^u(z+i)$, using $i$ also for the offset of member $i$. The value $R$ is an ordinary integer determined by the history at $u$. Indeed the remaining common input, with odd coefficient $3^{J_u^i}$ or $3^{J_u^j}$, cancels. Use any common positive lift in computing this difference.

Outside conditional probability $O_A(r^{-A})$ for each $A$, at every $u\in[S,t]$ we have, for all members and pairs,
$$
 \begin{aligned}
 J_u^i&=(u-D)/\gamma-c(u-s_i)+O_A(1+\sqrt{(u-s_i)\ln r}),\\
 \log_2(2+|R|/3^g)&\le B+O_A(\log r).
 \end{aligned}                                                     \tag{7}
$$
For a single member at its prescribed passage the future parities are independent fair bits given the history, by the odd-slope bijection. This assertion is first used without the other members' prescriptions. Hoeffding's inequality on all subintervals from that date through $t$ bounds every centered count increment of length $v$ by $C_A\sqrt{v\ln r}$, with arbitrarily high polynomial probability. The same bound holds with all prescriptions by the marginal comparison in §2. The count at passage is $(s_i-D)/\gamma+O(1)$, proving the first line.

On these events all post-passage increments of $U$ have lower bound $\mu v/2-C_A\ln r$. The additive part $E_u^i=Y_u^i-2^{-U_u^i}(z+i)$ on a common lift is at most $s_i/2$ at the first passage by [the affine identity (6)](interval-information.md#2-finite-counting-at-a-contraction-record), since then $U$ is maximal. The increment bound applied to every suffix now gives $0\le E_u^i\le r^{C'_A}$. Subtracting the two affine formulas yields
$$
         |R|/3^g\le H2^{-U_u^i}+E_u^i+E_u^j/3^g
                 \le 2^B r^{C''_A}.
$$
This proves (7). For two groups it holds in each from its own last date, and between groups from the later date. The proof also shows that, conditional on a history at or after $S$ with the bounds on $U$ and $E$ just obtained, the offset bound persists through $t$ with the same type of high probability. Indeed the remaining bits are fair and we apply the increment estimate anew.

Let $C$ be the event that all labels of the group agree at $t$. Uniformly over the retained prescriptions,
$$
 \Pr(C\mid (s_i))\le C_0\exp\left(-\eta_0
                        \frac{(\Delta/l)^2}{1+|x_S|}\right)
                                      +O_A(r^{-A}).                 \tag{8}
$$
At $S$ the range of the counts is $c\Delta+O_A(1+\sqrt{\Delta\ln r})$. For $\Delta\ge l$ this is at least $c\Delta/2$ with the stated accuracy. Once the history at $S$ is exposed the signed gap of any chosen pair is a martingale with increments at most one in absolute value. Each next bit is fair in each marginal. The extreme counts must tie by $t$, of probability at most $\exp(-c'\Delta^2/N)$ by the maximal exponential bound, or zero if $N=0$. Use $N\le C m(1+|x_S|)$. For $\Delta<l$ enlarge $C_0$.

## 4. The last part of a group

We give the conditional estimate used at one or two different groups. Time remaining divided by $m$ will tend to $u>0$. Suppose at the common starting history each group has count range $O(l)$, all counts are $O(r)$, and the normalized offsets satisfy the bounds in §3 with the stated persistence. For two groups suppose every cross-group gap has absolute value at least $\eta m$ for fixed $\eta>0$. For a group with initial range $j$ define
$$
              K(j/l,u)=\operatorname{erfc}\left(\frac{j}{l\sqrt u}\right),
 \qquad \operatorname{erfc}(x)=\frac2{\sqrt\pi}\int_x^\infty e^{-v^2}\,dv .
$$
Then the probability of agreement of all labels **within** each group by the deadline is
$$
     K(j/l,u)+o(1)\quad\text{or}\quad
     K(j_1/l,u)K(j_2/l,u)+o(1),                                    \tag{9}
$$
respectively. The errors are uniform for bounded scaled ranges and $u$ in a compact subset of $(0,\infty)$. No independence of the physical bits between paths is being assumed.

### 4.1. Two stopped count differences

In each group pick the two initial extremes, breaking ties deterministically. Follow the signed gap until it hits zero. After this first hit extend the gap from zero by fresh independent steps of probabilities $1/4,1/2,1/4$ on $-1,0,1$, also independent between the extensions. Keep the original physical paths for all other uses.

Here are the inputs to the martingale limit. For a pair of the original paths, let $A_k$ be the indicator of different next input bits, determined by the past. The fresh common bit acts bijectively on each next parity, so this indicator is predictable. With $G_k$ the signed count gap, SP (1) gives
$$
  \max_{h\le N}\left|\sum_{k<h}(2A_k-{\bf1}_{G_k\ne0})\right|
                                                   =o_{\Pr}(m)      \tag{10}
$$
on any remaining horizon $N\sim um$. Indeed after conditioning the two starting positions are $3^{a_i}z'+b_i$ with $a_i$ the counts, $z'$ fair, and fixed offsets. Their count gap is polynomial in $N$. SP is uniform in those offsets. For a fixed finite set of paths take the union bound.

Before a hit, the conditional variance of each gap increment is $A_k$. After extension it is $1/2$. By (10) the cumulative predictable variances are $h/2+o_{\Pr}(m)$ uniformly in $h\le N$. For the cross term, the conditional product of two centered parity bits on different paths has mean $(1-2A_k)/4$. Each cross-group gap stays nonzero with probability $1-o(1)$ by the bounded martingale increments and the initial separation. Applying (10) to the four cross pairs up to the earlier hit gives cumulative covariance $o_{\Pr}(m)$, uniformly. After that hit the cross term vanishes by construction.

Consequently the extended gaps minus their initial values, divided by $l=\sqrt m$ on the time scale $m$, converge jointly to independent Brownian motions of variance rate $1/2$. One may see the martingale limit directly. For a fixed linear combination of increments over finitely many disjoint time intervals, the scaled differences $D_k$ are bounded by $C/\sqrt m$ and the sum of their conditional variances $v_k$ tends in probability to the corresponding deterministic variance. The expectations of $\exp(i\sum D_k+\frac12\sum v_k)$ tend to 1 by telescoping the conditional Taylor expansions, with total error $O(m^{-1/2})$ and uniformly bounded moduli. This gives the joint Gaussian finite-dimensional laws. The fourth moment of a sum over $h$ successive unscaled differences is $O(h^2)$ by the bounded-increment exponential inequality, giving tightness for the linear interpolations.

Pass to a subsequence with converging initial scaled ranges. Hitting zero is tested by the minimum of the extended signed path, since jumps cannot skip zero. Brownian minima have continuous distributions for positive time, including at zero for a path starting at zero. Reflection gives the probabilities in (9) for **count ties of the chosen extremes**. The same argument applies at any fixed slightly earlier positive scaled time.

### 4.2. From a tie to agreement of the entire group

At a count tie the two positions differ by an ordinary integer $R$ with $\log_2(2+|R|)=O(B+\log r)$ except on the exceptional event of §3. The bound at the tie itself can be tested on the revealed history. With $\epsilon m$ or more steps left, the conditional chance of failure to agree by the deadline is
$$
               O\left(\frac{B+\log r}{\sqrt{\epsilon m}}\right)=o(1)
$$
for fixed $\epsilon>0$. Indeed the common future input of one path is Haar, and we may require synchronization of the whole consecutive block of $|R|+1$ from the lesser translate, by SY (1). If $R=0$ the labels already agree. This argument applies at a stopping time, without conditioning on any later good event.

When the initial extremes tie, each intermediate member must have tied with one of them by that date. Until either tie the two strict comparisons would have persisted, since a signed gap cannot skip zero. This also covers any initial ties. Use the preceding estimate at the first tie of each relevant pair, and take a union bound over the fixed group. Agreement implies a tie of the extremes by the deadline. Conversely a tie of the extremes by $\epsilon m$ steps before the deadline gives agreement except with probability $o(1)$. Use the same two bounds jointly for two groups. Letting $\epsilon$ decrease to zero proves (9), with uniformity by the subsequence argument.


## 5. Integrating close groups of dates

For a group put
$$
     x=(s_1-n)/m,\qquad h_i=(s_i-s_1)/l,\quad h_1=0,\qquad
                      w=\max h_i-\min h_i .
$$
Uniformly on compact sets with $x<a$, the conditional probability of agreement is
$$
              \operatorname{erfc}\left(\frac{c w}{\sqrt{a-x}}\right)
                                 +o(1).                            \tag{11}
$$
Indeed (7) gives $j/l=c w+o(1)$ at $S$, and $(t-S)/m=a-x+o(1)$. Apply (9). Offsets with coinciding dates cause no difficulty, including range zero.

For two such groups, restrict first to compact sets where the two $x$ coordinates are bounded away from each other and from $a$ on its left. Then the conditional probability of the two agreements is the **product** of the two expressions in (11), up to $o(1)$. To justify this, let $S<S'$ be the last dates of the earlier and later groups. Expose both groups at $S'$. Their cross-count differences have absolute values $\gg m$ with probability $1-o(1)$ by (7) and the separation of the centers. The later group's range divided by $l$ is its prescribed $cw'+o(1)$. The earlier group's range divided by $l$ is tight. Indeed at $S$ it was bounded on this scale outside a negligible event, and the additional $O(m)$ steps have tight increments after centering and dividing by $l$ under the earlier prescription alone, by the martingale variance bound. This tightness persists under both prescriptions by §2, item 3.

Truncate the earlier scaled range at a large constant. Conditional on the history at $S'$, (9) now makes the joint probability equal, up to $o(1)$, to the probability for the earlier group alone from this history multiplied by the deterministic factor in (11) for the later group. Here the single-group assertion in (9) is used at the same history as the two-group assertion, so even ties before $S'$ are allowed. Remove the truncation by tightness and average. The earlier marginal changes by $o(1)$ when the later prescription is dropped, again by §2, item 3. We can thus apply (11) to it at its own starting date $S$. This proves the product assertion.

### 5.1. Bounds for the discarded ranges

Multiplying the independent date measures by $l^{b-1}$ gives, in the variables $(x,h_2,\ldots,h_b)$, local weak convergence on $x<a$ to
$$
                         f(x)^b\,dx\,dh_2\cdots dh_b .               \tag{12}
$$
In fact use the normal limit on the first date and (6) on each relative interval, uniformly in the first date. Here $m/l=l$. Products give the assertion for two groups. The restrictions in §2 change the scaled integrals by $o(1)$, since $P$ can be chosen arbitrarily large.

For control outside compact sets one can use the first inequality of (6) on the **largest** date $S$ and the bound $C/m$ on all others. In the boxes $j\le |x_S|<j+1$ and $k\le\Delta/l<k+1$, where $j,k$ are nonnegative integers, the scaled date mass is bounded by
$$
                           C_b e^{-\eta' j^2}(1+k)^{b-1}.
$$
There are at most $2m+2$ choices of $S$, at most $b$ choices of its index, and at most $1+(k+1)l$ choices for each other date. Multiplication by (8) supplies $\exp(-\eta' k^2/(2+j))$ up to a constant. The errors $O_A(r^{-A})$ contribute $o(1)$ using the total unscaled mass at most 1. For two groups the conditional probability of simultaneous agreement is at most the geometric mean of its marginals. Each satisfies (8) with negligible errors by §2. The same summable majorants with decreased exponents apply to their product.

It follows that we may restrict to bounded coordinates, then discard arbitrarily small neighborhoods of $x=a$ and, for the product assertion, of $x=x'$. On a bounded box the scaled masses of these strips are $O(\epsilon+1/m)$ for strip width $\epsilon$ by the point bound in (6). The upper endpoint for the retained groups is $(t-n)/m=a+o(1)$. This justifies passage to the integrals without a claim of asymptotic independence at exactly equal centers.

### 5.2. Moments

For a fixed translation the probability that all $b$ sampled labels agree is $\sum_j p_j^b$. Two groups sampled independently conditional on that translation give its square. By (11), (12) and the preceding estimates, the first moment after scaling tends to
$$
   \int_{-\infty}^a f(x)^b
       \int_{\mathbb R^{b-1}}\operatorname{erfc}
                    \left(\frac{c w}{\sqrt{a-x}}\right)\,dh_2\cdots dh_b\,dx ,
$$
and the second moment tends to the square of this integral. The volume of $w\le z$ in these coordinates is $b z^{b-1}$ for $z>0$. If the pinned coordinate is the minimum this contributes $z^{b-1}$. For each of the other minima integrate its location from $-z$ to 0 and allow length $z$ to each free coordinate. Thus the inner integral, by the Gaussian integral for $\operatorname{erfc}$ and Tonelli, is
$$
                 \frac{b\Gamma(b/2)}{\sqrt\pi}
                          \left(\frac{\sqrt{a-x}}c\right)^{b-1}.
$$
This proves (3). In particular the use of the two groups gives a vanishing variance at the scale of the main term.

## 6. The law and the list curve

The $(b-1)$st moment of $W$ equals $2\Gamma((b+2)/2)/\sqrt\pi=b\Gamma(b/2)/\sqrt\pi$. Hence (3) gives precisely the positive integer moments of (2). Since $f(x)\sqrt{(a-x)_+}$ is bounded, $V_a$ has finite exponential moments of all orders. Its law is determined by its moments. Every subsequence has a further subsequence along which all the moments converge almost surely, by (3) and diagonal extraction. On that subsequence tightness and passage of each moment to a weak limit follow from the next higher moment. This proves Theorem 1.

For $v>0$, there is no atom at $v$ and
$$
 \frac1l\,\#\{j: l p_j>v\}=\int_{(v,\infty)}\frac{d\nu_z(y)}y,
 \qquad
       \sum_{j:\,l p_j>v}p_j=\nu_z((v,\infty)).
$$
Both converge in probability to the corresponding expressions under (2). The first limit is strictly decreasing and continuous for $v>0$, with limit zero at infinity. At $v\downarrow0$ it increases to infinity because $\mathbb E(1/W)$ is positive and finite and $\int_{-\infty}^a (a-x)^{-1/2}\,dx=\infty$. Sandwich the first $K$ classes between two thresholds near the solution to obtain (4). For $K/l\to0$ let the threshold tend to infinity, or use Cauchy–Schwarz and (3). For $K/l\to\infty$ let it tend to zero for the lower bound. The upper bound for $\log K=o(m)$ is [Interval information (4)](interval-information.md) applied on a positive lift. This proves Corollary 2, since the covered mass is bounded by one.

### 6.1. Integer and prefix readings

Equality of $T^t(z+i)$ and $T^t(z+j)$ with different counts imposes at most one $z$ on each fixed binary cylinder of length $t$, by the unequal slopes. Hence it has Haar probability zero, including given any fixed finite low bits. Alternatively take a positive integer translation in each cylinder, large enough that the different counts give disjoint ranges, by adding a sufficiently large multiple of $2^t$ as in [Interval information §5](interval-information.md#5-an-adverse-translation).

For $H=2^r$ and the first $r$ bits of $z$ all zero this gives the counted partition of the $2^r$ completions of a common high prefix with independent remaining low bits of the prefix. More generally the choice $d=\lfloor n-m\ln r\rfloor$ leaves only $t-d=O(\sqrt r\ln r)$ fair bits. The estimates are statements about a distribution on translations. The adverse translations in the companion result prevent replacing this distribution by a uniform guarantee at the smaller list scale.


## 7. Shifts and the spectrum at a finite date

Return to unconditioned Haar translation. Write
$$
 P_t(k)=\Pr(T^t z=T^t(z+k)),\qquad k\in\mathbb Z .
$$
By §6.1 we may include equality of counts. The function is positive definite since each finite equality matrix of labels is a Gram matrix and Haar is translation invariant. Write $\sigma_t$ for the probability measure with these Fourier coefficients on $\mathbb R/\mathbb Z$. In [post 220](https://rstation.ai/r/collatz/posts/220) the corresponding symbols are $p_t^{(3,1)}$ and its Bochner measure. For every fixed $k$, $P_t(k)\to1$, for instance by SY (1). Thus the limiting measure is the point mass at zero. The [uniform pair absorption theorem of Leen](https://doi.org/10.5281/zenodo.23268751) already gives $1-P_t(k)\ll\sqrt{(1+\ln(1+|k|))/t}$ for $t\ge1$. Our scale (1) lies outside the range where this last upper bound tends to zero for shifts of order $H$.

**Corollary 3.** Under (1), for every fixed $v>0$ and every fixed $0\le u<w$,
$$
 \begin{aligned}
 \sigma_t\{\theta:\|\theta\|_{\mathbb R/\mathbb Z}\le v/H\}
           &\sim C_2(a)r^{-1/4},\\
 \frac1{(w-u)H}\sum_{uH<k\le wH}P_t(k)&\sim C_2(a)r^{-1/4}.
 \end{aligned}                                                      \tag{13}
$$
In particular there is a sharp growing-shift average at the nominal date itself, where $a=0$.

Indeed define $e(y)=\exp(2\pi i y)$ and $F_L(\theta)=|L^{-1}\sum_{j<L,\ j\ge0}e(j\theta)|^2$. Then
$$
 \int F_L\,d\sigma_t=
       \frac1{L^2}\sum_{|k|<L}(L-|k|)P_t(k)
         =\mathbb E_z\sum_j p_j(z,L,t)^2,                           \tag{14}
$$
with interval length $L$. For $\log_2 L=r+O(\log r)$ the time still meets (1) with the same limit, so the integral is asymptotic to $C_2(a)/l$. Taking $L=\lfloor H/r^2\rfloor$ gives the upper bound for the first assertion, since $F_L=1+o(1)$ inside the indicated arc. With $L=\lceil Hr^2\rceil$ the kernel is bounded by 1 everywhere and is $O_v(r^{-4})$ outside the arc. This proves the reverse inequality.

For the second assertion the function $Q(y)=\sum_{k\ge1}(y-k)_+ P_t(k)$ is convex and $2Q(L)+L=L^2\int F_L\,d\sigma_t$. Hence $l Q(Hx)/H^2\to C_2(a)x^2/2$ at every fixed $x>0$, by monotonicity between adjacent integer arguments. The right derivatives converge to $C_2(a)x$ by difference quotients on the two sides. Subtract at $w$ and $u$, using zero derivative at zero. This proves (13). No asymptotic for an individual moving shift follows from convexity alone.

### 7.1. Odd rational frequencies at a finite date

For comparison one has the following estimate away from zero, directly from [Integer clocks (34a)](../integer-clocks.md#102-a-uniform-comparison-of-the-full-law-after-a-fixed-cut). For each $A>0$ there is $\kappa_A>0$ such that, for $p=\lfloor r/8\rfloor\ge1$, $t\ge p$, odd $1<M\le H^{\kappa_A}$ and $b\not\equiv0\bmod M$,
$$
      \sigma_t\{\theta:\|\theta-b/M\|_{\mathbb R/\mathbb Z}
                        \le1/(2H)\}\ll_A (1+r)^{-A}.                \tag{15}
$$
In fact at **every** translation the partition into classes $C$ of equal counted labels obeys
$$
                    \sum_C\left|\sum_{i\in C} e(bi/M)\right|
                               \ll_A H(1+r)^{-A}.
$$
To see it on an arbitrary positive lift, test the classes with complex phases of modulus at most one to realize the sum. The phase at $x=z+i$ is a function of $(J_p(x),T^p x)$, since the remaining evolution gives the full label. Apply (34a) to each residue, multiply by its character and divide the sum by $M$. The unconditional terms cancel and the error is $O_A(Hp^{-A}+M2^p)$, uniformly in the location. Decrease $\kappa_A$ as needed. The integral of $F_H(\theta-b/M)$ is the expected sum of the squared class moduli divided by $H^2$. The kernel is bounded below by $4/\pi^2$ on the indicated arc, proving (15). This finite-time comparison does not require any claim about the limiting atomic classification.

