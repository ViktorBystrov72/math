# Information carried by a block in an additive digit process

21 December 2026 · Working manuscript

Let $X_1,\ldots,X_m$ be independent random variables with finite
alphabets, $Z=\sum_{i=1}^m F_i(X_i)$ in the ring of $a$-adic
integers for $a\ge2$, and $Z_h=Z\bmod a^h$. Write $P_h$ for
the law of $Z_h$ and use natural logarithms. For $h\ge0,d\ge1$
define
$$
             I_{h,d}=\ln P_h(Z_h)-\ln P_{h+d}(Z_{h+d}).
$$
This is the observed information in the new digits. In particular
$\mathbb E I_{h,d}=H(Z_{h+d})-H(Z_h)$.

**Lemma.** If $p_i$ is the law of $X_i$, then
$$
    \sum_{h\ge0}\operatorname{Var}(I_{h,d})
            \le d\sum_{i=1}^m\mathbb E(2-\ln p_i(X_i))^2.       \tag{1}
$$
The constant is inessential.

**Proof.** Let $q_{i,h}(x)=\Pr(X_i=x\mid Z_h)$ and put
$D_{i,h}=\ln(q_{i,h+d}(X_i)/q_{i,h}(X_i))$. With
$Z_{-i}=Z-F_i(X_i)$, independence and translation invariance
give
$$
                 I_{h,d}=I_{h,d}^{-i}+D_{i,h},
$$
where $I_{h,d}^{-i}$ is the information for $Z_{-i}$ with
its own marginal laws. Indeed Bayes' identity at each resolution
cancels the prior $p_i(X_i)$. Since $I_{h,d}^{-i}$ is measurable
in all variables except $X_i$, the variance inequality for
independent variables gives
$$
         \operatorname{Var}(I_{h,d})
             \le\sum_i\mathbb E\operatorname{Var}(I_{h,d}\mid X_{-i})
             \le\sum_i \mathbb E D_{i,h}^2.
$$

Here is a scalar bound for the last sum. For $0<x\le1$ let
$\varphi(x)=-x(2-\ln x)^2$, setting $\varphi(0)=0$ by continuity.
Its second derivative is $2(1-\ln x)/x$. For $0<y\le1$,
$0\le x\le1$,
$$
  x\ln^2(x/y)\le
     \varphi(x)-\varphi(y)-\varphi'(y)(x-y).                     \tag{2}
$$
For $x\le y$ the second derivative in $x$ on the left is
$2(1+\ln(x/y))/x\le\varphi''(x)$. At equality of the arguments
both sides and their first derivatives vanish. For $x\ge y$
integrate $\varphi''(u)$ against $x-u$ from $y$ to $x$.
Using $1-\ln u\ge1+\ln(x/u)$ gives the lower bound
$$
       2x\int_0^{\ln(x/y)}(1-e^{-v})(1+v)\,dv
           \ge 2x\int_0^{\ln(x/y)} v\,dv=x\ln^2(x/y).
$$

For the posterior martingale the linear term disappears in
conditional expectation. The term on the left, at
$x=q_{i,h+d}(z)$, $y=q_{i,h}(z)$, summed over $z$ and averaged,
is $\mathbb E D_{i,h}^2$. Terms with $y=0$ vanish almost surely.
Summing the increase of $\sum_z\mathbb E\varphi(q_{i,h}(z))$
over $h$ in the $d$ residue classes bounds the result by
$d\mathbb E(2-\ln p_i(X_i))^2$. This proves (1).


## Finite Syracuse sums beyond their native number of digits

Write $g_i$ for independent copies of a positive integer variable $g$
of finite mean, put $L_r=\sum_{i=1}^r g_i$ and
$$
             Y_r=\sum_{i=1}^r 3^{i-1}2^{-L_i}\quad\text{in }\mathbb Z_3.
$$
We use the convention that digit zero is the least significant one.
Group the gaps, starting at the first, in blocks of $b$ letters. Reveal
a tag $T$ of each block, a function of its letters which determines their
sum. The tags of the first $m$ blocks are denoted by $E_m$.
The main example is the sum itself. Assume
$$
             H(g_1,\ldots,g_b\mid T)>b\ln 3.                    \tag{3}
$$
If $H(g)>\ln3$, the example satisfies (3) for every sufficiently
large fixed $b$, since the entropy of a nonnegative integer of mean
$x$ is at most $\ln(1+x)+1$ by comparison with a geometric law.

**Proposition.** Under (3) there are $C<\infty$ and $\lambda>0$
depending only on the tagged block law such that, for $r=bm$,
$u\ge0$ and $d\ge1$, one has
$$
 \begin{split}
 d\ln 3-H(Y_r\bmod3^{r+u+d}\mid E_m,Y_r\bmod3^{r+u})
      &\le C d\left(\frac{u+d}{r+u+d}\right)^\lambda,\\
 \mathbb E\left\|P_{r,u,d}-U_{3^d}\right\|_{\rm TV}^2
      &\le \frac C2 d\left(\frac{u+d}{r+u+d}\right)^\lambda .
 \end{split}                                                       \tag{4}
$$
Here $P_{r,u,d}$ denotes the law of the next $d$ digits given
the displayed conditioning. In particular the digits immediately
above the first $r$ approach the uniform law, even in expected total
variation, in blocks of length $o(r^{\lambda/(1+\lambda)})$.
The same conclusions at every $r$ hold with just $L_r$ as tag,
provided $H(g)>\ln3$.

We use [Leen's single-digit product bound and decoding argument](https://doi.org/10.5281/zenodo.23268832).
The difference from a bound on the infinite series is that both
parts after a cut are finite and the total of each block can be known.

**Proof.** Let $p_{m,u}$ be the conditional law of the $b$ digits
ending at digit $bm+u$, given $E_m$ and all digits strictly before
the block. In cyclic order modulo $3^b$, put
$$
 k(m,u)=\mathbb E\max_{3\nmid \xi}|\widehat p_{m,u}(\xi)|^2,
                  \qquad e(m,u)=\mathbb E H(p_{m,u}).
$$
The hat denotes expectation of the character of frequency $\xi$.
For $1\le j<m$ we have
$$
             k(m,u)\le k(j,u)\,k(m-j,bj+u).                    \tag{5}
$$
Indeed split off the last $j$ blocks. The suffix contributes an
independent sum with multiplier $3^{b(m-j)}2^{-L_{b(m-j)}}$ once
the tags are known. Reveal the lower digits of the two contributions
separately. Their sum fixes the carry. A unit multiplier acts by
an affine permutation of the block once the lower digits are
fixed. The maximum squared modulus over primitive frequencies
for the convolution is at most the product of the maxima.
Removing the extra conditioning decreases its expectation by
convexity. Averaging the product factors it, since the maximum for
the second part is independent of the unit multiplier. This proves
(5), also with an empty part if $k(0,u)=1$.
In particular $k$ is nonincreasing when more blocks are put on
the left at fixed $u$, or on the right at fixed absolute position.

There is a fixed $D>1$ such that for every $m$ tending to infinity,
$$
 H(Y_{bm}\bmod3^{\lfloor Dbm\rfloor}\mid E_m)
             \ge mH(g_1,\ldots,g_b\mid T)-o(m).                 \tag{6}
$$
In fact $2^{L_r}Y_r$ is a positive integer below
$r3^r2^{L_r}$. It determines the word given $L_r$, since its
difference from $3^{r-1}$ has exact 2-adic valuation $g_r$ for
$r>1$. Divide after subtraction and repeat, using the total
at the last step. Take $D>1+(1+\mathbb E g)\ln2/\ln3$.
The discarded event $L_r>r(1+\mathbb E g)$ has probability $o(1)$
by the law of large numbers, and the loss of entropy is $o(r)$
because at a given total the number of words is at most $2^{L_r}$.
Indeed $L_r/r$ converges in $L^1$, so these random variables are
uniformly integrable. This proves (6).

Put $\Delta=H(g_1,\ldots,g_b\mid T)/b-\ln3>0$ and
$a=\Delta/(4\ln3)$. Subtracting the capacity of the first $bm$
digits from (6) leaves at least $(\Delta-o(1))bm$ in the remaining
positions. Omit the first $\lceil abm\rceil$ of these. For each
fixed congruence class modulo $b$ partition what remains into
consecutive $b$-digit blocks ending in that class, discarding at most
$b-1$ digits at each end. There remains entropy of at least
$\Delta bm/2$, by the chain rule, for large $m$. Thus in each
class some $w$ with $abm\le w<(D-1)bm$ satisfies
$e(m,w)\ge \Delta b/(2D)$. By compactness there exists
$\epsilon>0$ independent of $m$ for which $k(m,w)\le1-\epsilon$.
Indeed a positive proportion of the laws have entropy at least
$\Delta b/(4D)$. The modulus of a primitive character average can
equal one only for a point mass because the character is injective.

For each $u\ge0$ take $m=\lceil (u+u_0)/(ab)\rceil$, with $u_0$
large and fixed, and $j=\lceil Dm\rceil$. Choose $w$ in the class of
$u$. Put $(w-u)/b$ more blocks on the right, and enough on the
left to make $j$ in all. This is possible since $bj+u\ge bm+w$.
Thus $k(j,u)\le1-\epsilon$ with $bj\le C_1(u+1)$ for a fixed $C_1$.
For an arbitrary starting word, remove this many blocks from the
right whenever they fit, changing $u$ to $u+bj$. Each removal costs
a factor at most $1-\epsilon$ by (5) and increases $u+1$ by a factor
at most $1+C_1$. The final remaining length in gaps is at most
$C_1$ times the final value of $u+1$. Hence, with
$\lambda=-\ln(1-\epsilon)/(2\ln(1+C_1))$,
$$
             k(m,u)\ll\left(\frac{1+u}{bm+1+u}\right)^{2\lambda}.
                                                                    \tag{7}
$$

For a block law with masses $p_z$ on prefixes of $b-1$ digits
and last-digit laws $Q_z$, Parseval gives
$$
        \sum_{3\nmid\xi}|\widehat p(\xi)|^2
         =3^{b-1}\sum_z p_z^2\chi^2(Q_z\Vert U_3).
$$
The sum of $p_z\chi^2(Q_z\Vert U_3)$ is bounded by the square
root of twice the left side by Cauchy–Schwarz and $\chi^2\le2$.
Averaging and using (7) bounds the mean last-digit divergence by
$O_b(((u+1)/(bm+1+u))^\lambda)$. Relative entropy is bounded by
chi-square divergence. Sum over $d$ positions, then apply Pinsker's
inequality to obtain (4).

For $r=bm+i$, $0\le i<b$, put the $i$ ungrouped letters on the
left. Reveal them and the tags for the rest. The first $i$ terms
then contribute a translation and the remaining terms a scaled
copy of $Y_{bm}$ with a known unit after the $i$-digit shift.
The refined data include $L_r$. Removing the extra conditioning
increases entropy, proving the claim at arbitrary $r$, with the
finitely many $r<b$ covered by enlarging $C$. $\square$



## Random totals in chronological order

There is a much stronger conclusion if the sums are sampled once on
a chronological stream of independent blocks. In particular, neither
a geometric letter law nor a lower bound on a numerical bias is needed.

**Theorem.** Retain the assumptions of (3), with the same tag
function in every block. Start with the affine recursion
$$
          Z_0=0,\qquad Z_i=2^{-g_i}(1+3Z_{i-1})\in\mathbb Z_3 .
                                                                    \tag{8}
$$
The $g_i$ are read in chronological order. Group them in consecutive
blocks of size $b$ and let $\mathcal E$ be the infinite sequence of
tags. There are constants $\alpha,c>0$ such that for almost every
$\mathcal E$, for **all** sufficiently large $m$, the following
holds. Put $r=bm$ and $w=\lfloor m^\alpha\rfloor$. Conditional on
$\mathcal E$, denote by $P_z$ the law of digits $r-w,\ldots,r+w$
of $Z_r$ given $Z_r\bmod3^{r-w}=z$. Then
$$
     \mathbb E_{z\mid\mathcal E}\left\|P_z-U_{3^{2w+1}}\right\|_{\rm TV}
           \le \exp(-c\ln m\ln\ln m).                            \tag{9}
$$
The same conclusion holds with arbitrary initial values independent
of the word given the tags. They can vary with $m$. It even holds
if a sufficiently short initial power of the number of blocks
is fully exposed.

In particular a geometric gap law of parameter $\theta$ with
$H(g)>\ln 3$ works with the total alone as tag, whenever $b$ is
large enough. The entropy inequality in bits is
$H_2(\theta)>\theta\log_2 3$, or $0<\theta<0.60908976\ldots$,
where the endpoint denotes the unique root. Indeed the mean
gap is $1/\theta$ and the entropy is strictly decreasing in
$\theta$.

The conditioning and the order of the quantifiers matter.
Reversing the input in (8) recovers the finite sum $Y_r$. At any
single horizon one can reverse the independent blocks, reversing
also the tag function. Reversal at a *different* horizon generally
uses a different ordering of the environment. In particular (9)
does not imply the same eventual estimate with a common infinite
sequence of tags read from the least significant end of $Y_r$.
Nor does it give a summable estimate on the exceptional probabilities.
It leaves the absolute continuity question for the full untagged
series open in the range where that conclusion is not already known.

### Information at one scale

For a law $\nu$ on $\mathbb Z_3$, a length $d$ and a position $t\ge d-1$,
let $P$ denote the conditional law of the $d$ digits ending at $t$
given the digits strictly below those $d$. Put
$$
 V_{\nu,t,d}(\xi)=\mathbb E|\widehat P(\xi)|^2,\qquad
 K_{\nu,t,d}=\frac1F\sum_{3\nmid\xi} V_{\nu,t,d}(\xi),
                   \qquad F=2\cdot3^{d-1},                      \tag{10}
$$
on frequencies modulo $3^d$. We use the primitive energy in
[the comment on post 219](https://rstation.ai/r/collatz/posts/219#comment-_gEFLdPnpcleYmG8)
as in [Interior parity windows, §5](tilted-interior-windows.md).
For independent sums the $V$ at each frequency is at most the
product of the corresponding $V$'s, by the same proof as (5) before
taking the maximum. Multiplying the input by $3^a v$, where $v$
is a unit, replaces $t,\xi$ by $t-a,v\xi$ when $t-a\ge d-1$.
Other independent summands whose $V$ is not estimated can simply
be omitted from upper bounds, by conditioning on their full values.

Write $\nu_M$ for the random law of (8) after $M$ blocks starting
at zero, conditional on the tags in those blocks. Fix the constants
$D,a$ used after (6). There are constants $p_0>0,C_2<\infty$
such that for every large $M$, every $2\le d\le\sqrt M$ and every
residue class $q$ modulo $b$, one can choose a **deterministic**
integer $v\equiv q\bmod b$ with
$$
 \begin{gathered}
 abM\le v<(D-1)bM,\qquad
 \Pr\left\{K_{\nu_M,bM+v,d}\le C_2/d\right\}\ge p_0 .
 \end{gathered}                                                    \tag{11}
$$

Indeed the word can be recovered at the resolution in (6) using
the reversed order. The reversed tag function still satisfies (3).
Subtracting the capacity of the first $bM+\lceil abM\rceil$ digits
leaves mean entropy at least $\Delta bM/2$ for large $M$.
For $v$ uniform over the specified integers, independently of the
tags, the mean entropy of the $d$ digits ending at $bM+v$ given
the lower digits and a fixed realization of the tags, averaged
over the tags and $v$, is at least $c_0d$ for a fixed $c_0>0$
when $d\ge 2b$. This follows from the chain rule since each digit
away from the two ends is counted at least $\lfloor d/b\rfloor$
times. Removing $O(d)$ digits at the ends costs $O(d)$ in the
single-digit entropy sum. A positive fraction of pairs of tags and
positions therefore have conditional block entropy at least $c_0d/2$.

Given the tags, (8) is a sum of independent contributions, one
per block, with all their multipliers known. Each alphabet is
finite since the total of the block is known. The expectation of
the right side of (1) is $O(dM)$. In fact for the conditional
probability $p_T(W)$ of a word $W$ given its tag,
$-\ln p_T(W)\le-\ln\Pr(W)$. Finite mean of a positive integer
variable implies a finite second moment of its information:
$\sum_j p_j^{3/4}\le (\sum_j j p_j)^{3/4}(\sum_j j^{-3})^{1/4}$
and $x\ln^2 x\ll x^{3/4}$. Thus the average over the displayed
pairs of the conditional variance of the observed information
is $O(d)$. A positive fraction has both the entropy lower bound
and variance at most $C_3d$ with $C_3$ fixed and sufficiently large.

For each such pair Chebyshev bounds the probability that the
realized information is below $c_0d/4$ by $O(1/d)$. The expected
mass of the realized block, conditioning on its lower digits, is
therefore at most $e^{-c_0d/4}+O(1/d)$. By Parseval over **all**
frequencies this bounds $K$ up to a factor $3^d/F=3/2$.
Averaging out the choice of position proves (11). Small $d<2b$
can be covered by enlarging $C_2$.

### Independent intervals and rotations

Take a large dyadic $n$ and consider all $n\le m<2n$. We prove
a simultaneous bound for endpoints $bm+u$ when
$|u|\le(2n)^\alpha$. We will take $\alpha<1/4$ small enough.
Take
$$
             d=\lfloor c_4\ln n\rfloor
             \quad\text{with}\quad 0<c_4<1/(8\ln3).
$$
First fix $u$. For each $M$ in a geometric list between $\sqrt n$
and $n/(2D+4)$, use (11) with $q\equiv u\bmod b$ and place
the selected $M$ blocks just after block $l=(v-u)/b$.
Thus $aM/2\le l$ and $l+M\le(D+1)M$ for large $n$.
For example one can take the integers
$\lceil \sqrt n\,A^j\rceil$ in this range with a fixed
$A>8(D+1)/a+2$. There are at least $c_5\ln n$ such intervals.
They all lie in the first $n$ blocks, and any two consecutive ones
are separated by at least $c_6\sqrt n$ free blocks. The contribution
from each to $Z_{bm}$, after the outer shift, has just the required
local terminal position
$$
                bm+u-b(m-l-M)=bM+v.                            \tag{12}
$$
The events in (11) depend only on their respective interval tags.
They are independent, so except with probability $O(n^{-c_7})$
at least $c_8\ln n$ intervals are successful, with $c_7,c_8>0$
independent of $u,n,\alpha$ in the indicated range. This follows
from the exponential bound for a sum of independent indicators.

Condition on the tags in the selected intervals, leaving the
separating gaps of blocks free. At the level of laws for fully
specified tags, the vectors $V$ of the successful intervals are
multiplied coordinate by coordinate after rotation by the outer
unit multipliers $2^{-L_{\rm out}}$. Here $L_{\rm out}$ is the
sum of all gaps strictly after that interval, up to the horizon.
More precisely the rotated product is an **upper bound** on the
vector for the full law. The sum over primitive frequencies of
this product does not depend on a common rotation, and therefore
does not depend on $m$ in this range.

The maximum probability of any given rotation generated by
$c_6\sqrt n$ or more consecutive free blocks is at most $C_9/F$.
For the verification, take two values in the support of $g$ with
positive probabilities and difference $h_0\ne0$, available by (3).
If $\phi$ is the characteristic function with period one, then
$|\phi(x)|\le\exp(-c_9\|h_0x\|_{\mathbb R/\mathbb Z}^2)$
by expanding its squared modulus. Fourier inversion on
$\mathbb Z/F\mathbb Z$ for $N\gg\sqrt n$ letters bounds each
residue probability by
$$
       \frac1F\sum_{j=0}^{F-1}
       \exp(-c_9 N\|h_0j/F\|_{\mathbb R/\mathbb Z}^2)
            \ll_{h_0} F^{-1}
$$
since $F^2=o(\sqrt n)$. The order of $2$ modulo $3^d$ is $F$,
by $v_3(4^{3^k}-1)=k+1$. Sums of letters are determined by the
free tags, so this calculation averages only the rotations.

If there are $s$ successful intervals, summing their product
bound over primitive frequencies and averaging over free tags
gives at most
$$
                       F(C_{10}/d)^s .                         \tag{13}
$$
Indeed the common final rotation can be suppressed. The successive
relative rotations between successful intervals use disjoint
sets of free blocks. Integrate first the rotation acting on the
earliest successful interval alone, then the next one, and so on.
Each average costs at most $C_9$ times the mean in (10), and the
last sum is bounded by $F C_2/d$. This proves (13).

For $s\ge c_8\ln n$ this is at most
$\exp(-c_{11}\ln n\ln\ln n)$ for large $n$. Markov's inequality
bounds the probability of exceeding the square root of this bound
by that same square root. Choose $\alpha<\min(1/4,c_7/2)$.
The union bound over $u$ and summation over dyadic $n$ now give,
almost surely for all large dyadic $n$, a simultaneous estimate
$\exp(-c_{12}\ln n\ln\ln n)$ for the sum of the $V$'s over
primitive frequencies at each required endpoint. No union bound
over $m$ is needed, by (12) and the common rotation observation.

The last-digit Cauchy–Schwarz bound after (7) costs only a square
root of twice this sum, independently of $d$. Sum the resulting
mean relative entropy bounds over the $2w+1$ digits in (9).
Pinsker's inequality proves (9), with a smaller positive $c$.
The discarded initial part can include any initial values and
the full data in the first $m^{1/3}$ blocks, since each selected
interval starts after that point for large $n$. All bounds on
the remaining products are independent of those values. $\square$
