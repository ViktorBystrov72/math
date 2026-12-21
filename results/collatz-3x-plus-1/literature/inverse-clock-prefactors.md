# Prefactors for the shortest Collatz paths and the least preimage errors

21 December 2026 · Research manuscript

The number of ternary roots with a short inverse path has a simple
upper bound, the number of ways to choose the odd positions. Near
and above the critical **odd fraction** $\log_3 2$ the true number
is a positive fraction of this bound. We give the fraction and its
expansion to each fixed order. The result includes a short interval
of negative logarithmic drift. On that side it also gives the
number of small errors of the largest positive preimage under
$F(x)=3x+2^{\nu_2(x)}$. At zero drift a factor coming from a
centered random walk changes the order of the second count.

The input on coincidences is [Biased Collatz mergers,
Theorem 2, (6)](biased-waits.md), abbreviated BW. For the centered
walk we use [Critical inverse phases, Lemma 5](critical-inverse-phases.md),
abbreviated CI. The exponential-scale comparison is in
[The spectrum of fast inverse paths](inverse-clock-spectrum.md),
abbreviated ICS. The proof below does not require the worst-root
theorem or an estimate for mixtures of tilted laws.

## 1. Notation and the two counts

Write $T(x)=x/2$ for even integers, $T(x)=(3x+1)/2$ for odd
integers. The ordinary map skips the division on the odd step,
so $t$ shortcuts with $d$ odd steps take $t+d$ ordinary steps.
For a bit word $w$ in forward order and its odd positions
$1\le i_1<\cdots<i_d\le t$ put
$$
 J(w)=d,\qquad c(w)=\sum_{a=1}^d3^{d-a}2^{i_a-1},\qquad
 D(w)=i_d\quad(d>0).                                             \tag{1}
$$
The notation $D$ ignores trailing zeroes. In particular
$2^tT^t x=3^d x+c(w)=F^d(x)$ on the word. Positive roots prime
to three admitting such a path are exactly the class
$z=c(w)2^{-t}\bmod3^d$, by odd inversion as in ICS (1)–(3).
The source is $(2^t z-c(w))/3^d$. Every lift is positive, since
in reverse the steps are doublings or integral divisions of
$2z-1$ by three. The extra condition on this source modulo three
uses one more trit. Distinct words at common $t,d$ have distinct
constants, by reading the odd positions by valuation at two.

Let $P_d=2\cdot3^{d-1}$, $d\ge1$. Let $A_d(z)$ and $C_d(z)$
be the minimum shortcut times with $d$ odd inputs to a unit $z$,
with the initial integer arbitrary or also a unit, respectively.
A unit means prime to three. The costs depend only on the root
modulo $3^d$ and $3^{d+1}$ respectively. Put
$$
 N(t,d)=\#\{z\bmod3^d:A_d(z)\le t\},\qquad
 N_U(t,d)=\#\{z\bmod3^{d+1}:C_d(z)\le t\},                        \tag{2}
$$
using unit classes. Initial halvings can pad any such path to
time $t$ while preserving the unit condition. The other count is
over actual positive integers,
$$
 \begin{split}
 E_d(x)&=F^d(x)-3^d\max\{y\ge1:F^d(y)=F^d(x)\},\\
 H_d(v)&=\#\{0\le i<P_d:E_d(2^{b+i}n)<v\},                       \tag{3}
 \end{split}
$$
for any $n>0,b\ge0$. All estimates for (3) are uniform in them.
Write $\gamma=\log_2 3$, $p_0=1/\gamma$, $\lambda=-\ln(1-p_0)$,
$s_0=\lambda/\ln2$. Use natural logarithms except where marked.

Choose a sufficiently small absolute $\eta>0$ as in BW, reducing
it so that $p_0-\eta>p_*$ for the entropy threshold
$H(p_*)=p_*\ln3$. Here $H(p)=-p\ln p-(1-p)\ln(1-p)$.
No explicit width is supplied. On
$$
                             p_0-\eta<p<1                         \tag{4}
$$
we define three positive smooth functions $a,a_1,a_2$ in §2.
In the part $p<p_0$ of (4) let $B$ be the convergent real sum
$$
 B=\sum_{j\ge1}3^{j-1}2^{-L_j},\qquad
                       U(p,u)=\Pr_p(B<u),                        \tag{5}
$$
where $L_j$ is the position of the $j$th one in a fresh iid
Bernoulli word of parameter $p$, starting at position one.

**Theorem 1.** Write $p=d/t$. Uniformly on compact subintervals
of (4),
$$
 \begin{split}
 \frac{N(t,d)}{\binom td}
    &=a(p)-\frac{p(1-p)}{2(t-1)}a''(p)+O(t^{-2}),\\
 \frac{N_U(t,d)}{\binom td}
    &=a_U(p)-\frac{p(1-p)}{2(t-1)}a_U''(p)+O(t^{-2}),\qquad
       a_U=a_1+a_2 .                                              \tag{6}
 \end{split}
$$
Uniformly on compact subintervals of $p_0-\eta<p<p_0$ and
$1/2\le u\le1$, one has
$$
 \frac{H_d(2^t u)}{\binom td}
  =a(p)U(p,u)-\frac{p(1-p)}{2(t-1)}
                  \partial_p^2(a(p)U(p,u))+O(t^{-2}).            \tag{7}
$$
In particular the leading factors here are positive. The
functions in (7) are smooth in $p$, including at fixed endpoints
of the $u$ interval. For each integer $J\ge1$ any of the right
sides with leading factor $h(p)$ can be written
$$
     \sum_{i=0}^{2J-1}\frac{h^{(i)}(p)}{i!} m_i + O_J(t^{-J}),
   \qquad m_0=1,\quad m_1=0,
$$
$$
       (t-i)m_{i+1}=-i\big((1-2p)m_i+p(1-p)m_{i-1}\big).          \tag{8}
$$
Results for the centered range and moments are below.

## 2. Equivalence of parity strings

For an infinite bit sequence $X$ write $X|_j$ for its prefix
of length $j$. Call $X,Y$ equivalent at $j$ when they have
the same tail after $j$, equal counts through $j$ and
$$
           \Delta(X,Y)=\frac{c(X|_j)-c(Y|_j)}{3^{J(X|_j)}}
                              \in\mathbb Z .                      \tag{9}
$$
This says that an integer with the first word and its shift
by $\Delta$ can have equal states and counts by $j$. The
formal test suffices here. Equivalence persists at every
larger time with the same difference by (1). If the last
differing bit is at $l\le j$, equivalence already holds at
$l$, by canceling the common suffix. We use the increasing
union of these equivalence relations. Each class has a total
order by the sign of $\Delta$, by injectivity in (1).

**Lemma 2.** For independent bits of parameter $p$ in (4),
$$
 \Pr_p\{\text{some equivalent string differs at a position }
                   \ge k\}\le C\exp(-c\ln^2(k+1)).              \tag{10}
$$
Constants can be chosen on each compact subinterval of (4).
In particular almost surely the equivalence class is finite.

**Proof.** Except on a set of probability $O(e^{-c k^{1/3}})$
there are at most $k^{1/3}$ leading zeroes in $X$, and every
prefix of length $l\ge k$ has at least $c_0 l$ ones for a
fixed $c_0>0$. This follows by a binomial deviation bound and
summation. Suppose that $l\ge k$ is the last difference.
Continue until just before the next common one. This exists
almost surely. Delete the leading zeroes on each side. Both
remaining words consist of $r\ge c_0 l$ successive gaps,
each gap now starting with a one and followed by zeroes as
in BW. The terminal residues in BW (3) agree, since the
deleted leading zeroes do not affect $c$ or the total time
measured from any odd position to the common end. The last
gaps differ. The other word's length exceeds the sampled
length by at most $k^{1/3}\le\sqrt r$ for large $k$.

The gaps from the first sampled one are independent geometric
variables of parameter $p$. Apply BW (6) for each $r\ge c_0 k$
and sum. This is an unconditional union bound, with no
conditioning on the position of the last difference.

For clarity about uniformity, use the first regularity rule
in BW (15), $E(l)=\epsilon(l+r^{2/3})$, throughout a fixed
compact interval here. The binomial deviation estimate and
the cost bound BW (8) are uniform. The lower bound by
$\ln^2(r+1)$ in BW §4.2 uses only the positive lower bound
on $p$. In BW (17),(19) the drift cost is $(1-\gamma p)_+$
times the remaining length. On $[3/5,p_0]$ the constants in
BW (21) may be fixed first, and then $\eta$ reduced as there.
Above $p_0$ the drift cost vanishes, so the same geometric
cuts work with the constants of the compact interval on that
side. The irregularity cost $O(e^{-c r^{2/3}})$ absorbs
the likelihood comparison in BW §5 on both intervals.
This gives (10). $\square$

Define $M_j$ to be the event that no equivalent word at $j$
has smaller $c$. Define $M_{j,u}$ for $u=1,2$ by excluding only
smaller words with $u+\Delta\ne0\bmod3$. These events decrease
with $j$. Write $M_\infty,M_{\infty,u}$ for their limits, and
$$
               a(p)=\Pr_p(M_\infty),\qquad
               a_u(p)=\Pr_p(M_{\infty,u}).                       \tag{11}
$$
We have $0<a(p)\le a_u(p)\le1$. In fact the minimum of each
finite class exists and is unique. If the set of minima were
null, all its images under exchanges of finite prefixes of
equal count would be null. They are countably many and cover
almost every sequence, a contradiction. Also $a(p)<1$ by
the words $001,100$ with constants 4 and 1.

All three finite probabilities in (11) at depth $k$ converge
together with every fixed derivative, with error
$O_j(e^{-c_j\ln^2(k+1)})$ for derivative order $j$.
Indeed successive differences are probabilities of cylinder
events bounded by (10). Differentiating any length-$k$
cylinder probability $j$ times costs at most $C_j(1+k)^j$
times that probability on a compact interval. Sum the
derivative bounds. This also proves smoothness.

## 3. Sampling without replacement

Write $\Pr_{t,d}$ for a uniform binary string of length $t$ with
$d$ ones, and $B_t^\leftarrow=c(X|_t)/2^t$. The following identities
hold even outside the range (4).
$$
 \begin{aligned}
  N(t,d)&=\binom td\Pr_{t,d}(M_t),\\
  N_U(t,d)&=\binom td\sum_{u=1}^2\Pr_{t,d}(M_{t,u}),\\
  0&\le\binom td\Pr_{t,d}(M_t,\ B_t^\leftarrow<u)
                      -H_d(2^t u)\le t-d
                        \qquad(0<u\le1,\ t\ge d).
 \end{aligned}                                                    \tag{12}
$$
For the first line group all constants modulo $3^d$ and retain
the least in each class. For the second line a pair consisting of
a word and a source class $v=1,2$ gives the target
$2^{-t}(c+3^d v)\bmod3^{d+1}$. At that target an alternative
word of the same lower class has source class $v+\Delta$,
which explains the marked test and counts each target once.

For the third line every constant below $2^t u$ is supported
within the first $t$ positions by (1). The least constant in
a class, when below that threshold, is thus the one selected
by $M_t$. The images $F^d(2^{b+i}n)$ run once over all unit
classes modulo $3^d$. Their valuations at two are at least
$d+b+i$. Each selected constant is realized at the corresponding
position if the valuation is at least $t$ by inversion from
the integer image divided by $2^t$, as in ICS §3. A smaller
realized error would also have been available as a formal
constant. This proves the stated inequalities. In particular
no divisibility of the image at the very first position is
assumed.

### 3.1. From a polynomial probability to the bridge

Set $k=\lfloor t^{1/6}\rfloor$. Any event on a specified
ordered list of $K\le 2k$ different bits has iid probability
$h_K(x)$ polynomial in the parameter $x$ of degree at most $K$.
To evaluate the probability under $\Pr_{t,d}$, apply the
linear functional sending $x^i$ to
$(d)_{\underline{i}}/(t)_{\underline{i}}$ for $i\le K$, using
falling factorials. This follows by expanding in monomials
of the distinct bits. Thus the Taylor polynomial at $p=d/t$
gives the exact answer
$$
                   \sum_{i=0}^K h_K^{(i)}(p)m_i/i!.              \tag{13}
$$
Here $m_i$ is the mean of the product of $i$ distinct
centered bits. Multiplying this product by the sum of all
centered bits, which vanishes, and using
$(X-p)^2=(1-2p)(X-p)+p(1-p)$ gives (8).
In particular $m_2=-p(1-p)/(t-1)$ and
$m_i=O_i(t^{-\lceil i/2\rceil})$ for fixed $i$.

Suppose that $h_K$ and all its fixed derivatives converge
to those of $h$ faster than every power of $t^{-1}$.
Then (13) gives (8). To check the remainder, the recursion
gives $|m_i|\le(C K/t)^{i/2}$ for $i\le K$, by induction with
an absolute $C$ large enough. On any compact parameter
interval the absolute Taylor coefficient of $h_K$ is at most
$(C' K)^i$ by expanding the product of the individual
Bernoulli probabilities around $p$. Thus terms $i\ge4J+2$
are bounded in total by $O_J(t^{-J})$ since
$K^{3/2}/\sqrt t=O(t^{-1/4})$. For the remaining fixed
orders use the first bound on $m_i$ and convergence of the
derivatives.

The law $\Pr_{t,d}$ is obtained from the iid law at $p=d/t$
by conditioning on an event of probability $\gg t^{-1/2}$
uniformly on compact parameter intervals. Consequently by (10)
we can replace $M_t$ by $M_k$, or make the marked replacement,
with error smaller than every inverse power of $t$.
Equations (11)–(13) now prove (6) and its expansion.

### 3.2. The second end for real errors

The reverse bits of the string give $B_t^\leftarrow$ by
truncating (5) to the first $t$ bit positions. In the negative
drift range of (7), denote the analogous forward sum from the
first $k$ bits of an independent sequence by $B^{[k]}$.
Uniformly on each compact subinterval, for some $\alpha>0$,
$$
  \mathbb E_p |B-B^{[k]}|^\alpha\ll e^{-ck},\qquad
  \sup_u \Pr_p\{|B^{[k]}-u|\le 2^{-\epsilon k}\}
                             \ll_\epsilon e^{-c_\epsilon k}
                                     \quad(\epsilon>0).           \tag{14}
$$
Indeed $\mathbb E(3^{X_1}/2)^\alpha<1$ for small $\alpha>0$
by negative mean log multiplier. Sum the $\alpha$th moments
of the omitted terms using $\alpha\le1$. For the second bound
expose all bits except the orders in mixed pairs within the
first $m=2\lfloor\min(\epsilon,1)k/4\rfloor$ bits. Use disjoint
consecutive pairs. All remaining orders are independent fair
choices. They have distinct contributions to the sum on the
grid of mesh $2^{-m}$. At the first different mixed pair
the difference has a strictly smaller valuation at three
than all subsequent differences, and the part after $m$
is fixed. Except with exponentially small probability there
are at least $c m$ mixed pairs by the binomial tail bound.
This proves (14), also for the real sum with an arbitrary
additional fixed number of bits after $k$.

Using small $\epsilon$ in (14), changing a truncation at $k$
to any later truncation, or to the infinite sum, changes the
strict threshold probability by $O(e^{-c' k})$, uniformly
in the threshold. In particular the real law is nonatomic.
The truncation probabilities converge with every fixed
$p$ derivative, by bounding the successive differences on
cylinder events exactly as after (11). For $u>0$,
$U(p,u)>0$ by taking sufficiently many leading zeroes
and a bounded independent remaining sum.

In (12) replace $M_t$ by $M_k$ and test the real offset using
only the last $k$ bits. By (10),(14) and conditioning the
error is smaller than every power of $t^{-1}$. In the iid
calculation the two ends are independent, so $h_K$ with
$K=2k$ has the asserted convergence to $a(p)U(p,u)$ with
all fixed derivatives. The $O(t)$ possible losses in (12)
are exponentially small relative to $\binom td$ here.
Equations (13)–(14) prove (7)–(8). $\square$

## 4. Weighted minima at and below the drift transition

The discrete transform of (12) removes the conditioning on
the total. Let $s>0$, $p=1-2^{-s}$, and define
$$
 \begin{aligned}
 L_d(s)&=(2^s-1)^d\sum_{z\bmod3^d}2^{-s A_d(z)},\\
 L_d^U(s)&=(2^s-1)^d\sum_{z\bmod3^{d+1}}2^{-s C_d(z)},\\
 W_d(s)&=(2^s-1)^d\sum_{0\le i<P_d} E_d(2^{b+i}n)^{-s},
 \qquad h_s(u)=\big(\max(1/2,u)^{-s}-1\big)_+ .                 \tag{15}
 \end{aligned}
$$
Again the first two sums use unit classes. Let $p$ belong
to (4). Then
$$
 L_d(s)=a(p)+O(e^{-c\ln^2(d+1)}),\qquad
 L_d^U(s)=a_U(p)+O(e^{-c\ln^2(d+1)}).                             \tag{16}
$$
For the preimage errors we have
$$
 W_d(s)=
  \begin{cases}
   p^{-1}a(p)\,\mathbb E_p h_s(B)+O(e^{-c\ln^2(d+1)})&s<s_0,\\
   C_0 d^{-1/2}+O(d^{-1}) &s=s_0 .
  \end{cases}                                                     \tag{17}
$$
Both leading coefficients are positive. The bound on $p$ is
needed in the first line. In the second, $p=p_0$. The
constants in (16) and the first line of (17) are locally
uniform in their stated parameter intervals.

To compare (16) with the normalization
$3^{-d}\sum(3^d 2^{-A_d})^s$ of
[The first three moments of the largest inverse slope](../slope-moments.md),
multiply $L_d(s)$ by $(3^{s-1}/(2^s-1))^d$.
For example the positive limit already known there for
$s=2$ is $a(3/4)$, the probability that no larger simultaneous
partner exists for the indicated random word. These moments
are distinct from the sum in [176 v1, (23)](https://rstation.ai/problems/collatz/papers/176/v1)
which weights the least positive odd representatives.

### 4.1. Stop immediately before a new one

Let $G_1,G_2,\ldots$ be the successive iid forward waiting
times through a one, $D_j=G_1+\cdots+G_j$, and $\tau=D_{d+1}-1$.
Writing $q=1-p$, we have
$$
     \Pr_p(\tau=t)=p^{d+1}q^{t-d}\binom td,\qquad
     \mathcal L(X|_t\mid\tau=t)=\Pr_{t,d}.                       \tag{18}
$$
Indeed there must be exactly $d$ ones and then the bit at
$t+1$ must be a one. Since $q=2^{-s}$, telescoping (12) gives
$$
     L_d(s)=\Pr_p(M_\tau),\qquad
          L_d^U(s)=\sum_{u=1}^2\Pr_p(M_{\tau,u}).                \tag{19}
$$
For example $q^A=p\sum_{t\ge A}q^t$, and
$(2^s-1)^d=(p/q)^d$. Since $\tau\ge d$, (10) proves (16).

For each unit residue $z\bmod3^d$ let $c_{\min}(z)$ be the
least formal constant (1) in the residue, allowing any last
position. These exist. At a common time $4d$ the integral gap
cover reaches every positive unit by gaps at most four with
initial padding, so $2^{4d}$ times the targets cover the
unit residues. The cover constants are at most $2^{4d}3^d$.
Thus all least constants have last position at most $6d+1$.
As in (12), at most $O(d)$ of them can be missed on the
actual period. Their individual weights are bounded by
$(3^d-2^d)^{-s}$. Consequently replacing the errors with
these constants in $W_d(s)$ costs $O(e^{-c_s d})$ since
$(2^s-1)/3^s<1$.

Use the identity
$$
    c^{-s}=\sum_{t\in\mathbb Z}2^{-s t}
                \int_{1/2}^1 s u^{-s-1}{\bf1}_{\{c<2^t u\}}\,du .
$$
The terms with $t<d$ vanish by (1). For the formal minima
the third line of (12) has equality without losses. Thus
$$
       W_d(s)=p^{-1}\mathbb E_p[
                  {\bf1}_{M_\tau} h_s(B_\tau^\leftarrow)]
                     +O(e^{-c_s d}).                            \tag{20}
$$
At this random time the real sum is particularly simple.
Let $(g_1,\ldots,g_d)=(G_{d+1},\ldots,G_2)$ in reverse order and
$S_j=\gamma j-(g_1+\cdots+g_j)$. Then
$$
                     B_\tau^\leftarrow
                           =\frac13\sum_{j=1}^d2^{S_j}.           \tag{21}
$$
Indeed the first odd position read backwards from $\tau$
is $G_{d+1}$, with the subsequent gaps as given. The leading
zeroes in forward time do not enter the sum.

If $s<s_0$, replace $M_\tau$ by $M_{D_l}$, $l=\lfloor d/3\rfloor$.
This costs $O(e^{-c\ln^2 d})$ by (10). Truncate (21) at $l$,
at exponentially small cost since $h_s$ is bounded and Lipschitz
and $\mathbb E_p 2^{\alpha(\gamma-g)}<1$ for small $\alpha>0$.
The resulting two variables are independent. Use (10) again
and restore the infinite sum. This proves the first line of
(17).

### 4.2. A centered survival calculation

At $s=s_0$ define $R_j=\gamma-S_j$, started at $\gamma$.
The increments have mean zero. Kill below zero and call the
survival event through $j$ steps $\mathcal D(j)$, with probability
$q_j(x)$ from height $x\ge0$. Write $V_+(x)$ for the
renewal function of the strict ascending heights of $S$,
including zero, with the convention of CI (21). The dual
one is $V_-$, and both vanish at negative arguments. We
will use
$$
 q_j(x)=\frac{\mathfrak c V_+(x)}{\sqrt{j+1}}
             +O((1+x)^2/(j+1)),\quad
 \mathfrak c=\frac1{\sqrt\pi}
   \exp\left(\sum_{i\ge1}
       \frac{\Pr(-S_i>0)-1/2}{i}\right)>0.                       \tag{22}
$$
Here and in the rest of the centered calculations the probability
without a subscript is at $p_0$. To see (22), use the positive
factor of the walk series as in CI (24), summing over heights.
At $x=0$ the generating function is $(1-z)^{-1/2}$ times the
exponential of the series in (22) with an extra $z^i$.
No nonempty increment sum vanishes. By Berry–Esseen the
coefficients of this latter series are $O(i^{-3/2})$.
The exponential also has coefficients $O((1+i)^{-3/2})$,
by the convolution bound for that sequence and the exponential
series. Convolution with the central binomial coefficients
divided by $4^j$ gives the desired $O((j+1)^{-1})$ error,
splitting at half time. For general $x$ split at the unique
minimum of $-S$. The resulting renewal kernel at time $i$
has mass at most $C(1+x)^2(1+i)^{-3/2}$ by ICS (20), and
total mass summed over $i$ equal to $V_+(x)$. The same
convolution proves (22).

Use the Doob law $\mathbb Q^+_x$ of this killed walk. Its
density through $j$ relative to the original steps is
${\bf1}_{\mathcal D(j)}V_+(R_j)/V_+(x)$ when started at $x$.
Consistency follows from harmonicity in CI Lemma 5.
The infinite sum $\sum_{i\ge1}2^{-R_i}$ is finite under this
law by ICS (20) and $V_+(y)=O(1+y)$. We claim
$$
 \mathbb E\left[h_{s_0}\left(\sum_{i=1}^d2^{-R_i}\right)\right]
  =\frac{\mathfrak c V_+(\gamma)}{\sqrt d}\,
       \mathbb E_{\mathbb Q^+_\gamma}
       h_{s_0}\left(\sum_{i\ge1}2^{-R_i}\right)+O(d^{-1}).         \tag{23}
$$
In the left side survival can be imposed, because a single
negative height makes the function vanish. Write $Z_j$ for the function evaluated on the sum through $j$, including
$Z_0=h_{s_0}(0)$. Telescope to obtain
$$
 Z_0 q_d(\gamma)+
 \sum_{j=1}^d\mathbb E[{\bf1}_{\mathcal D(j)}
                 (Z_j-Z_{j-1})q_{d-j}(R_j)] .
$$
On survival $|Z_j-Z_{j-1}|\ll2^{-R_j}$. With any fixed
power of $1+R_j$ added the absolute expected cost of that
difference is $O((j+1)^{-3/2})$ by ICS (20). For $j\le d/2$
use (22), replacing the leading denominator by $\sqrt d$
at added relative cost $O((1+j)/d)$. For $j>d/2$ use
$q_{d-j}(y)\ll(1+y)/\sqrt{1+d-j}$. The errors, including
extension of the main sum to infinity, are $O(d^{-1})$.
The leading term telescopes under $\mathbb Q^+_\gamma$,
giving (23).

The expectation on the right is positive. From a high
starting position $x$, the expected sum of $2^{-R_i}$ under
$\mathbb Q^+_x$ is $O(1/V_+(x))$. Indeed the expected
number of visits before killing to $[j,j+1)$ is bounded
by $C(1+j)^2$, uniformly in $x$. If $x>j+1$ first enter
$(-\infty,j+1]$, then use ICS (20) from that entry,
discarding a killed path. The same bound holds directly
if $x\le j+1$. Multiply by the Doob weight and sum over
$j\ge0$. Since $V_+(x)$ grows linearly, a sufficiently
large first gap, which has positive transformed probability,
followed by Markov's inequality gives a sum below $1/2$
with positive probability.

Finally replace $M_\tau$ in (20) by $M_{D_l}$ with
$l=\lfloor\sqrt d\rfloor$. Drop the last $l$ terms of
(21) at expected cost $O(d^{-1})$ in the function. This
follows from monotonicity and (23) at $d-l$ and $d$.
The remaining sum is independent of $M_{D_l}$.
Using (10) and $2^\gamma=3$ proves (17) with
$$
  C_0=\frac{a(p_0)}{p_0}\,\mathfrak c V_+(\gamma)
        \mathbb E_{\mathbb Q^+_\gamma}
              h_{s_0}\left(\sum_{i\ge1}2^{-R_i}\right)>0.          \tag{24}
$$

## 5. The full central window for (17)

Let $\sigma^2=\gamma(\gamma-1)$, the variance of a critical gap,
and take $s=s(d)$ with
$$
                     \xi=(s-s_0)(\ln2)\sigma\sqrt d .
$$
Uniformly for $\xi$ in any fixed compact real interval,
$$
 \sqrt d\, W_d(s)
   =C_0 e^{-\xi^2/2}\int_0^\infty y e^{-y^2/2-\xi y}\,dy+o(1).   \tag{25}
$$
The integral is the Laplace transform at $\xi$ of the endpoint
of a standard Brownian meander. Only a one-dimensional limit
is needed, which we prove here.

### 5.1. Survival with a terminal weight

For the centered walk of §4.2 put $Z_j=-S_j$ starting at zero.
Use $Z$ only for that walk in this section. For each fixed $x\ge0$,
uniformly for bounded $v$,
$$
 \begin{split}
 \sqrt n\,\mathbb E\left[
      e^{v Z_n/(\sigma\sqrt n)}\,
          {\bf1}_{\{\min_{i\le n}(x+Z_i)\ge0\}}\right]
     \longrightarrow
      \mathfrak c V_+(x)\int_0^\infty y e^{-y^2/2+v y}\,dy .        \tag{26}
 \end{split}
$$
The left side is $O(1+x)$ for all $x$ with constant depending
on the bound on $v$, for all sufficiently large $n$.

Here is the uniform bound first. Tilt one increment by
$\exp(v Z_1/(\sigma\sqrt n))$, normalizing to a probability.
The price over at most $n$ steps is bounded by the centered
exponential moment expansion. This family still has geometric
gaps and uniform overshoot and free maximum atom estimates,
with drift bounded by $D/\sqrt n$ for a fixed $D$. The same
facts hold for the reflected walk. For survival probability
$u_m(x)$ through $m\le n$, stopping at the first crossing
below zero or $m$ gives
$$
  \mathbb E[(x+Z_m){\bf1}_{\text{survival}}]
           \le x+C+(D/\sqrt n)\sum_{j<m}u_j(x)
$$
under the tilted law, with the expectation of the entire
height restricted to survival. Splitting at height
$\epsilon\sqrt m$ as in ICS (20), bound the low part by
$C(\epsilon+m^{-1/2})u_{\lfloor m/2\rfloor}(x)$.
For $m\le\delta n$, induction now gives
$u_m(x)\le A(1+x)/\sqrt{1+m}$. Indeed the part of the upper
estimate proportional to $A$ has relative cost
$O(\epsilon+m^{-1/2}+D\sqrt\delta/\epsilon)$, so take
$\epsilon$ small, then $\delta$ small, and treat bounded
$m$ by increasing $A$. For $\delta n<m\le n$ use survival
through $\lfloor\delta n\rfloor$. This proves the bound
in (26), and the bound (20) of ICS also follows under the
tilt up to length $n$ by splitting into thirds.

At $x=0$ take the positive factor of the free walk series as
in (22), keeping its exponential variable $u$. As a formal
power series in time $z$ it is
$$
 \sum_{n\ge0} z^n\mathbb E[
       e^{u Z_n/\sigma}{\bf1}_{\{\min_{i\le n}Z_i\ge0\}}]
    = Q(z)\exp\left(\sum_{j\ge1}\frac{u^j}{j!}F_j(z)\right),
 \qquad
 F_j(z)=\sum_{k\ge1}\frac{z^k}k
                \mathbb E[(Z_k/\sigma)^j{\bf1}_{\{Z_k>0\}}],
                                                                    \tag{27}
$$
where $Q(z)=\sum_{n\ge0} q_n(0)z^n$. The coefficient of $z^k$
in $F_j$ is asymptotic to $m_j^+ k^{j/2-1}$ by the central
limit theorem and bounded higher moments of the normalized
sums. Here $m_j^+=2^{j/2-1}\Gamma((j+1)/2)/\sqrt\pi$ is the
positive half of the normal moment integral.

For fixed $j$ extract the $u^j$ coefficient of (27) and
convolve the time coefficients. We use the elementary rule
that sequences asymptotic to $a n^{\alpha-1}$ and
$b n^{\beta-1}$ with positive exponents convolve to
$ab\,\mathrm B(\alpha,\beta)n^{\alpha+\beta-1}$, by the
Riemann sum with the two integrable ends truncated first.
Thus each factor supplies the gamma factor of its exponent
in the numerator and the combined exponent supplies the
denominator. The factor from $Q$ is
$\mathfrak c\Gamma(1/2)$ by (22), and
$$
 \frac{m_j^+\Gamma(j/2)}{j!}=\frac{2^{-j/2}}j,\qquad
             \exp\left(\sum_{j\ge1}\frac{2^{-j/2}u^j}j\right)
                           =(1-u/\sqrt2)^{-1}.
$$
After division by $q_n(0)$ the conditional moment of order
$j$ of $Z_n/(\sigma\sqrt n)$ therefore tends to
$$
 \frac{j!\sqrt\pi\,2^{-j/2}}{\Gamma((j+1)/2)}
                         =2^{j/2}\Gamma(1+j/2).
$$
These are the moments of the density $y e^{-y^2/2}$ on the
positive half-line. The exponential bound already proved,
also on larger compact $v$ intervals, justifies termwise
passage for the entire transform uniformly on compacts.
For fixed $x$ split at the minimum as in (22). The initial
displacement has magnitude at most $x$ and tends to have
weight one for each fixed split time. The tail is negligible
by the same $O_x((1+i)^{-3/2})$ renewal bound and the
uniform estimate just proved. This gives (26).

### 5.2. Tilting back

For $k\le d$ the ratio of the product laws of $k$ gaps at
$p$ and at $p_0$ is
$$
 \exp\left(k\psi(s)-\frac{\xi}{\sigma\sqrt d} Z_k\right),
 \quad \psi(s)=
       \ln\frac{2^s-1}{2^{s_0}-1}-(s-s_0)\ln3,\qquad
            d\psi(s)=-\xi^2/2+o(1).                             \tag{28}
$$
The last assertion follows by two derivatives or by
normalization of the centered exponential tilt. For $k/d\to1$
the survival probability at a fixed $x$, times $\sqrt d$,
therefore tends under the varying law to the right side of
(26) at $v=-\xi$ multiplied by $e^{-\xi^2/2}$, with an $o(1)$
error uniform on compact intervals of $\xi$.

Apply the telescoping argument of (23) under the new gap law.
For fixed $j$ the initial law tends to the critical one,
$h_s$ converges uniformly to $h_{s_0}$, and the remaining
survival probability has just been evaluated. For $j\le d/2$
after rescaling the summands are bounded by
$C(1+j)^{-3/2}$ using the tilted version of ICS (20).
For $j>d/2$ their total after rescaling is $O(d^{-1/2})$
by the two separate bounds for the initial kernel and
the remaining survival. This proves the analogue of (23)
with the asserted extra factor and an $o(d^{-1/2})$ error.
Finally the last $\lfloor\sqrt d\rfloor$ terms in the real
sum can again be omitted, since the unscaled cost of the
last such telescoping terms is $O(d^{-1})$ even without
the remaining survival factor. The same bound controls
paths killed for the first time during these last steps since
the killing probability at step $j$ is $O(j^{-3/2})$
by the bounded downward jump and the kernel estimate at
$j-1$. This restores the independence used after (23).
Together with (10) and continuity of $a$ it proves (25).

## 6. The profile at the bottom of the real range

Write $f=\gamma H(1/\gamma)$ in the rest of this paper.
There is a continuous function $\mathcal H(u,\phi)$ on
$(0,\infty)\times(\mathbb R/\mathbb Z)$, zero for $u\le1$
and strictly positive for every $u>1$, such that for absolute
$\delta>0$ and $C<\infty$,
$$
 d^{3/2} e^{-fd}H_d(3^d u)
       =\mathcal H(u,\{\gamma d\})+O((1+U)^C d^{-\delta})
              \qquad(0<u\le U,\ U\ge2).                         \tag{29}
$$
In particular this refines the boundary count in ICS (8).
We give a formula because the floor and both end laws matter
for this scale.

Fix $A=2+\log_2 U$. Use independent Doob walks
$$
        R^-_j=A+S_j,\qquad R^+_j=y-S'_j,\qquad y=A+v ,
$$
where $S,S'$ before the transforms are centered walks with
increments $\gamma-G$ at parameter $p_0$. The laws in this
order are $\mathbb Q^-_A$ with harmonic function $V_-$ and
$\mathbb Q^+_y$ with $V_+$. Write $\mathbb Q_{A,y}$ for
the product. At the first end the gaps give the forward
bit string for $M_\infty$. Define
$$
 \begin{split}
  \mathcal V&=2^{A-1}\left(
        \sum_{j\ge1}2^{-R^-_j}+\sum_{j\ge0}2^{-R^+_j}\right),\\
  \mathcal H(u,\phi)&=\frac{V_-(A)}{\sigma\sqrt{2\pi}}
     \sum_{\substack{v\in\phi+\mathbb Z\\v\ge-A}}
       e^{-\lambda v}V_+(A+v)
           \mathbb Q_{A,A+v}(M_\infty,\ \mathcal V<u).
 \end{split}                                                      \tag{30}
$$
The term at time zero occurs at the second end only.
The series defining $\mathcal V$ converge almost surely by
ICS (20). We prove (29) first for this choice of $A$ and
then show that the formula is independent of the allowed $U$.

### 6.1. Turning the small-error count into a bridge

It suffices to consider $u>1/2$ for large $d$, by (11) of ICS.
Take $t=\lceil\gamma d+\log_2 U\rceil$. Every relevant word
has $D\le t$. Replace $M_t$ in (12) by $M_{D_k}$ where
$k=\lfloor d^{1/12}\rfloor$ and $D_k$ is the time of the
$k$th forward one. The resulting error in the count, in
addition to $O(t)$, is
$$
     O\left(p_0^{-d}(1-p_0)^{d-t} e^{-c\ln^2(k+1)}\right)
                      \ll U^{s_0}e^{df-c'\ln^2(d+1)} .           \tag{31}
$$
Indeed on $J_t=d$ we have $k\le D_k\le t$ and (10) applies
before conditioning. Each admissible word has the same iid
probability at fixed $t,d$.

Each word of $d$ forward waiting gaps through its ones is
now counted once, with the final padding determined.
In forward order set $S_j=\gamma j-D_j$ and
$V_d=\tfrac12\sum_{j=1}^d2^{-S_j}$. By (1), $V_d=c/3^d$,
and $V_d<u$ already forces $D_d\le t$. The formal count
after replacement divided by $e^{df}$ is exactly
$$
       \sum_{v\in\gamma d+\mathbb Z} e^{-\lambda v}
                \Pr(S_d=v,\ M_{D_k},\ V_d<u) .                  \tag{32}
$$
This is the change of law (19) of ICS. In particular
$A+S_j>0$ is necessary for all $j$. We may kill below zero
in this shifted coordinate.

In $V_d$ keep the first $k$ and the last $k$ terms.
In the shifted coordinates the truncated sum is
$$
         \mathcal V_k=2^{A-1}
                \left(\sum_{j=1}^k 2^{-R^-_j}
                      +\sum_{j=0}^{k-1} 2^{-R^+_j}\right).        \tag{33}
$$
Here for the finite bridge the last walk uses the last $k$
gaps in reverse. On survival with endpoint $A+v=y$, the
unnormalized expected discarded amount times $d^{3/2}$
is at most
$$
                   C2^A(1+A)(1+y) k^{-1/2},                     \tag{34}
$$
by summing the product of two bounds ICS (20) over each
intermediate height and time. In the product Doob law the
tail bound with the weight $V_-(A)V_+(y)$ is of the same
order, by summing the single transition bounds at both ends.

The truncated test, including $M_{D_k}$ and any threshold
on (33), involves only the ends. For each pair of end paths
use the surviving middle transition of $d-2k$ steps from
$R^-_k$ to $R^+_k$. The lattice condition holds by
$v\in\gamma d+\mathbb Z$. CI (22) gives after multiplication
by $d^{3/2}$ the main term
$$
                \frac{V_-(A)V_+(y)}{\sigma\sqrt{2\pi}}\,
                      \mathbb Q_{A,y}(\text{end test}),           \tag{35}
$$
with absolute error $O((1+A+y+k)^3/\sqrt d)$. Indeed the
third moments of the absolute displacements of the ends
are $O(k^3)$ and the change of length in the leading factor
costs $O((1+A)(1+y)k/d)$. The extra reverse step in the
second end at $j=k$ supplies the starting point of the
middle transition, without a second copy of a summand.

### 6.2. A small interval in the real coordinate

For $0<\epsilon<1/2$ and $k\ge C_1\ln(2/\epsilon)$ there exist
absolute $\beta>0,C_2$ such that
$$
 \sup_z\mathbb Q_{A,y}(|\mathcal V_k-z|\le\epsilon)
                 \le C_2(1+A)\epsilon^\beta .                   \tag{36}
$$
The same assertion holds for $\mathcal V$. To prove it,
take the first $2m$ gaps at the first end where
$m=\lfloor\ln(1/\epsilon)/(4\ln3)\rfloor$. For bounded $m$
enlarge the constant. Under the original product measure
expose their disjoint unordered pairs. Among the pairs
equal to $\{1,2\}$ the orders are independent fair choices.
Except with exponentially small probability in $m$ there
are at least $c m$ such pairs. Reveal all other orders.
The contributions to (33) for the different remaining choices
are spaced by at least $3^{-2m}$. They are on that grid,
since the first sum after rescaling is
$\sum_{j=1}^k2^{D_j-1}3^{-j}$. Changing the order in a pair
starting after $2i$ gaps changes it by
$\pm 2^{D_{2i}}3^{-2i-1}$. A nonempty signed sum of these
changes cannot vanish because its first term has strictly
smallest valuation at two.

The endpoint at $2m$ is the same for every order, so the
remaining conditional law of the real sum beyond $2m$ is
the same. Drop the survival restriction on the orders for
an upper bound, retaining the density factor
$V_-(R^-_{2m})/V_-(A)\ll 1+A+m$ on surviving paths. Thus a
test of length $2\epsilon$ costs an exponentially small
quantity in $m$ times this factor. This proves (36) also
after integrating the second end.

To replace $M_{D_k}$ by $M_\infty$ at the first end of (35),
sum the successive losses between $D_j$ and $D_{j+1}$ for
$j\ge k$. The density at $j+1$ gaps for the first Doob
walk is at most $C(1+A+j)$ by its bounded upward jumps.
Thus (10) gives a total error
$O((1+A)e^{-c\ln^2(k+1)})$ in probability.

In (34) discard tails greater than $\epsilon=k^{-1/4}$ by
Markov. For the remaining threshold uncertainty use (35)
and (36), and do the same in the product law. All errors
are now bounded by $d^{-\delta}$ times a polynomial in
$2^A,1+A,1+y$ for some absolute $\delta>0$.
Summation with $e^{-\lambda v}$ over $v\ge-A$ costs at most
a further polynomial in $U$, since $e^{\lambda A}\ll U^{s_0}$.
Together with (31) this gives (29) with the formula (30).

### 6.3. Dependence on the phase

There is a point concerning continuity. The renewal functions
by themselves may have jumps. For fixed bounded $U$ compare
(30) with its truncation at $k$ at the two ends using
$M_{D_k},\mathcal V_k$. The preceding product-law estimates
give uniform convergence as $k\to\infty$. In the untransformed
second end replace the terminal weight $V_+(R^+_k)$ by
$c_+ R^+_k$ on survival, where $V_+(y)=c_+ y+O(1)$ for
$y\ge0$ by CI Lemma 5. This costs at most
$C(1+y)/\sqrt k$ before the exponential weight, using survival.
For the reverse walk the untested position $k$ could introduce
a new jump via killing. Instead stop the second end at $k-1$
in this argument. Its untested last transition integrates to
the previous weight by harmonicity. The real threshold in
(33) then forces **every** position at the second end to be
positive with room, since $2^{A-1}>U$.

Replace the indicator of the threshold by a continuous
transition on an interval of width $\epsilon$, remaining
below $2^{A-1}$. The error using the original weights is
bounded by (36) for large $k$. The replacement by the linear
weight costs the same survival error for this smooth test.
With the linear weight and smoothed test the finite-end
expression is continuous in $u,v$, extended by zero through
$A+v=0$. This follows by dominated convergence, using the
finite first moment of the end heights. The periodized
series is locally uniformly convergent by the exponential
factor. Taking $\epsilon\to0$ and $k\to\infty$ with (36)
applicable proves continuity on the phase circle. Since
$\{\gamma d\}$ is dense, (29) forces any two allowed choices
of $A$ to give identical functions on the common range.

ICS (8) and monotonicity now give strict positivity for
$u>1$ and the bound
$$
  \mathcal H(1+\epsilon,\phi)\asymp\epsilon^{s_1}
           \quad(0<\epsilon\le1),\qquad
              s_1=f/\ln(3/2).                                   \tag{37}
$$
Indeed for fixed $\epsilon$ the length $m$ there differs from
$d+\log_{3/2}\epsilon$ by a bounded amount for all sufficiently
large $d$. The two-position result of ICS proves vanishing
for $u\le1$. For $0<\epsilon\le1/2$ one also has
$$
 \mathcal H(1+\epsilon,\phi)=
          e^{-f}\mathcal H(1+3\epsilon/2,\phi-\gamma).            \tag{38}
$$
At large $d$ the first position must be odd, since otherwise
the least constant is $2(3^d-2^d)$. Remove this position.
The constants change by $c=3^{d-1}+2c'$. The intervals
before and after removal both have width less than their
respective modulus for large $d$, since their upper endpoints
in normalized coordinates are at most $3/2$ and $7/4$ and
both lower endpoints tend to 1. Hence no distinct constants
in either allowed interval coincide modulo that modulus.
The **counts** therefore agree without identifying the
residue spaces. The realization costs only $O(d)$ positions.
Use (29), then density and continuity. $\square$

## 7. Two consequences of the profile

### 7.1. Above the critical moment

For any fixed $s>s_0$ there is $\delta_s>0$ with
$$
 W_d(s)=e^{d\psi(s)}d^{-3/2}
    \left(K_s(\{\gamma d\})+O_s(d^{-\delta_s})\right),\qquad
 K_s(\phi)=s\int_1^\infty u^{-s-1}\mathcal H(u,\phi)\,du .        \tag{39}
$$
Here $\psi$ is as in (28). The function $K_s$ is continuous,
bounded above and bounded away from zero. Indeed (19)–(20)
of ICS give
$$
 d^{3/2}e^{-fd} H_d(3^d u)\ll(1+\ln u)u^{s_0}\quad(u\ge1)
$$
by the shifted floor $-1-\log_2 u$. The same holds for
$\mathcal H$ by continuity and (29). Apply (29) under the
integral up to $U=d^\beta$ with $\beta>0$ small enough,
and use this bound for the rest. For $u<1$ at most two
terms occur and $E_d/3^d\ge1/3$. Since
$f=s_0\ln3-\ln(2^{s_0}-1)$, the normalization is exactly
$e^{d\psi(s)}$. This proves (39).

### 7.2. The singularity of the series of microscopic errors

Use the list $\Lambda$ in ICS (26), with no repetitions, and
$D(s)=\sum_{a\in\Lambda}a^{-s}$. Although its abscissa of
convergence is $s_1$, the series is finite there. We refine
the two-sided order in ICS (28). Put $h=\ln(3/2)$ and
$$
  \overline b=\int_0^1\int_0^1
      e^{(2-x)f}\mathcal H\big(1+e^{(x-2)h},\phi\big)
                                             \,dx\,d\phi .
$$
Then $0<\overline b<\infty$ and
$$
   D(s_1)-D(s_1+v)\sim
        2s_1 h\sqrt{\pi h}\,\overline b\sqrt v
                           \qquad(v\downarrow0).                \tag{40}
$$

Write $L=\exp(h(m+x))$, $m$ a nonnegative integer, $0\le x<1$.
Every list entry below $L$ comes from a constant that can
be embedded at depth $d=m+2$, by the minimum at each length.
At that depth being below $L$ is the strict test on constants
$$
         c/3^d<1+(L-2)(2/3)^d .
$$
The right side lies between $1+1/3$ and $1+2/3$ for large
$m$. Hence there are no collisions modulo $3^d$ among these
constants. The count differs from the realized count by
$O(d)$ by ICS §3. Applying (29) and uniform continuity gives
for $N(L)=\#(\Lambda\cap[1,L))$,
$$
  e^{-s_1 h(m+x)}N(L)=
    m^{-3/2}\left[e^{(2-x)f}
       \mathcal H\big(1+e^{(x-2)h},\{\gamma(m+2)\}\big)
                      +o(1)\right]                               \tag{41}
$$
uniformly in $x$. Denote the integral of the leading bracket
over $0\le x<1$ by $b_m$. These bounded numbers
have Cesàro mean $\overline b$ by irrational rotation.

Integrate $D(s)=s\int_1^\infty N(L)L^{-s-1}\,dL$ using
(41). The factor $s$ can be replaced by $s_1$ in the
difference at cost $O(v)$ since $D(s_1)<\infty$. Replacing
$1-e^{-vh(m+x)}$ by $1-e^{-vhm}$ costs $O(v)$ as well.
The leading expression is
$$
                  s_1 h\sum_{m\ge1} b_m m^{-3/2}(1-e^{-vhm}).
$$
Divide by $\sqrt{vh}$ and take Riemann sums with variable
$y=vhm$. On a compact subinterval of the positive half-line
the Cesàro mean suffices by step approximation. At the ends
use the integrable bounds $y^{-1/2}$ and $y^{-3/2}$. This
also removes the uniform $o(1)$ in (41). The integral of
$y^{-3/2}(1-e^{-y})$ is $2\sqrt\pi$, which proves (40).

## 8. Scope and earlier results

The source correction $a(p)$ is the probability of avoiding
a larger synchronous partner for a biased random parity string.
The distinction between the two cuts in (12) matters. The
first groups the same depth and time before counting classes.
The third also imposes a real bound on the restored error.
For the shift-free cost, [150 v2, Theorem 3](https://rstation.ai/problems/collatz/papers/150/v2)
addresses a different endpoint, the entropy ceiling $p_*$.
The results here do not reach that ceiling from above. For
the real count, in the terminology of
[The growth rate of the preimage error](../frontier.md), (29)
applies to one full period including its first positions,
with any supplied integer and any initial number of doublings.

The stabilization of shortest competitors in BW uses
chronological gap words at a random total. We use the same
last-difference estimate for a finite modification of an
infinite string, then pass to fixed totals, a final unit mark,
and an independent real comparison at the opposite end.
The harmonic functions and the killed local estimate come
from CI. In (25) the transform is the usual centered walk
survival transform, with the two observational factors
retained in (24). All these estimates allow exceptional
individual positive trajectories. Neither a ratio bound for
all prescribed starts nor the absence of additional positive
cycles or escape follows.
