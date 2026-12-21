# The spectrum of fast inverse paths and the Collatz preimage error

21 December 2026 · Research manuscript

Consider the map $F(x)=3x+2^{\nu_2(x)}$ on positive integers. At
depth $d$ replace $x$ by the largest positive integer with the same
image. We study the error in the upper bound $F^d(x)/3^d$ for
this replacement. We compute the common exponential base of
[The growth rate of the preimage error](../frontier.md), show that
a constant times that base to the power $d$ does not suffice, and
give a large deviation principle over any period of doublings of
any positive integer. A second scale describes the distance from
the smallest possible error.

The same entropy function gives the Hausdorff dimension of each
exceptional inverse speed and the full spectrum of local dimensions
of every tilted Syracuse law at or above the entropy threshold.
This includes the tilt $3\cdot4^{-g}$ of
[Weaver, 176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1).
All the dimension claims use the ternary metric. The error estimates
are on positive integers. They do not settle the behavior of the
error at one fixed integer as the depth grows.

## 1. Clocks and constants

Let $T$ halve even inputs and take odd inputs to $(3x+1)/2$.
Writing $J_t(x)$ for the number of odd inputs in its first $t$
steps, we have
$$
   F^{J_t(x)}(x)=2^tT^t x,\qquad T^t x=C^{t+J_t(x)}x,             \tag{1}
$$
where $C$ has ordinary odd step $3x+1$. Indeed at an even input
the restored integer is unchanged. At an odd input its exact
two-adic valuation is $t$ and the next step triples the restored
integer and adds $2^t$. The second identity inserts the omitted
halvings. Every odd count is reached since halving a positive even
integer cannot continue forever. The restored map is an accounting
device, and its own growth does not mean escape under $C$.

Use natural logarithms except where indicated. Put
$$
 \begin{aligned}
  \gamma&=\log_2 3,\qquad H(p)=-p\ln p-(1-p)\ln(1-p),\\
  f(r)&=rH(1/r)=r\ln r-(r-1)\ln(r-1)\quad(r\ge1),\\
  f(r_*)&=\ln3,\qquad p_*=1/r_*,\qquad
  t_*=-\ln(1-p_*),\qquad R=2^{r_*}.                              \tag{2}
 \end{aligned}
$$
Take $0\ln0=0$. The function $f$ is strictly concave and increasing,
with derivative $\ln(r/(r-1))$ and $f(\gamma)<\ln3<f(2)$.
In particular $\gamma<r_*<2$ and $f'(r_*)=t_*$.
Numerically $r_*=1.64179412077248\ldots$ and
$R=3.12053657397647\ldots$.

Equip $U=\mathbb Z_3^\times$ with the metric $3^{-\nu_3(x-y)}$
and normalized Haar probability $h$. An inverse odd gap $g\ge1$
sends $z$ to $(2^g z-1)/3$. Require each state to be integral
in $\mathbb Z_3$. Write $A_d(z)$ for the shortest total of $d$
such gaps and $C_d(z)$ for the corresponding minimum with the
last state also a unit. This subscripted $C_d$ is a cost.
Every nonfinal state is necessarily a unit. For real positive
integer roots the same words give actual positive integer paths.
Indeed each integral step is positive odd and returns in $g$
shortcuts, or $g+1$ ordinary steps. No assumption on further
forward iterates is involved.

For $w=(g_1,\ldots,g_d)$ read outwards from $z$ put
$$
 L_j=\sum_{i=1}^j g_i,\quad B_w=\sum_{j=1}^d 3^{j-1}2^{-L_j},
 \qquad I_w(z)=2^{L_d}3^{-d}(z-B_w).                             \tag{3}
$$
The congruence $z=B_w\bmod3^d$ is necessary and sufficient, by
successive reduction modulo three and division by three. The
last unit condition requires one more trit. In particular the
costs depend on $d$ or $d+1$ trits, respectively. Write $\mu_p$
for the law of the infinite ternary sum in (3) with independent
gaps of probabilities $p(1-p)^{g-1}$ and $\mu_{p,d}(z)$ for the
mass of the ball $z+3^d\mathbb Z_3$. Every ball in $U$ has
positive mass, since at a unit one can choose a gap at most
four keeping the next state a unit.

We use two entropy estimates. The first is
[Inverse entropy threshold, (23),(28)](inverse-entropy-threshold.md)
(IET). For every $0<p<1$,
$$
 \begin{split}
 &\max_{z\in U} C_d(z)/d\longrightarrow r_*,\\
 &\max_{z\in U}(-\ln\mu_{p,d}(z))/d\longrightarrow
      \begin{cases}
       \ln3 & p\le p_*,\\
       g_p(r_*) &p\ge p_*,
      \end{cases}\qquad
 g_p(r)=-\ln p-(r-1)\ln(1-p).                                    \tag{4}
 \end{split}
$$
For the second line one can also use (17) of IET with a total
near $d/p$ if $p<p_*$ or near $rd$, $r>r_*$, followed by
$r\downarrow r_*$ if $p\ge p_*$. The matching inequality for
$p>p_*$ follows from the average over roots after excluding short
words as in §4 below. The other estimate is
[Rényi dimensions, Theorem 1](power-dimensions.md). For $s>1$,
$$
 \lim_d d^{-1}\ln\sum_z\mu_{p,d}(z)^s=
 \max\{(1-s)\ln3,\ \ln\lambda_p(s)\},\qquad
            \lambda_p(s)=\frac{p^s}{1-(1-p)^s}.                  \tag{5}
$$
Here and below the sum uses one representative per unit ball.
For this prime the proof also follows from IET, Appendix A.
In its last step the input sum over words of power $s$ is
$\lambda_p(s)^d$. Assuming the output entropy rate strictly
below both $\ln3$ and $-\ln\lambda_p(s)/(s-1)$ gives the same
exponential saving for the groups with a heavy atom. The
conditional argument and the exponential tail are unchanged.
The reverse inequality follows by grouping the input atoms
and by the number of output balls.

## 2. The two large deviation principles

For $d\ge1$ write
$$
 M_d(x)=\max\{y\ge1:F^d(y)=F^d(x)\},\quad
 E_d(x)=F^d(x)-3^d M_d(x),\quad P_d=2\cdot3^{d-1}.
$$
The maximum exists by $F^d(y)\ge3^d y$. In the following statements
pick $i$ uniformly among $0,\ldots,P_d-1$ and write $E=E_d(2^{b+i}n)$,
where $n>0,b\ge0$ are arbitrary integers. They can vary with $d$.

**Theorem 1.** The random variables $d^{-1}\log_2 E$ satisfy a large
deviation principle at speed $d$ with rate
$$
 I_E(r)=
 \begin{cases}
     \ln3-f(r) &\gamma\le r\le r_*,\\
     +\infty &\text{otherwise}.
 \end{cases}                                                     \tag{6}
$$
For $d^{-1}\log_2(E-3^d+2^{d+1})$ the same result holds with
the extended rate
$$
 I_{\rm ext}(r)=
 \begin{cases}
    \ln3-\dfrac{r-1}{\gamma-1}f(\gamma)&1\le r\le\gamma,\\
    \ln3-f(r)&\gamma\le r\le r_*,\\
    +\infty&\text{otherwise}.
 \end{cases}                                                     \tag{7}
$$
Both are uniform in $n,b$. Precisely, for any closed set the upper
limit of the normalized log probability, maximized over $n,b$, is
at most minus the infimum of the rate on the set. For any open
set the lower limit with a minimum over $n,b$ is at least minus
the infimum there. For $A_d/d$ and $C_d/d$ under $h$ the rate is
$\ln3-f(r)$ on the **whole** interval $[1,r_*]$ and infinite
outside.

The minimum of $E$ is $3^d-2^d$. Exactly two positions have
$E<3^d$, with respective values $3^d-2^d$ and $3^d-2^{d-1}$.
More precisely for any $0\le\epsilon\le1$ put
$$
 B=\epsilon(3/2)^d,\qquad
 m=\min\{d,\lfloor\log_{3/2}(2+B)\rfloor\}.
$$
Uniformly including exponentially small $\epsilon$,
$$
   \#\{0\le i<P_d:E_d(2^{b+i}n)<(1+\epsilon)3^d\}
                     \asymp \frac{\exp(m f(\gamma))}{(1+m)^{3/2}}.
                                                                    \tag{8}
$$
The constants here are absolute. The shift inside (7) is the
error above the minimum, with $2^d$ added to make the logarithm
finite even at that minimum.

**Consequences.** Let $W_d$ be the least common shortcut time for
paths with $d$ odd inputs to every positive unit target, allowing
all positive starts. It is $\max_U A_d$ since unused time can be
padded by initial halvings and all ternary classes have positive
integer representatives. Dropping the last inverse gap and taking
any integral step at a unit give
$$
       C_{d-1}(z)+1\le A_d(z)\le C_{d-1}(z)+2 .                   \tag{9}
$$
It follows that $W_d/d\to r_*$ by (4). The equivalence in
[The growth rate of the preimage error, (1)–(3)](../frontier.md)
therefore gives the exact base $R$ in (2). We include the
finite argument since we need its uniformity.

In fact with $\mathcal M_d(n,b)=\max_{i<P_d}E_d(2^{b+i}n)$ we have
$$
     \mathcal M_d(n,b)\ \ge\ 2^{W_d-1}
        \ \gg\ R^d (d+1)^{3\ln2/(2t_*)},\qquad
     \sup_{x>0}E_d(x)=R^{d+o(d)} .                               \tag{10}
$$
In particular the endpoint bound by $O(R^d)$ fails on the
doublings of every single positive start. The logarithmic
correction in $W_d$ used here is the lower bound of
[Weaver, 150 v2, Theorem 3, (7)–(8)](https://rstation.ai/problems/collatz/papers/150/v2).
Already the binomial count below gives the same failure with
one third the polynomial exponent. No matching polynomial upper
bound is asserted.

In [229 v1, §§2–3](https://rstation.ai/problems/collatz/papers/229/v1)
the worst-root coefficient is already identified as
$1/\Theta_\infty$. For smaller visitors after prescribing the
ternary digits of an odd triple, substitution of IET gives
$\kappa=(r_*-1)/(\gamma-1)$ and incoming shortcut coefficient at
most $r_*+\kappa-1=\gamma\kappa$ in that construction.
The corresponding numbers are $1.09715429618\ldots$ and
$1.73894841695\ldots$.

## 3. Finite estimates, including early positions

Let $0\le i_1<\ldots<i_d$ be the positions of the odd inputs
in a forward shortcut word, numbering from zero. Its restored
constant is
$$
          c=\sum_{j=1}^d 3^{d-j}2^{i_j},\qquad c\ge3^d-2^d.       \tag{11}
$$
This follows from (1). All such constants are units modulo three.
They are distinct for distinct position sets, since the valuation
at two recovers $i_1$ and one then subtracts and continues.
For $x>0$ let $Q=F^d(x)$. If $i_d<t$ and $2^t\mid Q$, the
congruence $Q=c\bmod3^d$ suffices to realize the word with
$F^d(y)=Q$. Indeed start backwards from the positive integer
$Q/2^t$. Double on an even inverse and take $(2z-1)/3$ on
an odd one. The congruence is precisely (3) with $B_w=c/2^t$,
discarding any initial forward zeroes in converting to gaps.
All inverse steps give positive integers and $y=(Q-c)/3^d$.
In particular $E_d(x)\le c$.

By (1), $F^d(2^{b+i}n)=2^{b+i}F^d(n)$. These numbers give
each unit modulo $3^d$ once, since
$\nu_3(4^{3^j}-1)=j+1$ by induction. Their two-adic valuations
are at least $d+b+i$. Thus in counting constants supported on
positions $i_d<t$, at most $(t-d)_+$ positions in the period can
be lost to the divisibility requirement. Conversely any actual
error $<2^t$ comes from (11) with $i_d<t$. Dividing the images
by $2^t$ **modulo** $3^d$ still permutes the units and proves
$$
   \Pr(E<2^t)\le h\{A_d\le t\}\le P_d^{-1}\binom td.              \tag{12}
$$
The last inequality counts all position sets. This is the
binomial obstruction of [frontier, (5)](../frontier.md).
For $t=W_d-1$ the middle probability is less than one, giving
the first inequality of (10). The next follows from (9) and
the mean lower bound in 150 v2. Stirling alone in (12) at
$t=r_*d+(\ln d)/(2t_*)-C$ rounded down, with a sufficiently
large constant $C$, gives a bound strictly below one.

For the upper bound let $t=W_d$. If $2^t\mid Q$, use the inverse
cover at $Q/2^t$ to get $F^d(y)=Q$ with $i_d<t$. If $2^t\nmid Q$
take $y=x$, since the position $i_d$ of the last odd input is
strictly less than $\nu_2(Q)$. In both cases $M_d(x)\ge M_{d-1}(y)$
by applying $F$ to the common image. Hence, just as in
[frontier, (3)](../frontier.md),
$$
 E_d(x)\le3E_{d-1}(y)+2^{W_d-1},\qquad
        \sup_x E_d(x)\le\frac12\sum_{j=1}^d3^{d-j}2^{W_j}.        \tag{13}
$$
Here $E_0=0$. Now $W_j/j\to r_*>\gamma$ gives (10).

The curved-barrier estimate in 150 v2 also transfers to the
distribution, including the first period. For $d\ge2$, $v\ge0$,
$$
 \Pr\left(\log_2 E\le r_*d+
                     \frac{(3/2)\ln d-v}{t_*}\right)
                         \ll(1+v)e^{-v}.                         \tag{14}
$$
Indeed round the threshold up to the next strictly larger integer
and use (12) and (9). This shifts $v$ by a bounded amount in
(7) of that paper. For bounded $v$ increase the constant.

## 4. The exponential rates above the real lower boundary

We first record a consequence of (5). For each fixed
$p\ge p_*$ with $p<1$, put $r=1/p$. Given $\delta>0$,
for all sufficiently large $d$ and every collection $\mathcal B$
of at most $\exp(d(f(r)-\delta))$ ternary balls of depth $d$,
$$
                \mu_p(\bigcup\mathcal B)\le e^{-c_\delta d}.      \tag{15}
$$
Indeed $-\ln\lambda_p(s)/(s-1)\to f(r)\le\ln3$ as $s\downarrow1$.
Fix $s>1$ close enough to one and use Hölder's inequality with
(5). The constant can depend on $p$. In particular accounting
for repeated outputs at this scale requires no assumption of
independence between words visiting the same root.

For $1<r<r_*$ and integers $t/d\to r$, (12) gives an upper
log rate per depth $f(r)-\ln3$ for both inverse costs. Take
$1<r'<r$, sample gaps of parameter $1/r'$, and use as root the
infinite sum (3) of this same path. All its inverse states are
units by the tail formula. The total through $d$ is at most
$t$ with probability tending to one. Thus (15) requires at least
$\exp(d(f(r')-o(1)))$ different depth-$d$ balls supporting these
paths. In each such ball a chosen word is legal on a proportion
$2/3$ when the last unit requirement is included. Let $r'\uparrow r$.
We get
$$
     \lim_d d^{-1}\ln h\{A_d\le t\}
       =\lim_d d^{-1}\ln h\{C_d\le t\}=f(r)-\ln3 .               \tag{16}
$$

For $\gamma<r<r_*$ take $\gamma<r'<r$. Under the same gap law
the infinite sum in (3) also converges as a positive real sum by
the strong law. It is less than one with positive probability,
by choosing the first gap large and the independent remaining
series bounded. Thus (15) still supplies as many distinct balls
using words with $L_d\le t$ and real $B_w<1$. The integer
$2^t B_w$ has precisely the form (11), with positions $t-L_j$
in reverse order. It is smaller than $2^t$. Its residue modulo
$3^d$ distinguishes the chosen balls. Section 3 realizes them
all except for at most $O(d)$ losses. This proves uniformly
$$
       \lim_d d^{-1}\ln\Pr(E<2^t)=f(r)-\ln3
                                      \quad(\gamma<r<r_*).       \tag{17}
$$
Any strict or weak real threshold of the same limiting slope
gives the same result by rounding or squeezing.

The rates in (16) and (17) are strictly increasing. Subtracting
the count at a slightly smaller slope therefore gives the same
log rate for intervals ending at an interior point. Equations
(4), (10), (11) give the outer bounds on the support.
Approximation of the endpoints from the interior gives the
lower bound on open sets. For a closed set use the upper bound
at its largest point in the support interval, enlarging by an
arbitrarily small margin before taking limits. A closed set
disjoint from the interval is eventually missed. This proves
(6) and the assertions about the inverse costs.

### 4.1. Interrupted periods and arithmetic progressions

The rate (6) still holds along $x_i=2^{b+qi}n$, $0\le i<L$,
for arbitrary varying positive integers $q,L$ with
$$
          \nu_3(q)=o(d),\qquad \ln L\ge d\ln3-o(d).
$$
There is no bound on the other factors of $q$, on $b\ge0$
or on $n>0$. For the upper bound each unit residue in (12)
is repeated at most $1+L\gcd(q,P_d)/P_d$ times by the order
of two, giving the same log bound.

For the lower bound let $k=1+\nu_3(q)$,
$j=\min(d,\lfloor\log_3 L\rfloor)-1$. Thus $k=o(d)$,
$j=d-o(d)$ and $P_{j+1}\le L$. Fix the first $k$ trits of
$Q/2^t$ to agree with those at $i=0$. Every extension of
these digits modulo $3^{j+1}$ occurs, since agreement on the
first $k$ digits fixes the exponent of two modulo $P_k$ and
$\gcd(q,P_{j+1})$ divides $P_k$. Each occurs at least
$L/(2P_{j+1})$ times.

Choose $k-1$ inverse gaps in this cylinder leading to units.
If $k>1$ take the first gap between $4k+10$ and $4k+16$
and all subsequent gaps at most four. This is possible by
the unit test modulo nine. The class fixes all necessary
digits. The word uses $O(k)$ steps, has real sum below $1/8$
and the multiplier of the remaining sum $3^{k-1}2^{-L_{k-1}}$
is at most one. The unused digits at the new root still range
over the whole unit ball prescribed by its first trit, by (3).
For $k=1$ start directly in that ball.

Use the construction in (17) for the next $j-k+1$ gaps with
the required first trit. This costs only a constant factor in
the sampling probability. Choose the parity of a sufficiently
large fixed first gap, and restrict the independent remaining
real series to a bounded set. Thus one can require real sum
below $1/4$ and total within $o(d)$ of $r'(j-k+1)$, with
$\gamma<r'<r$. By (15) there are at least
$\exp(d f(r')-o(d))$ distinct depth-$j$ classes before the
unit test at the cut. For each select one extra trit ensuring
a unit. In every lift append $d-j$ gaps of size at most four
to units. Their real sum before scaling is at most
$(3/2)^{d-j}$, whereas the multiplier after the middle segment
is exponentially small. Thus $B_w<1$ and $L_d\le t$.
There are at most $O(d)$ losses of actual positions by
divisibility. Counting the occurrences above and letting
$r'\uparrow r$ proves the assertion. This argument does not
assert (7) or (8) for such subperiods.

## 5. A count at the real boundary

For $l\ge1$ let $N_l(u)$ count all constants (11) at depth $l$
below $u3^l$, without reduction modulo $3^l$. For any compact
interval $[u_0,u_1]\subset(1,\infty)$,
$$
            N_l(u)\asymp_{u_0,u_1} e^{l f(\gamma)}(1+l)^{-3/2}.
                                                                    \tag{18}
$$
For the proof encode the positions by the independent gaps
$G_j$ through each odd step in **forward** order, including
the odd step itself. Thus $D_j=G_1+\cdots+G_j=i_j+1$. Write
$p_0=1/\gamma$, $q_0=1-p_0$, $\lambda=-\ln q_0$ and use gaps of
parameter $p_0$. For the centered random walk $S_j=\gamma j-D_j$
put
$$
   V_l=\frac12\sum_{j=1}^l 2^{-S_j}=\frac{c}{3^l},\qquad
   N_l(u)= e^{l f(\gamma)}
               \mathbb E[e^{-\lambda S_l}{\bf1}_{\{V_l<u\}}].    \tag{19}
$$
The weight cancels $p_0^l q_0^{D_l-l}$ exactly.

We use the elementary bound for the probability $K_j(x,y)$ of
going from $x\ge0$ to $y\ge0$ while staying nonnegative, with
these increments or their negatives,
$$
                   K_j(x,y)\ll(1+x)(1+y)(1+j)^{-3/2}.            \tag{20}
$$
Here is a proof as in [Critical inverse phases, Lemma 5](critical-inverse-phases.md).
The maximum free atom is $O((1+j)^{-1/2})$ by Fourier inversion
of the geometric characteristic function, whose modulus is at
most $e^{-c s^2}$ for $|s|\le\pi$. Stop at the first negative
position or time $j$. The overshoot has bounded conditional
mean by the geometric tail or bounded jumps, so the expectation
of the endpoint on survival is at most $x+C$. The part above
$\varepsilon\sqrt j$ therefore costs $O((1+x)/(\varepsilon\sqrt j))$.
The part below costs $O(\varepsilon+j^{-1/2})$ times the
probability of survival through half the time by the free atom
bound. Taking $\varepsilon$ small and using induction gives
$O((1+x)/\sqrt{j+1})$ for survival. Apply this to the first
third, to the reversed last third from $y$, and use the free
atom bound in the middle to obtain (20).

If $V_l<u_1$ then $S_j\ge-\log_2(2u_1)$ for every $j\le l$.
Summing (20) from this shifted origin with the endpoint weight
in (19) gives the upper bound. For the lower bound first use
a path of length $k$ ending at $\{\gamma k\}\in(0,1)$ and
staying nonnegative. This has probability at least $c k^{-3/2}$
for large $k$. Stirling's formula gives order $k^{-1/2}$ for
the free hit, and among the $k$ cyclic shifts one starting at
a minimum stays nonnegative. On these paths the unnormalized
expectation of $V_k$ is $O(k^{-3/2})$. Indeed split at $j$ in
each term and use (20) twice. The height sum of
$2^{-y}(1+y)^2$ on a shifted unit lattice in $[0,\infty)$ is
bounded and
$\sum_{j=1}^k(1+j)^{-3/2}(1+k-j)^{-3/2}\ll(1+k)^{-3/2}$.
We retain a fixed positive fraction with $V_k\le C_0$ for
an absolute $C_0$.

Prepend $a$ consecutive odd steps. For the full path of length
$l=a+k$ the real sum is
$1-(2/3)^a+(2/3)^a V_k$. Fix $a$ large enough to make it less
than $u_0$. The endpoint weight stays bounded below and the
prescription costs a constant. This proves (18), including
the finitely many short lengths by the all-odd word.

### 5.1. Removing the forced first odd steps

Let $a_j=i_j-j+1$ in (11). These nonnegative integers are
nondecreasing. If the first positive one has index $d-v+1$,
the increment above the minimum is at least
$$
     \sum_{j=d-v+1}^d 3^{d-j}2^{j-1}
                      =2^d((3/2)^v-1).                           \tag{21}
$$
With the strict threshold in (8) this gives $(3/2)^v<2+B$.
Thus the first $d-m$ steps are all odd. Removing them replaces
$c$ by a depth-$m$ constant $c'$ with
$$
       c=3^m(3^{d-m}-2^{d-m})+2^{d-m}c',\qquad
       c'<(1+B/(3/2)^m)3^m .                                    \tag{22}
$$
Conversely each such $c'$ works as a formal constant. For large
$m$ the factor in parentheses is between $3/2$ and $5/2$,
including when $m=d$, by the definition of $m$ and $B\le(3/2)^d$.
For bounded $m$ the number is bounded. Reduction modulo $3^d$
loses at most a factor two since distinct constants are below
$2\cdot3^d$. The last odd position plus one is at most
$d-m+\gamma m+O(1)$ by (22). The number of unavailable positions
in §3 is therefore $O(1+m)$, absorbed in (18) for large $m$.
For all $m$ the minimum itself occurs. Take the unique position
with its residue and use divisibility by $2^d$. This proves (8).

At $\epsilon=0$ the only possibilities by (21) are the all-odd
word or a single delay at the last odd step. A delay of at least
two would already add $3\cdot2^{d-1}$. The two values have
different residues. To realize the second one needs valuation at
least $d+1$. If the valuation were $d$, all of the first $d$
inputs would be odd, forcing the first residue. Thus the second
one is available as well. Neither can be reduced by $3^d$ to
a positive constant. This proves the two-position assertion.

For fixed $1<r<\gamma$, the condition in (7) with strict upper
bound $r$ is (8) with
$\epsilon=(2^{rd}-2^{d+1})/3^d$. Thus $m/d\to(r-1)/(\gamma-1)$.
For $\gamma<r<r_*$ the shift makes no difference to (17).
The rates join continuously at $\gamma$ and the interval
argument of §4 proves (7). $\square$

## 6. Moments and a summable endpoint

Let $G_d(z)=3^d2^{-A_d(z)}$ be the largest inverse slope with
integral leaves. Put
$$
 s_*=\frac{t_*}{\ln2},\qquad
 s_0=\frac{-\ln(1-1/\gamma)}{\ln2},\qquad
 s_1=\frac{f(\gamma)}{(\gamma-1)\ln2},\qquad s_*<s_0<s_1 .        \tag{23}
$$
The inequalities follow by strict concavity of $f$. For all
real $s$,
$$
 \lim_d\frac1d\ln\int_U G_d(z)^s\,dh(z)
   =\begin{cases}
      s(\ln3-r_*\ln2)&s\le s_*,\\
      (s-1)\ln3-\ln(2^s-1)&s\ge s_* .
    \end{cases}                                                  \tag{24}
$$
The same rates apply with $C_d$ in place of $A_d$. For the
period mean of $(3^d/E)^s$ use (24) through $s_0$, then use
$f(\gamma)-\ln3$ for all $s\ge s_0$. If the denominator is
$E-3^d+2^{d+1}$ keep these answers through $s_1$, then use
$s\ln(3/2)-\ln3$ for $s\ge s_1$. Indeed on the common compact
range the log mean is obtained by maximizing
$s(\ln3-r\ln2)$ minus the rate in Theorem 1. For the upper
bound partition the interval into finitely many short closed
intervals. For the lower bound use a neighborhood of a maximizer.
In (24) the interior maximizer is $1/(1-2^{-s})$.

For comparison, [The first three moments of the largest inverse
slope](../slope-moments.md) uses mass $3^{-d}$ per unit instead of
$1/P_d$. It proves exponential decay at orders 1 and $3/2$
and a positive finite limit at order 2. The rates in (24) there
are $\ln(3/R)$, $\tfrac12\ln3-\ln(2^{3/2}-1)$ and zero,
respectively. The positive limit is stronger than a zero rate.

For the error itself we have the finer bound
$$
      \mathbb E (3^d/E)^s
       \asymp_s e^{d(f(\gamma)-\ln3)}(1+d)^{-3/2}
                        \qquad(s>s_0).                           \tag{25}
$$
The lower bound uses (8) with $\epsilon=1$. For the upper
bound use (19) and (20) at $u=2^j$, $j\ge1$. The walk must
stay above $-1-j$, so after shifting and summing the endpoint
weight,
$$
       N_d(2^j)\ll (1+j)2^{s_0j}e^{df(\gamma)}(1+d)^{-3/2}.
$$
Sum dyadically and recall that $E/3^d\ge1/3$.

For the shifted error one can obtain an actual endpoint limit.
Let $\Lambda$ be the set consisting of 1 and the numbers
$$
       2+\frac{c'-3^m}{2^m},\qquad m\ge1,
           \quad c'\text{ as in (11) at depth }m,\ i_1\ge1 .
                                                                    \tag{26}
$$
All entries in this list are distinct. Indeed embed any two
at the same depth $d\ge m$ by prepending odd steps as in (22).
The resulting constants have normalized values
$(c-3^d+2^{d+1})/2^d$ equal to the displayed entries. Their
position sets determine the first delay and hence the original
entries by (11). An entry of length $m$ is at least $(3/2)^m$
by (21). For $L\ge3$,
$$
 \#(\Lambda\cap[1,L))\asymp\frac{L^{s_1}}{(1+\ln L)^{3/2}}.        \tag{27}
$$
To see this take $d$ large with $L\ll(3/2)^d$, set $B=L-2$
in (22), and count formal constants without reducing modulo
$3^d$. Every entry below $L$ is present and the proof of (8)
before reduction gives (27).

Consequently $D(s)=\sum_{a\in\Lambda}a^{-s}$ converges precisely
for real $s\ge s_1$, including equality, and
$$
       D(s_1)-D(s_1+v)\asymp\sqrt v\qquad(0<v<1).                \tag{28}
$$
Partial summation in (27) gives a tail of order
$(1+\ln L)^{-1/2}$ at $s_1$ for large $L$. The boundary term is
smaller by a logarithm. For (28) use $1-a^{-v}\asymp \min(1,v\ln a)$ and integrate this tail.

Let $k=\min(d,b+\nu_2(F^d(n))-d)\ge0$. For $s\ge s_1$,
$$
 \begin{split}
 0\ \le\ D(s)-P_d\,\mathbb E
       \left(\frac{2^d}{E-3^d+2^{d+1}}\right)^s
  \ \ll_s\
       \begin{cases}
          (1+k)^{-1/2}&s=s_1,\\
          \exp(-c_s k)&s>s_1 .
       \end{cases}                                               \tag{29}
 \end{split}
$$
Every realized value of the normalized denominator is on the list
and occurs once, since
the residues in the period are distinct. Conversely every entry
$a<(3/2)^{k/2}$ is realized for large $k$. For $a=1$ this is already known. Otherwise its length $m\le k/2$
suffices even when the last position of the shorter word is
large. Indeed $c'<3^m+2^m(3/2)^{k/2}$, so after embedding
the last odd position plus one is at most
$$
   d-m+1+\log_2 c'
      \le d+1+\log_2\big((3/2)^m+(3/2)^{k/2}\big)
      \le d+2+(\gamma-1)k/2 .
$$
The latter bound suffices for divisibility in §3. These constants
are less than $3^d$ above the minimum, hence minimal in their own
residues. Now (27) bounds the omitted tail.

For any fixed $n$, $k\to\infty$ uniformly in $b$. Otherwise
there would be only finitely many even shortcut inputs along
its entire orbit, since the valuation through $d$ odd steps
counts the initial halvings and all the shortcut steps up to
the next odd state. A positive integer $y$ with $j$ consecutive
odd steps has $2^j\mid y+1$. This excludes an infinite run.
In fact the convergence holds whenever $\ln(n+1)=o(d)$. If
there were only a bounded number of even steps, the finitely
many intervening runs of odd steps could have total length only
$O(\log_2(n+1))$. Each run has length at most the current
$\log_2(y+1)$ and increases it by at most the factor $\gamma$.
This proves the stated endpoint limit without any orbit
assumption.

## 7. Exceptional speeds and local dimensions

For $\theta\in[p_*,1)$ set
$$
       R_{\theta,d}(z)=g_\theta^{-1}
                       \big(-d^{-1}\ln\mu_{\theta,d}(z)\big).
                                                                    \tag{30}
$$
Use the affine inverse also at arguments below $g_\theta(1)$.
For each unit root take any of the quantities
$$
                 A_d(z)/d,\qquad C_d(z)/d,\qquad R_{\theta,d}(z).
                                                                    \tag{31}
$$
By a single legal word, $R_{\theta,d}\le A_d/d$. By (5) and
$\max\mu_{\theta,d}\le(\sum\mu_{\theta,d}^s)^{1/s}$ as
$s\to\infty$ we have $R_{\theta,d}\ge1-o(1)$ uniformly in $z$.
Here $\theta>1/3$. Thus all the quantities have limit points
only in $[1,r_*]$.

**Theorem 2.** For any $r\in[1,r_*]$ the set of roots on which
**all** quantities (31) converge to $r$, simultaneously for
every $\theta\in[p_*,1)$, has Hausdorff dimension
$$
                              f(r)/\ln3.                           \tag{32}
$$
One may require also that some infinite inverse path has limiting
odd frequency $1/r$ and that no path has larger upper frequency.
The answer is the same inside every fixed unit ball. Even the
larger set where just one *fixed* quantity in (31) has lower
limit at most $r$ has the same dimension. In particular the level
set $\Theta(z)=1/r$ of the supremum of lower inverse odd
frequencies has that dimension, and for each such $\theta$ the
spectrum of local dimensions of $\mu_\theta$ is
$$
 \dim_{\rm H}\left\{z\in U:
         \lim_d\frac{-\ln\mu_{\theta,d}(z)}{d\ln3}
                     =\frac{g_\theta(r)}{\ln3}\right\}
                      =\frac{f(r)}{\ln3}.                         \tag{33}
$$
There are no other finite local dimensions on $U$.

For the zero drift value $r=\gamma$, the dimension for the
inverse minimum itself, with further distinctions by bounded or
unbounded gain, is already in
[184 v1, Theorem 4](https://rstation.ai/problems/collatz/papers/184/v1).
For the dimension of the law at its own typical points compare [Leen, Theorem C](https://doi.org/10.5281/zenodo.23268832)
and [422 v1](https://rstation.ai/problems/collatz/papers/422/v1).
Here both the observation tilt and the speed may vary.

**Theorem 3.** For $p\in[p_*,1)$ and $Z$ distributed by $\mu_p$,
each fixed quantity in (31) obeys a large deviation principle
at speed $d$ with rate
$$
    J_p(r)=g_p(r)-f(r)
       =r D(1/r\Vert p)\qquad(1\le r\le r_*),                    \tag{34}
$$
infinite off this interval. Here $D$ is the binary relative
entropy in nats. For Haar sampling the rate is $\ln3-f(r)$
on this interval for each quantity. In particular there is an
exponential bound for every fixed deviation from $1/p$ under
$\mu_p$ or from $r_*$ under $h$. The lower bound at $r$ holds
for intersection of neighborhoods of $r$ for any finite list
of the quantities and with the root in a prescribed unit ball.

### 7.1. A ball count at a given slope

Write $b_\theta=-\ln(1-\theta)>0$. For $1<r\le r_*$ let
$s=f'(r)/b_\theta$. Then
$$
       1-(1-\theta)^s=1/r,\qquad
       s g_\theta(r)+\ln\lambda_\theta(s)=f(r).                  \tag{35}
$$
For $s\ge1$ the exponential rate of the power sum in (5) is
$\ln\lambda_\theta(s)$ because the gap entropy is at most
$\ln3$. For $0<s<1$, subadditivity of $x^s$ gives the upper
bound $\lambda_\theta(s)^d$ by summing over all words before
grouping. Consequently
$$
        \#\{z\bmod3^d:R_{\theta,d}(z)\le r\}
                         \le\exp(d f(r)+o(d)).                    \tag{36}
$$
The same bound with the appropriate depth, allowing a factor
three at depth $d+1$, applies to the two costs by (12).
At $r=1$ let $r$ in the upper bound decrease to one.

For $r<r_*$ apply (36) at $r+\epsilon$ and sum the costs
of the covers of all depths beyond $n$ for any dimension
above $f(r+\epsilon)/\ln3$. Let $n\to\infty$ and then
$\epsilon\downarrow0$. This proves the Hausdorff upper bounds
for the lower limits. If the supremum of lower frequencies
is $1/r$, take paths with lower frequencies approaching
$1/r$. At their odd steps the minimum cost is at most the
time spent. Hence $\liminf C_d/d\le r$. This also covers
a supremum not attained. The dimension bound at $r_*$ is
automatic.

### 7.2. Exponential concentration and changing the sampling law

For $1<r<1/p$ use $s=f'(r)/b_p>1$ and Hölder in (36) with
the sampling law $\mu_p$. It bounds the probability that the
chosen quantity is at most $r$ by
$$
 \exp\left(d\left[(1-1/s)f(r)+s^{-1}\ln\lambda_p(s)+o(1)\right]\right)
                  =\exp(-dJ_p(r)+o(d)).                           \tag{37}
$$
For $C_d$ use the next digit or enlarge the event to $A_d$.
For $1/p<r\le r_*$, the sampled word gives all quantities
at most $L_d/d$, so the opposite tail at $r$ has probability
at most $\exp(-dJ_p(r))$ by exponential Markov for geometric
gaps. Explicitly the optimizing change of parameter is to
$1/r$. These bounds and the uniform range prove the closed-set
upper estimate in (34), by monotonicity on each side of $1/p$.
For Haar use (36) and the range instead. They imply the
exponential concentration assertions.

Take $1<r\le r_*$ and sample at $p'=1/r$. Almost surely all
limits in (31) are $r$, by summability, at first for countably
many observation tilts. To include all tilts, note that
$$
   \frac{-\ln\big(\mu_{\theta,d}(z)/\theta^d\big)}{d}
             =b_\theta(R_{\theta,d}(z)-1)                         \tag{38}
$$
is increasing in $\theta$, by the word expansion. Use a countable
dense set including the left endpoint and continuity of the
limiting expression. The sampled ray has limiting odd frequency
$1/r$ by the strong law, since inversion of $L_d/d\to r$ gives
the frequency even between odd steps. The limit of $C_d/d$
excludes a larger upper frequency on any ray.

For a prescribed unit ball the event of lying in it has positive
probability. For any finite list, intersect the prescribed
neighborhoods with this ball and $|L_d/d-r|<\delta$. The
probability under $p'$ is bounded below independently of large
$d$. On these words the likelihood ratio, using the first
$d+1$ gaps if needed for the last unit digit, costs at most
$\exp(d[J_p(r)+O_{p,r}(\delta)])$ up to a constant. For a
precise use of the extra gap one can require $g_{d+1}\le M$
with $M$ fixed large enough to retain positive probability.
This proves the lower bound under $p$ on taking $\delta\downarrow0$.
For Haar, (15) at $p'$ requires at least
$\exp(d f(r)-o(d))$ depth-$(d+1)$ balls in the intersection
after forgetting the total. Each ball has normalized mass
$1/P_{d+1}$. At $r=1$ approximate from above. This proves
Theorem 3.

### 7.3. The dimension lower bound

Use the same $p'=1/r$ and take the observation tilt equal
to $p'$. Almost surely the normalized negative log mass tends
to $g_{p'}(r)=f(r)$ by (38). To see the lower bound directly,
restrict to a positive mass subset of the full event, inside
any prescribed unit ball, where each depth-$d$ ball about
a retained point has mass at most $e^{-d(f(r)-\epsilon)}$
for all $d$ beyond a common threshold. Sum this bound over
covers by small ternary balls and let $\epsilon\downarrow0$.
This proves (32) and (33) for $r>1$.

For $r=1$ the all-ones ray at $-1$ suffices. Inside any
prescribed unit ball first apply the forward branches of a
finite gap word to $-1$ in the order giving
$B_w+3^{|w|}2^{-L}(-1)$ in that ball. Such a word exists
by choosing legal steps from any point in the ball through
its number of digits. Then follow the all-ones ray. Its
rate and the uniform lower bounds give all limits in (31).
This finishes the proof. $\square$

### 7.4. An equivalent moment formula and an application to the quadratic tilt

For $p_*\le\theta<1$ and all real $s$, with only unit balls
included, (36) and Theorem 3 give
$$
 \begin{aligned}
  \lim_d\frac1d\ln\sum_z \mu_{\theta,d}(z)^s
   &=\sup_{1\le r\le r_*}\{f(r)-s g_\theta(r)\}\\
   &=\begin{cases}
        \ln3-sg_\theta(r_*)&s\le t_*/b_\theta,\\
        \ln\lambda_\theta(s)&s\ge t_*/b_\theta.
      \end{cases}                                                \tag{39}
 \end{aligned}
$$
The affine part includes negative orders as in IET. For the
entrance tilts the orders between zero and one are in
[Fractional moments, Theorem 2](tilted-entrance-moments.md).
More generally for nonnegative $s_i$ and $p_*\le\theta_i<1$
one has
$$
 \lim_d d^{-1}\ln\sum_z\prod_i\mu_{\theta_i,d}(z)^{s_i}
          =\sup_{1\le r\le r_*}
                      \left(f(r)-\sum_i s_i g_{\theta_i}(r)\right).
                                                                    \tag{40}
$$
The lower bound uses the common neighborhoods in Theorem 3.
For the upper bound omit zero powers and suppose
$B=\sum_i s_i b_{\theta_i}>0$. Use Hölder with reciprocals
$s_i b_{\theta_i}/B$ in (39). All the suprema then have the
same maximizer because the coefficient of $r$ in the individual
penalty is $B$. If all powers vanish the sum is $P_d$.

For the law of $3\cdot4^{-g}$ the local dimension therefore
ranges from $\ln(4/3)/\ln3$ to $(r_*\ln4-\ln3)/\ln3$. Its value
at a root of the full event in (32) is
$(r\ln4-\ln3)/\ln3$. In particular the level 1 corresponds
to $r=\gamma$ and has dimension $f(\gamma)/\ln3$.
The normalized cylinder
$3^d\mu_{3/4,d}$ has log rate $2(\ln3-r\ln2)$ on the full event at $r$. The passage from these typical or exceptional roots to the
sum against the reciprocal squares of the least positive odd
representatives is not automatic. Equations (6), (33) and (40)
give no exclusion of escape or of an additional positive cycle.
