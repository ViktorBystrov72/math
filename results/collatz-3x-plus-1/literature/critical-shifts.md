# The least probability of a Collatz merger at the contraction time

21 December 2026 · Research manuscript

Take $T(2x)=x$ and $T(2x+1)=3x+2$. Let $z$ have independent fair low
bits, that is, Haar probability on $\mathbb Z_2$. We determine
$$
     \min_{1\le d\le H}\Pr\{T^t(z)=T^t(z+d)\}
$$
to relative error tending to zero throughout the critical window
$t=(\log_2 H)/(1-\tfrac12\log_2 3)+O(\sqrt{\log H})$.
The answer has order $(\log H)^{-1/4}$. Almost every shift in the
range attains the same leading term. Prescribing low bits of the
shift changes the answer in an explicit way. We allow all but a
vanishing fraction of its bits to be prescribed.

The main issue is a local probability for two correlated counts.
A pair can spend a long time at a count tie. A one-sided comparison
with two heat kernels retains these delays with the sign needed for
a lower bound at **every** shift. The reverse inequality needs a
separate estimate of delays. We state the arithmetic input for the
largest range of prescribed bits separately.

## 1. Statement

Write $\log=\log_2$ and use $\ln$ for natural logarithms. Let
$J_j(x)$ count the odd inputs among the first $j$ shortcuts from $x$.
Define
$$
 \begin{aligned}
 L_j(x)&=(J_j(x),T^j x),\qquad U_j(x)=j-\gamma J_j(x),\\
 G_j&=J_j(z+d)-J_j(z),\qquad W_j=J_j(z+d)+J_j(z)-j,\\
 P_t(d)&=\Pr\{L_t(z)=L_t(z+d)\},\\
 \gamma&=\log 3,\qquad \mu=1-\gamma/2,\qquad c=\mu/\gamma.
 \end{aligned}                                                       \tag{1}
$$
A shortcut of an odd integer performs the ordinary $3x+1$ step and
the forced halving. Equal labels give the same state at the same
ordinary time $t+J_t$, and the equality persists. We continue through
1. On each class modulo $2^t$ the two slopes in the remaining
coordinate are $3^{J_t(z)}$ and $3^{J_t(z+d)}$. For unequal counts
at most one lift gives equal states. For equal counts equality depends
only on that class. Thus $P_t(d)$ is also the state collision
probability on $\mathbb Z_2$ and the natural density of either event
on positive starts.

Take $H\to\infty$ through the integers. Put
$$
 r=\log H,\qquad m=\sqrt r,\qquad l=\sqrt m,\qquad
 n=r/\mu,\qquad a=(t-n)/m .
$$
Here $t$ is an integer and $a$ stays in any fixed compact interval.
For $0\le k\le r$ and an integer $b$ let
$$
 \mathcal D=\{1\le d\le H:d\equiv b\bmod 2^k\},\qquad
 K_v(x)=\frac{e^{-x^2/v}}{\sqrt{\pi v}},\qquad \nu=(n-k)/r .
$$
Only integer $k$ are used. The law of $(G_k,W_k)$ is common to the
class. Define the following smoothed density and coefficient,
$$
 \begin{aligned}
 f_{b,k}(g,w)&=\mathbb E\left[
          K_\nu(g-G_k/m)K_\nu(w-W_k/m)\right],\\
 C_{b,k}(a)&=\frac{4c}{\sqrt\pi}\int_{-\infty}^a
                   f_{b,k}(0,2cx)\sqrt{a-x}\,dx .
 \end{aligned}                                                       \tag{2}
$$
The dependence on $H$ is implicit. These coefficients are bounded
above and bounded away from zero uniformly in $k,b$ and bounded $a$.

**Theorem 1.** For every $k\le r$ and **every** $d\in\mathcal D$,
$$
                lP_t(d)\ge C_{b,k}(a)-O(r^{-1/512}).                \tag{3}
$$
If $k\le\mu r$, then outside a fraction $O(\exp(-c_1 r^{1/32}))$
of $\mathcal D$ one has
$$
                lP_t(d)= C_{b,k}(a)+O(r^{-1/512}) .                 \tag{4}
$$
With the additional arithmetic input of §4.2 the same two-sided
result holds whenever
$$
           r-k\ge C_* r/(\ln r)^{1/4}                           \tag{5}
$$
for a sufficiently large absolute $C_*$. In either range
$l\min_{d\in\mathcal D} P_t(d)=C_{b,k}(a)+O(r^{-1/512})$.
The implicit constants can depend on the compact interval. In (4)
one exceptional set suffices for all its times.

**Corollary 2.** Write $D=1/\mu$, $\kappa=k/r$ and
$$
  A_\kappa(a)=\frac{4c}{\sqrt\pi}K_{D-\kappa}(0)
                     \int_{-\infty}^a K_{D+\kappa}(2cx)\sqrt{a-x}\,dx .
                                                                    \tag{6}
$$
For $k=0$ the coefficient is $A_0(a)$, equal to $C_2(a)$ of
[Critical coalescence (3)](critical-coalescence.md).
For $d\equiv0\bmod 2^k$ the coefficient is $A_\kappa(a)+O(1/m)$.
For fixed $a$ this limiting value is strictly increasing in
$\kappa\in[0,1]$, since the product of kernels in (6) is
$e^{-4c^2x^2/(D+\kappa)}/(\pi\sqrt{D^2-\kappa^2})$.
The same leading term works for the exact valuation $v_2(d)=k$
when the prescribed length $k+1$ is in range. At any given $k$ the
largest coefficient in (2) is attained by $b=0$. In either range
of (4) even the smallest coefficient among classes differs from
$A_0(a)$ by at most $O(r^{-1/512})$.

Section 7 gives a version on positive starts, including a restriction
to paths that reach 1.

### Earlier bounds and inputs

* [Typical shifts (3)–(4)](../shift-typical.md) treats the expected
  count gap and gives an arcsine estimate for the probability of
  distinct labels. Its error near $n$ exceeds the probability of a
  merger here. The earlier [critical-window average](critical-coalescence.md)
  determines the mean but by itself allows small exceptional values.
* The [first comment on post 220](https://rstation.ai/r/collatz/posts/220#comment-D1o3vJDcdtNLuJNm)
  gives a contraction path for an individual shift and a polynomial
  lower bound in the size of the shift, with a time allowance.
  One needs a bounded allowance for small shifts, for example at
  $d=1$. Infinite-time absorption for every fixed shift already
  follows from [Said Duran](https://doi.org/10.5281/zenodo.23003524)
  or [Leen, Exact rates](https://doi.org/10.5281/zenodo.23268751).
  See also [Late synchronization](https://doi.org/10.5281/zenodo.23268753).
* The probabilistic inputs below are [Pair activity (1)](../shift-collisions.md)
  (CL) and the block bound [Synchronization (1)](../synchronization.md)
  (SY). In §4 we adapt [Typical shifts (9)–(13)](../shift-typical.md).
  Only the enlargement to (5) uses a quantitative Subspace Theorem.
  The argument uses written results and does not constitute a full
  formal proof. No hypothesis on the fate of arbitrary starts is used.

## 2. Two counts and a stopped comparison

Let $\mathcal F_j$ reveal the first $j$ low bits of $z$. For fixed
$d$, each state at time $j$ is an odd multiple of the same fresh
Haar input plus a known offset. Each parity is fair conditional
on $\mathcal F_j$. The indicator $A_j$ that the parities differ
is already determined. If $A_j=1$ the increment of $(G,W)$ is
$(\pm1,0)$ with equal probabilities. Otherwise it is $(0,\pm1)$
with equal probabilities. In particular each coordinate is a
martingale. The marginal signs in either original parity word are
independent fair signs.

On any deterministic block starting at $j$ of length $L\ge r^{1/5}$
up to time $t$, CL (1) gives, conditional on $\mathcal F_j$,
$$
 \max_{q\le L}\left|\sum_{j\le i<j+q}
           (2A_i-1+{\bf1}_{G_i=0})\right|\le C L^{1-1/32}          \tag{7}
$$
outside probability $O(e^{-c_2 L^{1/4}})$. Indeed the two common
input exponents are the counts at $j$, with gap $O(r)$ bounded by
$L^6$ for large $r$. The theorem permits arbitrary offsets, and
$1/32<(1-1/4)/12$. The same bound holds for a longer observation
with the maximum restricted to a random prefix of the given block.

The two contraction exponents are
$$
        U_j(z),\,U_j(z+d)=\mu j-\tfrac{\gamma}{2}W_j
                                    \ \pm\tfrac{\gamma}{2}G_j       \tag{8}
$$
with the plus sign for $z$. Put $B=r^{1/8}$. Let $\tau$ be the
first $j$ at which either exceeds $r-B$, or $\infty$ in the absence
of a crossing. We will also use an auxiliary pair
$(\widehat G,\widehat W)$ equal to the original up to and including
$\tau$. After $\tau$ give it independent increments, each of
$(\pm1,0),(0,\pm1)$ having probability $1/4$. The added randomness
is independent of the original input. Our applications have
$k\le r-B$ so $\tau>k$ whenever we use this extension.
Its first coordinate has conditional variance $A_i$ at $i<\tau$
and $1/2$ at $i\ge\tau$.

For either original trajectory write
$$
               E_j(y)=T^j y-2^{-U_j(y)}y .
$$
This nonnegative rational number is defined by the parity prefix,
or using any ordinary positive lift of the input. Its updates are
$E/2$ and $(3E+1)/2$. Hence
$$
                   \sup_{d,j,y}\mathbb E\sqrt{E_j(y)}<\infty,     \tag{9}
$$
where $y$ ranges over the two random inputs. This follows by
subadditivity of the square root and $(1+\sqrt3)/(2\sqrt2)<1$.
An estimate called *negligible* below is $O_P(r^{-P})$ for every
fixed $P>0$. Except with negligible probability both paths satisfy
$$
    E_j\le 2^{B/4},\qquad U_i-U_j\le B
                         \quad(0\le i\le j\le t).                  \tag{10}
$$
For the second assertion apply a small negative exponential moment
to each sum of independent increments of positive mean $\mu$.
For the first use (9). Union bounds cost polynomial factors. If
(10) holds through a date $s$, the future from $s$ has the same
increment estimate on every subinterval with conditional probability
$1$ up to negligible error. We will only need a conditional version
of this increment estimate, with threshold $B/4$.

## 3. Heat comparison on unequal scales

Let $|s-n|\le 3m\ln r$ and let $s\le t$ be an integer. Write
$H_0=r^{15/16}$ and take $r^{1/4}\le h\le H_0$. Uniformly in
$w\in\mathbb R$ we claim
$$
 \mathbb E[K_h(G_s)K_{H_0}(W_s-w)]
       \ \ge\ r^{-1}\big(f_{b,k}(0,w/m)-O(r^{-1/256})\big).         \tag{11}
$$
This holds for every shift in the class. For the auxiliary pair
there is an equality with absolute error $O(r^{-1-1/256})$ outside
the exceptional fraction of (4). The auxiliary assertion uses the
following property, proved in §4. In each full block specified below,
with negligible failure probability,
$$
          \#\{i\text{ in the block}: i<\tau,\ G_i=0\}
                                    \le C L^{1-1/32}.              \tag{12}
$$

Use either process, writing its coordinates as $(g_j,w_j)$ and the
conditional variance of its first increment at $i$ as $a_i$. Define
$$
  F(j,g,y)=K_{h+s-j}(g)K_{H_0+s-j}(y-w),\qquad
                F_j=F(j,g_j,w_j).
$$
Thus $F_j$ is a random value. The derivatives below are those of
the deterministic function, evaluated at the current time and
position. Its time derivative equals $-(F_{gg}+F_{yy})/4$.
Starting at $j=k$, write $v=h+s-j$, $v'=H_0+s-j$. Use a block
of length $L=\lfloor v^{7/8}\rfloor$, shortened to $s-j$ if
necessary, then repeat up to $s$. A full block has $L\ge r^{1/5}$
for large $r$. The sum of $L/v$ is $O(\ln r)$, by integration of
$1/v$ as $v$ decreases.

A conditional Taylor expansion over one block gives
$$
 \begin{aligned}
 \mathbb E_j F_{j+L}
    ={}& F_j+\tfrac14(F_{gg}-F_{yy})
                         \mathbb E_j\sum_{i=j}^{j+L-1}(2a_i-1)\\
       &+O\big(F_j(\ln r)^C (L/v)^{3/2}\big)+O_P(r^{-P}).          \tag{13}
 \end{aligned}
$$
Here $\mathbb E_j$ conditions on the history including the auxiliary
randomness used so far. The conditional cross moment of the two
displacements is zero. Their second moments are the conditional
expectations of $\sum a_i$ and $\sum(1-a_i)$ by orthogonality.

For the remainder, first restrict both displacements to
$\sqrt L\ln r$ in absolute value by the bounded-increment
martingale inequality. On the complement the kernels, derivatives
and displacements are polynomially bounded, so the absolute error
is negligible. If either initial coordinate relative to its center
exceeds its own width $\sqrt v$ or $\sqrt{v'}$ times $\ln r$,
the kernels in (13) and the relevant derivatives are negligible
in absolute value on the restricted event. Otherwise the kernel
ratio along the Taylor segment is bounded by a constant, since
$(L/v)^{1/2}(\ln r)^2=o(1)$. A spatial derivative costs
$O((\ln r)^C/\sqrt v)$ and a time derivative $O((\ln r)^C/v)$
relative to the kernel. Keeping the first time and second spatial
terms gives the stated remainder, including mixed terms.

For the original process the sum in (13) is, up to (7), minus the
number of zeros of $G$ in the block. In the central range just
used the error from (7) costs at most
$O(F_j(\ln r)^C (L/v)L^{-1/32})$ plus negligible error. For the
zero contribution the sign matters. We have
$$
 \frac{F_{gg}-F_{yy}}{F_j}=
   -\frac2v+\frac2{v'}+\frac{4g_j^2}{v^2}
                          -\frac{4(w_j-w)^2}{(v')^2}
                   \le \frac{4g_j^2}{v^2}.
$$
The expected number of zeros given the history is at most
$2L\exp(-g_j^2/(2L))$, by the maximal martingale inequality.
Thus the loss in a lower bound is at most $O(F_j L^2/v^2)$.
This step also covers paths already absorbed.

For the auxiliary process apply (7) up to the earlier of the block
end and $\tau$. Later terms $2a_i-1$ vanish. With (12) the total
error from this sum now has the same bound **in absolute value**
as the error from (7), after taking expectations. In detail, in the
expectation of the product of the derivative and the sum one can
remove the conditional expectation of the sum. On failure of (12)
use a polynomial bound times its negligible probability. No
conditional version of (12) is needed. On a possible shortened
last block simply bound the sum by $L$ in either argument.

The relative errors in the comparisons of consecutive expectations
sum to $O(r^{-1/256})$. Indeed $L/v\le v^{-1/8}$ and
$L^{-1/32}\ll v^{-7/256}$ on full blocks, $v\ge r^{1/4}$,
and the logarithmic factors are absorbed since $7/1024>1/256$.
Iteration costs only a bounded product and the absolute errors
remain negligible. At the initial time, by rescaling,
$$
  \mathbb E F_k=r^{-1}\left(f_{b,k}(0,w/m)+O(r^{-1/16})\right).
$$
Both initial kernel parameters divided by $r$ differ from $\nu$
by $O(r^{-1/16})$ and stay in a compact subset of $(0,\infty)$.
This proves (11) and its auxiliary version subject to (12).

## 4. Ruling out long waits before contraction

Put $R=\lceil r^{1/32}\rceil$. Call time $i$ a long wait if $G_i=0$
and the next $R$ parities agree between the two paths. If needed,
supply additional low bits at the horizon. For now choose $d$ uniformly
in $\mathcal D$ independently of $z$.

### 4.1. A direct estimate for the first range of classes

For $k\le i\le\lfloor r\rfloor-R$, first expose $z$ and the low
$i$ bits of $d$. The next $R$ bits of $d$ have each atom at most
$2\cdot2^{-R}$, by dividing the progression into full periods and
at most one extra period. The state at $i$ on the second path is an
odd affine function of the remaining bits. A given length-$R$ parity
prefix fixes one residue modulo $2^R$ by successive odd slopes.
Thus the long wait has probability at most $2^{1-R}$.

Suppose $k\le\mu r$ and $i\ge r+r^{3/4}$. Outside probability
$O(\exp(-c_3\sqrt r))$ we have $U=U_i(z)\ge k$ by the binomial tail.
For a long wait before $\tau$ we also have $U\le r-B$. The count
tie makes the state difference an ordinary integer,
$d2^{-U}+E_i(z+d)-E_i(z)$. The common parities make it divisible
by $2^R$. Except with probability $O(2^{-R/4})$, by (9),
$$
                \operatorname{dist}(d2^{-U},2^R\mathbb Z)
                                          \le 2^{1+R/2}.           \tag{14}
$$
We used (9) in the joint law before any conditioning. Now fix
$z$ in the indicated range. The progression of $d2^{-U}$ has
step $2^{k-U}\le1$ and number of terms times step at least
$2^{B-1}$. Counting the allowed intervals in successive periods
of length $2^R$, including both incomplete periods, bounds the
fraction satisfying (14) by $O(2^{-R/2})$.
The uninspected interval has length $O(r^{3/4})$.

### 4.2. The larger range using arithmetic separation

This subsection can be omitted if $k\le\mu r$. Write
$M=|\mathcal D|=2^{r-k}+O(1)$ and suppose (5) holds. Take
$i>\lfloor r\rfloor-R$ with $i\le t$. We count (14) for a fixed
$z$ with $U=i-\gamma u\le r-B$, $u=J_i(z)$. After division
by $2^R$ the step of the progression is
$$
             \xi=\frac{3^u}{2^{i-k+R}},\qquad M\xi\ge 2^{B-R-1}.
$$
Choose coprime integers $p,q$ by Dirichlet approximation with
$1\le q\le M$ and $|q\xi-p|\le 1/M$. Then $p\ge1$. We claim
$q>2^{R/2}$ for all large $r$.

Here is the precise arithmetic bound. With
$H'=\log(\max(|x|,|y|)/\gcd(|x|,|y|))$ and $xy(x-y)\ne0$ integral,
$$
 |x-y|\min(|x|,|y|)\,|xy|_2\,|xy|_3
 \ge 2^{-C r/(\ln r)^{1/4}}
                               \qquad (H'\le 12r).                 \tag{15}
$$
This is [Grid separation, Lemma 1](effective-grid-separation.md)
with the threshold from [Reserving order, Theorem 3](asymmetric-jet-elimination.md).
Set $\epsilon=C_0/(\ln r)^{1/4}$ with $C_0$ sufficiently large.
By (3) there, $\ln\mathcal A_0(2,\epsilon)\ll\epsilon^{-4}=C_0^{-4}\ln r$.
This makes the threshold at dimension two and margin $\epsilon$
at most $r^{1/3}$ for large $r$. For $H'\le\sqrt r$ the elementary bound $2^{-H'}$ suffices,
by $|xy|_2 |xy|_3\ge1/|xy|$ and $\gcd(|x|,|y|)\mid x-y$.
Otherwise use the difference and the smaller coordinate at infinity
and both coordinates at 2 and 3. Their row heights are zero. The
product of the three local maximum norms is at least $2^{H'}$.
If the left side were at most $2^{-\epsilon H'}$, that theorem
would supply a nonzero integral normal of natural log height at
most $144$, whereas the only normal line has height $H'\ln2$.
This proves (15). For a fixed proportional gap $r-k\gg r$ the
original bound in Grid separation suffices.

If $q\le 2^{R/2}$, apply (15) to
$x=3^u q,\ y=2^{i-k+R}p$. They are unequal since $2^{i-k+R}$ divides $y$ and
cannot divide $3^u q$, as $i-k+R>r-k$.
Both are below $2^{12r}$ by $u\le i\le t<6r$ and the approximation.
On the other hand the product in (15) is at most
$$
  |x-y|\cdot 3^u q\cdot 3^{-u}2^{-(i-k+R)}
                       \le q/M\le 2^{R/2+1-(r-k)}.
$$
This contradicts (15) under (5) with $C_*$ sufficiently large.

Over $M$ terms with an arbitrary initial phase, replacing the
step by $p/q$ costs at most $1/q$ in position modulo one. In any
$q$ consecutive terms of the rational progression the fraction
within $2^{1-R/2}+1/q$ of an integer is $O(2^{-R/2}+1/q)$.
An incomplete final block costs at most the count of a full block.
As $q\le M$ this proves the required $O(2^{-R/2})$ bound on the
fraction in (14). No interval of times is left uninspected in this
case.

### 4.3. From a long wait to the total delay

Take a union bound through $\lceil n+3m\ln r\rceil$ in the
preceding arguments. Markov's inequality shows that outside a
fraction $O(e^{-c_1R})$ of the class, the probability over $z$ of
any inspected long wait before $\tau$ is $O(e^{-c_1R})$ after
reducing $c_1>0$. We may also discard $d<H2^{-B/2}$ at this cost
since $M$ is large in either range.

Fix a remaining shift. For every block $[j,j+L)$ of original steps
the number of departures from zero is
$$
 |G_{j+L}|-|G_j|-
              \sum_{i=j}^{j+L-1}\operatorname{sgn}(G_i)(G_{i+1}-G_i),
                       \qquad \operatorname{sgn}(0)=0 .
$$
Both $G_{j+L}-G_j$ and the sum are martingale displacements.
The number is therefore $O(\sqrt L R)$ outside negligible
probability simultaneously on all blocks, by a union bound.
Outside the uninspected interval, a zero at an inspected time
before $\tau$ is followed within $R$ steps by a departure.
Allowing also the last $R$ steps of a block, this accounts for
$O(R+R^2\sqrt L)$ zeros there. This is $O(L^{1-1/32})$ whenever
$L\ge r^{1/5}$. In §4.1 any full block of §3 meeting the
uninspected interval has $L\gg r^{7/8}$, since $s-i\gg r$ there.
Its additional $O(r^{3/4})$ zeros also fit (12). This completes
the proof of (11) for the auxiliary process.

## 5. The remaining time after a count observation

Put
$$
   \delta=r^{-1/128},\qquad \sigma=r^{-1/64},\qquad
   \eta=r^{-1/256},\qquad \Psi_u(g)=\operatorname{erfc}(|g|/\sqrt u),
$$
where $\operatorname{erfc}(x)=2\pi^{-1/2}\int_x^\infty e^{-v^2}\,dv$.
Take $s=t-N$, $\sigma m/2\le N\le 2m\ln r$. Conditional on any
history of the original pair through $s$, the probability of equal
labels by $t$ is bounded above by
$$
                  (1+O(\eta))\Psi_{(1+\eta)N}(G_s)+O_P(r^{-P}).
                                                                    \tag{16}
$$
If both $U_s$ are at least $r+B$ and both $E_s$ at most $2^{B/4}$,
there is a lower bound
$$
                  (1-O(\eta))\Psi_{(1-\eta)N}(G_s)-O_P(r^{-P}).
                                                                    \tag{17}
$$

To prove these bounds first ask for a count tie, including a tie
already present at $s$. Until the first tie the signs of the active
increments can be supplied by one stream of independent fair signs.
A separate stream supplies the inactive signs. The decision between
them precedes each sign. Thus for $G_s\ne0$ the tie occurs at the
hitting time of zero in active steps from $G_s$. By (7), except
with negligible probability, a tie by $t$ implies this hitting
time is at most $\lceil(1+\eta)N/2\rceil$. Conversely, a hitting
time at most $\lfloor(1-\eta)N/2\rfloor$ implies a tie by
$s+\lfloor(1-\eta/2)N\rfloor$ with the same accuracy. Indeed
until and including the step into the tie all pre-step gaps are
nonzero and $N^{-1/32}=o(\eta)$. These implications use a free
stream, without conditioning on the number of active steps.

For a free simple walk and starting distance $j>0$, the probability
of hitting zero within $q$ steps is
$\Pr(S_q\ge j)+\Pr(S_q>j)$ by reflection, with $S_0=0$.
For $j\le \sqrt q\ln r$ it equals
$\operatorname{erfc}(j/\sqrt{2q})(1+O((\ln r)^C/\sqrt q))$
up to negligible absolute error. Indeed Stirling's formula up to
$2\sqrt q\ln r$ gives twice the Gaussian density of variance $q$
on the accessible lattice with relative error
$O((\ln r)^4/q)$. On cells of length two the logarithmic
derivative costs $O(\ln r/\sqrt q)$, including displacement of
the boundary by a bounded distance by the Gaussian tail ratio.
Further tails are negligible, as are both probabilities when
$j>\sqrt q\ln r$. Rounding the time by one costs at most the
stated error. For $j=0$ the tie probability is one. This proves
(16) and the count part of (17).

Under the extra hypotheses of (17), all future $U$ remain above
$r$ and both additive errors remain below $2^B$ except with
negligible conditional probability. Indeed apply the increment
bound after (10) to all future subintervals. Each factor
$2^{U_i-U_j}$ is then at most $2^{B/4}$ for $s\le i\le j$.
The affine formula carries the initial error with such a factor
and adds at most $N$ terms bounded by the same factor. At the
first tie the state difference is therefore an integer of size
at most $1+2^{B+1}$ except with negligible error. Test this bound
at that stopping time. The state of either trajectory is then
Haar conditional on the history. For a nonzero difference apply
SY (1) to a consecutive block spanning both states, translating
the Haar input by the smaller offset. With at least $\eta N/2$
steps left its failure probability is
$O((1+B)/\sqrt{\eta N})=o(\eta)$. A zero difference already
gives success. Averaging this conditional estimate **only over
early ties** gives the relative loss in (17).

### 5.1. Integrating the heat comparison

For either pair $(g_s,w_s)$ of §3 put $X_s=w_s/(2cm)$ and
$F(x)=f_{b,k}(0,2cx)$. For any interval $I$ of length at most
$2\delta$ let $I^-$ delete a margin $\sigma/4$ at either end
(take the empty interval if needed), and $I^+$ add these margins.
For $u=(1\pm\eta)N$ the original pair satisfies
$$
 \begin{split}
 l\mathbb E\left[{\bf1}_{X_s\in I}\Psi_u(g_s)\right]
   &\ge \frac{4c}{\sqrt\pi}\sqrt{\frac u m}
           \left(\int_{I^-}F(x)\,dx-O(|I|r^{-1/256})\right)
           -O_P(r^{-P}).
 \end{split}                                                       \tag{18}
$$
For the auxiliary pair at a shift outside the exceptional set
the reverse inequality holds with $I^+$ in place of $I^-$ and
positive errors, using $|I^+|$ in the error.

Indeed integrate $K_{H_0}(w_s-w)$ in $w$ over $2cm I^-$ for
a minorant, or $2cm I^+$ for a majorant, up to negligible absolute
error. This follows from $\sigma m/\sqrt{H_0}=r^{1/64}$.
For the other factor use
$$
  \Psi_u(g)=\frac2\pi\int_0^\infty
      \exp(-(1+y^2)g^2/u)\frac{dy}{1+y^2}.                         \tag{19}
$$
Differentiation in $|g|/\sqrt u$ and the value at zero prove the
identity. Truncate at $Y=r^{1/16}$ for a lower bound. For the
upper bound dominate the tail by $O(1/Y)$ times its exponential
at $Y$. For $0\le y\le Y$ put $h=u/(1+y^2)$. It belongs to the
range of (11), and the exponential is $\sqrt{\pi h}K_h(g)$.
The integrated scalar factor is
$$
       \frac{2\sqrt u}{\sqrt\pi}\int_0^Y
                \frac{dy}{(1+y^2)^{3/2}}
             =\frac{2\sqrt u}{\sqrt\pi}(1+O(Y^{-2})).
$$
The upper tail majorant contributes $O(\sqrt u/Y^2)$ to this
factor. Apply (11), change variables $w=2cm x$ and use $l^2=m$,
$m^2=r$. This gives (18) and the stated upper version.

## 6. Slicing by the sum of the two counts

For this section first take $X_j=W_j/(2cm)$ on the original pair.
Except with negligible probability,
$$
 \begin{aligned}
 |X_t|&\le\ln r,\\
 |G_i-G_j|+|W_i-W_j|&\le l(\ln r)^2
             \qquad (t-2m\ln r\le i\le j\le t).
 \end{aligned}                                                      \tag{20}
$$
These are bounded-increment martingale estimates. The second
implies $|X_i-X_j|=o(\sigma)$ throughout that time interval.
The density $f_{b,k}$ in (2) and its first derivatives have uniform
Gaussian tails. Indeed the widths $\nu$ are bounded above and away
from zero, and $G_k/m,W_k/m$ have uniform subgaussian tails.
On every fixed compact set $f_{b,k}$ is also bounded away from
zero, by restricting these two random shifts to a sufficiently
large fixed box. This proves the bounds following (2).

### 6.1. Lower bound at every shift

Take grid points $x=a-\sigma-j\delta$ for integers $j\ge0$ down to
$x\ge-\ln r$. For each use
$$
       s=\lfloor n+x m\rfloor,\qquad
       I=[x-\delta+\sigma,x-\sigma].
$$
The events $X_s\in I$ for different grid points are disjoint
outside the negligible event in (20), by their margins. Consider
histories through $s$ with $X_s\in I$, $|G_s|\le l(\ln r)^2$
and both errors $E_s\le 2^{B/4}$. Equation (8) gives
$$
       \min(U_s(z),U_s(z+d))
               \ge r+\mu\sigma m-O(1+l(\ln r)^2)\ge r+B .
$$
Use (17) on these histories. On removing the restrictions on $G_s$
and $E_s$ from its main term the errors are negligible. For $G_s$
this uses the tail of $\Psi_u$ for $u\le 3m\ln r$, and for $E_s$
it uses (9). Thus each grid point contributes the lower bound in
(18) with $u=(1-\eta)(t-s)$ and factor $1-O(\eta)$, up to
negligible errors. There are polynomially many grid points.

The sum gives (3). In detail the missing portions of each cell
have total length $O(\sigma)$, and the top omitted interval has
length $\sigma$. The bottom tail past $-\ln r$ is negligible.
Replacing $\sqrt{u/m}$ by $\sqrt{(a-y)_+}$ inside the cell at
$y$ costs $O(\sqrt{\delta}+\eta\sqrt{\ln r})$, using
$(t-s)/m=a-x+O(1/m)$. Since $F$ is bounded the total error is
$$
        O\left((\ln r)^C(\sigma/\delta+\sqrt\delta+\eta
                                          +r^{-1/256})\right)
                                  =O(r^{-1/512}).                 \tag{21}
$$
The integral left over is precisely (2).

### 6.2. Matching upper bound

Fix a shift outside the exceptional fraction of §4, so
$d\ge H2^{-B/2}$. If the labels agree at $t$, then $G_t=0$ and
$d2^{-U_t(z)}=|E_t(z+d)-E_t(z)|$. On (10) this forces
$U_t(z)\ge r-B$, so $X_t\le a+\sigma$ for large $r$.

Cover $[-\ln r,a+\sigma]$ by cells $[x,x+\delta]$, starting at
$-\ln r$ and taking $x\le a+\sigma$ with spacing $\delta$.
For each cell take
$$
       s=\lfloor n+(x-2\sigma)m\rfloor,\qquad
       I=[x-\sigma/4,x+\delta+\sigma/4].
$$
Here too $\sigma m/2\le t-s\le2m\ln r$. On (20) a merger in
this cell requires $X_s\in I$ and $|G_s|\le l(\ln r)^2$.
By (8) both $U_s$ are at most
$r-\mu\sigma m$ for large $r$. By (10) all earlier values are
at most $r-\mu\sigma m+B<r-B$. In particular $\tau>s$.

Thus on the original history at $s$ we can require $X_s\in I$
and $\tau>s$, and apply (16) to the future without a further
restriction on it. In the resulting upper bound the two processes
have identical counts at $s$ on $\{\tau>s\}$. Drop this event
after switching to the auxiliary pair. The upper version of
(18) now applies with $u=(1+\eta)(t-s)$. Adding over the cells
gives the integral (2) with error (21). The total overlap added per
cell has length $O(\sigma)$ and the last cell extends at most
$\delta+\sigma$ past $a$, costing $O((\delta+\sigma)^{3/2})$ there.
This proves (4). Combining (3) and (4) proves the minimum assertion.

### 6.3. The coefficients of the bit classes

At $k=0$ use the individual contraction date density
$f_1(x)=\sqrt{2}c K_D(\sqrt{2}cx)$, of variance
$D/(4c^2)=\gamma^2/(4\mu^3)$. Then
$$
        K_D(0)K_D(2cx)=\frac{f_1(x)^2}{2c^2}.
$$
This proves the identification with [Critical coalescence (3)](critical-coalescence.md).

For any $k$ put $Y_1=(2J_k(z)-k)/m$ and
$Y_2=(2J_k(z+d)-k)/m$. They have the same law. The integrand in the
expectation defining $f_{b,k}(0,w)$ equals
$$
               K_\nu(0)\sqrt{K_\nu(w-Y_1)K_\nu(w-Y_2)} .
$$
The arithmetic mean bounds the geometric mean and gives equality
when $b=0$. In that class the common $Y$ is a sum of $k$ independent
fair signs divided by $m$. Replacing the signs one at a time by
independent standard Gaussians in $\mathbb E K_\nu(w-Y)$ costs
$O(k/m^3)$ by bounded third derivatives. This produces
$K_{\nu+2k/r}(w)$. To integrate this estimate in (2) with error
$O(1/m)$ one may perform the replacements directly on
$$
      y\longmapsto\int_{-\infty}^a K_\nu(2cx-y)\sqrt{a-x}\,dx .
$$
Its first three derivatives are uniformly bounded. For each derivative
subtract the constant $\sqrt{(a-y/(2c))_+}$ from the weight on the
full real line with the positive part used. The derivative kernel
has integral zero and Gaussian tails, and the remaining difference
is bounded by $\sqrt{|2cx-y|/(2c)}$. This proves (6) for $b=0$.
For valuation exactly $k$, one extra bit changes the two scaled counts
by $O(1/m)$ and $\nu$ by $1/r$. The same integrals have bounded
first derivatives after expectation, by the subgaussian tails, so
the change from $C_{0,k}$ is $O(1/m)$.

Finally in the ranges of (4), each class minimum is at least the
unrestricted minimum, and one class contains a minimizing shift.
Applying the formula for both minima proves the last assertion
of Corollary 2.

## 7. Positive starts, including the basin of 1

For any $X\ge1$ the number of positive integers $X\le x<2X$
with $L_t(x)=L_t(x+d)$ is $X P_t(d)+O(2^t)$ by periodicity
on binary cylinders. For state equality alone at most one more
integer per cylinder qualifies. Thus for $H\le X^{c_0}$, with
a sufficiently small fixed $c_0>0$, both counts have the same
asymptotic formulae as in Theorem 1 upon division by $X$.

There is a relative transfer to the basin of 1. Let $p_1>0$ be
its natural density, using [Integer clocks (35) and §9](../integer-clocks.md).
Uniformly in $d$ in the same range, on reducing $c_0$ if necessary,
$$
 \#\{x\in[X,2X)\cap\mathbb N:L_t(x)=L_t(x+d),\ x\to1\}
                        =(p_1+o(1))X P_t(d).                       \tag{22}
$$
The second input also reaches 1 in this event. Neither can have hit
1 before $t$, since $X>2^t$ for large $X$ and each step reduces
the input by at most a factor two. Hence their first visits occur at
the same shortcut and ordinary times and have the same odd counts.

To prove (22), on one successful binary cylinder put $u=J_t(x)$,
$Q=3^u$, $Y=XQ/2^t$. The state $T^t x$ runs bijectively through
one progression modulo $Q$ in $[Y+E_t,2Y+E_t)$. Here
$0\le E_t\le(3/2)^t=o(Y)$ by the affine recurrence, uniformly for
small $c_0$. Also $Y\ge X/2^t\to\infty$. The unrestricted fraction
in this interval reaching 1 tends uniformly to $p_1$.
[Integer clocks (34a)](../integer-clocks.md) at
$p=\lfloor(\log Y)/8\rfloor$ gives the same fraction on this
progression up to $o(1)$. Indeed $Q\le3^t\le Y^{\kappa_0}$ for
the small fixed power permitted there, and reaching 1 is a function
of the state after $p$ more shortcuts because the cycle through 1
continues. Sum over successful cylinders. Their sizes are uniformly
$(1+o(1))X/2^t$. This proves (22). The density error in (22)
need not have the power saving of (3)–(4).

These statements describe mergers at a specified finite time.
They neither rule out a single divergent orbit nor exclude another
positive cycle.
