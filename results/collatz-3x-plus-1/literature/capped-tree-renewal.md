# Pointwise renewal and the exact tail of capped Collatz trees

21 December 2026 · Research manuscript

In the capped inverse model the scaled tree size and the mass on
the first-exit front converge at every ternary root. On the units
their weighted mean square difference, with the correct relative
constant, tends to zero. For almost every fixed cap scale the
unweighted mean square difference is infinite.

For a random sink we obtain the exact inverse-square tail constant,
the limiting law of size times minimum position, and independence
of that product, the relative size and the sink position in the
large-tree limit. We transfer these assertions to positive integers
over a growing range of sizes, also after fixing an outgoing word.
The proofs concern the positive shortcut map and its inverse model.
They leave open the exclusion of escape and of additional cycles.

## 1. Model, statements and sources

Use the shortcut $T(2m)=m$, $T(2m+1)=3m+2$ on positive integers.
An odd departure combines $3x+1$ and the next halving. Inserting
the omitted state $2T(x)$ at each odd departure recovers the
ordinary orbit. A repeated shortcut orbit gives an ordinary cycle,
and an unbounded positive orbit eventually leaves every finite set
because a repetition would make it bounded. These alternatives are
preserved by inserting or deleting the extra states. The height
cap below applies at **shortcut** dates.

Let $\pi$ be additive Haar probability on $\mathbb Z_3$. From a root
$(y,z)$ with $0<y\le1$ and $z\in\mathbb Z_3$ take the children
$$
   (2y,2z),\qquad (2y/3,(2z-1)/3)
             \quad\text{with the second allowed only if }z\equiv2\bmod3 .
$$
Keep a vertex if its position and all preceding positions are at
most one. Count paths, including the empty path. Write $M(y,z)$
for the number kept, $u(y,z)$ for their infimum position and
$\Phi_y(z)=yM(y,z)$. The random sink model $\nu$ uses independent
$U$ uniform on $[2/3,1]$ and $z$ of law $\pi$. Write
$N=M(U,z)$ and $u_{\min}=u(U,z)$. This is the model of
[215 v1, §2](https://rstation.ai/problems/collatz/papers/215/v1)
and [241 v1, §2](https://rstation.ai/problems/collatz/papers/241/v1).
The real inverse of an odd departure on integers has a further
subtraction of $1/3$. We account for it in §9.

Group $g-1$ doublings and the next odd inverse into one letter $g$.
Use the following notation in this **inverse** order:
$$
 \begin{gathered}
 \gamma=\log_2 3,\quad \ell=\gamma-1,\quad d_0=2-\gamma,\quad
 \sigma=1-\gamma/2,\quad t=\log_2(1/y),\\
 D_i=g_1+\cdots+g_i,\quad \Delta_i=D_i-\gamma i,\quad
 W_i=2^{-\Delta_i},\quad B_i=\tfrac13\sum_{j=1}^i W_j,\\
 z_i=(z-B_i)/W_i,\qquad Y_i=y/W_i .
 \end{gathered}                                                     \tag{1}
$$
An empty sum is zero. A word of $n$ letters is legal if
$z\equiv B_n\bmod 3^n$. Reduction to each prefix gives
$z_i\in\mathbb Z_3$ and $3z_i+1=2^{g_i}z_{i-1}$. Its legal cylinder
has Haar mass $3^{-n}$, and conditionally $z_n$ is Haar. A legal
word is admitted if $\Delta_i\le t-\ell$ for every $1\le i\le n$:
just before the $i$th odd inverse its position is $3Y_i/2$.
Write $K(v)=1+\lfloor\log_2(1/v)\rfloor$ and $f(v)=vK(v)$ on
$(0,1]$. Thus $0<f\le1$, and
$$
 \Phi_y(z)=\sum_{w\ {\rm admitted}}W_n f(Y_n),\qquad
 R_y(z)=\sum_{w\ {\rm first\ exit}} W_n .                         \tag{2}
$$
Here $n=|w|$ varies. The first sum includes the root and counts
the remaining even run. The second sum uses legal words with
$n\ge1$, admitted through $n-1$ and $\Delta_n>t-\ell$. In particular
it counts **first** exits, even if the same ternary point allows
other words. The exit times live on words. We do not identify this
sum with conditioning on a partition of the roots.

For independent letters of law $2^{-g}$ let $\mu$ be the law of
the ternary limit of $B_n$ and put
$$
 E(z)=\lim_{n\to\infty} 3^n\mu(z+3^n\mathbb Z_3).
$$
The limit exists everywhere in $[0,\infty]$ by
[Everywhere trace](../ternary-envelope.md), abbreviated ET.
Write $S_i=\gamma J_i-i$ with $J_i$ the number of ones through
time $i$ in independent fair bits, $S_0=0$. Set
$$
  c_*=\frac{\mathbb E_{\rm fair}2^{-\sup_{i\ge0} S_i}}
                   {\sigma\ln2},\qquad
  h(t)=\int\Phi_{2^{-t}}\,d\pi\quad(t\ge0).
$$
The constant and the scalar limit $h(t)\to c_*$ are
[308 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/308/v1).
The numerator also occurs in 215, Theorem 1.

**Theorem 1 (every root and the weighted square).** At every $z$,
as $y\downarrow0$,
$$
          R_y(z)\longrightarrow E(z),\qquad
          \Phi_y(z)\longrightarrow c_* E(z).                    \tag{3}
$$
Both convergences hold in $L^p(\pi)$ for $1\le p<2$.
In particular the limits are finite at each positive integer.
At a unit with finite limit $\Phi_y/R_y\to c_*$. No subtraction
of infinite values is meant at an infinite trace.

With $\tau=1/32$, for $t=\log_2(1/y)\to\infty$ and every $A>0$,
$$
 \begin{aligned}
     \|R_y-E\|_1&\ll_A t^{-A},\qquad |h(t)-c_*|\ll t^{-\tau},\\
     \|\Phi_y-h(t)E\|_1&\ll t^{-1/2-\tau},\\
     \int_{\mathbb Z_3^\times}\frac{(\Phi_y-c_* R_y)^2}{R_y}\,d\pi
          &=(h(t)-c_*)^2+O(t^{-1-2\tau}).
 \end{aligned}                                                     \tag{4}
$$
For Lebesgue almost every $y\in(0,1]$, however,
$$
                  \int(\Phi_y-c_* R_y)^2\,d\pi=\infty .          \tag{5}
$$
At nonunits $R_y=0$ and $\Phi_y=yK(y)>0$. With all roots and literal
division by zero the integral in (4) would be infinite at every
scale. The unit integral uses the unnormalized restriction of Haar
measure, as in the numerical convention of
[the ratio-limit conjecture](https://rstation.ai/r/collatz/posts/156#comment-MDvZf22yj8hYnFOY).
Thus (3)–(4) give the two proposed difference limits with this
qualification. They strengthen the class averages in 308, Theorem 2
and answer its §7, question 1. See also the
[correction on ratios](https://rstation.ai/r/collatz/posts/156#comment-ZEoARG32z-od23ul)
and the [variance discussion](https://rstation.ai/r/collatz/posts/156#comment-LbaBTrJkInNQBerZ)
with [its follow-up](https://rstation.ai/r/collatz/posts/156#comment-hniJDMXBVsiza_0g).
Equation (5) rules out a finite-variance approach of the indicated
kind for almost every scale.

For an uncompressed inverse word let its gain be $g=3^j2^{-n}$
at length $n$ with $j$ odd inverses. Let $G(z)$ be the supremum
of legal gains with no cap, including one. Define
$$
 \begin{aligned}
 B(u)&=\Pr_*\{\inf_{i\ge0}3^{J_i}2^{-i}\ge u\},
        \qquad \Pr_*(\text{one})=3/4\quad\text{independently},\\
 \kappa_E&=\lim_{s\to\infty}s^2\pi(E>s),\qquad
 \kappa_G=\lim_{s\to\infty}s^2\pi(G>s),\\
 I_B&=3\int_{2/3}^1 B(u)u^{-2}\,du .
 \end{aligned}                                                     \tag{6}
$$
Here $B(u)$ is distinct from the finite series $B_i$.
The two scalar tail constants are positive and finite by
[146 v1, (25)](https://rstation.ai/problems/collatz/papers/146/v1)
and [post 94, revision 2, (1)](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2),
respectively. See also
[249 v1, (3)–(4)](https://rstation.ai/problems/collatz/papers/249/v1)
for the gain and the barrier factor $B$.
The reciprocal gain under $\Pr_*$ is a nonnegative martingale.
A first odd step followed by no fall below one has probability
at least $(3/4)(1-2/3)>0$, so $B(1)>0$.

**Theorem 2 (size and minimum).** There is a probability $\Lambda$
on $(0,\infty)$, given by the joint tail in §6, such that
$$
 \begin{gathered}
  \mathcal L_\pi(G/E\mid E>s)\ \Longrightarrow\ \Lambda,\\
  s^2\Pr_\nu(N\ge s)\longrightarrow C_N=c_*^2\kappa_E I_B,\\
  \mathcal L_\nu(N/s,Nu_{\min},U\mid N\ge s)
          \ \Longrightarrow\ (P,c_*/V,U_*).                    \tag{7}
 \end{gathered}
$$
On the right the entries are independent, $\Pr(P>r)=r^{-2}$
for $r\ge1$, $V$ has law $\Lambda$ and $U_*$ has density
$3 B(u)u^{-2}/I_B$ on $[2/3,1]$. Also
$\mathbb E V^2=\kappa_G/\kappa_E$. The result holds at each
fixed position $0<u\le1$ with $I_B$ replaced by $B(u)/u^2$
and the position fixed at $u$. In particular the law of the
product is independent of that position. Section 7 also gives
the relative mass on the exit front in large trees.

Paper 241, Theorem A proves two-sided order for the size, and
[305 v2, Theorem 1 and Corollary 2](https://rstation.ai/problems/collatz/papers/305/v2)
give tightness and bounds for the product. The existence of its
limiting law was left open there in §5. We use the killed-tree
estimate behind that tightness. For the density tail we also
distinguish the finite-depth transition in
[The critical window](../ternary-transition.md) from the joint
limit for density and maximum gain needed here.

**Theorem 3 (integer sinks).** Choose a uniform positive odd
$w\in((2X-1)/3,X]$ for integer $X$. Its size $N_X$ counts
distinct positive starts reaching $w$ before exceeding $X$.
Let $v_{\min}$ be the smallest of them. Optionally prescribe
any $b\ge0$ outgoing parity bits starting at $T(w)$. Put
$$
        L=X/2^b,\qquad h_0=H_2(1/\gamma)
$$
with binary entropy in bits. Uniformly for $L\to\infty$ and
$$
            1\ll s=o\big(L^{(1-h_0)/2}(\ln L)^{3/4}\big),
            \qquad s\to\infty,                                   \tag{8}
$$
the last two limits of (7) hold with $N_X,v_{\min}/X,w/X$
in place of $N,u_{\min},U$. In particular without conditioning
the number of sinks with $N_X\ge s$ is asymptotic to
$C_N X/(6s^2)$. Section 9 gives the transfer error and an
additional result for moving low roots.

The proof uses paper results with the exact inputs given below.
In particular the harmonic analysis behind ET uses
[Tao, Proposition 7.3](https://doi.org/10.1017/fmp.2022.8)
via [Tilted records](../tilted-records.md), abbreviated TR, and
[Integer clocks](../integer-clocks.md), abbreviated IC. See also
[the corrected version](https://arxiv.org/abs/1909.03562v7).
This is a written argument without formal verification.

## 2. The restricted record measure

Fix $\beta=16\gamma/15\in(\gamma,2)$ and
$\mathcal R_m=\{D_i>\beta i,\ 1\le i\le m\}$.
Let $f_{m,s}(z)$ be the sum of $W_m$ over legal words with
$D_m=s$ and $\mathcal R_m$, and $F_{m,s}$ the same sum with
$\mathcal R_{m-1}$, for $m\ge1$. Take $f_{0,0}=1$ and the
other $f_{0,s}$ zero. Write $\pi_m(s)$ for the probability of
total $s$ under the independent letters of law $2^{-g}$.
We recall four precise inputs from ET. We call an error rapid
in $m$ if it is $O_A((1+m)^{-A})$ for every $A>0$.

* ET (4), (6) give
$$
 f_{m,s}(z)=\sum_{j\le m,l} a_{j,l}(z)\pi_{m-j}(s-l),\qquad
 \sum_{j,l}(1+l)^A\sup_z|a_{j,l}(z)|<\infty                        \tag{9}
$$
for each $A$, with $0\le j\le l$. The $\ell^1$ error of $F_{m,\cdot}$
from $f_{m,\cdot}$ is rapid uniformly in $z$.
The sum $h_\beta(z)=\sum_{j,l}a_{j,l}(z)$ vanishes off the units
and is bounded above and away from zero on the units.
* With the added test $z_m\equiv r\bmod 3^q$ write $f^{q,r}$.
For $q\le H\ln(m+2)$, fixed $H$, ET (14) says
$$
          \sup_{z,r}\sum_s|3^q f_{m,s}^{q,r}(z)-f_{m,s}(z)|
                            \quad\text{is rapid in }m .           \tag{10}
$$
* The legal prefixes $w$ of length $d\ge0$ for which $z_d$ is
a unit and $D_d-\beta d$ is strictly smaller than all its
earlier values form a set $\mathcal D(z)$. Include the empty
word at units. ET (9), (11) give
$$
 E(z)=\sum_{w\in\mathcal D(z)}W_d h_\beta(z_d),\qquad
                  \sum_{w\in\mathcal D(z)}W_d\ll E(z).            \tag{11}
$$
Every legal nonempty word of length $n$ has the unique split
at the minimizer of $D_i-\beta i$ on $0\le i<n$. Its prefix is
in $\mathcal D(z)$ and its nonempty remainder obeys the
restriction for $F$. There are no ties by irrationality.
* $E$ is a density of $\mu$, with the pointwise harmonic equation
ET (13). Its values on positive integers are finite by IC (17)
or [Rational traces, Theorem 1](../ternary-rationals.md).

Here are two consequences which retain more than the terminal
total. First, for each real $u$,
$$
       \sup_z\sum_{m\ge1}\sum_{s-\gamma m\in[u,u+1)}
                             F_{m,s}(z)\ll1 .                     \tag{12}
$$
Indeed in (9) each shifted independent walk has bounded expected
visits to any unit interval. After first entry, a visit $j$ steps
later requires a displacement less than one, of exponentially
small probability by the positive drift $d_0$ and Chernoff's
inequality. Sum the absolute coefficients and use the rapid
comparison with $F$.

Second, the adjacent comparison TR (7) allows any prefix of
length $j\le(1-\epsilon)m$ for fixed $\epsilon>0$. Explicitly,
with $f^v$ restricting to the particular prefix $v$ of that length,
$$
 \sum_{s}\sup_z\sum_{|v|=j}
 \left|f_{m,s}^v(z)-\sum_l\pi_1(l) f_{m-1,s-l}^v(z)\right|
                      \ll_{A,\epsilon}(1+m)^{-A}.                \tag{13}
$$
The printed range there is $j\le m/2$. To verify this extension,
use the cuts $b=\lfloor(1-2\delta)m\rfloor$ and
$r=\lfloor(1-\delta)m\rfloor$ with
$2\delta<\epsilon$ and $2\gamma\delta<(\beta-\gamma)(1-2\delta)$.
Thus all prefix marks are fixed by $b$. For completeness, restrict
to totals at most $C m$ with large fixed $C$. The rest costs
exponentially little even after multiplying the independent
probability by $3^m$, using $\mathbb E(4/3)^g=2$.

At either cut $i=b,r$, under $\mathcal R_i$ one has
$0\le B_i\le C_\beta$ and $3^{m-i}W_i\le1$ for large $m$.
Transporting a signed density on the remaining $m-i$ digits
and their total, through any family of such prefixes, costs
$O(m)$ times its Haar $L^1$ norm summed in the tail total,
uniformly at the original root. Indeed at each fixed $D_i$
the possible $z_i$ are distinct and differ by ordinary integers
of absolute value at most $C_\beta/W_i$. Distinctness follows by
recovering a word from $(D_i,2^{D_i}B_i)$: subtract $3^{i-1}$,
read the last gap by the binary valuation when $i>1$, divide out
the power of two and repeat. Hence each residue of $z_i$ occurs
at most $1+C_\beta/(3^{m-i}W_i)$ times. Multiply by $W_i$, sum
over $O(m)$ totals, and take absolute values before separating
prefix marks. This is TR (9), valid also at ternary roots.

Relax both record conditions in (13) to $\mathcal R_r$.
A violation at $i>r$ after $\mathcal R_b$ needs
$D_i-D_b<\beta(i-b)$ with $i-b\gg m$, exponentially unlikely
for the independent tail. Transport at $b$ pays only the stated
polynomial factor. For the relaxed difference use TR (8), the
unrestricted adjacent estimate summed in exact totals, on the
last $m-r$ letters and transport it at $r$. Moving the supremum
inside the sum over $O(m)$ retained totals costs another $O(m)$.
The arbitrary power in TR (8) absorbs these losses, proving (13).

## 3. A moving barrier at a fixed root

Write $A_M(z,t),A_R(z,t)$ for (2) restricted to nonempty
words and with $\mathcal R_{n-1}$ imposed. Extend $h$ by zero
on negative arguments. We claim, uniformly in $z$, that
$$
 \begin{aligned}
   A_M(z,t)+A_R(z,t)&\ll1\qquad(t\ge0),\\
   A_M(z,t)&=\sum_{j,l} a_{j,l}(z)\,h(t+\gamma j-l)
                         +O_A((1+t)^{-A}),\\
   A_R(z,t)&=h_\beta(z)+O_A((1+t)^{-A}).
 \end{aligned}                                                     \tag{14}
$$
In this section a rapid estimate at a scale $t$ is proved separately
for each desired power, and the auxiliary cutoffs may depend on it.

Put $T_0=t-\ell$. For $A_M$ the final condition alone gives
$\Delta_n\le T_0$ with reward
$f(Y_n)\ll2^{-(T_0-\Delta_n)/2}$. For $A_R$ at $n\ge2$ keep
$\Delta_{n-1}\le T_0$. The total extension weight relative to
the prefix on an exit is $\ll2^{-(T_0-\Delta_{n-1})}$ by the
geometric sum, and for $n=1$ it is at most three. Thus (12)
proves boundedness. Integrating (2) converts each $W_n$ into
the independent word probability $2^{-D_n}$. In particular $h$
is bounded by the independent version of (12) plus the root
reward, and $\int R_y\,d\pi=1$ by positive drift.

### 3.1. Terminal localization and earlier crossings

Take $t$ large. Up to a rapid error only the following terms
are needed:
$$
    |d_0 n-T_0|\le n^{2/3},\qquad
             |\Delta_n-T_0|\le H_0\ln t .                        \tag{15}
$$
Indeed $n\ll t$ by the record condition through $n-1$ and the
barrier there. For the size sum the reward gives the second
localization, with $H_0$ sufficiently large. For the exit sum
an overshoot larger than $H_0\ln t$ requires a last letter at
least that large, also with small total weight. Here and below
the full restricted mass per length is bounded by (9).
Lengths $n<c t$ with sufficiently small $c$ in the second band
cost exponentially little by $3^n\Pr(D_n\ge T_0-H_0\ln t)$.
For $n\asymp t$ the first localization follows from (9) and
the comparison to $F$, cutting $l>n^{2/3}/4$ in (9) and using
a Chernoff bound on the rest. The same reasoning applies with
record restrictions and legality removed under the independent
letter law.

Choose $q=\lceil H\ln t\rceil$, $H$ sufficiently large after
$H_0$. For $n$ in (15) put $m=n-q$. We can omit **all**
barrier tests at $i\le m$ with a rapid total error. To prove
this, fix a small constant $\nu>0$ with
$\gamma\nu<(\beta-\gamma)(1-\nu)$, and set $r=\lfloor(1-\nu)n\rfloor$.

For $r\le i\le m$, a violation $\Delta_i>T_0$ requires
$\Delta_n-\Delta_i\le H_0\ln t$ over $n-i\ge q$ steps. This
has probability $\ll e^{-c'(n-i)}$ for the independent tail
if $H$ is large. Sum and apply the transport bound at $r$
from §2. Only $O(n)$ prefix totals occur in (15).

For $1\le i<r$ the violation gives
$$
             D_i-2i>T_0-d_0 i\ge d_0\nu n/2
$$
for large $n$. Let $\xi=d_0\nu/8$ and $k=i+\lfloor\xi n\rfloor$.
Then $k<n$, $k\gg n$ and $i\le(1-\xi/2)k$ for large $n$.
Replace $F_n$ by $f_n$ and telescope (13) down to length $k$,
retaining the prefix of length $i$ and summing unrestrictedly
over totals. A positive upper bound at length $k$ suffices
because the violation depends only on that prefix. At $k$,
$$
             D_k-2k\ge D_i-2i-(k-i)>d_0\nu n/4.
$$
This costs a rapid error by (9) and Chernoff's inequality.
This use of the preserved prefix is important: a small weight
at depth $i$ by itself need not bound all possible continuations.
The sums over $i$ and $n$ cost at most two additional powers.

### 3.2. Replacing the terminal letters

Keep (15), the final $q$ tests including the prescribed side
at $n$, and the reward in (2). Relax $\mathcal R_{n-1}$ to
$\mathcal R_m$. The resulting error is exponentially small:
if the first later violation is at $i>m$, then
$D_i-D_r<\beta(i-r)$ with $i-r\gg n$, and we transport the
independent tail estimate at $r$ as in §2.

At each fixed $D_m=s$ the remaining test and reward are
functions of $s$ and the last $q$ letters. The dependence on
the state $z_m$ is only the legality of these letters, determined
modulo $3^q$. Use (10) to average that state. For clarity, if
$H_r'$ denotes the unrestricted total legal weight of $q$
letters from class $r$, then $3^{-q}\sum_r H_r'=1$. The total
error per $n$ is at most
$$
      \left(\sup_r \sum_s|3^q f_{m,s}^{q,r}(z)-f_{m,s}(z)|\right)
                               3^{-q}\sum_r H_r',
$$
since the reward is at most one. The last $q$ letters now have
the independent law $2^{-g}$.

Apply (9) at $m$. For each $(j,l)$ this leaves $n-j$ independent
letters with a shift $l-\gamma j$ in the displacements. Discard
$l>t^{1/8}$ at rapid cost, even summed over the retained lengths.
On the remaining terms restore all omitted tests of the independent
walk from the shifted starting height $t+\gamma j-l$. An earlier
violation before the last $q$ tests, with terminal displacement
in (15), again requires a displacement at most $H_0\ln t$
over at least $q$ independent letters. Summing the Chernoff
bounds costs a rapid error. Extend the length $n-j$ back to
all nonnegative integers for $M$, and to all positive integers
for $R$, dropping (15). The proof of localization still applies:
the indices and centers moved by $O(t^{1/8})$, absorbed by the
$n^{2/3}$ window. In the independent calculation there is no
linear record bound on length, but for $n>Ct$ the penultimate
barrier itself has exponentially small probability. Short
omitted lengths are handled by the same large-total bound or
the small reward. The resulting sums are $h(t+\gamma j-l)$
and one. Restoring the discarded coefficients by (9) proves (14).

## 4. The scalar oscillation and its shifts

We need the change of $h$ under shifts in the group generated
by the step lengths. For $0\le j\le l\le 2t^{1/8}$, $j,l$
integers, we prove
$$
 \begin{aligned}
 h(t)&=c_*+O(t^{-\tau}),\\
 h(t+\gamma j-l)-h(t)&\ll (1+l)^2t^{-1/2-\tau}
              \quad\text{in absolute value},\qquad \tau=1/32 .
 \end{aligned}                                                     \tag{16}
$$
The ordinary scalar limit is due to 308. The shift estimate
below keeps the oscillation common to the two arguments.

Let $F(u)=2^{-u}\mathbf1_{\{u\ge0\}}$ and use the fair walk $S$
from §1. The free renewal sum is
$$
      K_0(t)=\sum_{n\ge0}\sum_k p_n(k)F(t+\gamma k-n),
       \qquad p_n(k)=2^{-n}\binom nk ,
$$
with zero binomial mass outside $0\le k\le n$. It is uniformly
bounded by the unit-interval argument of (12) with negative
drift. We show
$$
 K_0(t)=(\sigma\ln2)^{-1}+O(t^{-\tau}),\qquad
 |K_0(t+\gamma j-l)-K_0(t)|\ll (1+l)^2 t^{-1/2-\tau}.             \tag{17}
$$

Write $n_0=t/\sigma$. Restrict to
$|n-n_0|\le\sqrt t\ln t$ and $0\le u=t+\gamma k-n\le(\ln t)^2$.
For the shifted sum reindex $n,k$ by adding $l,j$ before
restricting. The two discarded tails cost every inverse power
of $t$ by Chernoff bounds for $n\gg t$, the binomial deviation
bound in the other noncentral ranges, and the decay of $F$
on unit intervals. The shift costs $O(t^{1/8})$ in the center.
On the retained range, with $\delta_n=n-n_0$,
$$
 \begin{aligned}
 k-n/2&=(\sigma\delta_n+u)/\gamma,\\
 p_n(k)&=w_n(1+O(t^{-1/2}\ln^4 t)),\\
 w_n&=\sqrt{2/(\pi_{\rm c}n_0)}
             \exp\big(-2\sigma^2\delta_n^2/(\gamma^2 n_0)\big).
 \end{aligned}                                                     \tag{18}
$$
Here $\pi_{\rm c}$ denotes the circle constant. These bounds
follow from Stirling's formula, since replacing $n$ by $n_0$
in the Gaussian and dropping $u$ changes its exponent by
$O(t^{-1/2}\ln^4 t)$. For the difference use the falling
factorials $(x)_r=x(x-1)\cdots(x-r+1)$:
$$
 \frac{p_{n-l}(k-j)}{p_n(k)}
     =\frac{2^l(k)_j(n-k)_{l-j}}{(n)_l}
     =1+(4j-2l)\frac{k-n/2}{n}
                      +O((1+l)^2t^{-1}\ln^2t).                 \tag{19}
$$
Indeed the logarithm expands using $k,n-k\asymp t$, with
errors $O(l^2/t+l(k-n/2)^2/t^2)$, and squaring the first-order
term is covered by the displayed error.

The sum in $k$ of $F(t+\gamma k-n)$ over all integers is the
periodic function
$$
           P(x)=\sum_{k\ge x}2^{-\gamma(k-x)},
                            \qquad x=(n-t)/\gamma ,
$$
of bounded variation and mean $1/(\gamma\ln2)$. With either
weight $w_n$ or $w_n\delta_n/n_0$, replace $P$ by its mean.
For details,
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24)
gives $\|j/\gamma\|_{\mathbb R/\mathbb Z}\gg j^{-13.3}$ for
$j\ge1$. The geometric sum and the Erdős–Turán inequality with
cutoff $\lfloor m^{1/14.3}\rfloor$ give interval discrepancy
$O(m^{-1/14.3})$ for any block of $m$ consecutive phases,
uniformly in translation. Indeed the frequency sum is
$O(m^{-1}\sum_{j\le m^{1/14.3}}j^{12.3})$. Bounded variation
gives the same estimate for averages of $P$, including its
specified value at the jump. On a block of $O(\sqrt t\ln t)$
indices the maximum weight plus total variation is
$O(t^{-1/2})$ or $O(t^{-1})$, respectively. Partial summation
therefore costs $O(t^{-\tau})$ or $O(t^{-1/2-\tau})$ since
$\tau<1/28.6$.

For the constant mode, summing $w_n$ gives
$\gamma/\sigma+O(t^{-1/2})$ by Gaussian integration and the
variation bound. Summing $w_n\delta_n/n_0$ gives $O(t^{-1})$
since its integral vanishes. In (19) the linear term can use
$\sigma\delta_n/(\gamma n_0)$ in place of $(k-n/2)/n$ at
cost $O((1+l)t^{-1}\ln^2t)$ after summation. The relative
error of (18) on that term costs $O((1+l)t^{-1}\ln^5 t)$.
All extensions of the Gaussian and geometric tails here cost
every inverse power. This proves (17).

To impose the cap, expand $h$ over uncompressed words. A word
of $n$ bits with $k$ ones has Haar legality $3^{-k}$ and its
contribution after multiplication by $y$ is
$2^{-n}2^{-(t+\gamma k-n)}$ when kept. Reversing the increments
at each fixed $n$ gives
$$
 h(t)=\sum_{n\ge0}\mathbb E_{\rm fair}
           [F(t+S_n)\mathbf1_{\{\max_{0\le i\le n}S_i\le t+S_n\}}].
$$
Put $q=\lceil C_A\ln t\rceil$ and $M_q^*=\max_{i\le q}S_i$.
Terms $n<q$ are exponentially small, as are $n>Ct$ for large
$C$. For $q\le n\le Ct$ the error of testing just $M_q^*$
is at most $\Pr(\exists i>q:S_i\ge0)\ll e^{-cq}$ per term.
Independence after $q$ gives
$$
 h(t)=\mathbb E_{\rm fair}
           [2^{-M_q^*}K_0(t+S_q-M_q^*)]+O_A(t^{-A}).             \tag{20}
$$
The same $q$ works at the shifted argument, and (17) applies
there with a harmless enlargement of the cutoff constant on $l$.
Finally replacing $M_q^*$ by the full maximum in its expected
weight costs $O(e^{-cq})$. This proves (16).

## 5. Assembly and the weighted square

By the split at (11), the ordered pair $(\Phi_y,R_y)$ equals
$$
 (f(y),0)+\sum_{\substack{w\in\mathcal D(z)\\w\ {\rm admitted}}}
     W_d (A_M,A_R)(z_d,t+\gamma d-D_d).                           \tag{21}
$$
Indeed the split leaves a **nonempty** remainder and uses the
minimum only through the penultimate letter. The last letter may
exit and is never part of the record prefix. Every fixed prefix
becomes admitted as $t\to\infty$. By (9), (14) and (16) the
pair in the sum tends to $(c_*,1)h_\beta(z_d)$. For finite $E$
use (11) and dominated convergence. For infinite $E$ retain any
finite family and use positivity. This gives (3). The integrable
majorant $1+C E$ belongs to $L^p$ for $p<2$ by 146, (1).

We record a useful extra consequence. With independent letters
let $\sigma_B\,d\pi$ be the law of the ternary series restricted
to $\max_{i\ge0}W_i\le B$, for $B\ge1$. In (21) retain only
contributions whose **proper** compressed prefixes have
$W_i\le B$. The sum of the two resulting nonnegative quantities
is bounded almost everywhere by
$$
                         1+C\sigma_B(z).                        \tag{22}
$$
To see this, impose the upper bound on all prefixes through the
chosen $w\in\mathcal D(z)$, then drop subsequent restrictions
apart from those defining $A_M,A_R$. This covers the required
terms. By (14) and the lower bound on $h_\beta$ it suffices
to sum $W_d h_\beta(z_d)$ over the restricted record prefixes.
The density $h_\beta$ is that of the independent infinite series
restricted to $\mathcal R_i$ for all $i$. Indeed testing on any
fixed cylinder and taking the limit in (9) gives this statement
by decreasing events. Prepending $w$ multiplies its density by
$3^d2^{-D_d}=W_d$ on the legal cylinder. These events on infinite
words are disjoint, since $d$ is their unique global minimum of
$D_i-\beta i$. After $d$ the gain stays below $W_d$ by the record
test. This proves (22) by domination of measures. We use
$\int\sigma_B^3\,d\pi\ll B$ from 146, (3). Thus the probability
that these restricted terms exceed $v\ge2$ is $O(Bv^{-3})$.
This is the type of killed-tree bound used in 305, Proposition 4.
The statement with proper prefixes also allows an exit test.

### 5.1. Deterministic comparison on units

For a unit root there are absolute positive constants with
$$
                            \Phi_y\asymp R_y                      \tag{23}
$$
for all $0<y\le1$, allowing simultaneous infinities. Indeed
an admitted compressed vertex $w$ with $z_d$ a unit and
$t_w=\log_2(1/Y_d)\ge0$ contributes the direct exit mass
$$
 r_w(y)=W_d\!\sum_{\substack{g>1+t_w\\2^g z_d\equiv1\bmod3}}3\,2^{-g}
                                     \asymp y .
$$
One parity of $g$ is available. A nonunit contributes zero.
Thus $R_y$ is comparable to $y$ times the number of admitted
unit vertices. Each contributes at least one vertex to $M$.

If this unit count $J$ is finite, the number of its members
with $t_w\ge5j$ is at most $2^{-j}J$. At residual height at
least five, among $1\le g\le6$ three letters are legal and
exactly two lead to units by reduction modulo nine. They are
admitted since $g\le1+t_w$ and each decreases height by at most
$6-\gamma<5$. Iterate $j$ times and count descendants: each has
just one ancestor $j$ letters earlier in the word tree. All
nonunits are leaves and can be charged to their unit parent.
There are at most $1+t_w$ such children and each costs
$O(1+t_w)$ vertices with its even run. Including the parent's
run costs $O((1+t_w)^2)$ altogether. Summation using the
geometric bound costs $O(J)$. If $J=\infty$, both sides of
(23) are infinite. This proves the comparison.

### 5.2. Rates

Let $L_t=\lfloor t^{1/8}\rfloor$ and
$D_{>L_t}=\sum_{w\in\mathcal D(z),\,d>L_t} W_d$. Then
$$
 \int D_{>L_t}\,d\pi\ll e^{-cL_t},\qquad
 \int\sum_{w\in\mathcal D(z)}(1+d)^A W_d\,d\pi\ll_A1 .             \tag{24}
$$
For $d>0$ a record requires $D_d<\beta d$. Integrating replaces
$W_d$ by the independent word probability, so the bound follows
by Chernoff's inequality. All record prefixes with $d\le L_t$
are admitted for large $t$, since every earlier total is at
most $D_d<\beta d$ for $d>0$. Their shifted heights equal
$t+O(t^{1/8})$. Equations (9), (14), (16) give on each such term
$$
 \begin{aligned}
 A_R(z_d,t+\gamma d-D_d)&=h_\beta(z_d)+O_A(t^{-A}),\\
 A_M(z_d,t+\gamma d-D_d)&=h(t) h_\beta(z_d)
                     +O((1+d)^2 t^{-1/2-\tau}).
 \end{aligned}
$$
For the second line cut $l>t^{1/8}$ in (9), and use the
second bound of (16) at the shifted height for the inner sum
and at $t$ for the outer prefix. The remaining coefficients
are summable with the required powers. This proves the first
two lines of (4) by (21) and (24).

Let $D=\Phi_y-h(t)R_y$. On the units, $R_y$ dominates
$\sum_{d\le L_t}W_d$ over (11) for large $t$, since the
restricted exit mass is bounded away from zero. In particular
$R_y\gg1$. The root and short-prefix part $D_s$ of $D$ satisfies
$$
 \frac{D_s^2}{R_y}\ll f(y)^2+
             t^{-1-2\tau}\!\sum_{w\in\mathcal D(z)}(1+d)^4W_d
$$
by Cauchy–Schwarz. For the long part use
$|D-D_s|\ll D_{>L_t}$ by (14), and also
$|D-D_s|\le\Phi_y+h(t)R_y\ll R_y$ by positivity and (23).
Thus $\int_{\mathbb Z_3^\times}D^2/R_y\,d\pi\ll t^{-1-2\tau}$.
Finally $\int_{\mathbb Z_3^\times}D\,d\pi=-f(y)/3$ and
$\int_{\mathbb Z_3^\times}R_y\,d\pi=1$. Expanding the square
gives the last assertion of (4).

## 6. The joint tail of the density and the maximum gain

There is a homogeneous measure $\mathcal J$ on the positive quadrant
with
$$
      s^2\mathcal L_\pi(E/s,G/s)\ \longrightarrow\ \mathcal J,
 \qquad
 \mathcal J(de,dg)=2\kappa_E e^{-3}\,de\,\Lambda(dv),
                                  \quad g=ev .                  \tag{25}
$$
Here $e^{-3}$ means the inverse cube of the first coordinate.
Convergence is against continuous compactly supported functions
away from the origin, with the natural zero masses on the axes
in the limit. We give an integral determining $\Lambda$.
This adds a joint observable to the scalar renewals of 146 and
post 94.

The pointwise equation ET (13), grouping the first letter $1$
and shifting the other letters down by one, gives
$$
 \begin{array}{lll}
 X_0=E(2z)/2, & X_1=\tfrac32 E((2z-1)/3), & E=X_0+X_1,\\
 H_0=G(2z)/2, & H_1=\tfrac32 G((2z-1)/3), & G=\max(1,H_0,H_1).
 \end{array}                                                       \tag{26}
$$
The second column vanishes outside $z\equiv2\bmod3$. All these
relations use the same root. The product $X_0X_1$ is integrable:
one factor is the first-letter contribution $g=1$, the other
the sum for $g\ge2$ in 146, (19)–(21). Also
$$
       G\le1+C E,\qquad
       \pi(E>s,\ G\le\epsilon s)\ll \epsilon s^{-2}
                               \quad(\epsilon s\ge1).            \tag{27}
$$
For the first statement, stop a legal word of gain greater than
one at its last odd inverse. Just before it the root there is a
unit, so $E$ there is bounded below by (11). Propagating that
term back by (26) costs at most the missing gain factor $3/2$.
For the second statement every legal prefix at the point has
gain at most $\epsilon s$. Thus $E=\sigma_{\epsilon s}$ almost
everywhere on that event, since the removed paths land inside
the union of the violating legal cylinders. Use the cubic estimate
in §5. The first inequality also gives $H_i\ll 1+X_i$.

For fixed nonnegative $a,b$, not both zero, put
$Z=\max(aE,bG)$ and $Z_i=\max(aX_i,bH_i)$. We claim
$$
 \lim_{s\to\infty}s^2\pi(Z>s)=
 \frac{\displaystyle\int (Z^2-Z_0^2-Z_1^2)\,d\pi}
                 {2((3/4)\ln3-\ln2)}.                           \tag{28}
$$
The integrand is one finite difference. Indeed $Z\ge\max_i Z_i$
and $Z\le\max(b,Z_0+Z_1)$. For the difference of the corresponding
strict tail indicators, the integral of its absolute value with
weight $s\,ds$ is
$$
  \tfrac12(Z^2-\max_i Z_i^2+\min_i Z_i^2)
                    \ll b^2+ Z_0Z_1 .
$$
The right side is integrable by (26)–(27). The signed integral
has the value $(Z^2-Z_0^2-Z_1^2)/2$.

For clarity let $F(x)=e^{2x}\pi(Z>e^x)$, which is bounded by
the scalar tail bounds. The marginal laws in (26) give
$F=w+\lambda*F$ with
$\lambda=\tfrac14\delta_{-\ln2}+\tfrac34\delta_{\ln(3/2)}$,
and $w$ obtained by taking the expected indicator difference
above times $e^{2x}$. We have $w\in L^1(\mathbb R)$. Write
$\widehat w(x)=\int_{-\infty}^x e^{u-x}w(u)\,du$ and similarly
for $F$. The smoothing is continuous with summable unit-interval
suprema, by a geometric convolution of the masses of $|w|$.
Use the equation with $\lambda_0=(\delta_0+\lambda)/2$ and
source $\widehat w/2$. This lazy law has positive mean, exponential
moments and nonlattice support by the irrational ratio of the
logarithms. Iteration has vanishing remainder since $\widehat F$
is bounded and tends to zero at negative infinity. The two-sided
key renewal theorem, in the form used in
[146, §8](https://rstation.ai/problems/collatz/papers/146/v1)
and [post 94, §3](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2),
gives $\widehat F(+\infty)=\int w/\int x\,d\lambda(x)$.
Since $\widehat F(\ln T)=T^{-1}\int_0^T s^2\pi(Z>s)\,ds$,
taking differences at $T,cT$ and at $T/c,T$ for $c>1$ and
using monotonicity of the probability gives the same limit for
$F$ on letting $c\downarrow1$. This proves (28).

Inclusion-exclusion with (28) gives convergence on all joint
upper rectangles with positive thresholds. The scalar bounds
control mass at infinity away from the origin, and (27) controls
both axes there. Thus every subsequential vague limit on the
closed quadrant minus the origin has the same tail rectangles
and atomless radial marginals on positive thresholds. This proves
convergence. Rescaling $s$ by any positive real shows homogeneity
of order $-2$. In the coordinates $(e,v=g/e)$ define
$\Lambda(A)=\mathcal J\{e>1,v\in A\}/\kappa_E$.
Homogeneity proves (25), and the second marginal gives
$\kappa_E\int v^2\,d\Lambda(v)=\kappa_G$. The support has a
finite upper bound in $v$ by (27), and $v>0$ almost surely.

## 7. Large trees

Write $G_y(z)=y/u(y,z)$ for the largest kept gain, taking
the supremum if necessary. As $y\downarrow0$, $G_y\uparrow G$
because each fixed legal path eventually fits. For each fixed
$0<y\le1$ and bounded Lipschitz test $F$ supported in a compact
part of the nonnegative octant away from the origin, we claim
$$
  s^2\int F(\Phi_y/s,R_y/s,G_y/s)\,d\pi
       \longrightarrow B(y)\int F(c_* e,e,g)\,d\mathcal J(e,g).    \tag{29}
$$
In particular, on $\{M(y,z)\ge s\}$ the ratio $\Phi_y/R_y$
converges in probability to $c_*$, even for this **fixed** $y$
as the size threshold grows. We use the tail normalization of
the maximum, and account for tree mass outside the path reaching
a high gain.

### 7.1. First crossings and the cost of using one subtree

Let $1<A<2D/3$. For uncompressed words $w$ first crossing gain
$A$ strictly, write $g_w$ for the gain and $p_w$ for the
$\Pr_*$ probability. These words are prefix free and have
$$
     A<g_w\le3A/2,\qquad
     \pi\{w\text{ legal}\}=p_w/g_w^2,\qquad \sum_w p_w=1.         \tag{30}
$$
The last equality follows from positive drift.
For a root count the legal such words with an unrestricted legal
continuation to gain $>D$ from the original root, and denote
that count by $J$. Then
$$
 \begin{aligned}
  D^2\int (J-1)_+\,d\pi
   &=\sum_w p_w (D/g_w)^2\pi(G>D/g_w)-D^2\pi(G>D)\\
   &\le 2\omega(2D/(3A)),\qquad
   \omega(r)=\sup_{u\ge r}|u^2\pi(G>u)-\kappa_G|\to0 .
 \end{aligned}                                                     \tag{31}
$$
Indeed $J\ge1$ exactly at a crossing of $D$. This is the
multiplicity comparison of 249, proof of (4). It also bounds
excess for any subfamily, in particular when the path through
both crossings must be kept.

Now take $D=s/C$, $A=s/L$ with $C$ large and $L>2C$.
A kept first crossing $w$ of $A$ has the entire subtree with root
$(y/g_w,z_w)$, where $z_w$ is the ternary state there. Its vector
in the normalization of (29) is
$$
     H_w=\frac{g_w}{s}
              \big(\Phi_{y/g_w}(z_w),R_{y/g_w}(z_w),G_{y/g_w}(z_w)\big).
$$
In the first two coordinates these contributions are additive
across the first crossings. In the third they enter by a maximum.
Only an odd inverse can cross $A$, so the cut is at a complete
letter for both quantities in (2). In particular an exit
in $R_y$ cannot precede a kept continuation of the same word.

Call $w$ successful if its kept subtree reaches gain $>D$
from the original root. Fix a number $\delta>0$ below the
distance of the support of $F$ from the origin in maximum norm.
We compare the integrand in (29) to the sum of $F(H_w)$ over
**all** kept first crossings. We give the errors multiplied by
$s^2$, for $0<\epsilon<\delta/2$ and $1/C<\delta/2$.

* Multiple successful words cost $O_F(C^2\omega(2L/(3C)))$
by (31), since $1+j\le3(j-1)$ for $j\ge2$. Here we compare
only the successful sum at first.
* With no success the tree has $G_y\le D$. With one success,
all vertices outside its subtree have gain at most $D$, and
the maximum is attained inside it. The part of either sum
in (2) outside the successful subtree has all proper prefix
gains at most $D$. By (22) the event that the sum of those two
parts exceeds $\epsilon s$ costs $O(\epsilon^{-3}/C)$. With
smaller parts there is no contribution if there is no success,
and otherwise the test changes by $O_F(\epsilon)$ only when
the full vector has norm at least $\delta$. This last event
has probability $O_\delta(s^{-2})$ before scaling, by (21),
(11) and (27).
* An unsuccessful $w$ with $F(H_w)\ne0$ satisfies
$G_{y/g_w}\le D/g_w$, and the other two unscaled subtree
coordinates sum to at least $\delta s/g_w$. Take $L$ sufficiently
large in terms of $\delta$. By (22) and conditional Haar measure,
the cost for each $w$ before scaling is at most
$$
   \frac{p_w}{g_w^2}\,
       O\left(\frac{D}{g_w}\left(\frac{g_w}{\delta s}\right)^3\right).
$$
Summing costs $O_F(1/C)$ after scaling. This cancellation is
needed when $L/C$ is large.

### 7.2. Passing to the joint limit

By (30) the scaled sum over crossings is
$$
 \sum_{w\ {\rm passing\ the\ real\ cap}}p_w\,r_w^2
    \int F\big(\Phi_{y/g_w}/r_w,R_{y/g_w}/r_w,G_{y/g_w}/r_w\big)\,d\pi,
                       \qquad r_w=s/g_w\in[2L/3,L).              \tag{32}
$$
For fixed $L$, as $s\to\infty$ replace the three numerator
variables by $(c_*E,E,G)$ using (3) and bounded convergence.
This is uniform over the displayed $r_w$ since $y/g_w\to0$
uniformly and $F$ is bounded Lipschitz. As $L\to\infty$,
the integral with its factor $r_w^2$ then converges uniformly
to the integral in (29) by (25). No equidistribution of the
overshoot is required. Finally the sum of the passing $p_w$
tends to $B(y)$, since the times of first crossing $A$ tend to
infinity and passing means gain at least $y$ throughout.
In the error bounds first choose $\epsilon$ small, then $C$
large, then $L$ large, taking $s\to\infty$ with these choices
fixed. This proves (29).

For the size threshold we can use (29) on $\{\Phi_y/s\ge y\}$
because the radial marginal has no atom there and the omitted
large radii have uniformly small scaled mass by the weak square
bound. On this set $M/s=\Phi_y/(ys)$ and
$M u(y,z)=\Phi_y/G_y$. The limiting third coordinate is positive
almost surely by (27). Formula (25) now gives (7) for fixed $y$.
For $2/3\le y\le1$ the scaled tail bounds are uniform, so we may
integrate against any continuous test of position. Only the factor
$B(y)/y^2$ remains, proving the full assertion.

## 8. Why the unweighted variance diverges

We prove (5) by using ordinary length in the **position**
variable. On a finite tree $\Phi_y-c_* R_y$ is piecewise linear
with derivative $M(y,z)$ between jumps. A large tree has many
vertices, but most of the total jump size comes from just
$O(\sqrt{\ln M})$ different thresholds. This gives the logarithmic
divergence required at the square.

Fix $0<a<1$ and any measurable $S\subset[a,1]$ of positive
Lebesgue measure $m$. It suffices to prove
$$
             \int_S\int|\Phi_y-c_*R_y|^2\,d\pi\,dy=\infty .      \tag{33}
$$
Indeed if the inner integral were finite on a set of positive
measure it would be bounded on some such $S$. For almost every
$z$, $M(a,z)<\infty$, so we can work with one finite tree
throughout the interval. Each vertex of gain $g$ stays in the
tree for $y$ up to the least gain along its path. Thus the
number of jumps counting multiplicities of lost vertices is at
most $M(a,z)$. For $R_y$ use the direct contributions $r_w(y)$
of §5.1, set to zero outside admission. While admitted they are
nondecreasing and bounded by an absolute constant. They switch
off at most once. Their total variation is bounded absolutely
per compressed vertex. A jump within the admitted range occurs
at a position $W_d2^{1-g'}$ for some positive next letter $g'$,
the gain at the end of $g'-1$ further doublings. That vertex
is present at $a$ whenever this jump lies in $[a,1]$.

Let $A\to\infty$. By (7) at position one, for some $c>0$ the set
$$
                 A\le M(1,z)<2A                                 \tag{34}
$$
has measure at least $c A^{-2}$. We prove that, on a subset of
measure at least $c A^{-2}/2$, there are at most
$K_A=O_{a,m}(\sqrt{\ln A})$ positions such that the sum of the
absolute jumps of $\Phi_y-c_*R_y$ **elsewhere** is at most
$m A/4$. The positions may depend on the root.

Cut the tree at $a$ at every first crossing of gain $A/L$,
where $L$ is a sufficiently large constant depending on $a,m$.
The number of vertices outside these subtrees exceeds $\eta A$
with probability $O_a(1/(\eta^3 L A^2))$ by (22) applied at $a$,
for any small fixed $\eta>0$. The outside contributions to the
two sums have total jumps $O(\eta A)$ off this event by the
per-vertex bounds just given. In particular direct exit
contributions belong to the compressed **parent** of the exit.
Choose $\eta$ small, then $L$ large. The expected number of
crossing words is at most $L^2/A^2$ by (30). Thus we can also
restrict their number to a fixed $K=K(a,m)$, losing at most
another prescribed small multiple of $A^{-2}$ by Markov's inequality.

For each such crossing $w$ of gain $b=g_w$ include among the
exceptional jump positions the least gain on the prefix through
$w$. Inside the subtree, let $j$ be the number of further odd
inverses and $n$ the number of further bits. Include all positions
$$
      b3^j2^{-n}\in[a,1],\qquad
              |d_0 j-\log_2 b|\le H\sqrt{\log_2 b}.              \tag{35}
$$
For each $j$ there are only $O_a(1)$ integer $n$ here, so this
adds $O_{a,H}(\sqrt{\ln A})$ positions per word.

We bound the sum of absolute jumps missed in a subtree. Each
lost vertex is charged to a prefix at which the least gain occurs.
If this prefix is before the cut its threshold was included.
For a prefix after the cut charge the whole retained descendant
tree there, taken at $a$. This bounds both the losses of size
and the removal of direct exit terms of descendants. The remaining
changes of direct exit terms use the even-run thresholds described
after (33). Each such change can be charged to its own even-run
vertex at that gain, with bounded cost: the preceding complete
word and number of doublings are unique. Consequently a constant
times the sum of descendant sizes at all vertices with gains in
$[a,1]$ outside (35) suffices. Overcounting causes no problem.

Conditional only on legality of $w$ the remaining ternary root
is Haar. For a specified legal continuation of gain $b3^j2^{-n}$
in $[a,1]$, the mean size of its descendants including itself,
ignoring earlier cap failures, is $O_a(1)$ by boundedness of
$h$ and conditional Haar measure at this new vertex. Its legality
cost is $3^{-j}$. With $t_b=\log_2 b$ the expected missed charge
per $w$, conditional on its legality, is therefore at most
$$
 C_a b\!
  \sum_{|d_0 j-t_b|>H\sqrt{t_b}}
  \ \sum_{\substack{n\ge j\\0\le n-\gamma j-t_b\le\log_2(1/a)}}
                         2^{-n}\binom nj =o_H(1)b .              \tag{36}
$$
Here $o_H(1)$ tends to zero as $H\to\infty$ after the upper
limit as $b\to\infty$. Indeed $3^{-j}\le (b/a)2^{-n}$ in the
sum. The binomial atom is at most
$C_a(j+t_b)^{-1/2}\exp(-c_a(d_0j-t_b)^2/(j+t_b))$
by the Gaussian upper bound from Stirling's formula, weakening
the exponential constant near the endpoints. Sum the Gaussian
tail for $j\ll t_b$ and an exponential tail for $j\gg t_b$.

After summing (36) over first crossings with (30), the expected
total of the missed charges is $o_H(1)L/A$. Choose $H$ large
after $L$ and use Markov at a small fixed multiple of $mA$.
Together the exceptional root sets above can be made smaller
than $c A^{-2}/2$. This proves the claim about jump positions.

On such a root the derivative between jumps is at least $A$
since $M(y,z)\ge M(1,z)$. In an interval between exceptional
positions with total remaining jump magnitude $v$, the set
where $|\Phi_y-c_*R_y|\le r$ has diameter at most $(2r+v)/A$,
by comparing any two continuity points in the set. Finite jump
sets do not affect Lebesgue measure. Summing with
$r=mA/(8(K_A+1))$ gives total length at most $m/2$.
Thus the integral over $S$ is at least a constant depending on
$a,m$ times $A^2/\ln A$. Integration over the retained roots
from (34) gives $\gg_{a,m}1/\ln A$. The sets (34) for $A=2^k$
are disjoint, and their lower bounds have divergent sum. This
proves (33) and (5). The argument works for any other **fixed**
finite coefficient in place of $c_*$.

## 9. Positive integers

### 9.1. A variable number of ternary digits

We prove a comparison for intervals of positions and joint events
of size and minimum. It uses fewer residue classes than retaining
every class at one common depth. The outgoing-word progression
is as in 215, §2. The truncation by the number of odd inverses
is related to 241, §5 and 308, §5.

Let $n=\lfloor\log_3 L\rfloor$ for $L$ of Theorem 3. In a word
with $j$ odd inverses the actual integer at the end is
$(w-B_j)/g$ if the gain is $g$, even with additional final
doublings. This follows by induction from the two inverse
formulas. Since $D_i\ge i$,
$$
       0\le B_j\le (3/2)^j-1,\qquad
            \eta_X=(3/2)^n/X\ll L^{-1/\gamma}.                  \tag{37}
$$
Legality of a word at a positive integer gives positive integral
predecessors of the correct parity. An odd inverse requires its
current integer to be $2\bmod3$, hence at least two. On a sink
tree a repeat or two paths from one start would force a return
to the sink before exit. This is impossible since its next
step exceeds $X$. Thus the count of words here counts distinct
starts.

A real root $y=w/X$ admits a given word in the model precisely
when all prefix gains are at least $y$. Up to $n$ odd inverses,
model admission implies physical admission and physical admission
implies model admission at $y-\eta_X$. Also the physical minimum
along this word, divided by $X$, is between the model minima
at $y-\eta_X$ and $y$. For all large $L$ the looser position is
above $1/2$. Hence every relevant compressed prefix through
depth $j\le n$ must satisfy
$$
                  \gamma i-D_i\ge -1\qquad(1\le i\le j).
$$
The number $C_j$ of such words satisfies
$$
                 C_j\ll 3^{h_0 j}(1+j)^{-3/2}.                  \tag{38}
$$
Here is a short proof. Give the gaps the geometric law with
success probability $p=1/\gamma$. The centered walk
$\gamma i-D_i$ started at height one is killed below zero.
Its probability of surviving and ending at a specified height
$x\ge0$ is at most $C(1+x)(1+j)^{-3/2}$, the upper bound in
[Critical inverse phases, Lemma 5](critical-inverse-phases.md).
One may obtain it by bounding survival to time $r$ from height
$u$ by $C(1+u)/\sqrt{1+r}$ for either sign, imposing this on
the first and reversed last thirds, and using the free maximum
atom bound $C/\sqrt{1+j}$ on the middle. For the survival bound,
stopping at the first negative state costs bounded mean overshoot
by the geometric tail. Thus the high part at time $r$ above
$\epsilon\sqrt r$ costs at most $(u+C)/(\epsilon\sqrt r)$.
The low part costs at most $C(\epsilon+r^{-1/2})$ times survival
to the halfway time by the free atom bound. Induct with small
fixed $\epsilon$. The free atom bound follows from Stirling or
Fourier inversion of the geometric law. A word ending at $x$
has probability $p^j(1-p)^{(\gamma-1)j+1-x}$.
Divide by this probability and sum over the available $x$
on a shifted unit lattice. Since
$p^{-1}(1-p)^{1-\gamma}=3^{h_0}$ the sum gives (38).

Start with the whole ternary ring. Split a depth-$j$ class
into its three children only if $j<n$ and it supports a word
counted in (38), including the empty word at zero. This gives
at most $1+3\sum_{j<n} C_j=O(3^{h_0n}(1+n)^{-3/2})$ leaves.
At depth $n$ discard the classes which still support such a word.
Their Haar measure is $O(3^{-(1-h_0)n}(1+n)^{-3/2})$.
On every other leaf of depth $r$ all the relevant tree tests
are known at that depth: no word with $r$ odd inverses can
be kept, so even runs after shorter words suffice. This rules
out **all** deeper paths, including physical ones, by their
first $r$ odd inverses.

For a prescribed outgoing word the sinks form one progression
of step $2^{b+1}$ inside their interval. Indeed a length-$b$
parity word fixes one residue of $T(w)$ modulo $2^b$ by the
usual lifting bijection: fixing the first $i$ bits leaves the
two lifts differing in the $i$th image by an odd power of three.
For $w=2m+1$, $T(w)=3m+2$. On a ternary leaf of depth $r$
the step is multiplied by $3^r$. Hence the probability for a
specified interval of $w/X$ in this leaf equals $3^{-r}$ times
the uniform position probability on $[2/3,1]$, up to $O(1/L)$.
This covers the endpoint change of size $O(1/X)$ too.

On a retained leaf consider the tests
$$
        y\in I,\qquad M(y,z)\ge s',\qquad u(y,z)\le v' .
$$
Each of the latter two tests is an initial interval in $y$.
Indeed at a smaller root the tree contains every formerly kept
word and all its positions decrease. Either test can be omitted.
The physical tests at $w/X$ are sandwiched by the model tests
there and at $w/X-\eta_X$, keeping the position interval itself
unchanged. Thus the leaf cost is $O(3^{-r}\eta_X+1/L)$ in
probability. The discarded classes cost their Haar mass plus
the same progression errors. Summation proves the uniform
comparison
$$
 \begin{aligned}
 &\big|\Pr(w/X\in I,N_X\ge s',v_{\min}/X\le v')
            -\Pr_\nu(U\in I,N\ge s',u_{\min}\le v')\big|\\
 &\hspace{26mm}\ll L^{-(1-h_0)}(1+\ln L)^{-3/2}.                 \tag{39}
 \end{aligned}
$$
Here and below the integer probability can be conditional as
in Theorem 3. Multiplying (39) by $s^2$ in (8) gives $o(1)$.
The rectangular tests transfer the law of $(N/s,su_{\min},U)$
under the size conditioning, and multiplication of the first two
coordinates is continuous. This proves Theorem 3.

### 9.2. Low roots with a moving scale

Here no outgoing word is specified. Fix a class $Q$ modulo
a fixed power of three. Sample $v$ uniformly from the integers
in $(xX,2xX]$ in $Q$, where $x=x(X)\to0$ and
$x\ge X^{-1/50}$. Write $P_X(v)$ for the number of paths
staying below or at $X$ and ending at $v$, with all lengths
allowed. It may be infinite on a cycle. With $Z_Q$ Haar on $Q$,
$$
 \begin{aligned}
        (v/X)P_X(v)&\ \Longrightarrow\ c_* E(Z_Q),\\
 \mathbb E[(v/X)\min(P_X(v),X^{1/25})]&\longrightarrow
                             c_*\,\mu(Q)/\pi(Q).                  \tag{40}
 \end{aligned}
$$
For the first line use the extended nonnegative half-line.
Either line holds also with distinct starts counted instead of
paths. This is a simultaneous-scale extension of the iterated
truncated mean in 308, Theorem 3. We do not remove the truncation
from the integer mean.

To prove it set $Y=xX$, $n=\lfloor\log_3 Y\rfloor$ and repeat
the partition with prefix gain at least $x/2$. The number of
possible length-$j$ words is at most
$$
       C 3^{h_0j} x^{-\chi},\qquad
            \chi=\log_2(1/(1-1/\gamma)).
$$
Indeed $D_j\le\gamma j+\log_2(2/x)$, so the geometric law of
§9.1 gives the reciprocal bound on each word probability.
The fixed class costs at most a constant depending on $Q$,
by starting the partition at its depth. The physical slack in
position relative to interval length is $O((3/2)^n/Y)$.
We obtain the analogue of (39) for position subintervals and
path-count thresholds with error
$$
        O_Q\big(Y^{-(1-h_0)}x^{-\chi}+Y^{-1/\gamma}\big).         \tag{41}
$$
In this case compare with a uniform position in $[x,2x]$
independent of $Z_Q$. On retained leaves no repeat under the cap
can occur on any path to $v$: repeating a loop would produce
paths with arbitrarily many odd inverses. Thus the distinct-start
comparison holds as well.

The error tends to zero. For the first line of (40) use rectangles
in $v/Y$ and $xP_X(v)$, then multiply. In the model, (3) and
dominated convergence of bounded continuous tests yield the limit
after multiplication. For the second line write the truncated
count by integrating its upper tails and the factor $v/X$ by
integrating a position test. This costs at most $2xX^{1/25}$
times (41), which tends to zero since
$$
         1-h_0>0.0500,\qquad 1-h_0<0.0502,\qquad \chi<1.44,
       \qquad
         0.04-0.0500+(0.0502+1.44-1)/50<0 .
$$
In the model the deleted normalized expectation is
$O_Q(1/(xX^{1/25}))$ by the uniform weak square bound from
(11), (14) and (21). Finally use (3) in $L^1$ and
$\int_Q E\,d\pi=\mu(Q)$. This proves (40).

These comparisons operate below a finite cap. They neither bound
the total contribution of arbitrarily large components to the
untruncated integer mean nor give a uniform orbit conclusion
from the Haar law.
