# Power weights and first entrance into a union of Collatz orbits

21 December 2026

For the union of the complete orbits of the integers through $M$,
we study the positive odd inputs still outside after $t$ shortcut
steps. We keep the weight $x^{-1-\alpha}$ on the initial integer.
Three scales occur. At small positive $\alpha$ the typical log
height above $M$ is proportional to $t$. It is of order $\sqrt t$
at a critical exponent, and stays bounded in probability at any
fixed higher exponent. We compute the masses and limiting laws,
including both approaches to the transition. At the harmonic
endpoint we obtain an additive constant for the mass that has
entered the union, and a strictly smaller constant for entry
into the interval itself.

## 1. Results

Use the ordinary map $C$ with branches $x/2$ and $3x+1$ according
to even or odd input. The shortcut $T$ uses $(3x+1)/2$ at odd
inputs. If $J_i$ counts odd inputs in the first $i$ shortcut steps,
then $T^i x=C^{i+J_i}x$. The omitted values are twice the following
shortcut states, so escape and the existence of additional cycles
are unchanged. We use **shortcut** orbit unions and times throughout.
The individual entrance times need not equal ordinary entrance times.

Let $\mathcal D_M$ be the union of the forward $T$-orbits of the
positive integers through $M$, including time zero. For integer
$M\ge1$ and $t\ge1$ put
$$
 \begin{aligned}
 \mathcal S_t&=\{x\ge1:\ x\text{ odd},\ T^t x\notin\mathcal D_M\},\\
 \mathcal S_t^\circ&=\{x\ge1:\ x\text{ odd},\
                              T^i x>M\ (0\le i\le t)\},\\
 A_t(\alpha)&=\alpha M^\alpha\sum_{x\in\mathcal S_t}x^{-1-\alpha},
 \qquad
 A_t^\circ(\alpha)=\alpha M^\alpha
                            \sum_{x\in\mathcal S_t^\circ}x^{-1-\alpha}
                   \quad(\alpha>0).
 \end{aligned}                                                     \tag{1}
$$
The test at $t$ in $\mathcal S_t$ checks all previous times by
forward invariance. A visitor from $[1,M]$ may take **any** number
of steps to reach $T^t x$. The superscript $\circ$ refers to the
floor alone. We always sum over positive integers, counting the
odd restriction as part of the event.

Use binary entropy $H_2$ in bits and the constants
$$
 \begin{aligned}
 \gamma&=\log_2 3,\qquad \ell=\gamma-1,\qquad p=1/\gamma,
       \qquad \sigma^2=\gamma^2p(1-p)=\gamma-1,\\
 a&=H_2(p),\qquad \rho=2^{a-1},\qquad z=p/(1-p),
                  \qquad \theta=\log_3 z=0.488077\ldots,\\
 C_\alpha&=\frac{1+3^\alpha}{2^{1+\alpha}},\qquad
 \eta_\alpha=\frac{3^\alpha}{1+3^\alpha},\qquad
 \tau_\alpha=-\log_2 C_\alpha,\qquad d_\alpha=1-\gamma\eta_\alpha .
 \end{aligned}                                                     \tag{2}
$$
Thus $\tau'_\alpha=d_\alpha$, $C_\theta=\rho$ is the minimum
and $\eta_\theta=p$. Write
$$
 k=\lfloor\log_2 M\rfloor,\qquad \phi(k)=(\ln k)^2/\ln\ln k,
 \qquad F(t)=\rho^t(t+1)^{-3/2}.
$$
Whenever the **main window** is specified we mean
$k\le t\le k+c\phi(k)$ for some sufficiently small fixed
$c>0$ and $k$ large. Positive constants may change between
bounds. All errors are uniform over the stated times. We give
no numerical onset.

In a sequence of independent bits of probability $\eta$ of one,
read in reverse chronological order, let $D'_j$ be the position of
the $j$-th one, starting at position one. Write
$$
 W_i=\gamma\sum_{h=1}^i B_h-i,\quad W_0=0,\qquad
 Y=\sum_{j\ge1}3^{j-1}2^{-D'_j}\in\mathbb Z_3 .
$$
At $Y$, a string of positive gaps read outwards from the target,
with partial totals $d_j$, is legal at length $r$ if
$\sum_{j=1}^r3^{j-1}2^{-d_j}=Y\bmod 3^r$. Define
$$
 Z_\infty=\sup\{\gamma r-d_r:\text{legal},\ r\ge0\},
 \qquad Z_\infty^\circ=\sup_{i\ge0}W_i .                         \tag{3}
$$
Include the empty string of gain logarithm zero. The second
supremum uses just the sampled path. These are constants in
probability formulas below. No formal trajectory is asserted to
start at a positive integer.

**Theorem 1 (small powers and the harmonic endpoint).** For
$1/2\le\eta<p$ the two variables in (3) are finite with exponential
tails. For $0<\alpha<\theta$ set
$$
 K_\alpha=\eta_\alpha\,\mathbb E_{\eta_\alpha}2^{-\alpha Z_\infty},
 \qquad
 K_\alpha^\circ=\eta_\alpha\,
                        \mathbb E_{\eta_\alpha}2^{-\alpha Z_\infty^\circ}.
$$
They are real analytic and $0<K_\alpha<K_\alpha^\circ$.
For each such fixed $\alpha$ and each fixed $\epsilon>0$,
$$
 \begin{aligned}
 A_t(\alpha)&=C_\alpha^t\{K_\alpha+O(e^{-c_1t})\},\\
 \beta&=\min\{\theta,\log_3(2^{1+\alpha}-1)\},
       \qquad t\le(\tau_\beta/\tau_\alpha-\epsilon)k,
                           \qquad t\to\infty .                   \tag{4}
 \end{aligned}
$$
The analogous floor formula holds with $K_\alpha^\circ$.
The upper time ratio before subtracting $\epsilon$ exceeds one.
The bounds are uniform on compact subintervals of $(0,\theta)$.

For each $\epsilon>0$, at $t\le(2/\gamma-\epsilon)k$, $t\to\infty$,
$$
 \sum_{\substack{x>M,\ x\ {\rm odd}\\T^t x\in\mathcal D_M}}\frac1x
   =\frac{\ln 2}{2}(1-\gamma/2)t-\frac{\ln3}{4}
       +\frac{\ln2}{2}\,\mathbb E_{1/2}Z_\infty
       +O_\epsilon(e^{-c_2t}).                                   \tag{5}
$$
For the sum over $x>M$ with $\min_{i\le t}T^i x\le M$ use
$Z_\infty^\circ$ instead. The two sums are finite and the difference
of their constant terms is strictly positive. Consequently the
harmonic mass of odd starts first entering at exactly $t$ equals
$(1-\gamma/2)(\ln2)/2+O_\epsilon(e^{-c_2t})$ for either comparison.
Time zero is included when defining a first entrance.

**Theorem 2 (transition).** In the main window there are positive
constants $\mathcal C<\mathcal C^\circ$ given in (34) below.
Let $R$ have density $v e^{-v^2/2}$ for $v>0$. Uniformly for real
$\lambda$ in compact sets,
$$
 A_t(\theta+\lambda/\sqrt t)
 =\frac{\rho^t}{\sqrt t}
    \left\{\mathcal C\,\mathbb E 2^{-\lambda\sigma R}
                          +O(t^{-1/6})\right\}.                  \tag{6}
$$
For each fixed $\alpha>\theta$ there is a continuous positive
periodic function $\Psi_\alpha$, of period one, given in (41), with
$$
 A_t(\alpha)=F(t)\{\Psi_\alpha(\{pt\})+O_\alpha(t^{-1/14})\}.
                                                                    \tag{7}
$$
The floor obeys the corresponding formulas with $\mathcal C^\circ$
and $\Psi_\alpha^\circ$. The ratio $\Psi_\alpha/\Psi_\alpha^\circ$
is nonconstant, strictly between zero and one. In particular the
ratio of the two physical masses has no limit even at $M=2^t$.

For $\delta\downarrow0$ the following asymptotics hold uniformly
in the phase $f$,
$$
 K_{\theta-\delta}\sim\mathcal C\sqrt{2\pi}\,\sigma(\ln2)\delta,
 \qquad
 \Psi_{\theta+\delta}(f)\sim
                   \frac{\mathcal C}{\sigma^2(\ln2)^2\delta^2}. \tag{8}
$$
In the main window for **any** $\delta\downarrow0$ with
$\delta\sqrt t\to\infty$,
$$
 A_t(\theta-\delta)\sim C_{\theta-\delta}^t K_{\theta-\delta},
 \qquad
 A_t(\theta+\delta)\sim F(t)
                         \frac{\mathcal C}{\sigma^2(\ln2)^2\delta^2}.
                                                                    \tag{9}
$$
The same assertions apply to the floor. In particular the ratio
of the masses tends to $\mathcal C/\mathcal C^\circ$ whenever
$\alpha\to\theta$ in this window.

**Corollary 3 (height of the initial integer).** Choose $x$ from
either set in (1) with probability proportional to $x^{-1-\alpha}$.
Write $b=\log_2(x/M)$. In the main window the two choices have
the following common limit laws.

* For $0<\alpha<\theta$ fixed,
  $(b-d_\alpha t)/\sqrt t$ converges to a centered normal of
  variance $\gamma^2\eta_\alpha(1-\eta_\alpha)$. This holds also
  in (4) with fixed slack. If $\alpha\to\theta$ from below and
  $(\theta-\alpha)\sqrt t\to\infty$, use the same centering and
  limiting variance $\sigma^2$.
* At $\alpha=\theta+\lambda/\sqrt t$ for fixed $\lambda$,
  $b/\sqrt t$ tends to $\sigma R$ with its law reweighted by
  $2^{-\lambda\sigma R}$ and normalized.
* For $\alpha=\theta+\delta$, $\delta\downarrow0$,
  $\delta\sqrt t\to\infty$, the variable $(\ln2)\delta b$ tends
  to the gamma law of density $v e^{-v}$ on $v>0$.
* If $\alpha\downarrow0$ and $\alpha\sqrt t\to L$ with
  $0<L\le\infty$, $(b-d_\alpha t)/\sqrt t$ tends to the sum
  of independent centered normal and exponential variables,
  the first of variance $\gamma^2/4$ and the second of rate
  $L\ln2$ (zero variable when $L=\infty$). If $L=0$, then
  $(\ln2)\alpha(b-d_\alpha t)$ tends to a rate-one exponential.

For fixed $\alpha>\theta$, $b$ is tight and the phase-dependent
limits of its Laplace transforms are given in §9.

### 1.1. Inputs and scope

The fixed reciprocal-square problem $\alpha=1$ is from
[Weaver 176 v1, §§5.5–5.6](https://rstation.ai/problems/collatz/papers/176/v1).
The floor phase in that case is Weaver's Theorem 6.
The corresponding union phase is in
[BP, Theorem 1](beyond-period-visitors.md).
We use [CI](critical-inverse-phases.md), [BP](beyond-period-visitors.md)
and [CT](critical-targets.md) with explicit inputs below.
CI (16)–(17) is used for a disagreement with the last native
gap at zero drift. BP (19), (25), (27), (35), (37) are needed
for heights of order at most $\phi(k)$ in the main window.
For matching the high-power limit with the transition we
use CT (13) for the initial factor. Neither (4) nor (5) needs
the discrepancy estimates or CT. The argument for (4)–(5)
only uses binary periods, elementary image counting, and
probability bounds proved below.

The analytic threshold here is a threshold for powers of the
**initial** integer in a moving-floor problem. The tilted
single-period moment of [176, §5.1, (23)] has different weights
and a different event. Our estimates do not imply that this
moment tends to zero. They do not exclude a particular escaping
orbit or a nontrivial positive cycle.

## 2. Which reverse test is needed

A length-$t$ shortcut parity string starting with one can be
written uniquely as $10^{g_1-1}\cdots10^{g_n-1}$, where the last
gap ends at time $t$ regardless of the next bit. Write
$$
 \begin{aligned}
 U_i&=\gamma J_i-i,\qquad D_j=g_1+\cdots+g_j,\qquad
 S_j=\gamma j-D_j,\qquad u=U_t=S_n,\\
 V_j&=\frac13\sum_{h=0}^{j-1}2^{-S_h},\qquad
 Q=T^t x=2^u(x+V_n)=2^u x+C_w .                                \tag{10}
 \end{aligned}
$$
Here $D_0=0$ and $C_w$ denotes an affine offset, distinct from
the scalar $C_\alpha$ in (2). These identities follow by
composition. A prescribed length-$t$ parity string fixes one
class of starts modulo $2^t$, since lifting a start by $2^i$
with its first $i$ bits fixed changes the next state by the
odd integer $3^{J_i}$.

A source reaching $Q$ may be stripped of initial halvings,
decreasing the source until it is odd or equals $Q$.
Each backward gap replaces $Q$ by $(2^g Q-1)/3$ when integral.
The condition in (3) at $Q$ is exactly the legality condition.
Indeed reducing modulo three first and then dividing by three
gives successive integrality, and each of the resulting integers
is positive odd for any positive integral target. In particular
the last gap of a forward arrival may stop at an even target.
The empty word compares $Q$ itself. Any incoming word of $r$
odd steps has forward offset between zero and $(3/2)^r-1$ by
induction on the two branches.

Read the native bits backwards as $B_1,\ldots,B_t$ and let
$n=\sum_{h\le t}B_h$. The first $n$ trits of the target are
already specified by these bits, independently of the lift of
the input. Put $Z_n$ equal to the maximum in (3) with $r\le n$
at these trits. Thus the cutoff counts **odd departures** on
the incoming path. It imposes no bound on its total time.
For the floor put $Z_n^\circ=\max_{0\le i\le t}W_i$. This maximum
occurs at zero or at a one. The dependence on the initial $n$
reverse gaps therefore suffices in both cases. We have
$$
             Z_n\ge Z_n^\circ=u-\min_{0\le i\le t}U_i\ge u .
$$
The identity uses the fact that the last $i$ forward steps have
displacement $W_i$.

Let $W_b^{[0]}(t)$ be the fair independent bit probability of
$B_t=1$ and $Z_n\le b+u$. For $W_b(t)$ instead use the supremum
over **all** legal words at the ternary target (10) with the
input replaced by an independent Haar element of $\mathbb Z_3$.
The extra trits are needed in this second experiment. For the
floor use $Z_n^\circ$ in both tests and denote the probabilities
by $W_b^\circ(t)$. These symbols with height subscript and
time argument are probabilities, while $W_i$ alone is the
reverse walk. In each case success implies $U_i\ge-b$ at
every native step.

The truncated integral has an exact expression. With
$\eta=\eta_\alpha$ put
$$
 \begin{aligned}
 I_t(\alpha)
  &=\alpha\ln2\int_0^\infty 2^{-\alpha b} W_b^{[0]}(t)\,db\\
  &=\mathbb E_{1/2}\big[{\bf1}_{B_t=1}2^{\alpha(u-Z_n)}\big]
   = C_\alpha^t \mathbb E_\eta
                   \big[{\bf1}_{B_t=1}2^{-\alpha Z_n}\big].      \tag{11}
 \end{aligned}
$$
The lower endpoint for the integral on each word is $Z_n-u\ge0$.
The one-bit factor is $\mathbb E_{1/2} 2^{\alpha W_1}=C_\alpha$.
The odd restriction has been kept in the expectation. There
is an identical formula for $I_t^\circ$ with $Z_n^\circ$.
For large powers we will use $W_b$ in part of the integral.
Replacing the full test by a word cutoff at all heights would
give an incorrect initial factor.

## 3. A comparison on positive integers

Here and below statements for the union hold for the floor
as well with the indicated replacements. We prove three forms
of the comparison.

1. For the range of (4), $A_t(\alpha)=I_t(\alpha)+O(C_\alpha^t e^{-c_3 t})$.
2. Given $\epsilon>0$ there is $\alpha_0>0$ such that uniformly
   for $0<\alpha\le\alpha_0$ and $t\le(2/\gamma-\epsilon)k$,
   $t\to\infty$,
   $$
          A_t(\alpha)=I_t(\alpha)
                         +O(\alpha C_\alpha^t e^{-c_4 t}).       \tag{12}
   $$
3. In the main window with $\alpha$ in any fixed compact
   subinterval of $(0,\infty)$ put $L_\alpha=C_{\min(\alpha,\theta)}$.
   For a sufficiently small constant $c_5>0$ let
   $J=\lfloor c_5\phi(k)\rfloor$. Take the window constant
   sufficiently small after $c_5$. Then
   $$
    A_t(\alpha)=\alpha\ln2
       \left(\int_0^J 2^{-\alpha b}W_b(t)\,db
             +\int_J^\infty 2^{-\alpha b} W_b^{[0]}(t)\,db\right)
                    +O(L_\alpha^t e^{-c_6\phi(k)}).             \tag{13}
   $$
   In particular for $\alpha\le\theta$ or
   $|\alpha-\theta|\le C/\sqrt t$ this implies
   $$
           A_t(\alpha)=I_t(\alpha)
                    +O\big(C_\alpha^t (1+\phi(k))^2 t^{-3/2}\big).
                                                                    \tag{14}
   $$

### 3.1. Small heights

Split the physical sum and the model integral into bands indexed
by integers $j\ge0$ with $2^j M\le x<2^{j+1}M$, or $j\le b<j+1$.
Throughout §3 we have $t\le(2/\gamma)k$. In (4) this follows
since $\tau$ is concave with $\tau_0=0$ and
$$
           1<\frac{\tau_\beta}{\tau_\alpha}
              \le\frac\beta\alpha\le\frac2\gamma .
$$
Indeed $\beta>\alpha$ by $C_\alpha<1$, and the derivative of
$\log_3(2^{1+\alpha}-1)$ is at most $2/\gamma$ for $\alpha\ge0$.

For a true floor survivor every affine correction factor at an
odd step is at most $1+1/(3M)$. Thus $U_i\ge-j-2$ through
$t$. The same bound holds for a model survivor. Take
$l=\min(t,k+j)$. A string of length $l$ has $O(2^jM/2^l)$
representatives in the band. For any $0<\beta'\le\theta$, the
physical and model band masses are bounded by
$$
             C\alpha\, 2^{(\beta'-\alpha)j} C_{\beta'}^l        \tag{15}
$$
by applying Markov to $2^{\beta' U_l}$ under the fair bits.
This also applies with only a necessary endpoint condition.

For (4) take $\beta'=\beta$. Write $s=t-k$ and
$s_+=\max(s,0)$. On $j\le s$ the bound in (15) is at most
$C\alpha C_\beta^k$ since $\beta-\alpha-\tau_\beta\le0$.
If $s\ge0$, it grows by at most $2^{(\beta-\alpha)(j-s)}$
beyond $s$. If $s<0$ start instead at $C\alpha C_\beta^t$.
The slack in (4) and $\tau_\beta>\tau_\alpha$ make the total
for $j<J'=\lceil s_++c_7 t\rceil$ at most
$O(\alpha C_\alpha^t e^{-c_8t})$ for small $c_7>0$.

For (12) take a **fixed** small $\beta'>0$. Because
$\tau_{\beta'}/\beta'\to1-\gamma/2$ as $\beta'\downarrow0$,
the exponent in (15) without the term $-\alpha j$ is at most
$-c_9 t$ throughout $j\le s_+$ for $t\le(2/\gamma-\epsilon)k$.
To see this for $s\ge0$, use
$s/t\le 1-1/(2/\gamma-\epsilon)<1-\gamma/2$, and the
increasing affine majorant up to $s$ with value
$\beta' s-\tau_{\beta'}t$ there. For $s<0$ use $l=t$.
Choose $c_7$ small and then $\alpha_0$ small. The same
conclusion holds through $j<J'$ with an exponentially small
relative bound as required in (12).

For (13) the bands $j<J$ use [BP, §§5–6 and §8.1]. We detail
the application to specify the cutoff and the scale of the
error. With $X=M$, [BP, (19)] counts the words passing the gain
test through $n+B$ incoming odd steps on any interval in
$[1,2^{b+1}M]$. Here $B$ is a sufficiently small fixed multiple
of $\phi(k)$ rounded down, chosen before $c_5$. The main term
is the interval size times the unrestricted $W_b(t)$ and the
error is $O(MF(t)e^{-c_{10}\phi(k)})$. Among paths with
$U_i\ge-b$ the exception where the true least source first
reaches the target with more than $n+B$ odd steps is within
this error by [BP, (25)]. By [BP, (27)] passing the gain test
at $b$ puts every tested source at least
$(1-O(e^{-c_{11}k}))x2^{-b}$. Conversely all tested sources
above $M$ imply success at $\log_2(x/M)+O(e^{-c_{11} k})$ with
a positive adjustment. For the floor only the native barrier
is needed. Its count with the same error follows from
[BP, (13)–(14)] with padding to height $b+O(1)$ as in the
proof of [BP, (37)]. It also follows directly from the
record construction there, as we specify below.

Use bins of log width $\Delta\asymp e^{-c_{12}\phi(k)}$ dividing
$J$ exactly. Compare at the right endpoint plus $\Delta$ and
the left endpoint minus $\Delta$, using zero as lower bound
on the first bin. Count and weight errors from endpoints and
[BP, (19), (25)] are $O(F(t)e^{-c_{13}\phi(k)})$ for small
$c_{12}$. The integral weight is $\alpha\ln2\,2^{-\alpha b}$.
The two translates by at most $2\Delta$ of the monotone test
probability cost at most
$$
    C\Delta F(t)(1+J)^2\,2^{(\theta-\alpha)_+(J+2)} .
$$
This follows by changing variables, extending the probability
by zero to the left, and using [BP, (6)]
$$
       W_b(t)\le W_b^{[0]}(t)\le W_b^\circ(t)
                         \ll (1+b)2^{\theta b} F(t).             \tag{16}
$$
For $\alpha\le\theta$,
$\ln(C_\alpha/\rho)\gg(\theta-\alpha)^2$ on the compact range.
Thus $(\rho/L_\alpha)^t 2^{(\theta-\alpha)_+(J+2)}=O(1)$
since $J=o(\sqrt t)$. This gives the small-height term of
(13). In (14) the two integrals up to $J$ are themselves
within the claimed error by (16).

For clarity about the floor count, [BP, (13)] estimates
discrepancy for selected records of positive paths. Pad the
front by a multiple of four ones whose displacement exceeds
$b+2$. The native barrier becomes a **fixed lower level** on
the native part. The question whether all positions meet
that level is read by recording the minimum within each
four-bit block. The two alternatives $1101$ and $1110$ switched in [BP, §3]
have the same counts and attain their common minimum at
the left endpoint when that point is included. The initial
padding can be frozen, as can the final incomplete block. The
resulting cost in [BP, (14)] is exponential in $O(1+b+s_+)$,
absorbed after reducing the window. This is the only
small-height discrepancy needed for the floor.

### 3.2. Bands containing many periods

Use $j\ge J'$ for the first two comparisons and $j\ge J$ for
(13). Each band now contains many periods of length $2^t$.
For the moment allow only incoming counts through $n$. On a
fixed word the model condition is the single threshold
$$
                   x\ge M\,2^{Z_n-u}.                           \tag{17}
$$
For the floor use $Z_n^\circ$ instead. The actual cutoff test
on that residue class is between (17) with the right side
multiplied by $1\pm O(2^{\ell t-k})$. To verify this, put
$E=2^{\ell t-k}$. A word of largest gain has source at most
$2^{-Z_n}(2^u x+EM)$. Conversely every allowed source is at
least $2^{-Z_n}(2^u x-EM)$ when the latter is positive, by
the two forward offsets in §2. Since $Z_n\ge0$, these bounds
suffice. For the floor compare every forward prefix directly
by its nonnegative offset at most $EM$.

The weighted count in a fixed progression above either threshold
differs from the integral divided by $2^t$ by at most a constant
times the weight of one integer at the bottom of the band. This
follows by the upper and lower rectangle rules for a decreasing
function, and includes an exact equality at a threshold on
either side. Only words with $u\ge-j-2$ can contribute. With
$\alpha'=\min(\alpha,\theta)$ we obtain the total rounding
bound per band
$$
 \begin{aligned}
 &C\alpha\, 2^{s-j}2^{-\alpha j}
                   \Pr_{1/2}(u\ge-j-2)
           \ll \alpha\,2^{s-j} C_{\alpha'}^t .                  \tag{18}
 \end{aligned}
$$
Indeed apply Markov at exponent $\alpha'$. The integral over
the uncertain threshold interval costs
$O(\alpha 2^{-\alpha j}E)$ per band after summation over all
words. It vanishes for $j>t+2$, since $Z_n-u\le t$ by
$Z_n\le\ell n$ and $Z_n^\circ\le Z_n$. Its sum is negligible
even in (12), since $k\ge\gamma t/2$ and
$\ell+1-a<\gamma/2$. Formula (18) sums geometrically.
After the change $x/M=2^b$ the resulting integral uses
$W_b^{[0]}(t)$ with the weight in (11).

### 3.3. A bound for images of intervals

We give the elementary form needed for removing the cutoff.
For $Y\ge2$ and $h\ge C(1+\log_2 Y)^2$,
$$
       \# T^h([1,Y]\cap\mathbb Z)
                          \ll (1+\log_2 Y)^2\,Y^a .            \tag{19}
$$
Starting in rank $l=\lfloor\log_2 x\rfloor$, wait at most
$l$ steps for a drop below $2^l$. At a drop repeat from the
new rank. At failure designate the starting state of that
stage, and designate immediately at bounded ranks. The time
to the designated state is at most $C(1+\log_2 Y)^2$.
In rank $l$ a failure has $U_l\ge-2$ by the same correction
bound as in §3.1. There are at most $C2^l C_\theta^l=C2^{al}$
such states by the parity bijection and Markov. Sum over
ranks and retain also the elapsed time. These data determine
the state at $h$, proving (19).

On a union of $K$ complete forward orbits, deletion of at most
$hK$ states makes $T^h$ injective on the rest. Add the orbits
one at a time. The new part is a simple ray, a path into the
old union, or a path into a new cycle with that cycle. Keep
the rays and cycles, and remove the last at most $h$ states
of each finite path before the junction. The retained images
stay within the corresponding disjoint pieces and are distinct.
This is the path argument of [UI, §5.1](unrestricted-inverse-survival.md).
Consequently the number of states of this union at most $Y$
is $O((1+\log_2 Y)^2(K+Y^a))$ by (19), without bounding the
time spent on any orbit.

### 3.4. Later visitors on integer orbits

Consider the excess counted in §3.2 for the union. At $Q=T^t x$
take the **least positive** source $v$ reaching $Q$ and its
**first** arrival time $d$. Here $v\le M$ and its number of odd
departures exceeds $n$, since the cutoff test passed. All
states through its arrival are at least $v$. The number of such
targets reached with $v\ge\sqrt M$ and $d\le k$ is
$$
                  \ll M \min(1,\rho^{t-j}).                     \tag{20}
$$
Indeed the true cutoff test implies that each native state
exceeds $M$, by appending the remaining native steps.
In particular $u\ge-j-2$. The visitor has
$U_d(v)>t-j-2-d$ and $U_d(v)\ge-1$, the latter by the
correction estimate since $d\le k$. Count $v$ by complete
periods of length $2^d$ and one remainder. Markov at $\theta$
bounds their number by
$CM\rho^d 2^{-\theta(t-j-d)_+}$. The sum over $d\ge0$
has the bound (20), since $\theta>1-a$. Each pair $v,d$
gives at most one target.

All remaining targets lie in $K\ll M^a$ complete forward orbits.
There are at most $\sqrt M$ small starts. The larger ones
with $d>k$ have $U_k(v)\ge-1$ and are bounded by $CM\rho^k$.
By §3.3 the number among these remaining targets at most $Y$
is at most
$$
                 C(1+\log_2 Y)^2 (M^a+Y^a).                   \tag{21}
$$

For fixed $n,Q$ the input satisfies $x=2^{-u}Q-V_n$.
Since all the native displacements are at least $-j-2$,
$V_n\le t2^{j+2}/3$. Thus the multiplicity is $O((1+t)2^j)$.
Put $y=j+2+u\ge0$, so $Q\le C M2^y$ by (10).
For each $n$ the weight per target in this band, including
multiplicity, is at most $C\alpha(1+t)2^{-\alpha j}/M$.

First suppose $\alpha$ is bounded away from zero and lies in
a compact subset of $(0,\infty)$. Choose a small fixed $c_{14}>0$.
For $y>c_{14} j$ count all possible starts by binary periods,
using
$$
 2^{-\alpha j}\Pr_{1/2}(J_t=n)
   = C_{\alpha'}^t
      2^{-(\alpha-\alpha')j-\alpha'(y-2)}
                      \Pr_{\eta_{\alpha'}}(J_t=n).              \tag{22}
$$
This gives an exponentially small factor in $j$. For
$y\le c_{14}j$ use (20)–(21) at $Y=C M2^{c_{14}j}$, with the
weight per target. Apart from polynomial factors in $1+k+t+j$,
the two bounds after summing over $n$ are respectively
$$
     \alpha 2^{-\alpha j}\min(1,\rho^{t-j}),
         \qquad
     \alpha \rho^k 2^{-(\alpha-a c_{14})j}.                      \tag{23}
$$
The first has polynomial factor only in $1+t$. It is bounded
before this polynomial by
$\alpha C_{\alpha'}^t 2^{-(\alpha-\tau_{\alpha'})j}$
since $\rho\le C_{\alpha'}$ and $\tau_{\alpha'}<\alpha$.
Take $a c_{14}<\alpha/2$ uniformly on the compact range.
In (4), $\rho^k\le C_\beta^k\ll C_\alpha^t e^{-c_{15} t}$
and there is also an exponential saving in $k$ by the fixed
slack. In (13) use $\rho^k\le L_\alpha^t \rho^{-s_+}$ with
$s_+$ a sufficiently small multiple of $J$. All these bounds
sum as required. This proves the first comparison and (13)
and hence (14), subject only to the separate treatment at zero.

### 3.5. Uniformity down to zero

In (12) choose $\alpha_0$ still smaller so that
$\tau_{\alpha_0}<(1-a)/8$. Write $\nu=(1-a)/8$ and use
$\eta=\eta_\alpha$. We can remove two exceptional parts at
expense $O(\alpha C_\alpha^t e^{-c_{16} t})$ in the large
bands $j\ge J'$.

* Remove $\max_{i\le t}W_i>\nu j$. Under $\Pr_\eta$ this costs
  $O(e^{-c_{17}j})$ by summing exponential Markov over $i$,
  since the drift is uniformly negative.
* For $j\le2t$ remove $u<-t/2$, of probability $O(e^{-c_{18}t})$
  since $\eta\ge1/2$ and $1-\gamma/2<1/2$.

Both uses of bit probabilities on the real interval follow
by the many periods and (22) word by word on $y\ge0$.
The factors $\alpha$ are retained. In the remaining sample
$u-U_i\le\nu j$ for all $i$. Hence $V_n\le t2^{-u+\nu j}/3$
and $u\le\nu j$. The multiplicity bound improves the weight
per target to
$$
   C\alpha(1+t) M^{-1}2^{-\alpha j}\min(1,2^{-y+\nu j}).          \tag{24}
$$
This follows by intersecting the two interval bounds for $x$
and using $2^{-u+\nu j}\ge1$.

For (20) at $j\le 2t/3$ use $\rho^{t-j}\le\rho^{t/3}$.
For $2t/3<j\le2t$ we have $y\ge j/4$, and for $j>2t$
we have $y\ge j/2$. The factor in (24) then pays for the
summation and for $C_\alpha^{-t}$. For (21) the product of
the extra multiplicity factor and $2^{ay}$ is bounded by
$2^{a\nu j}$ up to $j=2t$. Beyond that it is bounded by
$2^{-((1-a)/2-\nu)j}$. Thus the first range costs at most
$\alpha\rho^k 2^{2a\nu t}$ times a polynomial in $k+t$,
and the second has a summable exponential tail with only
polynomial losses in $k+t+j$. These bounds are
$O(\alpha C_\alpha^t e^{-c_{19}t})$ since $k\ge\gamma t/2$,
$2a\nu+\tau_{\alpha_0}<3(1-a)/8$ and $\gamma/2>3/8$.
There is room to absorb polynomials even when $k/t$ is
unbounded. This completes (12).

## 4. A negative drift and the ordinary ternary law

We first prove exponential stabilization of (3), uniformly for
$\eta$ in any closed subinterval of $[1/2,p)$. Denote by
$g'_j=D'_j-D'_{j-1}$ the independent reverse gaps. For $r\ge1$
and fixed $d=D'_r$ the numerator
$$
       N=2^d\sum_{j=1}^r3^{j-1}2^{-D'_j}
$$
is a positive integer. Distinct gap words at this $d$ have
distinct numerators. Indeed in forward order the first term
where the two sequences of powers of two differ gives the
least binary valuation in their difference, with odd coefficient.
The terminal class fixes $N$ modulo $3^r$.

Except on a set of probability $O(e^{-c_{20}r})$,
$$
    |d-r/\eta|\le\epsilon_1 r,\qquad
    \max_{j\le r}(\gamma j-D'_j)\le\epsilon_1 r
$$
for a fixed small $\epsilon_1>0$. Use the exponential moments
of the gaps and the strictly negative drift, uniformly on
the compact range. Then $N/2^d\le r2^{\epsilon_1r}$, so at
each fixed $d$ and residue there are at most
$1+r2^{d-\gamma r+\epsilon_1 r}$ such words. The mass per
word is $2^{-r H_2(\eta)/\eta+O(\epsilon_1r)}$. At most
$\binom{\lfloor\gamma r\rfloor}{r}\le2^{\gamma a r}$ residues
admit a legal word with nonnegative gain logarithm at length
$r$, by counting the $r$ positions of its ones. Summing over
the permitted $d$, the upper exponent per gap, apart from
$O(\epsilon_1)+O(\log(2+r)/r)$, is
$$
                  \frac{1-H_2(\eta)}{\eta}-\gamma(1-a)<0 .
$$
Indeed the derivative of the fraction is
$(-1-\log_2(1-\eta))/\eta^2$, and equality in the displayed
comparison occurs at $p$. Choosing $\epsilon_1$ small gives
$$
 \Pr_\eta(\text{some legal word of length }r\ge m
                 \text{ has log gain }\ge0)\ll e^{-c_{21}m}.   \tag{25}
$$
This also controls $Z_\infty^\circ$. Since each gap adds at
most $\ell$, the exponential tails follow.

In (11) use the first $\lfloor t/2\rfloor$ reverse bits to
approximate $Z_n$ by the maximum through the ones already
seen. The latter is independent of $B_t$. Except with
exponentially small probability those bits contain at least
$t/8$ ones, and (25) controls every later nonnegative gain.
For $0<\alpha\le\theta$ the difference between the exponentials
of two of these maxima is bounded by $\alpha(\ln2) Z_\infty$
on the exceptional event, with zero difference elsewhere.
Cauchy–Schwarz and (25) therefore give
$$
        I_t(\alpha)=C_\alpha^t
                   \{K_\alpha+O(\alpha e^{-c_{22}t})\}          \tag{26}
$$
uniformly on $0<\alpha\le\theta-\epsilon_2$ for any fixed
$\epsilon_2>0$. With §3 this proves (4).

For analyticity use the same maxima at times $m=1,2,\ldots$
in the reverse bit stream, without the last-bit condition.
The expected value at each finite time is analytic locally
in the complex parameter $\alpha$, using the formula for
$\eta_\alpha$ in (2). The successive differences converge
absolutely and locally uniformly near each real parameter
in $(0,\theta)$. Indeed the event that the maximum changes
has exponentially small probability by (25) and the binomial
bound. Taking absolute values of the bit weights changes their
parameter to
$|\eta_\alpha|/(|\eta_\alpha|+|1-\eta_\alpha|)$ at the cost
$(|\eta_\alpha|+|1-\eta_\alpha|)^{m+1}$. In a sufficiently small
neighborhood this cost is absorbed by the uniform exponential
bound, and $|2^{-\alpha Z}|\le1$ there. This proves the claim.
At $\alpha=0$ convergence of the first moments is uniform by
(25), by truncating at a fixed number of bits first.

The maximum for the union is strictly larger than for the
floor with positive probability. If $g'_1=3$, the target
also permits gap one since $2^{-3}\equiv2^{-1}\bmod3$.
The native walk has strictly negative height at its first
one. There is positive probability of never exceeding zero
after that, by the negative drift and exponential Markov
from a sufficiently low height obtainable by further zeros.
On this event $Z_\infty\ge\ell$ and $Z_\infty^\circ=0$.
This proves the strict comparisons, including that of the
mean gains in (5).

To see the harmonic conclusion, the unrestricted tail satisfies
$$
 \alpha M^\alpha\sum_{\substack{x>M\\x\ {\rm odd}}}x^{-1-\alpha}
                       =\tfrac12+O(\alpha/M)
$$
by comparison with integrals at spacing two. Subtract (12)
and (26), divide by $\alpha$, and send $\alpha\downarrow0$
at fixed $M,t$. On the physical side monotone convergence
applies to $x^{-1}(M/x)^\alpha$ on the complementary set in
$x>M$. The estimates show the resulting sum is finite.
On the model side
$$
 \begin{aligned}
 C_\alpha^t&=1-\alpha(1-\gamma/2)t\ln2+o_{t}(\alpha),\\
 K_\alpha&=\tfrac12+\alpha\left(
           \frac{\ln3}{4}-\frac{\ln2}{2}\mathbb E_{1/2} Z_\infty
                                      \right)+o(\alpha).
 \end{aligned}
$$
For the second line use uniform second moments from (25) and
the continuity of the means just proved. This gives (5).
Taking the difference at $t,t-1$ gives the statement about
the first entrance. The argument did not replace a first
arrival by membership in one residue class.

## 5. The centered walk and its nearby tilts

We now need a precise terminal estimate when the drift tends
to zero. In this section time is counted in bits. Let
$$
 \begin{aligned}
 q_l^\eta(H)&=\Pr_\eta(\max_{0\le i\le l}W_i\le H),\\
 L&=\inf\{i\ge1: W_i>0\},\quad H_+=W_L\quad(L<\infty),\\
 \xi&=(\alpha-\theta)\ln2,\qquad
 \chi(\xi)=\ln\mathbb E_p e^{\xi W_1}
          =\ln(C_\alpha/\rho)
          =\tfrac12\sigma^2\xi^2+O(|\xi|^3).
 \end{aligned}
$$
Here $\eta=\eta_\alpha$. The density of the tilted bit law
through $l$ relative to probability $p$ is
$e^{\xi W_l-l\chi(\xi)}$. The same identity holds at any
fixed collection of finite stopping cylinders with the
individual length in place of $l$.

### 5.1. Survival at height zero

At the centered probability $p$ we have
$$
 \begin{aligned}
 q_l^p(0)&=c_0(l+1)^{-1/2}+O((l+1)^{-1}),\\
 c_0&=\frac1{\sqrt\pi}\exp\!\left(
          \sum_{j\ge1}\frac{\Pr_p(W_j<0)-1/2}{j}\right).
 \end{aligned}                                                    \tag{27}
$$
Here is a derivation. No nonempty segment has displacement
zero. Factor the free walk series in the convolution algebra
of endpoint measures at its unique minimum. If the minimum
occurs at $l$, the reversed left segment has partial sums
$W_l-W_{l-j}<0$ for $1\le j\le l$. The right segment has
sums $W_{l+j}-W_l>0$ for $1\le j\le t-l$ on a path of
length $t$. The two factors count paths of strictly negative
and strictly positive positions, each including its empty term. In their formal logarithms the
nonconstant measures are supported on the corresponding
open half-lines. The free logarithm is
$\sum_{j\ge1}u^j\mathcal L(W_j)/j$, so taking total mass
on the negative half-line and exponentiating gives
$$
 \sum_{l\ge0}q_l^p(0)u^l
     =(1-u)^{-1/2}
       \exp\sum_{j\ge1}\frac{u^j}{j}
                                \big(\Pr_p(W_j<0)-1/2\big).
$$
This is the same factorization as in [CI, §5].
The exponent coefficients are $O(j^{-3/2})$ by the
Berry–Esseen inequality for bounded independent increments.
The exponential has coefficients $O((1+j)^{-3/2})$ since this
sequence convolved with itself is bounded by a constant
multiple of itself, by splitting at $j/2$. In the convolution
with $(1-u)^{-1/2}$ use its coefficients
$(\pi l)^{-1/2}+O(l^{-3/2})$ for $l\ge1$. Terms with exponential
index greater than $l/2$ contribute $O((1+l)^{-1})$,
and replacing the other binomial coefficients by the one
at $l$ has the same cost. This gives (27).

Let $m_+=\mathbb E_p H_+$. It is positive and finite since
$L<\infty$ almost surely by (27) and $0<H_+\le\ell$. For
$\xi>0$ the drift is positive, so
$\mathbb E_p e^{\xi H_+-\chi(\xi)L}=1$ by summing over $L$.
On the other hand
$$
   1-\mathbb E_p e^{-v L}
     =(1-e^{-v})\sum_{l\ge0}q_l^p(0)e^{-vl}
       =c_0\sqrt{\pi v}+O(v\ln(2/v))\quad(v\downarrow0)
$$
by (27) and integral comparison. Expansion of the bounded
height for $\xi\downarrow0$ gives
$m_+=c_0\sigma\sqrt{\pi/2}$. For $\xi<0$ small choose the
positive root $\xi'$ of $\chi(\xi')=\chi(\xi)$, so
$\xi'=-\xi+O(\xi^2)$. Subtract the two first-passage sums
and use the preceding bound for the unweighted height error.
We obtain
$$
 q_\infty^\eta(0):=\Pr_\eta(L=\infty)
      =2m_+(-\xi)_++O(\xi^2),\qquad
 m_+=c_0\sigma\sqrt{\pi/2}.                                     \tag{28}
$$
For $\eta<p$ this probability is positive by negative drift.
For $\eta\ge p$ it is zero.

For bounded real $\lambda$, $\xi=(\ln2)\lambda/\sqrt t$,
put $w=\sigma(\ln2)\lambda$. Then
$$
             q_t^\eta(0)
       =\frac{c_0}{\sqrt t}\,e^{-w^2/2}\,
                  \mathbb E e^{-wR}+O(t^{-1}).                 \tag{29}
$$
Indeed add to (28) the tail
$\mathbb E_p[e^{\xi H_+-\chi L}\,{\bf1}_{L>t}]$.
Removing the bounded height factor costs $O(t^{-1})$.
By summation by parts using (27) the remaining tail equals
$$
  \frac{c_0}{2\sqrt t}
              \int_1^\infty v^{-3/2}e^{-w^2v/2}\,dv+O(t^{-1}).
$$
For detail, replace the tail probabilities of $L$ at integers
$l\ge t$ by $c_0/\sqrt l$ at uniform error $O(t^{-1})$
against the decreasing exponential. The continuous integral
with exponent $t\chi$ then costs $O(t^{-3/2})$ in rounding.
Replacing $t\chi$ by $w^2/2$ has relative parameter error
$O(t^{-1/2})$ for $w\ne0$, hence absolute error $O(t^{-1})$
by boundedness of $v'e^{-v'/2}$ on $v'\ge0$. At zero the
parameters coincide. Half the integral equals
$e^{-w^2/2}-|w|\int_{|w|}^\infty e^{-u^2/2}\,du$. Adding the
term $\sqrt{2\pi}(-w)_+$ from (28) gives
$e^{-w^2/2}-w\int_w^\infty e^{-u^2/2}\,du=e^{-w^2/2}\mathbb E e^{-wR}$ by integration by parts.

For later use at $\xi\le0$,
$$
     0\le q_t^\eta(0)-q_\infty^\eta(0)
                      \le e^{-t\chi}q_t^p(0).
$$
Thus, uniformly for $-\theta\ln2\le\xi\le C/\sqrt t$,
$q_t^\eta(0)\asymp(-\xi)_++(1+t)^{-1/2}$. For negative
$\xi$ bounded away from zero use monotonicity in $\eta$,
and near zero use (28), (29), or monotonicity and the tail
bound above.

### 5.2. Allowing a positive height

Write $R_j^\eta([0,H])$ for the probability of a new strict
high record at step $j$ with height at most $H$, including
the mass one at $j=0$ for $H\ge0$. Let
$V_\eta(H)=\sum_{j\ge0}R_j^\eta([0,H])$, zero on $H<0$.
In particular $V_p=V_+$ of [CI, (21)], since records occur
only at ones and the locations at those times form the gap
walk of increments $\gamma-g'$. We use also the descending
renewal function $V_-$ of that **gap** walk. At the centered
law both renewal functions are comparable to $1+H$ for $H\ge0$.
For the ascending function this follows by counting independent
positive ladder heights bounded by $\ell$. The corresponding
descending increments have bounded expected overshoot by the
geometric memoryless property [CI, §5, CT, §4].

At probability $p$ the transition mass for a walk started at
$x\ge0$, remaining nonnegative and ending at an allowed point
$y\ge0$ after $j$ steps is at most
$C(1+x)(1+y)(1+j)^{-3/2}$, for either sign of the bit walk.
One direct proof is to bound its survival from $x$ by
$C(1+x)(1+j)^{-1/2}$. The expected terminal height on survival
is at most $x+C$ by stopping the centered walk at first exit
or the prescribed time, since the overshoot is bounded. For
terminal heights at least $\varepsilon\sqrt j$ apply Markov.
For lower heights use survival to the halfway time and then
the free binomial bound $C(\varepsilon+j^{-1/2})$ on the
specified interval. Induction with $\varepsilon$ small proves
the survival estimate. Impose it on the first third and on
the reversed last third, using the maximal binomial atom in
the middle. This proves the point bound, as for the gap walk
in [CI, Lemma 5]. The same bounds apply to the centered gap
walk and its dual there. For the unbounded jump direction
the conditional mean overshoot is uniformly bounded by
memorylessness.

Reversal of a record and an endpoint tilt now give, for
$H\ge0$ and $\xi_+=\max(0,\xi)$,
$$
 R_j^\eta([0,H])
       \ll (1+H)^2(1+j)^{-3/2}e^{\xi_+H-\chi j},\qquad
       V_\eta(H)\le e^{\xi_+H}V_+(H).
$$
Also the probability of a first strict crossing of zero at
step $i$ is $O((1+i)^{-3/2} e^{-\chi i})$ by the same point
bound one step earlier, followed by the tilt. We have
$$
 q_l^\eta(H)=\sum_{j\le l}R_j^\eta([0,H])q_{l-j}^\eta(0)
$$
by splitting at the unique maximum. Consequently, for
$-\theta\ln2\le\xi\le C/\sqrt t$, $1\le l\le t$,
$$
 \begin{aligned}
 q_l^\eta(H)
   &\ll e^{\xi_+H}(1+H)\big((-\xi)_++(1+l)^{-1/2}\big),\\
 q_l^\eta(H)
   &=q_l^\eta(0)V_\eta(H)
       +O\!\left(e^{\xi_+H}(1+H)^2(1+l)^{-1}e^{-c_{23}\chi l}\right).
 \end{aligned}                                                     \tag{30}
$$
For the first bound at $\xi\le0$ the infinite survival is
$q_\infty^\eta(0)V_\eta(H)$ by the maximum split, and crossing
$H$ after time $l$ costs at most $q_l^p(H)$ by tilting at
the crossing. At $\xi\ge0$ use monotonicity in the bit law.
For the second line, on $j\le l/2$ the error replacing
$q_{l-j}^\eta(0)$ by $q_l^\eta(0)$ is at most
$Cj(1+l)^{-3/2}e^{-\chi l/2}$ by the first crossing bound.
The truncated first moment of the record estimate suffices.
On $j>l/2$ use the record bound and sum
$(-\xi)_++(1+l-j)^{-1/2}$ for $j\le l$. The tail $j>l$
in $V_\eta$ has the same error after multiplication by
$q_l^\eta(0)$. Absorb $1+|\xi|\sqrt l$ by reducing the positive
constant in the exponent, using $\chi\asymp \xi^2$.

With the additional condition $B_l=1$ the second line has
an extra factor $\eta$ in the main term, within the same
error. Indeed removing the last bit and requiring a final
one only excludes terminal positions in $(H-\ell,H]$ at
time $l-1$ on the previously surviving paths. Their mass is
$O((1+H)(1+l)^{-3/2} e^{\xi_+ H-\chi l})$ by the point
bound after tilting. The analogous bound for a crossing at
zero compares $q_{l-1}^\eta(0)$ to $q_l^\eta(0)$.

## 6. Removing the long reverse tests at small or zero drift

For $H\ge0$ define the following increasing functions, extended
by zero for negative argument,
$$
 \begin{aligned}
 B_{\eta,m}(H)
    &=\mathbb E_\eta[{\bf1}_{Z_m\le H}
                           V_\eta(H-W_{D'_m})],\\
 \mathcal B_\eta(H)
    &=\begin{cases}
        \Pr_\eta(Z_\infty\le H)/q_\infty^\eta(0),&\eta<p,\\
        B_*(H),&\eta=p .
       \end{cases}
 \end{aligned}
$$
Here $Z_m$ tests the first $m$ trits, obtained from the
first $m$ reverse gaps. The critical function $B_*$ is the
limit of $B_{p,m}$ from [BP, (29)] or [CI, (27)] for the
unrestricted geometric law without a mark. For the floor
replace $\mathcal B_\eta$ by $V_\eta$, including $V_p=V_+$.
The following argument accounts for the restriction to
nonnegative native heights without changing the distribution
of the final residue.

### 6.1. A uniform comparison for one block

Consider $q$ independent reverse gaps with total $d$. Require
the native heights through these gaps to be at most $h\ge0$.
Suppose a legal rival of $q$ gaps on these trits has log gain
larger than $h$, and differs at the first gap in reverse order.
Uniformly in $h$ and $1/2\le\eta\le p$ the probability is at most
$$
                           C e^{-c_{24} q^{1/32}}.               \tag{31}
$$

First take $\eta=p$. Write $w$ for the native segment and
$v$ for the rival, both now in chronological order. Then
$S_q(v)>h$, $e=d-D_q(v)>h-S_q(w)\ge0$.
Every native forward partial displacement is at least
$S_q(w)-h$ because the complementary suffix has gain at most
$h$. Hence $2^{-e}V_q(w)\le q/3$. The words have the same
terminal residue and different last gaps. This is the event
of [CI, (16)–(17)] with $H_0=0$, giving (31) at $p$.
The likelihood of $q$ independent geometric gaps of parameter
$\eta$ with respect to those at $p$ has second moment
$\exp(O((\eta-p)^2 q))$ near $p$. This follows by summing
the single-gap geometric series and Taylor expanding at its
minimum one. Cauchy–Schwarz thus gives (31) whenever
$(p-\eta)^2 q\le c_{25} q^{1/32}$ for sufficiently small
$c_{25}$, enlarging constants for bounded $q$.

For the complementary range use the numerator argument of
§4 with the **actual** height $h$. At fixed $d$ each class
contains at most $1+q2^{d+h-\gamma q}\le C q2^{d+h-\gamma q}$
native words under this cap, since $d\ge\gamma q-h$.
The number of classes admitting a rival is at most
$\binom{\lfloor\gamma q-h\rfloor}{q}$, interpreted as zero
for top index less than $q$. From the binomial mass with
probability $p$, an upper bound is
$2^{\gamma a q}(1-p)^h$. Multiply by the mass per sampled
word $\eta^q(1-\eta)^{d-q}$. With $D_2(p\Vert\eta)$ the
binary relative entropy in bits, the product is at most
$$
 Cq\, 2^{-\gamma q D_2(p\Vert\eta)}
       [2(1-p)]^h[2(1-\eta)]^{d-\gamma q}
       \le Cq\, 2^{-\gamma q D_2(p\Vert\eta)}.
$$
Indeed $d-\gamma q\ge-h$ and $1/2\le\eta\le p$.
Sum only $d\le C' q$, discarding the other lengths by
exponential Markov for a sufficiently large $C'$. The
result is $O((1+q)^2e^{-c_{26}(p-\eta)^2 q})$, which proves
(31) in the remaining range. This second estimate alone
would lose uniformity at the zero-drift point.

### 6.2. A first omitted competitor

Let $n$ be the number of ones by bit time $t$. On
$\max_{i\le t}W_i\le H$, $n\ge m$, $Z_m\le H$, a failure of
$Z_n\le H$ needs a word of some length $r>m$ up to $n$.
Remove its common initial reverse gaps with the native path.
If these occupy $l$ bits and $q$ gaps of the rival remain,
then $q\ge1$, $l+q>m$, and the residual level is
$h=H-W_l\in[0,\ell q]$. Indeed a wholly native competitor
cannot fail and $q$ gaps add at most $\ell q$. Removing a
common gap is legitimate because both reverse maps update
the target by $(2^g Q-1)/3$. The remaining $q$ sampled gaps
meet the conditions of (31). For $\eta\le p$ the probability
of all such missed failures is at most
$$
                 C (1+H)^2 q_t^\eta(0)(1+m)^{-1/2}
                       \qquad (1\le m\le t/8).                 \tag{32}
$$

To prove it, sum over the bit cut $l$ and $q$. The native
partial path above the dual floor from $H$ to $h$ costs at most
$C(1+H)(1+q)^2(1+l)^{-3/2} e^{|\xi|\ell q-\chi l}$
by the point bound and the possible endpoints. One should
avoid the exponential factor in $q$. The following elementary
split does so. For $l\ge C_{27}(1+q)^2$ use
$|\xi|\ell q-\chi l\le C_{28}q^2/l$ by $\chi\gg\xi^2$.
For $l<C_{27}(1+q)^2$ bound the prefix probability by one,
which is at most $C(1+q)^3(1+l)^{-3/2}$. Thus a single
polynomial in $1+q$ suffices in both cases. A cut at zero
is included. At $l>0$ we may impose that the last bit there
is one. No earlier count needs to be specified.

From this deterministic cut take the next $q$ gaps of total
$d$. The future after $l+d\le t$ needs survival with remaining
height at most $\ell q+d$. By (30) its probability is bounded
by a polynomial in $1+q+d$ times
$|\xi|+(1+t-l)^{-1/2}$, since
$1+t-l\le(1+t-l-d)(1+d)$. Take the expectation over the
segment using (31), Cauchy–Schwarz, and the polynomial moment
bounds for $d$. We obtain a bound for each pair $(l,q)$ of
$$
 C(1+H)(1+l)^{-3/2}e^{-c_{29}q^{1/32}}
                          \big(|\xi|+(1+t-l)^{-1/2}\big).
$$
In the sum over $l+q>m$, either $q>m/2$ or $l>m/2$.
In the latter sum split at $t/2$ to get
$O((1+m)^{-1/2}(|\xi|+(1+t)^{-1/2}))$. This proves (32).
When $0\le\xi\le C/\sqrt t$ change measure on the **whole**
event, with density at most $e^{\xi H}$ since $W_t\le H$.
Then use the centered estimate and (29). This introduces at
most a constant times $e^{\xi H}$ in (32).

### 6.3. Evaluation of the surviving mass

For $m\le t/8$, except with probability $O(e^{-c_{30} t})$,
the $m$-th one occurs by time $t/2$. At that one, $Z_m\le H$
implies survival so far. Put $x'=H-W_{D'_m}$ and use (30)
on the remaining bits with the last one required. Replacing
$q_{t-D'_m}^\eta(0)$ by $q_t^\eta(0)$ costs
$O(D'_m t^{-3/2}e^{-\chi t/2})$ before the renewal factor.
For $m\le t^{1/3}$ the resulting error including (30), in
addition to (32), is
$$
      O\!\left(e^{\xi_+H}(1+H)^2(1+m)t^{-1}\right).
$$
Here are details for this uniform estimate. We have
$\mathbb E_\eta (W_{D'_m})^2\ll m+\xi^2m^2$ and
$\mathbb E_\eta (D'_m)^2\ll m^2$. For $\xi\le0$, the factor
$e^{-c_{23}\chi t/2}$ absorbs the extra drift term. For
$0\le\xi\le C/\sqrt t$, in expectations through $D'_m$ use
the density $e^{\xi W_{D'_m}-\chi D'_m}$ relative to $p$.
The exponential $e^{\xi x'}$ in (30) then leaves at most
$e^{\xi H}$. Use Cauchy–Schwarz on $D'_m(1+x')$.
The contribution to the renewal expectation of $D'_m>t/2$
is exponentially small by the geometric tail and the same
change of measure. Thus the main term is
$\eta q_t^\eta(0) B_{\eta,m}(H)$.

For $\eta\le p$ compare any two fixed $m$ by sending $t$ to
infinity, after division by $\eta q_t^\eta(0)$. At $\eta=p$
the limit of the finite renewal factors is $B_*(H)$. At
$\eta<p$ the infinite test has probability
$\Pr_\eta(Z_\infty\le H)$, with an independent last-bit
factor $\eta$ in the limit by first approximating by finitely
many reverse bits, or by (25). This proves
$|B_{\eta,m}(H)-\mathcal B_\eta(H)|\ll(1+H)^2(1+m)^{-1/2}$
uniformly up to $p$. The finite functions are continuous in
$\eta$ from the left at $p$ by geometric domination and the
summable record bound. This also proves the left continuity
of $\mathcal B_\eta(H)$ at $p$ for each fixed $H$.

For $|\xi|\le C/\sqrt t$ one can replace $B_{\eta,m}$ directly
by $B_{p,m}$ with error $O((1+H)^3 e^{\xi_+H}t^{-1/6})$
when $m=\lfloor t^{1/3}\rfloor$. Indeed
$$
 |V_\eta(x')-V_+(x')|
      \ll |\xi|(1+x')^2 e^{\xi_+x'}
$$
by comparing record masses, using
$\sum_{j\ge1}j^{-3/2}\min(1,\chi j)\ll\sqrt\chi$.
For the change of the first $m$ gap weights use the likelihood
at $D'_m$. Its difference from one has second moment
$O(\xi^2 m)$ under $p$ by the geometric series for the
single-gap second moment, valid also on the upper side of $p$.
The factor $1+x'$ on survival has second moment
$O((1+H)^2+m)$ under $p$. This proves the stated error.
On the floor the whole argument reduces to (30).
Taking this $m$, we have proved
$$
 \begin{aligned}
 \Pr_\eta(B_t=1,\ Z_n\le H)
 &=\eta q_t^\eta(0)\Big\{\widehat B(H)
             +O((1+H)^3e^{\xi_+H} t^{-1/6})\Big\},\\
 \widehat B&=\mathcal B_\eta\quad(\xi\le0),\qquad
 \widehat B=B_*\quad(|\xi|\le C/\sqrt t).
 \end{aligned}                                                     \tag{33}
$$
Either choice works on the overlap. The corresponding floor
functions are $V_\eta$ and $V_+$.

### 6.4. The critical constant and the left side

For a nonnegative increasing right-continuous function $B$
zero on negative arguments use its Stieltjes measure, including
the atom at zero. Put
$$
 \begin{aligned}
 J_\alpha(B)&=\int_{[0,\infty)}2^{-\alpha H}\,dB(H)
           =\alpha\ln2\int_0^\infty 2^{-\alpha H}B(H)\,dH,\\
 \mathcal C&=p c_0 J_\theta(B_*),\qquad
 \mathcal C^\circ=p c_0 J_\theta(V_+).
 \end{aligned}                                                     \tag{34}
$$
We have $0\le B_*\le V_+$ by harmonicity. The lower bound
$B_*(0)>0$ is [CI, (6)] or [BP, (30)] with the specific mark
$7+9\mathbb Z_3$ dropped. For $0\le H<\ell$, the event
$g'_1=3$ does not pass $Z_1\le H$ since the rival gap one
is legal. It contributes strictly positively to
$\mathbb E_p[{\bf1}_{W_{D'_1}\le H}V_+(H-W_{D'_1})]=V_+(H)$.
Thus $B_*(H)<V_+(H)$ there, proving strictness in (34).

Integrate (33) against $\alpha(\ln2)2^{-\alpha H}dH$ and
use (11), (14), (29). For $\alpha=\theta+\lambda/\sqrt t$,
$C_\alpha^t=\rho^t e^{w^2/2}(1+O(t^{-1/2}))$ uniformly in
the given range. The main factors in (34) may use $p$ and
$\theta$ instead of $\eta,\alpha$ at cost $O(t^{-1/2})$
by the linear bound on $B_*$. This proves (6).

When $\alpha=\theta-\delta$ with $\delta\downarrow0$,
$K_\alpha=\eta q_\infty^\eta(0)J_\alpha(\mathcal B_\eta)$.
The convergence of the renewal factors proved after (32)
and their upper bound by $V_+$ give
$J_\alpha(\mathcal B_\eta)\to J_\theta(B_*)$ by domination.
Equation (28) now gives the first formula in (8). For
$\delta\sqrt t\to\infty$ we have
$q_t^\eta(0)\sim q_\infty^\eta(0)$ by the bound after (29).
Equations (11), (14), (33) prove the first formula in (9).
All estimates apply to the floor, giving its respective constants.

## 7. A terminal estimate for growing initial heights

For fixed $\alpha>\theta$, the small heights in (13) suffice.
For $\alpha\downarrow\theta$ from the right, the important
heights can be much larger than $\phi(k)$. We prove a local
estimate for the truncated test at such heights.

Use the critical independent **gap** law with parameter $p$,
and the notation of (10). Denote by $K_l(x,y)$ the mass of
a transition from $x$ to $y$ in $l$ increments $\gamma-g$,
remaining nonnegative. Write
$\kappa=(2\pi\operatorname{Var}_p(g))^{-1/2}$.
On the shifted lattice $y-x\in\gamma l+\mathbb Z$ we use
$$
 \begin{aligned}
 K_l(x,y)&\ll (1+x)(1+y)(1+l)^{-3/2},\\
 l^{3/2}K_l(x,y)
   &=\kappa V_-(x)V_+(y)
      +O\big((1+x)(1+y)(1+x+y)l^{-1/2}\big)\quad(l\ge1).
 \end{aligned}                                                     \tag{35}
$$
The second estimate tracks the two heights
separately in [CI, (22)]. Here are the details of that
refinement. Split at the unique minimum. For $j$ steps on
its left, the two factors are the strictly positive endpoint
masses $p_j^-(u),p_{l-j}^+(v)$ of the dual and original walk,
including time zero. They have $u\le x,v\le y$ and $x-u=y-v$.
For $j\le l/2$ insert [CI, (25)]
$$
   (l-j)^{3/2}p_{l-j}^+(v)
     =\kappa\sum_{i\ge0}\sum_{0\le v'<v}p_i^+(v')
        +O((1+v)^2/\sqrt l).
$$
Its error costs $O((1+x)(1+y)^2/\sqrt l)$ by $V_-(x)\ll1+x$.
The error of rescaling and extending the shorter sum to
infinity costs $O((1+x)^2(1+y)/\sqrt l)$, using
$\sum_{0\le u\le x}p_j^-(u)\ll(1+x)^2(1+j)^{-3/2}$.
The main term counts the product measure with $x-u<y-v'$.
The case $j>l/2$ gives the reverse strict inequality and the
same two errors interchanged. In the equality case the two
record lengths sum to $l$ by irrationality of $\gamma$.
At least one length is at least $l/2$, so the same tail bounds
cover it. This proves (35), with the first line established
also in §5.2.

A useful consequence for every $x,H\ge0$ is
$$
                \sum_{h\ge0}K_h(x,[0,H])\ll (1+H)^3 .           \tag{36}
$$
Start counting at the first visit to $[0,H]$ before killing,
then use (35) from that height and sum over the possible
endpoints at each time. This is [CT, (14)].

For a word of $n$ gaps in chronological order take $D_n=t$,
$y=b+\gamma n-t\ge0$. Reverse it, so that the reversed gap
heights have maximum at most $y$ if the forward path from
$b$ remains nonnegative. We claim, uniformly on this lattice,
$$
 \begin{aligned}
 n^{3/2}\Pr_p(D_n=t,\ Z_n\le y)
   ={}&\kappa V_-(b)B_*(y)\\
     &+O\left((1+y)^3\left[1+
            (1+b)n^{-1/6}+\frac{(1+b)^2}{\sqrt n}\right]\right).
 \end{aligned}                                                     \tag{37}
$$
The probability here uses $n$ independent gaps, with the
event $D_n=t$ included. For the floor, (35) gives the formula
with $V_+$ in place of $B_*$.

Keep only $Z_m\le y$ and the native barrier on all $n$ gaps,
with $m=\lfloor n^{1/3}\rfloor$. The mass is then
$$
          \mathbb E_p[{\bf1}_{Z_m\le y}
                           K_{n-m}(b,y-W_{D'_m})] .
$$
The lattice for the remaining kernel holds automatically.
On $Z_m\le y$, writing $x'=y-W_{D'_m}$, we have
$\mathbb E_p[{\bf1}_{Z_m\le y}(1+x')]\ll1+y$ by
$V_+(x')\gg1+x'$ and dual harmonicity.
The second moment costs $O((1+y)^2+m)$ by centering.
Thus (35), including rescaling, gives the main term of (37)
with $B_{p,m}$, at the asserted error. Replacing this by $B_*$
costs $O((1+b)(1+y)^2 m^{-1/2})$ by §6.3.

It remains to bound missed competitors. Remove the common
reverse prefix of $j$ gaps, leave a segment of $q\ge1$
gaps on which (31) is required, and set $h=n-j-q$.
We must have $j+q>m$. Write $u'$ for the residual height
after the reverse prefix, $0\le u'\le\ell q$. Let $d$ be the
length in bits of the segment. The height $v'$ after it
satisfies $0\le v'\le\ell q+d$. The two outer kernels are
$K_j(u',y)$ and $K_h(b,v')$, by reversal of the first one.
For any fixed $u'$ the probability of the middle event with
any fixed polynomial weight in $q+d$ is $O(e^{-c_{31}q^{1/32}})$
by (31) and Cauchy–Schwarz. In the following sum we may use
a common event independent of $u'$ since all these middle
events imply the single event [CI, (16)] at height parameter
zero, as proved in §6.1.

* If $h\ge n/3$, apply the first bound in (35) to both kernels
  and sum the $O(1+q)$ possibilities for $u'$ at fixed $j$.
  After multiplication by $n^{3/2}$ the sum over $j+q>m$
  costs $O((1+b)(1+y)(1+m)^{-1/2})$.
* If $j\ge n/3$, bound the first kernel by
  $C(1+q)(1+y)n^{-3/2}$. For fixed segment and $h$, the
  admissible $u'$ give distinct $v'$ on the lattice of
  $K_h(b,\cdot)$. Sum this kernel over $[0,\ell q+d]$ and
  then over all $h$ using (36). The rescaled cost is
  $O(1+y)$, independently of $b$. The exponential bound
  on the common middle event absorbs the polynomial.
* In the remaining range $q\ge n/3$ and (31) at $p$, or
  directly the same event in CI, absorbs every polynomial
  in $n$.

These estimates prove (37). This is where the bounded error
term independent of $b$ matters. Use of the stronger
unrestricted comparison at bounded heights will retain its
exact coefficient.

## 8. Phase and the approach from the right

Write $A(b)$ for the initial renewal factor of [BP, (29)].
To recall its definition, take $m$ independent critical gaps
in chronological order and an independent ternary Haar source.
At the terminal residue require every legal word, of arbitrary
length, to have log gain at most $b+S_m$. Multiply this indicator
by $V_-(b+S_m)$ and take expectation. The decreasing limit
in $m$ is $A(b)$. Write $A^\circ(b)=V_-(b)$. These functions
are extended by zero below zero. We use the following inputs,
with the first line from [BP, (29)–(31)] and the second from
[CT, (13)].
$$
 \begin{aligned}
     &0<A(0)\le A(b)\le V_-(b),\qquad
        A(\ell)-A(\ell-)>0,\\
     &0\le V_-(b)-A(b)\ll1\qquad(b\ge0).
 \end{aligned}                                                     \tag{38}
$$
The functions are increasing and right continuous. At
$0\le b<\ell$ one even has $A(b)\le(2/3)V_-(b)$, since the
initial class $2\bmod3$ permits a gap-one rival before the
native path. Failure persists by appending the native word.

For $f=\{pt\}$ define
$$
  G_b(f)=\kappa\gamma^{3/2} A(b)
          \sum_{i\in\mathbb Z}z^{-(i-f)} B_*(b+\gamma(i-f)).       \tag{39}
$$
For the floor use $V_-,V_+$ for the two factors. Both functions
are $O((1+b)2^{\theta b})$ by the linear bounds and the
geometric tail. On $[0,J]$, [BP, (35)] gives
$$
   W_b(t)/F(t)=G_b(f)+O((1+b)^3 2^{\theta b}t^{-1/14}).
$$
For the floor this follows with at least the same accuracy
from (35) here and the following summation over the count.

For $J\le b\le t/2$, (37) and (38) imply
$$
 \left|\frac{W_b^{[0]}(t)}{F(t)}-G_b(f)\right|
   \ll 2^{\theta b}\left[1+(1+b)t^{-1/6}
                                  +(1+b)^2t^{-1/2}\right].       \tag{40}
$$
In detail, words of $n$ chronological gaps and length $t$
have fair mass equal to their critical gap mass times
$\rho^t 2^{-\theta(\gamma n-t)}$, directly from (2).
The first one is part of this mass. Put
$n=\lfloor pt\rfloor+i$, $y=b+\gamma(i-f)\ge0$.
Then $n\gg t$ and $(t+1)^{3/2}n^{-3/2}$ differs from
$\gamma^{3/2}$ by $O((1+b+y)/t)$. In (37) the weight
$2^{-\theta(\gamma n-t)}$ equals $2^{\theta b}2^{-\theta y}$,
and all the polynomial factors in $y$ sum against this latter
geometric tail at spacing $\gamma$. Extending the main sum
past $n=t$ costs exponentially little. The replacement of
$V_-(b)$ by $A(b)$ costs $O(2^{\theta b})$ by (38). This
gives (40), with the same estimate for the floor. For all
$b$ one can use (16) instead.

Define for $\alpha>\theta$
$$
 \begin{aligned}
 D_\alpha(f)&=\sum_{i\in\mathbb Z}
             z^{-(i-f)}\min(1,3^{\alpha(i-f)}),\\
 \Psi_\alpha(f)&=\kappa\gamma^{3/2}
       \int_{[0,\infty)^2}
           2^{-(\alpha-\theta)x-\theta y}
                  D_\alpha(f+(y-x)/\gamma)\,dA(x)\,dB_*(y).
 \end{aligned}                                                     \tag{41}
$$
This is the integral of $G_b(f)$ against
$\alpha\ln2\,2^{-\alpha b}db$. Indeed for the Stieltjes
variables $x,y$ in (39) the lower integration limit is
$\max(x,y-\gamma(i-f))$. The integral from there is
$2^{-\alpha x}\min(1,2^{\alpha(x-y)}3^{\alpha(i-f)})$.
Tonelli and the shift of argument give (41). For
$\Psi_\alpha^\circ$ use $dV_-(x)dV_+(y)$.

At each fixed $\alpha>\theta$, the integrals beyond $J$ of
the model terms in (13) and (39), in units of $F(t)$, are
$O_\alpha((1+J)2^{-(\alpha-\theta)J})$ by (16).
The error on $[0,J]$ is integrable with bound
$O_\alpha(t^{-1/14})$. This proves (7).
For $\delta=\alpha-\theta\downarrow0$ with
$\delta\sqrt t\to\infty$ the error on $[0,J]$ is at most
$O(t^{-1/14}(1+J)^4)$ in the same units. Integrate (40) from
$J$ to $t/2$. Its cost is
$$
       O(\delta^{-1}+t^{-1/6}\delta^{-2}
                               +t^{-1/2}\delta^{-3})
                         =o(\delta^{-2}).
$$
The tail above $t/2$ is $o(\delta^{-2})$ by (16).
Thus (13) proves
$A_t(\alpha)/F(t)=\Psi_\alpha(f)+o(\delta^{-2})$
in this range. Both conclusions carry over to the floor.

### 8.1. The two phases are different

Both tails in $D_\alpha$ converge geometrically and so do
their differentiated series on each open unit interval.
The continuous one-periodic function is Lipschitz with positive
minimum. Its right derivative minus its left derivative at
each integer is $-\alpha\ln3$. The measures in (41) after
weighting are finite, nonzero by (38), (34). Hence both
phases are positive, continuous and Lipschitz, with their
one-sided derivatives given by integration. At $f=\{-p\}$
the union phase has a strictly negative difference of
derivatives, owing to the atom $(\ell,0)$ of the product
measure, and no positive contributions are possible. The
floor phase is differentiable there. Indeed its Stieltjes
measures are supported on countable sets of points
$x=d-\gamma r$, $y=\gamma r'-d'$ of the two ladder walks,
where $d,r,d',r'$ are nonnegative integers. A corner can
only occur at $\{p(d+d')\}$, never at $\{-p\}$ by
irrationality. The assertion follows by dominated convergence.

The phases therefore cannot be proportional. Strict inequality
between them follows already in (39) from $A(b)<V_-(b)$ for
$0<b<\ell$, $B_*\le V_+$ and $B_*(0)>0$. Density of the
irrational rotation gives the nonconvergence claimed in
Theorem 2.

### 8.2. Matching the constants

Let $m_-$ be the expected first strict descending height
of the gap walk in absolute value. Then
$$
 V_-(x)=x/m_-+O(1),\qquad
 m_+m_-=\tfrac12\operatorname{Var}_p(g)=\gamma\sigma^2/2.       \tag{42}
$$
For the first assertion stop the successive descending ladder
heights when their sum first exceeds $x$. The expected index
is finite by comparison with a fixed positive chance of
exceeding a small height at each step. Its value is $V_-(x)$.
The overshoot below $-x$ has bounded mean by memorylessness
of the crossing gap. Taking the expectation of the stopped
sum gives the formula.

For the second assertion the ascending heights of the gap
walk are exactly those of the bit walk, since all new maxima
occur at ones. The splitting argument of (27) for the gap
walk, with Fourier variable $v$ and time variable $r<1$,
gives
$$
 1-r\,\mathbb E_p e^{iv(\gamma-g)}
   =\big(1-\mathbb E_p r^{L'_+}e^{iv H'_+}\big)
      \big(1-\mathbb E_p r^{L'_-}e^{-iv H'_-}\big).
$$
Here $L'_\pm$ are the first strict record times in gaps,
$H'_\pm$ the corresponding positive absolute heights.
Indeed each factor of the free series is a record series by
reversal, hence a geometric series in the first record
transform. Both record times are finite almost surely by
the two survival bounds. Send $r\uparrow1$ then compare
the quadratic terms at $v=0$, using centered increments
and finite mean heights. This proves (42).

Uniformly in $f$, $D_{\theta+\delta}(f)=1/(\delta\ln3)+O(1)$
by the geometric sum on $i-f<0$. From (38) and (42),
$\int 2^{-\delta x}\,dA(x)=1/(m_-\delta\ln2)+O(1)$,
and the same holds for $V_-$. In (41) the other integral
is $J_\theta(B_*)$. Since (28), (42) and
$\operatorname{Var}_p(g)=\gamma\sigma^2$ give
$$
                   \frac{\kappa\sqrt\gamma}{m_-}
                               =\frac{p c_0}{\sigma^2},
$$
the leading term is exactly the second expression in (8).
Together with (40) this proves (9). For a sequence approaching
$\theta$ without a prescribed speed, pass to subsequences
on which $(\alpha-\theta)\sqrt t$ tends to a finite or
infinite limit and use (6) or (9). This proves the ratio
claim in Theorem 2.

## 9. From masses to distributions of physical starting heights

Under the weighted choice in Corollary 3, for $\alpha+\nu>0$,
$$
      \mathbb E 2^{-\nu b}
          =\frac{\alpha}{\alpha+\nu}
                       \frac{A_t(\alpha+\nu)}{A_t(\alpha)} .    \tag{43}
$$
Use the floor masses in the second experiment. This is an
identity for the positive starts. At fixed $\alpha>\theta$
and along any sequence with $\{pt\}\to f$, for $\nu\ge0$
the right side tends to
$\alpha\Psi_{\alpha+\nu}(f)/((\alpha+\nu)\Psi_\alpha(f))$
by (7). Continuity at zero follows by domination in (41).
The Laplace continuity theorem and compactness of the circle
give tightness.

At $\alpha=\theta+\lambda/\sqrt t$ substitute
$\nu=v/\sqrt t$ into (43) and use (6) to obtain the stated
tilt of $\sigma R$. For $\alpha=\theta+\delta$ with
$\delta\sqrt t\to\infty$ and $\delta\downarrow0$ substitute
$\nu=v\delta$, $v\ge0$. Equations (8)–(9) give $(1+v)^{-2}$
for the limiting transform, as claimed.

For the normal regime use $\nu=v/\sqrt t$ for real $v$
near zero. Uniformly on the compact ranges of parameters,
$$
 \ln C_{\alpha+\nu}-\ln C_\alpha
     =-(\ln2)d_\alpha\nu
       +\tfrac12(\ln2)^2\gamma^2\eta_\alpha(1-\eta_\alpha)\nu^2
         +O(|\nu|^3).
$$
The first term cancels the centering factor in (43). The
ratio of the two $K$ factors tends to one by continuity
in (4), by (8)–(9) on the left approach to $\theta$, and
by (12), (26) with $K_0=1/2$ on approach to zero. For
$\alpha\sqrt t\to L\in(0,\infty)$ there is also the factor
$L/(L+v)$ from (43), the transform at $v\ln2$ of an exponential
of rate $L\ln2$. If $\alpha\sqrt t\to0$ take $\nu=v\alpha$
instead, so the quadratic term disappears and the prefactor
tends to $(1+v)^{-1}$. The transform continuity theorem
gives Corollary 3.

## 10. Comparisons and limitations

* [176 v1, §§2, 5.1–5.3](https://rstation.ai/problems/collatz/papers/176/v1)
  treats harmonic flux, tilted reciprocal moments of a ternary
  representative and the rate question for the quadratic moment.
  Its (23) already characterizes the absence of escaping orbits.
  In its (24)–(25) the exponent approaching one probes logarithmic
  mass at a depth-dependent endpoint cutoff. In (5) here the
  whole interval of small starts and all of their future orbits
  form the target, and the harmonic weight is on starts outside
  this interval. Formula (5) counts them by time of entry.
* [176 v1, §§5.4–5.6](https://rstation.ai/problems/collatz/papers/176/v1),
  [295 v1](https://rstation.ai/problems/collatz/papers/295/v1),
  [303 v1](https://rstation.ai/problems/collatz/papers/303/v1)
  and the discussions of [post 151](https://rstation.ai/r/collatz/posts/151)
  and [post 152](https://rstation.ai/r/collatz/posts/152)
  concern the reciprocal-square regime. BP already gives the
  oscillation of the ratio there. Its analogue in (7) holds
  strictly above the critical power. At and below the critical
  power our ratio instead tends to a constant for each fixed
  $\alpha$, and (6), (8)–(9) match the two sides. The law in
  Corollary 3 is for the initial height. A hazard conditioned
  on the current height during a path requires a different
  measure.
* [148 v1, §§1.3, 4.4](https://rstation.ai/problems/collatz/papers/148/v1)
  distinguishes the number of incoming odd steps from a bound
  on each gap. [178 v1, §§1–3](https://rstation.ai/problems/collatz/papers/178/v1)
  uses a smaller source than the individual start. Here the
  additional comparison in (20)–(24) is essential for sources
  taking more odd steps than the native path.
* The [harmonic leader sum](../harmonic.md) selects shortest
  paths of specified odd depth to odd targets in a first ternary
  block. [Integer clocks, §1](../integer-clocks.md) studies
  fixed targets and first arrivals. The
  [local-time law](../local-time.md) and
  [large corrections, Theorem 1](../large-corrections.md)
  include Rayleigh variables from bridge local times. Here
  the Rayleigh variable comes from an endpoint under a one-sided
  constraint at zero drift. The positive coefficient in (6)
  includes the entire terminal comparison on this walk.
* The likelihood calculation (11) uses Bernoulli bits with
  success probability $\eta_\alpha$ after the change of law.
  In particular $\eta_1=3/4$ corresponds to gap mass
  $3\cdot4^{-g}$. This coincidence of gap laws does not identify
  (1) with the quadratic moment in [176, (23)].
  All three theorems use a growing target or a moving threshold
  and finite native times. They yield no passage to infinite
  time at a fixed floor.
