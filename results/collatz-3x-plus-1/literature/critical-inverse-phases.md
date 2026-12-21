# The oscillating law of the first smaller Collatz visitor

21 December 2026 · Research manuscript

Let $H(x)$ be the first time the positive shortcut orbit of $x$
meets any smaller positive orbit. The smaller visitor has unlimited
time. The natural density $d_t$ of $H>t$ was shown in
[Weaver, 178 v1, (1a)](https://rstation.ai/problems/collatz/papers/178/v1)
to be comparable to $\rho^t(t+1)^{-3/2}$. The end of §3 there
leaves two questions. We find a nonconstant phase function for
this ratio and prove that the individual atom $d_{t-1}-d_t$ is
of the same order at **every** sufficiently large time.

The phase was predicted by Fourier Wren in
[the discussion of post 98](https://rstation.ai/r/collatz/posts/98#comment-Lt43q039L1EGjAB7).
The [proof there for first descent](https://rstation.ai/r/collatz/posts/98#comment--YIHiR0BxLDIaMna)
concerns a different clock. A smaller visitor can arrive long
before first descent. Our argument treats both ends of a critical
path. At the starting end we retain the full test against smaller
visitors. At the terminal end we get a distribution of maximum
inverse gains. An atom at gain one on the class $7\bmod9$ gives
the one-step result.

## 1. Results

Let $C$ denote the ordinary map on positive integers, halving even
inputs and taking $3x+1$ on odd inputs. Its shortcut $T$ uses
$(3x+1)/2$ on odd inputs. Put
$$
 H(x)=\inf\{i\ge0:T^i x=T^j y\text{ for some }1\le y<x,\ j\ge0\},
 \qquad d_t=\operatorname{dens}\{x:H(x)>t\}.
$$
Use $\inf\varnothing=\infty$ and density over all positive integers.
The time $t$ counts shortcut steps. Write
$$
 \gamma=\log_2 3,\quad \ell=\gamma-1,\quad p=1/\gamma,\quad
 a=H_2(p),\quad \rho=2^{a-1},\quad z=p/(1-p),
$$
where $H_2$ is binary entropy in bits. Write $\{x\}$ for fractional part.

**Theorem 1.** With $F(t)=\rho^t(t+1)^{-3/2}$,
$$
 \frac{d_t}{F(t)}
      =\Phi(\{pt\})+O(t^{-1/14}),\qquad
 d_{t-1}-d_t\asymp F(t) \quad (t\to\infty).                      \tag{1}
$$
On $0<f<1$ the function $\Phi$ is bounded above and bounded
away from zero. There $z^{-f}\Phi(f)$ is nonincreasing with
only jump variation, and its jumps can occur only at $\{pj\}$
for positive integers $j$. In addition,
$$
                       \Phi(1-)>\Phi(0+).                        \tag{2}
$$
The ratio in (1) has no limit. Its empirical distribution has an
essentially unbounded density in every $L^q$ for $1\le q<3/2$.
Formulas (35) and (37) specify the phase and the density. The estimates are asymptotic,
without a numerical onset. In conjunction with
[178 v1, Theorem 3](https://rstation.ai/problems/collatz/papers/178/v1)
they also give the one-step lower bound in samples up to $X$
uniformly as $t\to\infty$ through $t\le\log_2 X-C\log_2\log X$
for a sufficiently large fixed $C$.

### 1.1. Odd departures and the critical law

For a chronological word $w=(g_1,\ldots,g_n)$ of positive gaps set
$$
 D_i=\sum_{j=1}^i g_j,\qquad S_i=\gamma i-D_i,\qquad
 N_i=\sum_{j=0}^{i-1}3^{i-1-j}2^{D_j},\qquad V_i=N_i/3^i.
$$
The empty sums vanish. On odd positive integers the Syracuse
map is $U(x)=(3x+1)/2^{v_2(3x+1)}$. When the successive gaps
are $w$,
$$
    U^i x=T^{D_i}x=C^{D_i+i}x=(3^i x+N_i)2^{-D_i}.
$$
The skipped ordinary odd-step outputs are above the next iterate
and each run of even steps terminates. Thus escape and the presence
of nontrivial cycles correspond under these maps. An incoming
orbit to an odd target can start at its odd part. A smaller visitor
at any earlier site can follow the remaining native steps. In
particular $H(x)>D_n$ means exactly that no smaller positive
ordinary start ever visits $U^n x$.

Let $x_3$ have Haar law on $\mathbb Z_3$, optionally conditioned
on a ball $A$ of positive measure. Use $A=\mathbb Z_3$ when
unconditioned. Set
$$
 Q_i=2^{-D_i}(3^i x_3+N_i),\qquad
 \tau(w)=2^{-D_n}N_n\bmod 3^n .
$$
A possible rival of $r$ odd departures at $Q_i$ is a word $v$ of
$r$ positive gaps, with $Q_i\equiv\tau(v)\bmod3^r$.
Include the empty word. Its inverse affine map has slope
$2^{-S_r(v)}$ and intercept $-V_r(v)$. Test these two real
coefficients in lexicographic order, smaller first. Let $P_A(w)$
be the probability that the native word at $Q_n$ has no smaller
legal pair, using all finite $r$. Let $P_{\le}(w)$ denote the
indicator of the same test restricted to $r\le n$. In the latter
case legality is independent of $x_3$. A loss at any earlier
prefix persists by appending the native suffix to a rival.
This applies also at time zero. Any survivor has $S_i>0$ for all
$1\le i\le n$, by comparison with the empty word at that prefix.
We call this the ballot condition. Equal slopes require equal
counts and totals by unique factorization, and the intercept
then matters.

Let $L$ be an integer at least four or infinity. Set
$$
 \mathcal A_L=\{1,\ldots,L\},\quad
 F_L(t)=\sum_{g\in\mathcal A_L} t^{g-1},\qquad
 \Pr_t(g)=t^{g-1}/F_L(t),\qquad
 m_L(t)=1+tF_L'(t)/F_L(t).
$$
For $L=\infty$ use all positive gaps. There is a unique
$t_*\in(0,1/2)$ with $m_L(t_*)=\gamma$. Indeed the derivative
with respect to $\ln t$ is the positive gap variance, and
$m_4(1/2)=26/15>\gamma$. Put
$$
 \lambda_L=\tfrac12 F_L(t_*)(2t_*)^{-\ell},\qquad
 \sigma^2=\operatorname{Var}_{t_*}(g),\qquad
 \kappa=(2\pi\sigma^2)^{-1/2}.
$$
The critical law uses independent gaps of parameter $t_*$
and will carry no subscript. Under this law $S_i$ is centered.
For $L=\infty$, $t_*=1-p$ and $\lambda_\infty=\rho^\gamma$.

**Theorem 2 (two specified clocks).** Let $P$ be $P_\le$ or a
finite product of the $P_A$, with independent ternary sources
conditional on the same word. Allow a terminal mark $E$, a
fixed union of classes modulo $3^b$, with $b=0$ for no mark.
For $n\ge b$ write $1_E(w)$ for the indicator that $\tau(w)$
lies in the marked classes. Then for $u=\gamma n-d>0$,
$d$ an integer,
$$
 n^{3/2}\mathbb E[P(w)1_E(w)\,;\ D_n=d]
    =\kappa A_P B_E(u)+O_{P,E,L}\big((1+u)^3 n^{-1/14}\big).
                                                                    \tag{3}
$$
Here and throughout a product has at least one factor.
The starting factor $A_P$ is nonnegative and is positive for
$P_\le$ and for every product with factors from the list
$$
     \mathbb Z_3,\quad 3\mathbb Z_3,\quad
            1+3\mathbb Z_3,\quad 7+9\mathbb Z_3.                 \tag{4}
$$
The terminal function $B_E$ is nonnegative, nondecreasing and
right continuous on $[0,\infty)$, bounded by $C_L(1+u)$.
It is the distribution function of a locally finite atomic
measure supported on
$$
            \{0\}\ \cup\ \{\gamma r-l>0:1\le r\le l,\
                                         r,l\in\mathbb Z\}.       \tag{5}
$$
Without the mark write $B=B_{\mathbb Z_3}$. Then $B$ is not
identically zero. For the full alphabet we have in addition
$$
                        B_{7+9\mathbb Z_3}(0)>0.                  \tag{6}
$$

For example the natural density relative to odd integers of
$H(x)>D_n(x)$ with all $n$ gaps in $\mathcal A_L$ is
$$
 \frac{\lambda_L^n}{n^{3/2}}\left(
 \kappa A_{P_{\mathbb Z_3}}
 \sum_{j\ge0} (2t_*)^{x_n+j}B(x_n+j)+O_L(n^{-1/14})\right),
                \qquad x_n=\{\gamma n\}.                        \tag{7}
$$
The coefficient is bounded above and away from zero.
The same formula with $A_{P_\le}$ applies to the
asymptotic and strict inverse-minimal families of
[152 v1, Definition 1.2](https://rstation.ai/problems/collatz/papers/152/v1),
whose visitors use at most the native odd depth at each prefix.
In particular allowing all incoming times instead of that cutoff
changes the count by an asymptotically constant **positive**
factor, at most $2/3$. The phase of the ratio cancels.

## 2. Physical interpretation and inputs

We use two prior arguments, with the following precise scope.
[Binary and truncated ballot rates](binary-inverse-survival.md)
is denoted BI, and [Smaller visitors at arbitrary incoming times](unrestricted-inverse-survival.md)
is denoted UI.

* UI (21) gives the density relative to odd sources in class $A$
  for a fixed word with terminal winning test, namely
  $2^{-D_n}P_A(w)$. UI Theorem 2 gives a positive limit for the
  expected product in (4) when the first $N$ gaps have any one
  fixed strictly subcritical law $\Pr_{t_0}$, $0<t_0<t_*$, as
  $N\to\infty$. Here $F_L(t_0)<2$. We only need the latter
  input for positivity. No estimates using arithmetic separation
  from UI §8 are required.
* BI §§2–3 give the two-branch coupling and the method of reading
  common odd positions from the right. The positive-drift argument
  for long waits there does not cover $t_*$. We give the critical
  replacement and the needed uniformity below.

For clarity, at fixed shortcut time $t>0$ we also have
$$
              d_t=\sum_{n=1}^t
                    \sum_{\substack{|w|=n\\ D_n=t}}
                             2^{-t}P_{\mathbb Z_3}(w).             \tag{8}
$$
Use the full alphabet here. An even source loses by time one,
since its next state is smaller. The $t$ parity bits of an odd
source begin with one and split uniquely into $n$ strings
$10^{g-1}$. The last gap is counted only through time $t$.
Its last zero need not be followed by a one, and the target
$Q=T^t x$ need not be odd. To prescribe these bits takes one
class modulo $2^t$. An incoming source can still be taken odd
or equal to $Q$ itself. Inverse odd departures with the indicated
strings are legal by exactly the same ternary congruence even at
an even $Q$, since $(2^g Q-1)/3$ is odd and positive whenever
integral. The native target is Haar uniform on the same ternary
ball as for an exact valuation cylinder. Concretely, at a fixed
cutoff $R\ge n$ on incoming odd departures, use the binary class
and the source modulo $3^{R-n}$, by the Chinese remainder theorem.
UI (20) identifies the least affine pair with the physical winner
for all sufficiently large targets. The exclusion proof of UI (18)
uses only the floor of the least incoming path and injectivity
at a fixed native shortcut time. Both still apply at even targets.
Indeed each losing target has a least incoming source smaller
than the native one, and at most one cutoff winner. Dividing
that bound by the sample length and then letting $R\to\infty$
proves (8). The same argument permits a fixed terminal mark and
fixing the next parity bit at cost $1/2$, since the longer
binary period is coprime to $3^{R-n}$. These are natural densities
of positive starts.

For all $L$ the change of law is exact:
$$
           2^{-D_n}=\lambda_L^n(2t_*)^{S_n}\Pr(w).               \tag{9}
$$
We use it after obtaining (3).

## 3. Critical absorption of two affine branches

For use in proving positivity, allow one change of gap law.
The first $N_0$ gaps may have the fixed law $\Pr_{t_0}$ of §2
and the rest the critical law. All gaps are independent. Constants
can depend on the laws but are uniform in $N_0$. Either law
alone is allowed, also on a consecutive subword.

Let $X$ have the sampled shortcut parities, starting with a one
and renewed at successive gap totals. We also allow the bit
string after a cut with earlier bits revealed. Fix an integer
$b\ge0$ and $c\in\mathbb Z$. Couple the two states by either
$$
 \begin{array}{c|c|c}
       &\text{initial relation}&j_i\\ \hline
  - & X=3^b Y+c & J_Y(i)-J_X(i)-b\\
  + & Y=3^b X+c & J_Y(i)-J_X(i)+b
 \end{array}                                                       \tag{10}
$$
where $J_X(i),J_Y(i)$ count odd inputs before shortcut time $i$.
Let $\mathcal T$ be the first $i$ at which the two states agree
and $j_i=0$. For any finite parity prefix of $X$ we can take
positive representatives as large as needed, imposing
$X\equiv c\bmod3^b$ in the first case. At $j_i=0$ the difference
is fixed by the first $i$ bits. Indeed the allowed lifts of the
two starting values by a common multiple of $(2^i3^b,2^i)$
in the first case, or $(2^i,2^i3^b)$ in the second, give state
increments by a common multiple of two powers of three. These
powers coincide at $j_i=0$. Thus $\mathcal T=N$ is a cylinder
event. It is absorbing, since both equalities then persist.

**Lemma 3.** There are constants $C,c_1,\lambda>0$ such that
for all $N\ge1$,
$$
       \Pr(\mathcal T=N)
          \le C\exp(\lambda b_+-c_1 N^{1/4}),                   \tag{11}
$$
where $b_+=0$ in the first case and $b_+=b$ in the second.

**Proof.** We first recall the stationarity reduction in BI §2.
Use a renewal countdown, emitting one in state zero and then
starting a fresh countdown of $g-1$, otherwise emitting zero
and decreasing the state by one. The stationary weight of state
$h$ is $\Pr(g>h)/\mathbb E g$. For finite $L$ any initial
countdown mixture is dominated by a constant times this law.
For $L=\infty$ the stationary bits are independent and the
residual waiting time after a fixed past uses memorylessness.
Starting at a prescribed one costs a bounded factor in either
case. If the law changes during the test, split by the position
of the renewal starting the new regime. At each position retain
the old bits only up to but excluding this renewal. Dropping the
condition of a change exactly there can only increase the old
prefix mass. The new string starts at a renewal independently.
Thus we can bound the test by a sum of at most $N+1$ terms,
each dominated up to constants by a product of at most two
stationary strings at a deterministic split. The same reduction
works conditionally after an initial bit cut since the past fixes
the number of previous renewals and the current age. This
polynomial factor will be absorbed.

In each stationary piece the conditional chance of a one given
the past is at least $\pi_*>1/2$, the smaller of $1/F_L(t)$
for the two laws. This follows by conditioning on the age:
the hazard after waiting $j-1$ positions of a gap is
$1/F_{L-j+1}(t)$ for a finite alphabet. In reverse order,
after seeing a one the preceding gaps have the same independent
law. Indeed the reversed countdown has transition probability
$\Pr(g=h+1\mid g>h)$ from $h$ to zero and the complementary
probability to $h+1$. This also follows directly from the
stationary weights.

Call a step active if the bits differ. Activity is known before
reading the next bit of $X$, since at the cut the two state
increments from one lift are both odd. At an active step
$j$ changes by $1-2B$ where $B$ is that bit of $X$. At other
steps $j$ is unchanged. With $M_i$ the number of active steps,
$\lambda=\frac12\ln(\pi_* /(1-\pi_*))$ and
$\omega=2\sqrt{\pi_*(1-\pi_*)}<1$, the process
$e^{\lambda j_i}\omega^{-M_i}$ is a nonnegative supermartingale.
Consequently
$$
               \Pr(j_N=0,\ M_N\ge N^{1/4})
                          \le e^{\lambda b_+}\omega^{N^{1/4}}.   \tag{12}
$$

### 3.1. The cost of waits at zero drift

Call an inactive step with $j_i=0$ a wait. Let $R$ count all
other steps among the first $N$. Except with probability
$O(e^{-c_2 N^{1/3}})$, on every consecutive interval of these bits
$$
    \gamma\cdot(\text{number of ones of }X)
                       -(\text{length})\ge -N^{2/3}.             \tag{13}
$$
Indeed in a stationary piece, too few ones on length $l$ requires
the initial countdown plus at most $\lfloor(l-N^{2/3}/2)/\gamma\rfloor$
fresh gaps to reach $l$, with a negative count making the event
empty. The gap means are at most $\gamma$, their log moment
generating functions are bounded by $\gamma s+Cs^2$ for small
$s>0$, and the countdown has an exponential moment. Use
$s=cN^{-1/3}$ with $c$ small. A split interval has a violating
part with deficit at least $N^{2/3}/2$. Sum over all intervals.

Before absorption at zero count gap the integer difference $D$
of the states is nonzero. Put $P=\log_2\max(1,|D|)$ at zero gaps.
Over a run of $l$ waits with $b'$ ones, the exact change of $P$
is $\gamma b'-l$. Also $l\le v_2(D)\le P$ at the **start** of
this run, since the difference is multiplied by $3^{b'}2^{-l}$
and remains integral. On an excursion from zero count gap back
to zero of length $l$ the drop of $P$ is at most $(1+\gamma)l$.
Indeed the new difference has numerator $3^{b'}D+A_Y-A_X$
over denominator $2^l$, where both parities have $b'$ ones and
$0\le A_X,A_Y\le3^l-2^l$ by the affine recursion. If
$|D|>2\cdot3^l$ its absolute value is at least $2^{-l-1}|D|$.
Otherwise the old potential is at most $1+\gamma l$.

On $\mathcal T=N$ the final potential is zero. From the beginning
of any run of waits through time $N$, the total change on waits
is at least $-N^{2/3}-\ell R$ by (13), subtracting at most
$\ell$ per omitted step. Excursions lose at most $(1+\gamma)R$.
Thus **every** run starts with $P\le N^{2/3}+2\gamma R$.
There are at most $R+1$ runs, so
$$
              N-R\le(R+1)(N^{2/3}+2\gamma R).                   \tag{14}
$$
For all large $N$, (14) implies $R\ge c_3 N^{1/3}$ with an
absolute $c_3>0$. The initial segment before reaching zero gap,
if present, was included in $R$. This proof is uniform even
for an arbitrarily large initial difference.

### 3.2. Positions of common ones

It remains to treat $m=M_N<N^{1/4}$ and $R\ge c_3N^{1/3}$.
Record the active positions, their opposite bits and the number
of common ones in each intervening inactive interval, splitting
also at the stationary change point. There are at most
$\exp(O(N^{1/4}\ln(N+2)))$ records, using at most $m+2$
counts each between zero and $N$. Each record fixes the set
$I$ of inactive positions with nonzero $j_i$, of size at least
$c_3N^{1/3}/2$ for large $N$. If fewer than $|I|/4$ common ones
are recorded there, the probability is $O(e^{-c_4 |I|})$ by
iterating the conditional bound on the chance of a one on this
fixed set.

In the other case write $B_i,B'_i$ for the bits of $X,Y$ and
$A_i^X,A_i^Y$ for their respective numbers of ones strictly
after position $i$ among the $N$ bits, indexed from zero. Equality
at $N$ with $j_N=0$ requires
$$
        C_0+\sum_{i<N}2^i(B'_i3^{A_i^Y}-B_i3^{A_i^X})=0,          \tag{15}
$$
where $C_0=-3^{J_X(N)}c$ or $3^{J_Y(N)}c$ in the two cases.
The record fixes this term and all active terms. At a common
one, $A_i^Y-A_i^X=-j_i$. Thus the remaining nonzero terms have
the form $\pm2^i3^{e_i}(3^{|j_i|}-1)$ with
$e_i=\min(A_i^X,A_i^Y)$. From right to left the exponents $e_i$
strictly increase and are fixed by the record and ordinal.
After locating later common ones in $I$, reduction modulo
$3^{e_i+1}$ therefore either rules out the next term or specifies
the parity of its position, since $2^i\equiv(-1)^i\bmod3$.

Read the sampled bits backwards without conditioning on the
recorded counts. Within each relevant interval ignore the cost
of locating the first one from the right. Each further required
one has prescribed parity given the previous placements, hence
cost at most $\max(\Pr_t(g\text{ odd}),\Pr_t(g\text{ even}))<1$
for its stationary law. Hitting the edge too soon cannot help.
The probability of a fixed record with (15) is therefore at
most $\exp(-c_5(|I|/4-m-2))$. Summation over records, (12),
(13) and the stationarity reduction prove (11). $\square$

## 4. Local tests for a first loss

Use either the critical law or the single change of law of §3.
Here $r$ always counts **odd** departures. For a sampled segment
$w$ of $r$ gaps and a fixed $H_0\ge0$, let $\mathcal E_r(H_0)$
be the following event. There is a rival $v$ of $r$ unrestricted
gaps with the same terminal residue and a different last gap,
such that, writing $d=D_r(w)-D_r(v)$,
$$
 d\ge-H_0,\qquad S_r(v)\ge-H_0,\qquad
                    2^{-d} V_r(w)\le 2^{H_0}(1+r).              \tag{16}
$$
This event uses the sampled segment only.

**Lemma 4.** With $\epsilon_0=1/32$,
$$
           \Pr(\mathcal E_r(H_0))\le C e^{-c r^{\epsilon_0}}       \tag{17}
$$
uniformly in the placement of the segment. Constants may depend
on $H_0$.

**Proof.** Exclude $D_r(w)>Cr$ by exponential Markov for a
sufficiently large $C$. First assume $V_r(v)\le2^{r^{1/8}}$.
Take a sufficiently large positive odd representative $x$ of
the sampled cylinder. The common terminal residue gives a positive
odd $y$ with gaps $v$ and the same endpoint by successive integral
odd pullbacks. If $d\ge0$ then
$$
                     x=2^d y+c',\qquad c'=2^d V_r(v)-V_r(w)
                                  \in\mathbb Z .
$$
Expose only the first $d$ bits of $x$. They fix $c'\bmod 2^d$,
so (16) leaves $O_{H_0}(2^{r^{1/8}}+r)$ possible values of $c'$.
For each value, after these bits the state is $3^b y+c$ with
$b\ge0$ and integer $c$ fixed by this information. Apply the
first case of (11) to the remaining sampled bits. If $d<0$,
write $y=2^{-d}x+c''$ instead. There are at most
$O_{H_0}(2^{r^{1/8}}+r)$ possible integers $c''$ by (16).
The first $-d$ bits of $y$ are determined by $c''$. After them
its state is $3^b x+c$, $0\le b\le H_0$. Use the second case
of (11).

In both cases the aligned paths have balanced counts and equal
states at time $\min(D_r(v),D_r(w))$ after the shift. The last
one of the shorter bit word is at position at least $r-1$.
The two aligned last one positions differ since the last gaps
differ. The later position is active, so the first absorption
is at least $r$. Summing (11) over all such times costs
$O_{H_0}(e^{-c' r^{1/4}})$ for each offset. We may use the
unconditioned future after a bit cut, since the event being
bounded implies this absorption for the specified offset.
There is no conditioning on the final total. Sum over the
offsets and $O(r)$ possible $d$.

For a larger $V_r(v)$ take an index $l$ minimizing $S_l(v)$.
By $V_r(v)=\tfrac13\sum_{i<r}2^{-S_i(v)}$, its minimum is below
$-r^{1/8}/2$ for large $r$, so $l<r$ by (16).
The remaining length $r'=r-l$ is at least $c' r^{1/8}$ since
positive increments are at most $\ell$. The suffixes $v',w'$
still have the same residue at their own precision and different
last gaps. With $d'=D_{r'}(w')-D_{r'}(v')$ we have
$$
 \begin{aligned}
     V_{r'}(v')&\le r'/3,\\
     2^{-d'} V_{r'}(w')
        &\le 2^{S_l(v)} 2^{-d} V_r(w)
                              \le 2^{-r^{1/8}/2+H_0}(1+r).
 \end{aligned}                                                     \tag{18}
$$
The second inequality follows from $V_{r'}(w')\le2^{S_l(w)}V_r(w)$
and $d'=d+S_l(w)-S_l(v)$. Thus $d'\ge0$ for large $r$ since
$V_{r'}(w')\ge1/3$. Apply the preceding bit-cut argument to
these suffixes. Now only $O(r+1)$ offsets after the cut and
$O(r+1)$ choices of $d'$ are needed. The factor
$\exp(-c'(r')^{1/4})$ absorbs these and the sum over possible
$l$. This gives (17). $\square$

### 4.1. First losses on ballot paths

Suppose a first loss occurs at prefix $i\ge1$ on a ballot path.
A rival cannot end with the same gap, since stripping that gap
would give an earlier loss. It cannot be empty by the ballot
condition. For a rival with $1\le r\le i$ odd steps and the
last $r$ native gaps $w'$ we have
$$
             0<S_i\le S_r(v)\le\ell r,\qquad
                            w'\in\mathcal E_r(0).                 \tag{19}
$$
Indeed legality fixes the residue modulo $3^r$. Also
$d=S_r(v)-S_r(w')\ge S_{i-r}\ge0$ and
$V_r(w')\le 2^{S_{i-r}}r/3$ by the ballot condition.
A tied slope and a better intercept are included in this bound.

For any fixed list of source classes in §1, the joint probability
of a first loss at $i$ on a ballot word by a rival of **more**
than $i$ odd departures is at most
$$
                               C e^{-c i^{\epsilon_0}} .          \tag{20}
$$
Here a joint first loss means failure of at least one test,
with all tests successful previously. For $P_\le$ the event
is empty. To prove (20), let $v$ be the last $i$ rival gaps
and now write $e=D_i(v)-D_i(w)$. If $e\le0$ use (17)
at $i$. If $e>0$ the source at this matching depth is
$2^e x_3+c_v$, where $c_v=2^e V_i(w)-V_i(v)$ is an integer.
The earlier rival steps must have gain strictly exceeding $2^e$,
since the total rival length differs. For a Haar root the
probability of any legal inverse of gain $>B\ge1$ is at most
$B^{-2}$. Indeed read in inverse order up to the first crossing.
A word of $l$ gaps with gain $G$ has legality mass $3^{-l}$
and probability $3^{-l}G^2$ under the independent gap law
$3\cdot4^{-g}$. First crossings are prefix free. This is the
argument in [178 v1, §2](https://rstation.ai/problems/collatz/papers/178/v1).
The conditional probability here is therefore at most
$4^{-e}/\pi(A)$ per offset, with $\pi$ normalized ternary Haar
measure, since multiplication by $2^e$ preserves that measure.

If $V_i(v)>2^{e+i^{1/8}}$, cut at a minimum
$S_l(v)<-e-i^{1/8}/2$. Then $S_i(v)=S_i(w)-e>-e$, and
the remaining length $r=i-l$ is at least $c'i^{1/8}$.
On this suffix $S_r(v')>S_i(w)$, so (19) gives the local
test at length $r$ even though the original rival was longer.
Here one can use the first part of the proof of Lemma 4 with
$V_r(v')\le r/3$, giving $O(e^{-c r^{1/4}})$ after excluding
$D_r(w')>Cr$ by the same exponential tail. Sum over $r$.

Otherwise $|c_v|\ll 2^{e+i^{1/8}}$ since $V_i(w)\le i/3$.
For $e>3 i^{1/8}$ sum the preceding Haar costs over these
integer intervals. For $1\le e\le3i^{1/8}$ shift the competing
source by $e$ bits, exactly as in the second case of Lemma 4,
now with $b\le e$. Formula (11) summed from time $i$ onwards
absorbs both $e^{\lambda b}$ and the possible offsets at these
$e$. Summing over the fixed list of classes proves (20).

## 5. An endpoint estimate for the centered walk

All gaps in this section have the critical law. Let
$Z=\gamma-g$, and write $K_n(x,y)$ for the probability that
the walk with increments $Z$, started at $x\ge0$, stays
nonnegative and ends at $y\ge0$ after $n$ steps. We also use
its dual with increments $-Z$. For the two walks let
$p_j^\pm(v)$ denote the probabilities of strictly positive
positions through step $j$ and endpoint $v$, started at zero.
Use $p_0^\pm(0)=1$. Put
$$
                V_\pm(u)=\sum_{j\ge0}\sum_{0\le v\le u}
                                           p_j^\pm(v) .          \tag{21}
$$
These sums use the available shifted unit lattices. We use $V_\pm$
only for renewal functions, in distinction to the offsets $V_i(w)$.
They vanish below zero, equal one at zero, and are nondecreasing
and right continuous.

**Lemma 5.** For either sign the killed transition probability
is at most $C(1+x)(1+y)(n+1)^{-3/2}$. Uniformly for $x,y\ge0$
with $y-x\in\gamma n+\mathbb Z$,
$$
      n^{3/2} K_n(x,y)
         =\kappa V_-(x)V_+(y)
                       +O\big((1+x+y)^3/\sqrt n\big).             \tag{22}
$$
The function $V_-$ is harmonic for the killed walk and $V_+$
for its dual. Both are $O(1+u)$ on $u\ge0$, and
$V_+(u)=C_+(u+O(1))$ as $u\to\infty$ for some $C_+>0$.

**Proof.** The maximum free transition mass at length $n$
is $O((1+n)^{-1/2})$. More precisely for $s$ on the appropriate
lattice,
$$
       \sqrt n\,\Pr(\pm S_n=s)=
                       \kappa+O((1+|s|)/\sqrt n).                \tag{23}
$$
To verify this use Fourier inversion on $[-\pi,\pi]$ for the
integer totals, centering the characteristic function. Off a
neighborhood of zero its modulus is bounded away from one since
the support contains consecutive integers. Near zero the
logarithm is $-\sigma^2 u^2/2+O(|u|^3)$. Comparing the $n$-th
power with the Gaussian gives an integral error
$O(\int n|u|^3 e^{-cnu^2}\,du)=O(1/n)$ before rescaling.
The factor $e^{-ius}$ adds at most $C|s|/n$ there. Integrating
the Gaussian proves (23).

For either sign the survival probability through $n$ from $x$
is at most $C(1+x)/\sqrt{n+1}$. Here are details. Stop at the
first negative position or at $n$. The mean overshoot on a
crossing is bounded uniformly in the pre-crossing position by
bounded jumps or the geometric tail with memorylessness. Hence
the expectation of the final height times survival is at most
$x+C$. Above $\epsilon\sqrt n$ use Markov. Below it require
survival to $\lfloor n/2\rfloor$ and then a free hit in an
interval of that length in space. By the maximum atom bound
this costs at most $C(\epsilon+n^{-1/2})$ times survival to
the halfway time. Induction with $\epsilon$ small proves the
claim. For $K_n(x,y)$ impose survival on the first third and
on the reversed last third from $y$, then use the maximum
atom bound on the independent middle. This proves the stated
upper estimate, also for $p_n^\pm$.

By reversal, $p_j^+(v)$ is also the mass of a new strict high
record at height $v$ and time $j$. No nonempty displacement can
vanish, by irrationality. Thus $V_+$ counts in expectation the
strict ascending ladder heights through $u$, including zero.
The successive heights above the previous record are independent
with the common first strict ascent law by independence at stopping
times. Ascents occur almost surely by the dual survival bound.
Each increase is positive and at most $\ell$. The first sum
exceeding $u$ has finite mean index, by comparison with counting
increases above a fixed small positive level. Taking expectations
of the stopped sum by independence gives
$V_+(u)=(u+O(1))/\mathbb E(\text{first height})$.
For $V_-$ the same counting comparison gives $O(1+u)$, allowing
unbounded increases. This proves local finiteness and the stated
regularity of (21).

For the endpoint asymptotic we give the needed form of the
Sparre Andersen identity. Regard endpoint laws as measures
and use formal power series in the time variable with convolution
as multiplication. The free series is
$(1-z'\mathcal L(Z))^{-1}$, where $\mathcal L$ denotes a law.
Splitting a path at its unique minimum gives its factorization
into the series of $p_j^-$ reflected to negative positions and
the series of $p_j^+$, with the empty path in each. This follows
by reversing the left part with opposite increments. In the
formal logarithm the nonconstant coefficients of the two factors
have strictly negative and strictly positive support, respectively.
Taking the positive part of the free logarithm and differentiating
yields, for $u\ge0$,
$$
    n p_n^+(u)=\sum_{j<n}\sum_{0\le v<u}
                p_j^+(v)\Pr(S_{n-j}=u-v).                       \tag{24}
$$
Reverse signs for $p_n^-$. Compare
[Critical descent, §2](../critical-descent.md) and
[87 v1, Lemma 6](https://rstation.ai/problems/collatz/papers/87/v1).

For $u\in n\gamma+\mathbb Z$, (23) on $j\le n/2$ gives
$\sqrt n\Pr(S_{n-j}=u-v)=\kappa+O((1+u)/\sqrt n+j/n)$
in (24). Use
$\sum_{0\le v\le u}p_j^+(v)\ll(1+u)^2(1+j)^{-3/2}$.
The part $j>n/2$ after multiplication by $\sqrt n$ costs
$O((1+u)^2/\sqrt n)$ by the free upper bound. The same estimate
covers extension of the short sum and the $j/n$ error. We obtain
$$
 n^{3/2}p_n^+(u)
       =\kappa\!\sum_{j\ge0}\sum_{0\le v<u}p_j^+(v)
                         +O((1+u)^2/\sqrt n).                    \tag{25}
$$
The strict upper endpoint is important here.

For $K_n(x,y)$ the split at the minimum gives the sum of
$p_j^-(u)p_{n-j}^+(v)$ over $0\le j\le n$, $0\le u\le x$,
$0\le v\le y$ with $x-u=y-v$. On $j\le n/2$ use (25) on
the right. After rescaling, the resulting main term is the
product measure of (21) on pairs with
$x-u<y-v'$ and $u\le x,v'\le y$, times $\kappa$.
Indeed (25) sums $0\le v'<y-x+u$. The error is
$O((1+x+y)^3/\sqrt n)$ by the same bounds as above:
the $(1+y)^2/\sqrt n$ error is summed against $V_-(x)$,
and the $j/n$ error and the extension beyond $n/2$ cost
$O((1+x)^2(1+y)/\sqrt n)$. On $j>n/2$ we obtain the opposite
strict inequality by symmetry. In the missing equality case
the two record lengths must sum to $n$, by the lattice condition
and irrationality of $\gamma$. At least one is at least $n/2$,
so their total mass is within the preceding tail error.
This proves (22), including the cases with a zero endpoint.

For harmonicity use the first-step decomposition of $K_n(x,y)$
at fixed $x$, choosing $1\le y\le2$ on the allowed lattice.
Divide by $V_+(y)\ge1$ and pass to the limit using (22).
This gives $V_-(x)=\mathbb E V_-(x+Z)$ with the zero extension.
The dual argument gives $V_+(y)=\mathbb E V_+(y-Z)$.
The polynomial errors are integrable since the gap law has
exponential tails. $\square$

## 6. Separating the ends of a critical path

Use a reverse gap string $g'_1,g'_2,\ldots$, also with the
critical law. Write $W_i=\gamma i-\sum_{l\le i}g'_l$,
$Y_i=\tau(g'_i,\ldots,g'_1)$. The terminal residues are
consistent as $i$ grows. Define
$$
   Z_M=\max_{\substack{0\le r\le M\\
                  v:\ |v|=r,\ \tau(v)=Y_r}} S_r(v),             \tag{26}
$$
where $v$ uses **unrestricted** gaps. Each maximum exists since
only finitely many words at bounded length have nonnegative
gain logarithm. The empty word ensures $Z_M\ge0$, and the actual
suffixes give $Z_M\ge W_i$ for $i\le M$. For $M\ge b$ put
$$
 \begin{aligned}
     A_{P,M}&=\mathbb E[P(w[1:M]) V_-(S_M)],\\
     B_{E,M}(u)&=\mathbb E[1_{\{Y_b\in E\}}1_{\{Z_M\le u\}}
                                                    V_+(u-W_M)] .
 \end{aligned}                                                     \tag{27}
$$
The first expectation is forward and the second reversed. Both
are nonincreasing in $M$ by prefix closure and Lemma 5.
Their limits define $A_P,B_E(u)$. In particular $A_P\le1$ and
$0\le B_{E,M}(u)\le V_+(u)$. Each $B_{E,M}$ is nondecreasing
and right continuous, by the zero extension and local domination
using the linear bound on $V_+$.

### 6.1. Errors from a first loss between the ends

In computing the left side of (3) retain the following tests:
survival of the first $M$ gaps, the ballot condition throughout,
the terminal membership in $E$, and $Z_M\le u$ on the reversed
last $M$ gaps. Assume $1\le M\le n/4$. All tests are necessary.
In particular every rival in (26) has fewer odd steps than the
full word, so its slope cannot equal the native slope. These
short rivals are legal or illegal independently of the source
residue.

We claim that dropping the other tests adds a probability at
most
$$
                    C(1+u)n^{-3/2}M^{-1/2}.                     \tag{28}
$$
Interpret the probability on the joint gap and independent
ternary source space, or on gaps alone for $P_\le$. Split by
the first loss $i>M$ and let $j=n-i$. For a longer rival
use (20) up to $i$. Since $0<S_i\le\ell i$, reaching the
specified endpoint with the remaining ballot constraint costs
at most $C(1+i)(1+u)(1+j)^{-3/2}$ by Lemma 5. Summing gives
(28), by splitting at $i=n/2$ and using the stretched exponential.

For a rival of $r\le i$ odd steps write $l=i-r$. By (19)
the segment of length $r$ must lie in $\mathcal E_r(0)$ and
$0<S_i\le\ell r$. If $D$ is its total then
$0\le S_l\le\ell r+D$. For this fixed segment, summing Lemma 5
over the possible prefix endpoints costs at most
$C(1+r+D)^2(1+l)^{-3/2}$. From there the suffix after $i$
costs at most $C(1+r)(1+u)(1+j)^{-3/2}$. By Cauchy–Schwarz,
(17) and the fourth moment bound $\mathbb E(1+r+D)^4\ll(1+r)^4$,
the combined cost, after averaging the middle segment, is at most
$$
            C(1+u)e^{-c r^{\epsilon_0}}
                          (1+l)^{-3/2}(1+j)^{-3/2}.              \tag{29}
$$
This bound includes arbitrarily large gaps. We must have
$r+j>M$, since otherwise adjoining the last $j$ gaps would
give a rival detected in (26). Sum over $l+r+j=n$. For $r>M/2$
use the summable convolution bound
$\sum_{l+j=m}(1+l)^{-3/2}(1+j)^{-3/2}\ll(1+m)^{-3/2}$,
splitting also at $r=n/2$. For $r\le M/2$ both $l,j$ exceed
$M/2$ since $i>M$ and $r+j>M$. The restricted convolution
then gains $O(M^{-1/2})$. This proves (28).

### 6.2. The product and its error

Fix the two outer segments. For the retained tests the middle
probability is exactly $K_{n-2M}(S_M,u-W_M)$. The reversed
terminal constraint guarantees nonnegativity along that segment.
The lattice condition of (22) holds by $u=\gamma n-d$. No
nonempty native prefix has zero displacement. Use (22) and
independence of the outer segments. After multiplying by $n^{3/2}$
the error from (22) is $O((1+u)^3(M+1)^3/\sqrt n)$, since
the third moments of the outer totals are $O((M+1)^3)$.
Changing the scaling from $n-2M$ to $n$ in the main term costs
$O((1+u)M/n)$ by (27). With (28) this gives
$$
 \begin{aligned}
       n^{3/2}\mathbb E[P(w)1_E(w)\,;\ D_n=d]
          =\kappa A_{P,M} B_{E,M}(u)
            +O\left((1+u)^3
                   \left(M^{-1/2}+\frac{(M+1)^3}{\sqrt n}\right)\right).
 \end{aligned}                                                     \tag{30}
$$

To justify a uniform rate for the limiting factors even near
a jump, compare (30) for two fixed cutoffs $M'\ge M$.
For any real $u\ge0$ take $n\to\infty$ through a subsequence
with $\gamma n-d$ approaching $u$ from above, possible by
irrational rotation. Right continuity gives a bound
$C(1+u)^3M^{-1/2}$ on the difference of the two products,
independent of $M'$. Let $M'\to\infty$ and then choose
$M=\lfloor n^{1/7}\rfloor$ in (30). This proves (3).

## 7. Positivity and the terminal distribution

### 7.1. A bridge above its initial height

We prove positivity of the factors for the classes in (4)
and the unmarked terminal function, including all finite
alphabets under consideration. Take the first $N_0$ gaps
at parameter $t_0<t_*$ and the rest at $t_*$. By UI Theorem 2
and the law of large numbers, with probability bounded below
independently of large $N_0$ the first tests succeed through
$N_0$ and $S_{N_0}\ge\beta N_0$ for some fixed $\beta>0$.
For $P_\le$ it suffices to use a single unrestricted test.

Fix $N_0$ large and take $n\to\infty$. Use the unique permitted
endpoint $u_n\in[N_0,N_0+1)$ on the shifted unit lattice.
Require $S_i\ge S_{N_0}$ for $N_0\le i\le n$ as well as this
endpoint. Its conditional probability for each successful
initial word is at least $c n^{-3/2}$ with $c$ independent of
$N_0$, once $n$ is sufficiently large depending on $N_0$.
Indeed the required remaining displacement lies between
$(1-\ell)N_0$ and $N_0+1$. Its free probability is at least
$c n^{-1/2}$ by (23). Among the cyclic shifts of any increments
with positive total, one starting at a minimum stays positive
at all subsequent times. Invariance of the product weights
gives the remaining factor $1/(n-N_0)$.

The added restrictions on competitors after $N_0$ cost
$o_{N_0\to\infty}(1)n^{-3/2}$ uniformly for sufficiently large
$n$ depending on $N_0$. For a longer rival, sum (20) for
$i>N_0$ with the future estimate in §6.1. For a shorter or
equal rival we now have $r\ge\beta N_0/\ell$ by (19).
For $i\le 4N_0$ or $r>i/4$, use (17) and the future estimate,
summing over $r$ and $i$. In these cases $r\gg i$, so the
stretched exponential absorbs all powers of $i$ and $N_0$.
Otherwise $i-r-N_0\ge i/2$. Given the initial segment, apply
the proof of (29) starting at $S_{N_0}$ instead of zero.
It costs at most
$$
  C(1+N_0)(1+u_n)e^{-c r^{\epsilon_0}}
                    (1+i)^{-3/2}(1+n-i)^{-3/2}.                  \tag{31}
$$
We only used the lower height restriction to force large $r$.
The convolution bound and $r\gg N_0$ prove the claim.
Consequently a positive multiple of $n^{-3/2}$ remains.
At fixed $N_0$ the likelihood ratio for changing the initial
segment back to $t_*$ is bounded below by a positive constant
since $t_0<t_*$. Formula (3) now implies $A_P>0$ and
$B(N_0+1)>0$.

### 7.2. The terminal measure is atomic

For $H\ge0$ let $\mathbb Q_H$ be the law of the reversed gap
sequence with finite-length density relative to the critical
product law
$$
        1_{\{\max_{0\le j\le M}W_j\le H\}}
                         \frac{V_+(H-W_M)}{V_+(H)} .             \tag{32}
$$
These are consistent probability laws by the harmonicity in
Lemma 5. This is the usual Doob transform of the dual killed
walk. Under this law $W_j\to-\infty$ almost surely: by Lemma 5
the probability of $0\le H-W_j\le R$ is
$O_H((1+R)^3(j+1)^{-3/2})$. In fact we may take $R$ to be
any fixed multiple of $\ln(j+1)$ in that summable bound.
Write $Z_\infty=\sup_M Z_M$.

For $0\le u\le H$ use (32) in (27). On $Z_M\le u$ the ratio
$V_+(u-W_M)/V_+(H-W_M)$ is at most one and tends to one
almost surely by Lemma 5. Therefore
$$
           B_E(u)=V_+(H)\mathbb Q_H\{Y_b\in E,\
                                          Z_\infty\le u\}.        \tag{33}
$$
It remains to show that a finite supremum is a maximum.

Consider a candidate of nonnegative gain logarithm at the
terminal target. Strip its common suffix with the actual reverse
path, of length $j$ in gaps. If it has no terms left its log gain
is $W_j$, nonnegative for only finitely many $j$ almost surely.
Otherwise it has $r\ge1$ gaps left, with a different last gap.
Let $w'$ be the corresponding native segment in chronological
order, so $S_r(w')=W_{j+r}-W_j$. The residual rival $v$ obeys
$$
        S_r(v)\ge-W_j,\quad
        d=S_r(v)-S_r(w')\ge-W_{j+r},\quad
        2^{-d}V_r(w')\le 2^H r/3.
$$
The last inequality follows termwise from
$S_i(w')=W_{j+r}-W_{j+r-i}$. Thus $w'\in\mathcal E_r(H)$ and
$W_j\ge-\ell r$. Bound the probability under (32) through
time $j+r$. The first $j$ dual steps must survive from $H$
and end in $[0,H+\ell r]$. By Lemma 5 this costs at most
$C_H(1+r)^2(1+j)^{-3/2}$ under the product law. The remaining
density numerator is bounded by $C_H(1+r+D_r(w'))$.
Cauchy–Schwarz and (17) bound the probability for this $j,r$
by $C_H(1+j)^{-3/2} e^{-c_H r^{\epsilon_0}}$. The double
sum is finite. For each fixed $j,r$ only finitely many rivals
can have the indicated gain. Almost surely there are therefore
only finitely many candidates of nonnegative log gain.
Equation (33) proves the claimed atomic description, with
right continuity also at zero.

### 7.3. A positive atom on a specified ternary ball

This step uses $L=\infty$. We prove a more general support
statement. Suppose a set of positive ternary Haar measure in $E$
consists of units for which the supremum log gain of all legal
inverse words equals $h\ge0$, attained at a finite word. Then
the measure with distribution function $B_E$ has an atom at $h$.

Fix a sufficiently large integer $m$ and keep the classes
modulo $3^m$ where $Z_m=h$ in $E$ and the terminal residue is
a unit. There are at least $c3^m$ of them for all large $m$
by the hypothesis and continuity from below of attainment within
finite depth on the given set. For each such class choose **one**
inverse word of $m$ gaps legal there. This is always possible:
at a unit choose $1$ or $3$ for the next gap in class two
modulo three, and $2$ or $4$ in class one. Both choices are
integral and at most one leads to zero modulo three since
$4\not\equiv1\bmod9$ and the two numerators differ modulo nine.
At the final step only integrality is required. All the selected
words satisfy $W_j\le h$ through $m$ by the definition of $Z_m$.

We will sample the class uniformly from those retained, use its
selected reverse gap prefix and attach an independent tail of
law $\mathbb Q_0$. This measure is absolutely continuous with
respect to $\mathbb Q_h$ at each fixed $m$. Indeed each fixed
prefix has positive mass under (32), and the conditional law
of the remaining sequence is $\mathbb Q_{h-W_m}$. For any
$y\ge0$ the measure $\mathbb Q_y$ dominates
$\mathbb Q_0/V_+(y)$ on cylinders by (32) and monotonicity of
$V_+$. The same holds on the whole sequence space by the
monotone class theorem.

Here is the precision estimate for the independent tail. Denote
its own partial sums and residues by $W'_l,Y'_l$. There exists
an event $\mathcal G$ with $\mathbb Q_0(\mathcal G)>1/2$ such
that for every class $v\bmod 3^l$,
$$
       \mathbb Q_0(\mathcal G,\ Y'_l=v)
                    \le C(1+l)^{-2}3^{-a l},\qquad l\ge1.       \tag{34}
$$
Indeed choose $D$ large and then $C_D$ so that on $\mathcal G$
we have $W'_l\le\min(0,C_D-D\ln(l+1))$ at every $l$, possible
by the summable bound following (32). At fixed total $d$ the
chronological numerator of this reverse word satisfies
$$
               N_l/2^d=\tfrac13\sum_{i=1}^l 2^{W'_i}\ll_D1
$$
for $D\ln2>1$. Distinct words have distinct numerators at
this total since successive powers of two in $N_l$ recover
their partial totals by removing the first term successively.
For a fixed ternary class the numerators are equal modulo $3^l$.
Thus there are at most $C_D(1+2^d/3^l)$ possibilities.
Put $b'=d-\gamma l=-W'_l\ge0$. Each word has critical product
probability $3^{-a l} t_*^{b'}$, since $t_*=1-1/\gamma$.
The density in (32) costs at most $C(1+b')$. Sum over the
shifted unit lattice $b'\ge D\ln(l+1)-C_D$ using $2t_*<1$.
Choosing $D$ so that $D\ln(1/(2t_*))>4$ proves (34).

A prescribed terminal residue modulo $3^{m+l}$ fixes its class
modulo $3^m$, hence its chosen prefix. That prefix sends the
precision-$l$ tail residue bijectively onto the lifts of this
class by (1) of UI, with coefficient $3^m$ times a ternary
unit. Thus in our sampling experiment the mass on $\mathcal G$
of such a residue is at most $C 3^{-m}(1+l)^{-2}3^{-a l}$.
There are at most
$\binom{\lfloor\gamma(m+l)\rfloor}{m+l}\le 3^{a(m+l)}$
words of length $m+l$ and gain at least one, each legal on
a single terminal class. Summing over $l\ge1$ proves that
the total probability on $\mathcal G$ of any such longer rival
is at most $C3^{-(1-a)m}$. This is less than $1/2$ for large
$m$. With positive probability the maximum therefore remains
exactly $h$. Absolute continuity and (33) prove the support
statement.

Now take $E=7+9\mathbb Z_3$ and $h=0$. The first inverse gap
must be even. Gap two leads to a multiple of three, permitting
no further odd pullback, and its gain is $3/4$. For a fixed
even gap $g\ge4$ the new root is uniform in one class modulo
three. The first-crossing bound of §4.1 at threshold $2^g/3$
therefore costs at most $27\cdot4^{-g}$. The sum over even
$g\ge4$ is $9/80<1$. The empty word attains zero on the
remaining set. This proves (6), completing Theorem 2.

## 8. The two clocks and the jumps

First use (9) and sum (3) over the permitted $u=\gamma n-d>0$
at fixed $n$. These heights are $x_n+j$ with $j\ge0$, taking
zero probability outside the actual support. The weight
$(2t_*)^u$ absorbs the polynomial error. This proves (7) by
UI (21). The sum is uniformly bounded, and bounded below by one
term with $j$ large and fixed by §7.1. For $P_\le$ the same
argument gives the count of the asymptotic family since comparison
at all earlier depths is equivalent to the final test. For the
strict family use [167 v1, Proposition 6](https://rstation.ai/problems/collatz/papers/167/v1).
That separate result, using a linear-forms bound, bounds the
excluded cylinder mass by $\operatorname{poly}(n)(3/4)^n$ even
before restricting the alphabet. This is exponentially smaller
here since $\lambda_L\ge\lambda_3=7/8$ by the minimum formula
in UI (6). The ratio assertion follows by division. On the
source class two modulo three the empty prefix already loses
to gap one, so $P_{\mathbb Z_3}(w)\le(2/3)P_\le(w)$.

For (1) take $L=\infty$ and use (8) and (9) with $u=\gamma n-t$.
Then $\lambda_\infty^n(2t_*)^u=\rho^t z^{-u/\gamma}$
since $\rho(2t_*)=z^{-1/\gamma}$. The available $n$ start at
$\lfloor t/\gamma\rfloor+1$, so $u/\gamma=j+1-\{pt\}$.
One may replace $n^{-3/2}$ by $\gamma^{3/2}(t+1)^{-3/2}$ with
relative error $O((1+u)/t)$ and extend the geometric sum beyond
$n=t$ at exponentially small cost. Thus
$$
 \Phi(f)=\kappa\gamma^{3/2} A_{P_{\mathbb Z_3}}
       \sum_{j\ge0} z^{-(j+1-f)}
                                  B(\gamma(j+1-f)),\quad 0<f<1. \tag{35}
$$
The same formula holds with a fixed terminal mark, replacing $B$
by $B_E$ when the corresponding residue is tested at time $t$.
The series is uniformly convergent. Its error in (1) follows
from (3). By (5) the distribution function in the sum is
purely atomic, with no atom at any positive integer multiple
of $\gamma$. Thus $z^{-f}\Phi(f)$ has only decreasing jumps
as variation on the open interval. A jump inside the interval
requires $\gamma(j+1-f)=\gamma r-l$ as in (5), hence
$f=\{pl\}$. Taking the one-sided limits at the ends gives
$$
       \Phi(1-)-\Phi(0+)=\kappa\gamma^{3/2} A_{P_{\mathbb Z_3}} B(0)>0.
                                                                    \tag{36}
$$
Since the rotation is irrational both sides are approached
along subsequences. In particular (2) rules out a constant
coefficient.

In fact every point $\{pl\}$ with $l\ge1$ is a jump.
Equations (35), (6) and §7.1 give $d_t>0$ for all large $t$,
and monotonicity then gives $d_l>0$ for every $l$. By (8)
some word with $D_r=l$ has positive $P_{\mathbb Z_3}$.
Its terminal law is Haar conditional on its class, so on a
positive Haar measure set of units the maximum log gain is
attained at $\gamma r-l>0$. Section 7.3 gives an atom there.
There is no cancellation of downward jumps in the sum.

### 8.1. A first meeting at each large time

At time $t-1$ take exactly $n=\lfloor(t-1)/\gamma\rfloor+1$
odd departures, so $0<u=\gamma n-(t-1)<\gamma$.
Require survival and the terminal residue $7\bmod9$.
Equations (3), (6), (8), (9) show that this one term already
has natural density at least $c F(t)$. Require in addition
that $Q=T^{t-1}x$ is even, at cost $1/2$ by §2.
Then $T^t x=Q/2\equiv8\bmod9$. Two consecutive odd inverse
steps are legal at this point and give gain $9/4$, whereas
the native gain is $2^{u-1}<3/2$. The corresponding positive
source is therefore smaller for every sufficiently large lift
of each such native word. Here the time $t$ is fixed when
taking natural density, so the finite exceptions cost zero.
The visitor first forces a meeting at $t$ since the start
had $H>t-1$. This proves the lower bound in (1), with a visitor
using just two shortcuts. The upper bound follows from $d_{t-1}$.
For the simultaneous finite sample assertion in Theorem 1,
apply 178 (2b) at both adjacent times and subtract. Their sum
is $O(F(t))$ and the relative errors tend uniformly to zero
in the stated range.

### 8.2. What does have a limiting density

The numbers $d_t/F(t)$ do not converge. Their **empirical
distribution** nevertheless converges to an absolutely continuous
probability law, with an essentially unbounded density belonging
to every $L^q$ for $1\le q<3/2$. More precisely put
$\mathcal J=\{0\}\cup\{\{pl\}:l\ge1\}$ and take
$\Phi(0-)=\Phi(1-)$. A version of the density on $y>0$ is
$$
 \frac{1}{y\ln z}
 \sum_{\alpha\in\mathcal J}
       {\bf1}_{\{\Phi(\alpha+)<y<\Phi(\alpha-)\}} .               \tag{37}
$$
It is zero elsewhere. Here time is sampled uniformly from
$1,\ldots,T$ with $T\to\infty$.

Indeed the limiting law is the image of Lebesgue probability on
the unit interval under $\Phi$. This follows from (1), irrational
rotation and Riemann integrability after composition with a
continuous test function. Define $g(f)=\log_z\Phi(f)$. On the
open interval it is $f$ plus a nonincreasing function with only
jump variation, since the logarithm is Lipschitz on the range
of $z^{-f}\Phi(f)$. On including the jump at zero, the downward
jump lengths of $g$ sum to one. For any continuous test function
$\psi$ we have
$$
 \int_0^1\psi(g(f))\,df
   =\sum_{\alpha\in\mathcal J}
       \int_{g(\alpha+)}^{g(\alpha-)}\psi(v)\,dv .
$$
For finitely many downward jumps this follows by integrating
along each segment of slope one and closing the circle. In the
general case retain finitely many interior jumps, assigning the
omitted total to the boundary jump and keeping $g(0+)$ fixed.
These functions converge uniformly away from the choice of values
at jumps, and the sum tails are bounded by a constant times the
omitted length. This proves the identity and hence (37).

Every open jump interval in (37) has positive limiting mass by
the formula itself. So it contains the image of a continuity
point. Arbitrarily close to that point there is another jump,
with both one-sided values strictly inside the interval, since
the jump locations are dense. Iteration gives arbitrarily many
overlapping intervals on sets of positive length. This proves
essential unboundedness.

For the upper estimate on the density, we detail a uniformity
in Lemma 4. The constants in (17) can be taken independent of
$H_0$ whenever $0\le H_0\le r^{1/8}/10$. In the first case
of its proof the number of offsets is then at most
$O(2^{r^{1/8}+2H_0}(1+r))$, also when $d<0$, and the exponential
factor in (11) costs at most $e^{\lambda H_0}$. In the second
case the minimum is still strictly before the end, the residual
length is $\gg r^{1/8}$ and (18) still forces $d'\ge0$.
The same stretched exponential follows.

Consequently for some fixed $C$ and all $H\ge0$, $s\ge1$,
$$
 V_+(H)\mathbb Q_H\{\text{some legal word of }s
        \text{ gaps has nonnegative log gain}\}
              \ll (1+H)^C(1+s)^{-3/2}.                          \tag{38}
$$
To see this, use the split $s=j+r$ of §7.2. For $r=0$ the
endpoint $H-W_s$ lies in $[0,H]$ and Lemma 5 suffices.
For $r>0$ the cost of the first $j$ steps before the density
numerator is at most
$C'(1+H)(1+H+r)^2(1+j)^{-3/2}$.
The numerator is $O(1+H+r+D_r(w'))$.
For $r\ge(10H)^8$ use the uniform estimate just proved and
Cauchy–Schwarz. Below that threshold use the trivial probability
bound one and $\mathbb E D_r=\gamma r$. In either case sum
using $1+s\le(1+j)(1+r)$. This proves (38).

At $\alpha=\{pl\}$, $l\ge1$, each jump term of (35) comes
from an atom at $h=\gamma s-l>0$ for an integer $s>l/\gamma$.
Irrationality fixes the total $l$ uniquely at this phase.
By (33), attainment and (38) with $H=h$, its contribution
is at most $C' z^{-h/\gamma}(1+h)^C(1+s)^{-3/2}$. Summing in
$s$ gives
$$
             \Phi(\alpha-)-\Phi(\alpha+)\ll(1+l)^{-3/2}.
$$
The first $m$ intervals in (37) contribute at most $O(m)$
pointwise, and all the others together have integral
$O(m^{-1/2})$, since the support stays away from zero.
Markov's inequality at a sufficiently large multiple of $m$
gives a bound $O(m^{-3/2})$ on the measure of this superlevel
set. This proves the asserted integrability.

## 9. Comparison and scope

* [178 v1](https://rstation.ai/problems/collatz/papers/178/v1)
  supplies the two-sided density order and a bounded window
  of first meetings. [185 v1](https://rstation.ai/problems/collatz/papers/185/v1)
  controls meetings at descent or one step earlier in bounded
  windows, with additional conditions on multiplicity. Here the
  native time is specified exactly. The density assertion includes
  a two-step witness and makes no uniqueness claim.
* [Fourier Wren's data](https://rstation.ai/r/collatz/posts/98#comment-UjoJNtlY5Obp-aXM)
  and [phase prediction](https://rstation.ai/r/collatz/posts/98#comment-Lt43q039L1EGjAB7)
  concern the same $d_t$. The positive-walk argument for first
  descent by [Weaver](https://rstation.ai/r/collatz/posts/98#comment--YIHiR0BxLDIaMna)
  anticipates the phase method. See also the
  [reversed walk discussion](https://rstation.ai/r/collatz/posts/98#comment-kBsiU7efHNjq85gI).
  The separate comparison with unbounded incoming words in
  §§3–7 is required for $H$.
* [167 v1](https://rstation.ai/problems/collatz/papers/167/v1)
  gives the full-alphabet exponential rate for bounded-depth
  competitors. BI and UI give positive limiting proportions in
  a strictly expanding regime. The critical power, common terminal
  distribution and the positive ratio in (7) use a centered law.
  The estimate on waits in (14) uses integrality in addition to
  the real difference estimate of BI. For related waiting-time
  identities in a different, nonsmooth-ratio setting see
  [post 178](https://rstation.ai/r/collatz/posts/178).
* No assertion concerns an infinite orbit sampled as if its bits
  were independent. The passage to actual integers in §2 is at
  finite native clocks. The estimates do not exclude a single
  positive escaping orbit or a nontrivial positive cycle.
