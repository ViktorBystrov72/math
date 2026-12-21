# First arrival at a high Collatz target beyond the source period

21 December 2026 · Research manuscript

For the set of all positive starts through $M$ we count **distinct**
large targets by the first time at which any of those starts reaches
them. We give the mass at an individual time, including a nonconstant
phase and a uniform estimate for prescribed outgoing parity bits.
The time can exceed $\log_2 M$ by a small fixed proportion of
$\log_2 M$. Theorems 1–3 first give a version with any fixed
sublinear power, then §8 gives the linear increase. This gives an asymptotic with a periodic coefficient for
short deadlines, and it completes the Gaussian window at
$X=M^{(3/4)\log_2 3}$ with no binary-period cutoff. On the ordinary
$3x+1$ clock the resulting lower bound for the unrestricted shell is
$(5\kappa/4+o(1))M^2/X$ in that window. We do not have a matching
upper bound for unrestricted times there.

## 1. Statements

Use the three maps
$$
 C(x)=\begin{cases}x/2&2\mid x,\\3x+1&2\nmid x,\end{cases}
 \qquad T(2x)=x,\quad T(2x+1)=3x+2,\qquad
 S(x)=\operatorname{oddpart}(3x+1)\quad(x\text{ odd}).
$$
A $T$ word of length $n$ with $j$ odd departures takes $n+j$
ordinary steps. Between odd states the $S$ clock counts exactly
these $j$ departures. Inserting the omitted states recovers
the ordinary path, with cycles corresponding and escape equivalent
because every skipped halving segment stays at least as high as
its final odd state. A separate count is needed for high even
targets at the intermediate $3x+1$ steps.

For $Y\in\mathbb Z_{>0}$ put
$$
    \tau_M(Y)=\min\{n\ge0:T^n x=Y,\ 1\le x\le M,\ x\in\mathbb Z\},
    \qquad \min\varnothing=\infty.
$$
Use $M,D>1$, $X=MD$, $b=\log_2 D$, $k=\lfloor\log_2 M\rfloor$.
Set
$$
 \begin{gathered}
     \gamma=\log_2 3,\qquad \ell=\gamma-1,\qquad
     p=3/4,\qquad \mu=p\gamma-1,\qquad \sigma=\gamma\sqrt{p(1-p)},\\
     j=j_n=\lfloor(n+b)/\gamma\rfloor+1,\qquad
     s=s_n=\gamma j_n-n-b\in(0,\gamma],\\
     I_s=I\cap[2^{s-\ell},2^s),\qquad I\subset[1,2).
 \end{gathered}                                                   \tag{1}
$$
Here $I$ is an interval. The outgoing bits of $Y$ are its parity
and the parities of its successive $T$ iterates. For a prescribed
string $\xi$ of length $l$ let $N_n(I,\xi)$ count $Y/X\in I$
with $\tau_M(Y)=n$ and outgoing prefix $\xi$. We omit $\xi$
for $l=0$. Write $\Phi$ for the standard normal distribution
function.

**Theorem 1 (one time).** For each $1/\gamma<q<1$ there is a
positive nonincreasing function $\phi_q$ on $[0,\ell]$ defined
in (10) below. It is a uniform limit of finite step functions
with exponential error, has only jump variation, and satisfies
$\phi_q(\ell)\ge q\phi_q(0)>0$. Define
$$
             B_q(s,I)=2^{-s}\int_{I_s}\phi_q(s-\log_2 u)\,du.
                                                                    \tag{2}
$$
Take any $0<\rho<1$, any fixed $A>0$, and suppose
$$
        n\longrightarrow\infty,\quad n-k\le A n^\rho,\quad
        l\le A n^\rho,\qquad q=j_n/n
        \ \text{in a fixed compact part of }(1/\gamma,1).
                                                                    \tag{3}
$$
Uniformly for $I,\xi$ we have
$$
 N_n(I,\xi)=\frac{M}{2^{n+l}}\binom{n}{j_n}
       \left\{B_q(s_n,I)+O\left(\frac{|I_{s_n}|}{n}
                                      +e^{-c n^\eta}\right)\right\} .
                                                                    \tag{4}
$$
One can use any fixed $\rho<\eta<1$, with constants depending on
the parameters. The estimate before taking a limiting step function
has a smaller error, given in (17). In particular, where $|I_s|$
is at least $2^{-n^\rho}$ the error in (4) is relative $O(1/n)$.
The phase $s\mapsto B_q(s,[1,2))$ extends continuously with period
$\gamma$, vanishes at the period boundary and is positive throughout
its interior.

**Theorem 2 (short deadlines).** Put $h\to\infty$ integral,
$h-k\le A h^\rho$, $q=(h+b)/(\gamma h)$, and first suppose $q$
lies in a compact part of $(p,1)$. With entropy $H_2$ in bits
define
$$
 \begin{aligned}
 \theta(q)&=2q^{1/\gamma}(1-q)^{1-1/\gamma},\\
 R_q(s,I)&=((1-q)/q)^{s/\gamma} B_q(s,I)
               \quad (0<s\le\gamma),\\
 \Psi_q(s,I)&=\sum_{t\ge0}\theta(q)^t
                  R_q(s+t,I),
 \end{aligned}                                                    \tag{5}
$$
where $R_q$ is extended periodically in $s$. Then for $l\le A h^\rho$,
$$
 \sum_{n\le h}N_n(I,\xi)
  =\frac{M\,2^{-h(1-H_2(q))}}{2^l\sqrt{2\pi hq(1-q)}}
       \{\Psi_q(s_h,I)+O(h^{-1})\}.                               \tag{6}
$$
For $I=[1,2)$ the coefficient is continuous, strictly positive
and nonconstant. Thus for fixed irrational $q\in(p,1)$, taking
$M=2^h,\ b=(\gamma q-1)h$, the count divided by the displayed
prefactor has no limit. For $q\downarrow p$ with
$(q-p)\sqrt h\to\infty$ the braces in (6), for the full interval,
can be replaced by
$$
                    \frac{\mu\kappa}{2\gamma(1-\theta(q))}
                         (1+o(1)).                              \tag{7}
$$

**Theorem 3 (the central window and three clocks).** Let
$1/2<\rho<1$, $b=\mu k+O(k^\rho)$ and $k\to\infty$. Write
$$
 m_b=b/\mu,\qquad w_b=\sigma\sqrt b/\mu^{3/2}.
$$
Let $h\le k+A k^\rho$ and $l\le A k^\rho$. Uniformly,
$$
 \frac{D\,2^l}{M}\sum_{n\le h}N_n(I,\xi)
    =\kappa\Phi\left(\frac{h-m_b}{w_b}\right)
           \int_I u^{-2}\,du+O(k^{-1/32}).                       \tag{8}
$$
The positive constant $\kappa$ is the Haar maximum-gain constant
of [Distinct high states, revision 2](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2)
(HT). Count visits through the indicated deadline, including
time zero. For the other two maps count each target only once
and take $I=[1,2)$. For $C$ take all starts through $M$ and all
targets in the shell. For $S$ take positive odd starts through
$M$ and odd targets. Denote these counts by $N^C(H),N^S(J)$.
Then
$$
 \begin{aligned}
 \frac D M N^C(H)
    &=\frac{5\kappa}{4}\,
       \Phi\!\left(\frac{H-(1+p)m_b}{(1+1/\gamma)w_b}\right)
                      +O(k^{-1/32})\qquad(H\le(1+p)k+A k^\rho),\\
 \frac D M N^S(J)
    &=\frac{\kappa}{4}\,
       \Phi\!\left(\frac{J-pm_b}{w_b/\gamma}\right)
                      +O(k^{-1/32})\qquad(J\le pk+A k^\rho).
 \end{aligned}                                                    \tag{9}
$$
Thus with unrestricted deadlines the lower limits of $D/M$
times the counts are at least $\kappa/2,5\kappa/4,\kappa/4$
for $T,C,S$ respectively. To see this choose the deadlines
above the corresponding centers by a sufficiently large fixed
multiple of $k^\rho$. The constants are unaffected by the
fractional part of $\log_2 M$.

### 1.1. Inputs and relation to prior work

HT (3) already gives a Gaussian limit for the shortcut count with
$2^h\le M$. HT (19) gives an order estimate including fixed
$D=2^{(\gamma q-1)h}$ for $q>p$ bounded away from one in that
time range. HT also proves an asymptotic for all times in a
smaller range of heights. [Quantitative high targets](quadratic-gain-tail.md)
(QG), Theorems 1–2, gives rates for the Haar model and for
a smaller power range of unrestricted positive targets. In
particular QG (2) supplies the value of the constant in (8).
[249 v1](https://rstation.ai/problems/collatz/papers/249/v1)
counts the first ordinary value above a height along a source
orbit. Our first time is a minimum over sources for a specified
target. See also [146 v1, §§3–6](https://rstation.ai/problems/collatz/papers/146/v1)
for the stopped reverse support and
[Large slopes](../peaks.md) for ordering legal words.

We use two further inputs, specifying their forms below.
[Exponential convergence](exponential-renewal.md) (ER),
Theorem 1, controls a first failure of the word test.
[Relative equidistribution](positive-drift-source-mixing.md)
(PD), (26) and §8.1, transfers that test to positive integers
even beyond the source period. Theorems 1–3 use its main estimate,
without the additional interval theorem in PD §8.2. The separate
extension in §8 below uses [Linear precision](linear-source-precision.md)
(LP), Theorem 1 and (30).

## 2. A finite comparison of words

Write a word $w=B_0\cdots B_{n-1}$ in forward order, $J_i$ for
the count of ones strictly before $i$, $j=J_n$, and
$$
 g(w)=3^j2^{-n},\qquad
 V(w)=\frac13\sum_{i:B_i=1}2^i3^{-J_i},\qquad
 F_w(x)=g(w)(x+V(w)).
$$
On the prescribed parity class modulo $2^n$, $F_w(x)=T^n x$.
For a target in $\mathbb Z_3$ call the word legal if the reverse
steps $z\mapsto2z$ for a zero and $z\mapsto(2z-1)/3$ for a one
are integral there. This is one class modulo $3^j$, the image
$F_w(\mathbb Z_3)$. At a positive integer target all the legal
steps give positive integers of the prescribed parities, since
the odd inverse requires $z\equiv2\bmod3$ and then $z\ge2$.
At fixed $n,j$ distinct words have distinct $V$. The first one
is located by the binary valuation of the integer $3^j V$ if
$j>0$. Subtract its summand and continue.

For $0\le v\le\ell$ define $A_n(v)$ as the following test on a
word $w$ with $j$ ones. At its output, exclude

* a legal word $w'$ of length less than $n$ with gain strictly
  greater than $2^{-v}g(w)$,
* a legal word of length $n$ with $j$ ones and larger $V$.

It suffices to test words with at most $j$ ones. Indeed for a
word of length at most $n$ with more than $j$ ones remove an
initial segment up to and including the excess ones. The remaining
legal word has $j$ ones and length less than $n$, hence gain at
least $2g(w)$. In particular the test is the same on the whole
native output class. It needs no trits of the source. Put $A_0(v)$
equal to the sure event. Under independent bits of parameter $q$
write
$$
       \phi_q(v)=\Pr_q\left(\bigcap_{n\ge0} A_n(v)\right).
                                                                    \tag{10}
$$
Indeed $A_n(v)$ decrease with $n$. A competing shorter word
extends on appending the native suffix, keeping its gain ratio,
and at equal gain the larger $V$ stays larger by composition.

Here is the threshold interpretation. For $z$ a ternary target
and $d>1$, take the first reverse time of a legal word with gain
$>d$. At a finite such time $n$ every successful word $w$ of
that length satisfies
$$
                 0<\log_2 g(w)-\log_2 d\le\ell.                 \tag{11}
$$
Deleting its first forward bit gives a shorter legal word of
gain at least $2g(w)/3$. This proves (11) and fixes the number
$j$ of ones at length $n$. Thus at $v=\log_2 g(w)-\log_2 d$
the test $A_n(v)$ selects just the largest $V$ at that first
time. Conversely (11) and this test imply the first time is
$n$ and the word is selected. If $d=Du$ with $1\le u<2$,
then $n+b<\gamma j<n+b+1+\ell=n+b+\gamma$.
Consequently the only candidate is $j_n$ and the possible $u$
are exactly in the phase interval of (1) before testing the
word. An empty interval at $s_n=\gamma$ is allowed.

At such a first time the number $j$ is also the smallest possible
odd count among all successful words. A longer word with at most
$j$ ones would have gain at most $g(w)/2<d$, by (11).
This proves simultaneous minimality of the three quantities
$n,j,n+j$ for the gain test. We transfer this observation to
integer arrivals in §6.

## 3. The limiting step function

**Lemma 4.** Locally uniformly for $1/\gamma<q<1$,
$$
 \Pr_q\{\exists v\in[0,\ell]: A_{n-1}(v)\text{ holds and }
                           A_n(v)\text{ fails}\}\le Ce^{-c n}.
                                                                    \tag{12}
$$

**Proof.** We use the following consequence of ER (2). In a
chronological word starting with one, let each letter consist of
a one and the following zeros before the next one or the end.
For $r$ independent lengths of mass $q(1-q)^{d-1}$, the
probability of a competing list of $r$ letters with the same
legal output class, a different last letter and no larger
total length is $O(e^{-c r})$. The tail ratio is $1-q<1-1/\gamma$.
For a word of fixed bit length starting with one, its unconditioned
probability is the product of these letter masses, including its
last possibly cut run. We may sum over the number of letters and
drop the total-length condition in an upper bound.

Write $U_i=\gamma J_i-i$. At a first failure for any $v$ every
proper nonempty native prefix has $U_i\ge v$, by comparison with
the empty word. In particular the first bit is a one when
$n\ge2$. Discard $U_n<(q\gamma-1)n/2$ using the binomial tail.
A competitor as in §2 can be taken to have $r\le j$ ones and
begin with one, on removing leading zeros, which only increases
its gain and shortens its length. Since its log gain is at least
$U_n-\ell$ and at most $\ell r$, we have $r\gg n$ for large $n$.
Its final bit must differ from the native one. Otherwise strip
that bit from both words, preserving legality at the preceding
target and the comparison, contrary to $A_{n-1}(v)$.

The last $r$ native letters have gain at most the whole native
gain by the prefix condition. They have the same output class
through $r$ trits as the competitor. The competing bit length
is at most that of these letters plus $v<1$, hence no larger.
The last letters differ by the last-bit test. This necessary
event is independent of the choice of $v$. Apply ER as above
and sum over at most $n^2$ choices of $j,r$, using product
measure on the other letters. This proves (12). $\square$

In particular $\Pr_q(A_n(v))$ approaches (10) uniformly with
exponential error. The same holds for its derivatives of any
fixed order on compact $q$ intervals, by differentiating the
series of first failure probabilities. More explicitly a
complex displacement of size $\delta$ from $q$ increases the
absolute probability weight of a length $n$ word by a factor
at most $\exp(C\delta n)$ on such compact sets. Thus $\phi_q(v)$
is real analytic in $q$ with uniform local bounds. In $v$ it
is nonincreasing and left-continuous on $(0,\ell]$. The potential
jump locations through length $n$ have the form
$\gamma(j-r)-(n-n')$ with $0\le r\le j\le n$ and $0\le n'<n$,
hence number $O(n^2)$. The variation outside these locations of
the continuous part of the limit is at most $O(n^2e^{-cn})$,
by comparison on each complementary interval with the finite
step function. This proves the claim about jump variation.

### 3.1. Positivity

We give a proof uniform on compact $q$ intervals. With probability
bounded below all nonempty native prefixes have $U_i>0$. Indeed
force a fixed number of initial ones and use
$\mathbb E_q 2^{-\epsilon U_1}<1$ for a sufficiently small
$\epsilon>0$ to bound the subsequent probability of dropping
to zero or below. The bound is at most $2^{-\epsilon b_0}$ from
height $b_0$ by stopping the nonnegative supermartingale at the
drop.

For a length $n$ word under this prefix condition, maximize gain
among legal words of length at most $n$ with at most $j$ ones
at the native output. Break ties by largest $V$. The chosen
word $w'$ passes $A_{|w'|}(0)$ by the truncation argument in
§2, applied with its own counts. Compare $w'$ with the native
word after removing the longest common suffix. Suppose $t$
bits remain on the native side. The rival has at most $t$
bits left and at most the native number of ones there. It
has at least the remaining native gain. If $t>0$ it cannot
be empty, and it begins with a one since an initial zero
contradicts maximality. The two remaining last bits differ.
For $t\ge L$ discard the events $U_t<(q\gamma-1)t/2$ and
apply precisely the last-$r$-letter estimate in (12) to
the native prefix of length $t$. Summing over $t\ge L$ gives
probability $O(e^{-cL})$. This argument does not require the
native word to pass any earlier tests other than positive
prefix gain.

Choose a fixed $L$ large enough to keep positive probability.
Then $w'$ has length in $[n-L,n]$ and agrees with the native
word on at least $n-L$ final bits. For a fixed $w'$ there
are at most $2^L$ such native words, and each probability
is bounded by a constant depending on $L$ and the compact
range times that of $w'$. Hence
$\sum_{m=n-L}^n\Pr_q(A_m(0))$ is bounded below, proving
$\phi_q(0)>0$.

Finally a first bit one followed by $A_{n-1}(0)$ on the remaining
word suffices for $A_n(\ell)$. The threshold is exactly the
gain of the remaining word. The shorter competitors are controlled
by its test, including the case of a larger odd count at length
$n-1$ by §2. A tied word of length $n$ with larger $V$ must start
with one, since deleting an initial zero would beat the threshold.
Deleting the first one would give a tie with larger $V$ at length
$n-1$. Hence
$$
                      \phi_q(\ell)\ge q\phi_q(0)>0.              \tag{13}
$$
Only this direction is needed. Prepending a one to an arbitrary
competitor of the remaining word could impose another trit test.

### 3.2. Conditioning on the total

Let $a_{n,j}(v)$ be the probability of $A_n(v)$ under the uniform
law on words with $j$ ones. For $q=j/n$ in the stated compact
range,
$$
              a_{n,j}(v)=\phi_q(v)+O(1/n)                       \tag{14}
$$
uniformly in $v$. Indeed a particular prefix of length $t$
with $r$ ones has likelihood ratio under this law relative
to the independent $q$ law
$$
      \frac{(j)_r(n-j)_{t-r}}{(n)_t q^r(1-q)^{t-r}}
                  =1+O(t^2/n)\qquad(t\le n^{1/3})
$$
using falling factorials. Apply this to the disjoint first
failures at $t$ for fixed $v$ and sum (12) with the factor
$t^2/n$. Later failures cost $O(\sqrt n e^{-c n^{1/3}})$
even on conditioning, by the binomial mass at its mean.
This proves (14).

## 4. Counting integer targets at one time

Fix the parameters in (3) and the integer $j=j_n$. We will
first count using $d=Y/M$ in the strict threshold of (11).
For a legal word of length $i\le n$ the true test on an
integer target is
$$
      Y\le M g(w)+g(w)V(w),\qquad
      0\le g(w)V(w)\le (3/2)^i-1 .                              \tag{15}
$$
The first statement is the inverse formula and positivity.
The second follows by iterating the largest affine branch.
Hence the tests for every word agree except possibly where
$Y/X$ belongs to the union $\mathcal E$ of the $O(n^2)$
intervals
$$
     [\,3^r 2^{-i}/D,\ 3^r 2^{-i}/D+\epsilon_0\,],\qquad
     0\le r\le i\le n,\qquad
     \epsilon_0=(3/2)^n/X\ll e^{-c n}.
$$
This includes both endpoints. By (3), $M\ge 2^{n-A n^\rho}$
and $D>1$, so the last bound holds even without using the
size of $b$. We estimate the intersection with the arrival
counts, since a bound using just the lengths of these intervals
could be too large relative to a rare binomial total.

### 4.1. The source estimate used here

For a length $n$ word chosen uniformly with a prescribed total
$j'$ with $j'/n$ in a compact part of $(1/\gamma,1)$, append
the prescribed string $\xi$. Its full source residue $X_{n+l}$
is modulo $2^{n+l}$. Keep a record as in PD, with parameters
$$
           \rho<\eta<\eta_1<\beta<\chi<1,\qquad \zeta=1,
$$
including the prescribed end. In particular it keeps the
initial $\lfloor n^{\eta_1}\rfloor$ bits. Let $J_0$ be a real
interval of length at most $L_0 M$ selected using this record,
where $0\le L_0\le 10$. Then
$$
 \mathbb E\left|
   \mathbb E\left[\#\{x\in J_0\cap\mathbb Z:
          x\equiv X_{n+l}\bmod2^{n+l}\}\mid\text{record}\right]
            -\frac{|J_0|}{2^{n+l}}\right|
 \ll\frac M{2^{n+l}}
        \{ L_0 e^{-c(\ln n)^2\ln\ln n}+e^{-c n^{\eta_1}}\}.       \tag{16}
$$
Indeed use independent parameter $j'/n$ on the free $n$ bits
and the prescribed last $l$ bits, then condition on the total
of the free bits at cost $O(\sqrt n)$. PD (26) and §8.1 with
multiplier one apply after removing complete periods. The
additive smoothing term is $O(2^{-(n+l)^\beta/3})$ before
polynomial factors, and $2^{n+l}/M\le 2^{2A n^\rho}$.
This proves (16), also for intervals of length zero, with
either endpoint convention. It is an averaged conditional
estimate. It allows record-dependent interval endpoints.

### 4.2. The phase and the exceptional intervals

For the strict threshold model, a target counted at $n$ has its
unique selected word by §2. For a given word with $j=j_n$
the test on $u=Y/X$ is membership in $I_s$ and $A_n(s-\log_2 u)$.
Its outgoing condition is exactly the source class from §4.1,
since $T^n x=Y$. In terms of the source,
$$
                  x/M=2^{-s}u-V(w)/M .
$$
Replace $A_n$ by $A_R$ with $R=\lfloor n^{\eta_1}\rfloor$.
By (12) the probability of any discrepancy for any tested
$v$ is $O(\sqrt n e^{-cR})$ on this bridge. The number of
possible lifts of a word is $O(1+M/2^{n+l})$, since $x/M$
lies in a fixed bounded interval. The ratio of this bound to
$M/2^{n+l}$ is at most $O(1+2^{2A n^\rho})$. Thus the
replacement costs $O(e^{-c n^{\eta_1}})$ in units of
$(M/2^{n+l})\binom nj$.

For each record the test with $A_R$ gives an interval in
$u$, possibly empty or a singleton, by monotonicity in $v$.
The shift $V(w)/M$ need not be part of the record, but it
is at most $2^{-s}\epsilon_0$ by (15). Bound the interval
in $x/M$ on both sides by adjusting its endpoints by this
upper bound, with an empty lower interval if necessary.
Use (16) and then return to $A_n$ for the expected interval
length. This gives the main term below for the model.

For the true first time $n$, a witness of length $n$ must
have gain at least $D(u-\epsilon_0)$. Deleting its first
forward bit gives a shorter path from a source greater than
$M$, so its gain is less than $Du$. The witness gain is
therefore less than $3Du/2$. Over $1\le u<2$ the possible
counts are only $j_n$ and $j_n-1$ for large $n$. This
includes an exact lower threshold hit. For both counts the
gain is comparable to $D$, and their binomial coefficients
are comparable. For each interval of $\mathcal E$ use (16)
on the source interval enlarged to cover the offset as
above, dropping all word tests. This bounds the true and
model counts there in the same units by
$O(n^2(\epsilon_0+e^{-c n^{\eta_1}}))$. Off $\mathcal E$ the
two tests agree. We have proved
$$
 \begin{aligned}
 \frac{2^{n+l}N_n(I,\xi)}{M\binom nj}
  &=2^{-s}\int_{I_s} a_{n,j}(s-\log_2 u)\,du\\
  &\quad+O\left(|I_s|e^{-c(\ln n)^2\ln\ln n}
                                  +e^{-c n^\eta}\right).         \tag{17}
 \end{aligned}
$$
The same argument permits intersection with any interval
$I\subset[1,2)$ even when its relative length tends to zero.

Using (14) proves (4). For the continuity assertion one may
substitute $v=s-\log_2 u$ in (2). For $I=[1,2)$ this gives
$$
 B_q(s,[1,2))=(\ln2)\int_{\max(0,s-1)}^{\min(s,\ell)}
                                  2^{-v}\phi_q(v)\,dv.           \tag{18}
$$
The function is Lipschitz in $s$, vanishes at $0,\gamma$,
and (13) makes it positive in the open period. The same
Lipschitz bound holds for every interval $I$, uniformly,
by using the corresponding endpoints. This completes Theorem 1.

## 5. Central sums and the normalization of the phase

The following formula gives the reference constant, with $d\pi$
additive probability on $\mathbb Z_3$ and $G_h$ the maximum
legal gain through $h$ bits:
$$
 D^2\int_I\pi\{G_h>Du\}\,du
    = \sum_{1\le n\le h}
          \Pr_p(J_n=j_n)4^{-s_n}
              \int_{I_{s_n}}a_{n,j_n}(s_n-\log_2 u)\,du .         \tag{19}
$$
Terms with inadmissible totals are zero. A legal word with $j$
ones has Haar probability $3^{-j}$. The first-time selection
of §2 counts a qualifying target once. For $p=3/4$,
$$
   D^2 3^{-j}\binom nj
       =4^{-s}\Pr_p(J_n=j)
       =D\,2^{-n-s}\binom nj,\qquad s=\gamma j-n-b.              \tag{20}
$$
This explains why the source count (17) at one time compares
directly to (19).

Take $b=\mu k+O(k^\rho)$ and $h\le k+A k^\rho$ as in Theorem 3.
For $n\ge(1-\delta)m_b$ with a sufficiently small fixed $\delta>0$
and $n\le h$, $j_n/n$ remains in a compact subinterval of
$(1/\gamma,1)$. We may enlarge the constant in (3).
By (17) and (20) the difference between the normalized counts
in (8) from these times and the corresponding terms of (19)
is $O(\exp(-c(\ln k)^2\ln\ln k))$, even allowing a factor $O(k)$
in summation.

For smaller times $n<(1-\delta)m_b$ we have $2^{n+l}\le M$ for
large $k$. Every true arrival has gain $>D/2$ by (15). A
particular word with its outgoing bits has at most $2M/2^{n+l}$
sources. After normalization the total cost at time $n$ is
therefore at most
$$
      2\mathbb E_p[2^{b-U_n}\mathbf1_{\{U_n>b-1\}}]
          \le4\Pr_p(U_n>b-1).
$$
The sum is exponentially small in $k$ by the binomial tail.
The same estimate holds for the omitted terms of (19).
Consequently
$$
 \frac{D\,2^l}{M}\sum_{n\le h}N_n(I,\xi)
     = D^2\int_I\pi\{G_h>Du\}\,du
                +O(\exp(-c(\ln k)^2\ln\ln k)).                   \tag{21}
$$
The Haar input QG (2) is, for $b\to\infty$, uniformly in $h$,
$$
    4^b\pi(G_h>2^b)
       =\kappa\Phi((h-m_b)/w_b)+O(b^{-1/32}),\qquad \kappa>0.
$$
Replacing $b$ by $b+\log_2 u$ for $1\le u\le2$ changes the
normal factor by $O(b^{-1/2})$, uniformly by boundedness of
the normal density and of its product with its argument.
This gives (8).

For later use,
$$
 \int_0^\ell 4^{-v}\phi_p(v)\,dv=\mu\kappa,\qquad
 \frac1\gamma\int_0^\gamma R_p(s,[1,2))\,ds
                            =\frac{\mu\kappa}{2\gamma}.           \tag{22}
$$
To check this take (19) for $I=[1,2)$ and $h=\infty$. Outside
$|n-m_b|\le\sqrt b\ln b$ the sum is $o(1)$ by the binomial
tails for $J_n=j_n$, with exponential decay in $n$ for
$n>2m_b$. Inside this range we have $j_n/n=p+o(1)$ uniformly.
Use (14), continuity in the parameter and (20). Stirling's
formula gives
$$
 \Pr_p(J_n=j_n)=(1+o(1))
    \frac{\gamma}{\sigma\sqrt{2\pi m_b}}
           \exp\!\left(-\frac{\mu^2(n-m_b)^2}{2\sigma^2m_b}\right).
$$
Indeed $\gamma(j_n-pn)=s_n-\mu(n-m_b)$ and the cubic error is
$O((\ln b)^3/\sqrt b)$. The sum of the displayed Gaussian
weights tends to $\gamma/\mu$. The weighted mean of
$R_p(s_n,[1,2))$ tends to its period mean. To see this,
approximate the continuous function by trigonometric polynomials.
For each fixed nonconstant character the unweighted partial
sums are bounded by the geometric sum for the irrational rotation
by $-1$ on circumference $\gamma$, and partial summation costs
$O(b^{-1/2})$. Thus the limit $\kappa/2$ of (19) gives the
second identity in (22). Since $((1-p)/p)^{s/\gamma}=2^{-s}$,
the first follows by changing variables $v=s-\log_2 u$
and using $\int_1^2u^{-2}\,du=1/2$.

## 6. Ordinary and odd clocks

Here $Y\in[X,2X)$ and $b=\mu k+O(k^\rho)$. A useful bound
for **any** word with $j$ odd departures is
$g(w)V(w)\le (3/2)^j-1$, since the even steps cannot increase
the additive part. Thus an arrival with $j\le pk+O(k^\rho)$
must satisfy $\gamma j-n\ge b-O(1)$. The same holds if
$n+j\le(1+p)k+O(k^\rho)$, because then
$j\le(1+p)k/2+O(k^\rho)$. In either case the time $n$ is
at most $k+O(k^\rho)$, by solving the two linear inequalities.

For a first $T$ arrival at such a time, (15) and removal of
the first step give
$$
       (1-o(1))Y/M\le g(w)<3Y/(2M),\qquad
                         j=(n+b)/\gamma+O(1).                   \tag{23}
$$
All paths of this minimum length use the same number $j$ of
odd departures, since a change would multiply the gain by at
least three in one direction. A longer path with at most $j$
ones would have gain less than $3Y/(4M)$ and additive part
at most $(3/2)^j=o(Y)$. This is impossible. In particular the
minimizing $n$ also minimizes $j$ and $n+j$, now for the actual
positive arrivals. We needed no approximation at the endpoints
of (11) for this assertion.

At odd targets the first $S$ time is the minimum $j$ over
$T$ arrivals, since initial even departures can be removed
by starting at the odd part of the source. Likewise the first
$C$ time is the minimum $n+j$, as the intermediate $3x+1$
state is even. By (23) the $S$ deadline $J$ is bracketed by
shortcut deadlines $\gamma J-b+O(1)$, and the $C$ deadline
$H$ at odd targets by
$(\gamma H-b)/(\gamma+1)+O(1)$, with upper and lower choices
of the bounded additive constants. Apply (8) with $l=1$ and
$\xi=1$. Bounded shifts in these deadlines cost $O(k^{-1/2})$
in the normal factors. The centering identities are
$\gamma p m_b=m_b+b$ and
$(\gamma+1)m_b=\gamma(1+p)m_b-b$.

For even $Y>2M$ there is an exact identity
$$
 \min\{t:C^t x=Y,\ 1\le x\le M\}
       =\min\{n+j-1:T^n x=Y/2,\ 1\le x\le M,\ J_n(x)=j\}.
                                                                    \tag{24}
$$
The minima range over positive integer sources and may be
infinite. Given an ordinary arrival, append the halving of
$Y$. The path now ends at a shortcut boundary. Conversely,
expand a shortcut arrival at $Y/2$ into ordinary steps.
Its last step is a halving from $Y$, and the arrival is
nonempty since $Y/2>M$. Thus (24) holds whether the last
shortcut bit is zero or one.

Now $Y/2$ is an unrestricted-parity target in the shell with
$D$ replaced by $D/2$. Apply (8) with $l=0$ and the deadline
for the expanded time $H+1$ as above, using $b-1$ in place
of $b$. The change of centering and scale costs $O(k^{-1/2})$
uniformly. In units of $M/D$ the even targets contribute
$\kappa$ times the normal factor and the odd targets contribute
$\kappa/4$ times that factor. This proves (9), and completes
Theorem 3.

## 7. Short and moderately short deadlines

We prove (6)–(7). In this section $q=(h+b)/(\gamma h)$ lies
in $[p,q_1]$ for some $q_1<1$, and in the limiting arguments
we specify the distance to $p$. Write
$$
   F(n,b)=n\{H_2((n+b)/(\gamma n))-1\},\qquad
   Q_n=(n+b)/(\gamma n).
$$
On the interior of its domain,
$$
 \frac{\partial F}{\partial n}=-\log_2\theta(Q_n),\qquad
 \frac{\partial^2 F}{\partial n^2}
       =\frac{b^2}{\gamma^2 n^3}H_2''(Q_n)<0 .                   \tag{25}
$$
The function $\theta$ decreases strictly to the right of
$1/\gamma$ and $\theta(p)=1$. Take $\delta>0$ small in terms
of $q_1$ so that for $n\in[(1-\delta)h,h]$, all $Q_n$ remain
in a compact part of $(1/\gamma,1)$.

The earlier times $n<(1-\delta)h$ have exponentially small
contribution compared with the prefactor in (6).
Indeed $2^{n+l}\le M$, and an arrival requires log gain
greater than $b-1$ by (15). The resulting fair binomial
tail bound is $2^{F(n,b-1)}$ when feasible. On this earlier
range $Q_n$ with $b$ replaced by $b-1$ exceeds $p$ by a
fixed positive amount for large $h$. Hence the maximum
exponent is bounded by $F((1-\delta)h,b-1)\le F(h,b)-c h$,
by (25) on the intervening interval and an $O(1)$ change
for decrementing $b$ there. Include the at most
$2M/2^{n+l}$ lifts per word.

For $n=h-t$ in the remaining range, use (4) and Stirling's
formula at $j_n=nQ_n+s_n/\gamma$. With
$P_h=M2^{F(h,b)}/(2^l\sqrt{2\pi hq(1-q)})$, we get
$$
 \begin{aligned}
  \frac{N_{h-t}(I,\xi)}{P_h}
      &= \theta(q)^t\left\{R_q(s_h+t,I)
                            +O((1+t)^2/h)\right\},\\
  0\le\frac{N_{h-t}(I,\xi)}{P_h}
      &\ll \theta(q)^t .                                        \tag{26}
 \end{aligned}
$$
In detail the bounded displacement $s_n/\gamma$ contributes
$((1-Q_n)/Q_n)^{s_n/\gamma}$ to the binomial estimate with
relative error $O(1/n)$. Replacing $j_n/n,Q_n$ by $q$ in
the bounded coefficients and the normalized square root
costs $O((1+t)/h)$ by §3. The difference
$F(h-t,b)-F(h,b)-t\log_2\theta(q)$ lies in $[-Ct^2/h,0]$
by (25). Thus its exponential has error $O(t^2/h)$ from
one and is bounded by one throughout. Finally
$s_{h-t}=s_h+t$ modulo $\gamma$.

For $q$ bounded away from $p$, summing the geometric bound
and the errors in (26) gives (6). For the full interval, (18)
shows that $R_q$ is continuous and has just one zero on the
circle. The sum is everywhere positive. If it were constant
then $R_q(s)=\Psi_q(s)-\theta(q)\Psi_q(s+1)$ would be constant,
which is impossible. The assertion about irrational $q$ follows
from density of the rotation $hq\bmod1$.

Finally when $q\downarrow p$ and $(q-p)\sqrt h\to\infty$ we
have $1-\theta(q)\asymp q-p$. After multiplying the braces
by $1-\theta(q)$ the summed error from (26) is
$O(1/(h(1-\theta(q))^2))=o(1)$ and the geometric tail beyond
$\delta h$ is negligible. Replace $R_q$ by $R_p$ with $o(1)$
error in supremum norm. The Abel averages of this continuous
function under rotation by one converge uniformly to its
period mean. Indeed this holds for each character by the
geometric sum and passes to the continuous function by
uniform approximation. Equation (22) gives (7).

The estimates above control the first arrival over a growing
set of finite times and an unrestricted lower bound. No estimate
here rules out further high states on very late excursions,
divergent positive paths or nontrivial positive cycles.

## 8. A linear increase of the deadline

The method of LP sharpens the transfer to the integer shell. We
record the version with long prescribed ends, because it also
applies to arrivals at an intermediate state followed by a long
specified parity word.

**Theorem 5.** Fix $C>0$, an accuracy exponent $A_0>0$ and
the compact parameter ranges in the respective statements.
There are sufficiently small $c,c'>0$ with the following properties.

1. Replace the size restrictions in (3) by
   $l\le C n,\ n+l\le k+c n$. Then (4) holds with $\eta=1$,
   and the error term in (17) can be replaced by
   $O(|I_s|n^{-A_0}+e^{-c'n})$.
2. The short deadline estimates (6) and (7) hold with
   $l\le C h,\ h+l\le k+c h$. Here $p<q\le q_1<1$ with
   the same restrictions on $q$ as in the two estimates.
3. For $b\to\infty$, $l\le C b$ and $h+l\le k+c b$, we have
   $$
      \frac{D\,2^l}{M}\sum_{n\le h} N_n(I,\xi)
       =D^2\int_I\pi\{G_h>Du\}\,du+O(b^{-A_0}).                 \tag{27}
   $$
   In particular (8) holds with $O(b^{-1/32})$. Uniformly as
   $b\to\infty$, (9) holds with the same change of error for
   $$
         \gamma J\le k+b+c b,\qquad
         \gamma H\le(\gamma+1)(k+c b)+b                         \tag{28}
   $$
   respectively for the odd and ordinary clocks. For some
   $\varepsilon>0$, the unrestricted lower limits of Theorem 3
   hold throughout $b\to\infty,\ b\le(\mu+\varepsilon)k$.

With the effective input in LP §6 one can replace $l\le C n$,
$l\le C h$ and $l\le C b$ in parts 1–3 by
$l\le c_0 n(\ln n)^{1/4}$, $l\le c_0 h(\ln h)^{1/4}$ and
$l\le c_0 b(\ln b)^{1/4}$ respectively, for $c_0>0$ sufficiently
small. The bounds on the **sum** of the deadline and the
prescribed length are retained.

**Proof.** For part 1 take $R=\lfloor\alpha n\rfloor$ with
$\alpha>0$ sufficiently small in terms of the compact range
of $j_n/n$. Fix any initial string of length $R$ on the
bridge with $j'=j_n$ or $j_n-1$ ones. The residual fraction
of ones in the remaining $n-R$ bits is still in a compact
part of $(1/\gamma,1)$, uniformly over the feasible strings.
Use LP with these $n-R$ bits free, the given initial string
and the prescribed final $\xi$ of length $l$. The modulus is
$2^{n+l}$. The record includes the initial string and the
pair counts in the free interval.

In (16) we now have
$$
 \mathbb E\left|
   \mathbb E\left[\#\{x\in J_0\cap\mathbb Z:
          x\equiv X_{n+l}\bmod2^{n+l}\}\mid\text{record}\right]
            -\frac{|J_0|}{2^{n+l}}\right|
   \ll \frac{M}{2^{n+l}}\{L_0 n^{-A_0}+e^{-c'n}\}.             \tag{29}
$$
Indeed LP (3) gives the sum of conditional moduli in expectation
at list precision $L\ge c_1 n$. This is uniform in the fixed
initial and final bits, so averaging the initial string costs
nothing. After removal of full periods LP (30) gives the term
proportional to length and an additive smoothing error
$O(2^{-L/3})$. Endpoint rounding costs $O(2^{-n-l})$ in
the main term. Since $2^{n+l}/M\le2^{cn}$, both are absorbed
in (29) for small enough $c$. Under the extra assumption of
LP (29), we still have $L\ge c_1n$ if $l\le c_0 n(\ln n)^{1/4}$,
by taking $c_0$ sufficiently small for its hypothesis on
the free length.

The total bridge probability of any failure after the cut
is $O(\sqrt n e^{-c_2R})$ by (12), before conditioning on
the initial string. It covers the entire interval of threshold
values. The worst lift factor is $O(1+2^{cn})$ in relative
units. Choose $c$ small compared with $c_2\alpha$ as well.
Also $\epsilon_0$ in §4 is exponentially small because
$M\ge 2^{(1-c)n}$ and $\ell<1$. Using (29) on the clipped
interval and on the exceptional intervals in §4.2 proves
part 1, with the same limiting error from (14) as before.

For part 2 use part 1 on $(1-\delta)h\le n\le h$, with
$\delta$ as in §7. Enlarge the constant on the individual
length $l$ and reduce $c$ if necessary. For earlier times
$2^{n+l}\le M$ as soon as $c<\delta$. Thus all steps of
§7 still apply.

For part 3 fix small $\delta>0$ so that
$|n-m_b|\le\delta m_b$ implies the compact range of
$j_n/n$ in part 1 for large $b$. There $n\asymp b$.
Apply part 1 at exponent $A_0+2$, using a smaller $c$
and, when applicable, a smaller $c_0$. Equations (19)–(20)
give (27) for this range, since normalization of the error
in (17) multiplies it by $2^{-s_n}\Pr_p(J_n=j_n)\le1$
at each time.

For every $n\le h$ the additive error in (15) divided by $X$
is at most $2^{-(1-\ell)n-(1-c)b}$, so the gain of an arrival
is greater than $D/2$. As in §5, counting lifts now gives
the following upper bound on the normalized contribution
at time $n$:
$$
        (1+2^{cb})\,\mathbb E_p[2^{b-U_n}
                     \mathbf1_{\{U_n>b-1\}}].                    \tag{30}
$$
For $n<(1-\delta)m_b$ the expectation is $O(e^{-c_3 b})$ by
the binomial upper tail. For $n>(1+\delta)m_b$ split at
$U_n=(b+\mu n)/2$. The lower part is $O(e^{-c_3 n})$ by
the lower tail and $2^{b-U_n}<2$. The upper part is at most
$2^{-(\mu n-b)/2}$. These estimates are summable with an
exponential saving for small $c$, including arbitrarily large
$h$. The corresponding terms of (19) satisfy the same bounds
without the lift factor, by (20). This proves (27) and the
normal estimate.

For (28), reduce $c$ once more to absorb bounded endpoint
shifts, including the replacement of $b$ by $b-1$ in (24).
An odd-clock witness has at most $(k+b+c b)/\gamma$ ones.
An ordinary-clock witness in the shortcut description has
at most $H/2+O(1)$ ones. Under (28) both bounds give
$(3/2)^j=o(X)$, uniformly, so the gain inequality implies
$n\le k+c b+O(1)$. The argument of §6 now applies with (27)
in place of (21), since the same bound on the number of ones
holds for the minimizing arrival by (23). Finally take
$\varepsilon$ small enough that $b/\mu\le k+c b/2$ when
$b\le(\mu+\varepsilon)k$. Deadlines with shortcut equivalent
$b/\mu+c b/4$ give normal factors tending to one for all
three maps. This proves the unrestricted lower bounds. $\square$
