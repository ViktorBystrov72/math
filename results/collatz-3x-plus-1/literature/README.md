# Collatz literature and claim checks

[Research manuscripts, 21 December 2026](research-2026-12-21.md) · [Harmonic moments](harmonic-delay.md) · [Inverse entropy](inverse-entropy-threshold.md) · [Quantitative inverse cost](quantitative-inverse-cost.md) · [Arithmetic checks](checks/)

[Research guide](../research-guide.md) · [Earlier bibliography](../README.md) · [Lean audit](../Audit.lean) · [20 December](2026-12-20.md) · [21 December](2026-12-21.md) · [Paper and discussion index](rstation.tsv)

The problem concerns **every positive integer** under the ordinary map $C$.
No complete proof or positive counterexample was established in this review.
For each start there are three mutually exclusive outcomes. It reaches 1,
enters a different cycle, or tends to infinity. A repeated value forces a
cycle. A sequence of distinct positive integers eventually leaves each
finite set. The two possible types of counterexample could coexist at
different starts.

## Read this before choosing a target

The 16 December research guide recorded an exclusion through 168 local
minima. Later searches found two stronger statements, including a paper
already posted on 15 December. Publication date and discovery date differ.

| Measure | Strongest relevant statements located on 20 December 2026 | Evidence and limits |
|---|---|---|
| Local minima $m$ of the shortcut map | [Gu, Theorem 1.1](https://doi.org/10.5281/zenodo.25225225) gives $m\ge170$. [Banthia's table](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/README.md#L76-L88) gives $m\ge213$. | Gu provides a derivation using earlier computations. Banthia [identified 213 as a manuscript result](https://github.com/anotb/collatz-density/blob/061782bd0fd0adf7811c540036df7915741a396f/README.md#L74-L84). We found no public derivation of 213 in the linked period package. Treat both as prior claims when planning research. |
| Ordinary period | [Banthia, cycle package](https://github.com/anotb/collatz-density/tree/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles) gives at least 11,115,567,857,750,527 steps. | The Lean implication takes finite return tests as inputs. This measures a different quantity from $m$. |
| Constant runs of halving counts | [rStation 414 v1, §4 and Appendix B](https://rstation.ai/problems/collatz/papers/414/v1) reports at least 178, or 522 with all counts in $\{1,2\}$. | These are runs in the odd-to-odd word. See the [counting conventions](2026-12-20.md#maps-and-units). |
| Escape from a single start | [Weaver, 173 v1](https://rstation.ai/problems/collatz/papers/173/v1) gives $P(n)/n\to\infty$ for aperiodic parity words of rational origins with odd denominator. | This is a qualitative lower bound for all overlapping factors. Density results and bounds on particular families of words have different quantifiers. |

The [source notes](2026-12-20.md) record assumptions, corrections, gaps in
proposed proofs, direct checks and related work on cyclic words. Read the
original theorem before using a numerical input. Indexing, an acceptance
label, a successful build and a proof of an implication each establish
different facts.

## Results and proof dependencies

All estimates below are necessary conditions or statements about sets
of starts. The two kinds of counterexample remain open. The effective
thresholds in the arithmetic estimates can be extremely large. Unless
indicated otherwise, logarithms in the comparisons are binary.

### Parity factors and rotations of a cycle

* [A height bound from a flag of successive minima](rational-flag-bound.md)
  proves a rational three-place estimate with polynomial dependence of
  the **logarithm** of the height threshold on dimension and inverse
  margin. It uses intermediate arithmetic results from Sernau's edition
  of AAC. [Section 9](rational-flag-bound.md#9-sources-and-scope-of-verification)
  specifies the external input and the parts checked here in Lean.
* On any escaping positive orbit at least $cN\log\log N$ distinct
  length-$N$ factors of the shortcut parity word occur within its first
  $O(N(\log\log N)^2)$ letters for **every** sufficiently large $N$.
  On a primitive cycle of shortcut period $h$, the cyclic count is
  $\gg\min(N\log\log N,\sqrt{hN})$ for $\log h\le N\le h$ and large $N$.
  These follow from [§8 of the flag manuscript](rational-flag-bound.md#8-applications-to-the-two-parts-of-the-collatz-problem)
  and [Parity factors on one orbit](factor-complexity.md). The latter
  also gives a triple logarithm with the original AAC theorem and a
  double logarithm outside a zero-density set of dyadic indices with
  [the interval estimate](../polynomial-intervals.md).
* For a least cycle of $q>1$ odd states write $e_i=v_2(3X_i+1)$.
  Let $S$ count disagreements of this word with its rotation by $j$,
  $0<j<q$, and let $R=q/\gcd(q,j)$. With $A=\log\log q$,
  [Partial sums of degrees](collective-flag-weights.md) gives
  $S\ge F_\Sigma(q)=(25/99+o(1))A$ for all shifts, including
  half-turns. This asymptotic describes the constructed lower bound.
  Letter sizes are unrestricted. [Reserving order](asymmetric-jet-elimination.md)
  gives $S\gg\min(\sqrt{q/\min(j,q-j)},(\log q)^{1/12})$ and
  $S\gg_a(\log q)^{1/(12+8a)}$ with at most $a$ distinct nonzero
  jump magnitudes. [AsymmetricElimination.lean](AsymmetricElimination.lean)
  checks the two elimination results used to lower the threshold.
  [Large margins](large-margin-rotations.md) also gives
  $A\min(\log R,A)\ll S\log(2S)$. If $S=O(A)$, a positive fraction
  of the jumps have all subset sums of their magnitudes separated by
  more than $\lfloor q/2^{(\log q)^\epsilon}\rfloor$ for any fixed
  $0<\epsilon<1$ and sufficiently large $q$.
* [Partial agreement arcs](partial-agreement-arcs.md) shows that
  covering all disagreements by arcs of total length at most
  $0.2618q$ requires $\gg\log\log q$ arcs. The estimate holds
  regardless of the number of disagreements. For small $S$ it also
  constrains the sliding sums of $h$ consecutive letters and the
  excess remaining on agreements after large letters are discarded.
* [Two-row endpoint heights](two-row-endpoint-heights.md) treats
  two length-$n$ rows of odd states differing at each common time
  before the end. For adjacent rows with $o(\log\log n)$ different
  letters and initial log height $O(n)$, the starting height is
  at least $(2-\log 3)n+E^\#-o(n)$. Here $E^\#$ counts divisions
  above one once on each agreement and in both rows on a mismatch.
  In a primitive cycle of odd period $q$, equation (4) gives
  $\gg\log\log n$ mismatches between the two blocks adjoining the
  minimum whenever $n<q$ and $q/n\le(\log n)^{1/4-\delta}$.
* [Counting nearby rotations](nearby-exponent-rotations.md) uses
  the heights of both states at each of the $q$ phases. The number
  of shifts of distance at most $s$, including zero, is at most
  $4096s$ for $\log q\ge C s^{12}$. For $s\le C_0\log\log q$
  it is bounded in terms of $C_0$ alone. A common periodic template
  and the least common multiple in (12) enter the linear bound.
* The preceding rotation estimates use the flag argument. The original
  [AAC input](2026-12-20.md#external-input-for-quantitative-arguments)
  alone gives the explicit lower bound $(200/99+o(1))\log\log\log q$
  in [Rotations of the odd-step exponent word](effective-exponent-rotations.md)
  and the [first jump restrictions](rotation-jump-structure.md).
  [Periodic pieces and rotation order](periodic-covers-and-order.md)
  gives $\min(\log R,\log\log q)\ll S\log(2S)$ with that same input.
  It strengthens [the earlier order estimate](rotation-order-and-scale.md).
* [Counting exceptional scales](flag-intervals.md) uses the published
  Evertse–Ferretti theorem on hyperplanes. Put
  $\mathcal L(x)=(\log x)^{6/5}/(\log\log x)^{1/5}$. A cycle has
  $\gg\mathcal L(q)$ shortcut local minima and $S\gg\mathcal L(q/d)$
  as $q/d\to\infty$ for $d=\min(j,q-j)$. The latter estimate gives
  no growth at a half-turn.
* [Rotation orders and exceptional indices](rotation-scale-count.md)
  gives $\log R\ll S^6\log(2S)$ at **every** period. Outside a
  zero-density set of integers $\lfloor\log q\rfloor$ it also gives
  $S\ge(200/297-o(1))\log\log q$ for **all** rotations. The
  earlier coefficient $25/99$ applies without omitting any index.

### Positive integer entrances and first meetings

* [Fractional moments](tilted-entrance-moments.md) gives the exact
  critical power at every tilt $s>1$ and the exponential growth rate
  below it. At $s=2$ the critical power is approximately $0.48269222$.
  The limit there measures escaping starts grouped by equality at
  a common odd depth. [Theorem 4](tilted-entrance-moments.md#71-a-test-for-cycles-which-allows-escape)
  gives a separate test for additional cycles using two observations
  by depth $3n$. Neither limiting quantity has been proved zero.
  [Entrance.lean](Entrance.lean) checks arithmetic used in the first
  entrance formula.
* [Geometric Syracuse collisions](subcritical-renewal.md) bounds
  normalized collision sums below the critical tail parameter $1/2$.
  It gives the distribution of the source and its entrance point.
  For the quadratic tilt the incoming reciprocal-square mass at odd
  depth $n$ is asymptotic to $3^{-n}/2$ and loses an exponentially
  small fraction during the next $\lfloor n/2\rfloor$ odd steps.
* [Exponential convergence](exponential-renewal.md) bounds the
  error in the normalized collision limit by $O_q(e^{-c_q n})$
  for $0<q<1/2$. It gives exponential summability in both the
  depth and the difference of the two division counts, including
  for nearby mixed laws. This does not control the rate of loss
  of the entire positive mass.
* [Inverse survival](binary-inverse-survival.md) gives the odd
  Haar masses $(C_L+O(e^{-cn}))(1-2^{-L})^n$ with $C_L>0$ for
  alphabets $\{1,\ldots,L\}$ with $L=2,3$. The strict and asymptotic
  tests of [152 v1](https://rstation.ai/problems/collatz/papers/152/v1)
  have the same leading constant. Rival letters can be arbitrarily
  large, but the rival's odd depth is bounded by the tested depth.
  Section 7 counts positive starts at finite logarithmic horizons.
* [Smaller visitors at arbitrary incoming times](unrestricted-inverse-survival.md)
  allows a smaller positive start **any** number of steps to reach
  the native target. For $L=2,3$ the relative odd density still has
  the form $(s_L^*+O(e^{-cn}))(1-2^{-L})^n$ with $s_L^*>0$.
  With the additional inputs of §8 this holds in $[X,2X)$ up to
  $n\le 0.15070\log X$ and $n\le 0.32468\log X$, respectively.
  Equation (6) gives the exponential base for every alphabet cutoff.
* [The oscillating law of the first smaller visitor](critical-inverse-phases.md)
  determines the leading factor in the density $d_t$ of starts still
  avoiding smaller visitors at shortcut time $t$. For
  $p=1/\log 3$ and $F(t)=2^{(H_2(p)-1)t}(t+1)^{-3/2}$ the ratio
  $d_t/F(t)$ has a nonconstant phase at $\{pt\}$ with error
  $O(t^{-1/14})$. Its empirical law has an unbounded density.
  The one-step loss $d_{t-1}-d_t$ is comparable to $F(t)$ at
  every sufficiently large $t$. These address the two questions
  at the end of [178 v1, §3](https://rstation.ai/problems/collatz/papers/178/v1).
* [Beyond the binary period](beyond-period-visitors.md) studies
  avoidance of every shortcut orbit from $1,\ldots,M$. Let $H_t(M)$
  be the sum of $x^{-2}$ over odd starts avoiding this union through
  time $t$. At $t=k+s$ with $k=\lfloor\log M\rfloor$ and
  $0\le s\le c(\ln k)^2/\ln\ln k$, the ratio $H_{k+s}(M)/H_k(M)$
  is comparable to $\rho^s$, where $\rho=2^{H_2(p)-1}$. With up to
  $\lfloor MF(k)\rfloor$ extra orbits chosen to minimize the mass,
  [Critical targets, Theorem 2](critical-targets.md) gives the order
  $M^{-1}F(k)((1+s)\rho^s)^{2/(1+\theta)}$, where
  $\theta=\log_3(p/(1-p))$. The same order holds for the minimum
  mass entering at exactly $t+1$.
* [Power weights and first entrance](weighted-avoidance-transition.md)
  treats $A_t(\alpha)=\alpha M^\alpha\sum x^{-1-\alpha}$ for the
  same odd starts avoiding the original union. In this window
  the order is $((1+3^\alpha)/2^{1+\alpha})^t$ for $0<\alpha<\theta$,
  $\rho^t/\sqrt t$ at $\theta$ and $F(t)$ above it. Equations
  (5)–(9) include the constant in the harmonic entry sum, a
  Rayleigh transform at the transition and a periodic factor
  for each fixed $\alpha>\theta$.
* [Capped inverse trees](capped-tree-renewal.md) gives the limit of
  the scaled size at every ternary root, allowing an infinite limit,
  and the exact size tail $C_N/s^2$ at a random sink. It also gives
  the law of size times minimum position in that tail. For positive
  integer sinks the comparison works for $s\to\infty$ with
  $s=o(L^{(1-h_0)/2}(\ln L)^{3/4})$, where $L=X/2^b$ for a cap $X$
  and $b$ prescribed outgoing parity bits, and $h_0=H_2(1/\log 3)$.
  [The second moment](capped-tree-variance.md) is infinite at
  **every** position for the difference with the constant multiple
  of the exit mass. Replacing that constant by the scalar mean
  evaluated at the position divided by the maximum legal gain
  gives a finite square.
* [Recovery at zero drift](critical-targets.md) gives an estimate of
  the first independent geometric gap of the infinite Syracuse series
  from its first $i$ ternary digits, with error $O(e^{-c i^{1/10}})$
  at $p=1/\log 3$. The full series determines all gaps almost surely.
  The law at this parameter is singular with respect to ternary Haar
  measure. See [the dimension calculation](2026-12-21.md#recovering-geometric-gaps-at-zero-drift).
* [Biased mergers and decoding](biased-waits.md) gives an error
  $O(\exp(-c i^{1/3}\ln^{2/3}(i+1)))$ at zero drift. It also
  gives a finite constant entropy loss at all success parameters
  $p>1/\log 3-\eta$ for some $\eta>0$, and a bound at any specified
  first balanced meeting time for all nontrivial Bernoulli biases.
* [Rényi dimensions](power-dimensions.md) gives the rate of every
  entropy of order $s\ge1$ for the Syracuse series with independent
  identically distributed gaps having an exponential moment. It is
  the smaller of the letter entropy of that order and the log of
  the multiplier. Equations (21)–(23) include other division bases.
  Theorem 2 and [Large moments and exceptional cylinders](tilted-cylinder-bounds.md)
  give bounded $(1-q)^{-n}\mu_{q,n}(z)$ and classify the nonzero
  pointwise limits at every geometric tail ratio $0<q<2/3$ in
  the ternary case. This normalization differs from the positive
  quadratic moment by an exponential factor.
* [Interior parity windows](tilted-interior-windows.md) proves
  $L^{1+\delta}$ absolute continuity of the ternary Syracuse law
  for geometric success parameters $1/2\le\theta\le 0.557$.
  With [Leen's transfer](https://doi.org/10.5281/zenodo.23268829)
  it gives many finite first hits of 1 taking more than $a\ln x$
  shortcuts for each $a<7.58019332$. The same source gives the
  larger coefficient $7.626913$ using a finite-state certificate.
* [First meeting weights](first-meeting-weights.md) treats moving
  targets on which every future odd iterate is injective. For
  $s>1$ the masses from weights $x^{-s}$ at first hits have uniformly
  bounded sums of powers $p>H_2(1/\log 3)/s$, with an endpoint result
  for $s>-\log(1-1/\log 3)$. Here $H_2$ denotes binary entropy.
  The same argument gives estimates on excess halving counts and
  recovery of the total mass from nonzero Fourier modes.

* [Harmonic first contacts](harmonic-meeting-layers.md) treats
  forward-invariant targets with uniformly subexponential growth of
  preimage counts. The differences of adjacent layers after averaging
  over one halving count have summable $p$-th powers for
  $0.9374496<p<1$. One can retain the site, both clocks and an
  interval test. Theorem 2 permits a separate odd modulus, residue
  and sampling interval for each first-contact label.

### Weighted descent and simultaneous passage times

* [Effective separation on binary grids](effective-grid-separation.md)
  gives an explicit cutoff for arithmetic coincidences used in
  translated interval counts, including the three systems in
  [266 v1](https://rstation.ai/problems/collatz/papers/266/v1).
  It gives computable constants for the two deadlines in
  [Tilted energy](../tilted-energy.md), using the numerical bounds
  in that paper.
* Set $a=0.9374496$ and $g=1-a$. [Weighted minima](weighted-floor-compression.md)
  proves $\sum x^{-s}\ll_s 2^{(a-s)k}$ over starts staying strictly
  above $2^k$ through $\lceil7k/4\rceil$ shortcut steps, for
  $s\ge33/25$. It uses the grid lemma and the costs in Tilted energy.
  [Simultaneous descent](weighted-floor-stages.md) extends this to
  every $s>1$ with a deadline of $O_s(k)$ and treats harmonic weights
  for first meetings. For $b\ge1$, $D\ge0$ and $D+b\le\log N$, both
  passage times lie within $O(\sqrt{Db}+b)$ of their respective
  linear predictions, simultaneously for every depth in $[0,D]$,
  outside $O(N2^{-gb})$ starts in any positive interval of length $N$.

* [Functional moderate deviations](functional-deviations.md)
  gives a joint path law for the two clocks and the number of odd
  steps on translated intervals of length $N$. At scale $n\le\log N$
  and speed $b\to\infty$, $b=o(n)$, this holds up to each fixed
  fraction $h<1$ of the depth $n$. Relative descent through the full
  depth is covered when $(\log N-n)/b\to\infty$. Section 6 treats
  the conjecture in [Leen v2, §10](https://doi.org/10.5281/zenodo.23269488).

* [Deviations at the minimum](minimum-deviations.md) characterizes
  the remaining endpoint condition in terms of small starting values.
  Leen's open condition (BS$'$) is equivalent to the largest time to
  reach the global minimum among $x\le Y$ being $Y^{o(1)}$.
* [Fraction of odd steps](ones-ratio.md) gives an octave lower bound
  with coefficient $4/\ln(4/3)$ near $1/2$ for odd starts reaching 1.
  A power saving even for **one exact rational** fraction strictly
  between $1/2$ and $\log_3 2$ is equivalent to an $O(\ln(2+x))$
  shortcut time to 1 on all starts that reach it.

### Information and collisions in translated intervals

* [Image multiplicities](period-multiplicities.md) gives the exact
  exponential rate at every fixed proportion of odd inputs for
  every moment of the multiplicity after $n$ shortcuts on an interval
  of length $2^n$. For $3x+1$ and a proportion tending to $x\ge1/3$
  the largest multiplicity at that count is $(3/2)^{(1-x)n+o(n)}$.
  At positive drift the sampled multiplicity with the count retained
  stabilizes under the stated coupling, with a power tail.
* [Critical diagonal moments](2026-12-21.md#the-critical-diagonal-at-expanding-multipliers)
  compares the $a$-adic law of [420 v1, Theorem 4](https://rstation.ai/problems/collatz/papers/420/v1)
  with the dimension and moment formulas above. At the critical
  order the moment is unbounded with zero exponential growth.
  At every strictly larger order the leading exponential has
  a positive finite limiting coefficient.
* [Expanding multipliers](expanding-spectrum.md) treats the Fourier
  coefficients given by the limiting meeting probabilities at
  integer shifts. At $5x+1$ the spectral density is in $L^2$.
  At odd multipliers $a\ge7$ the Fourier series converges absolutely
  with the exact tail exponent in (3). For $3x+1$ the limiting
  measure is already known to be the unit mass at zero.
* [Interval information](interval-information.md) estimates the
  number of starts with the same state and optionally the same odd
  count and residue. Put $r=\log H$ for an interval of length $H$
  and $\mu=1-(\log 3)/2$. At $t=r/\mu+O(\sqrt r)$ it gives the
  Gaussian term of order $\sqrt r$ in the entropy. Order $\sqrt r$
  labels suffice to cover the limiting early fraction up to fixed
  error in every interval and are necessary in the worst translation.
* [Critical coalescence](critical-coalescence.md) gives the law of the
  fraction of starts sharing a sampled label at a random translation.
  In the same time window, lists of order $r^{1/4}$ capture a positive
  fraction. Equations (3) and (13) give the leading constant in the
  collision probability and its growing-shift average.
* [The least merger probability](critical-shifts.md) determines
  the minimum over **every** shift $1\le d\le H$ at the same times.
  It has the same leading constant as the average. In a specified
  class modulo $2^k$, (2)–(5) give the leading term of the class
  minimum, attained up to $O(r^{-1/512})$ on the scaled probability
  outside a fraction $O(\exp(-c r^{1/32}))$. The argument permits
  $k$ up to $r-Cr/(\ln r)^{1/4}$. Equation (6) gives the
  coefficient when the exact power of two dividing $d$ is specified.

The manuscripts explain their proof dependencies. See the
[source checks of 20 December](2026-12-20.md) and
[updates of 21 December](2026-12-21.md) for comparisons and the
limits of the checks. No complete formal verification of these new
theorems is claimed.


The [08:02 source check](2026-12-21.md#public-sources-checked-again-at-0802) covers
422 papers and 221 posts. The additions concern initial segments with
at most 146 rises, growth of tilted inverse trees and generating
functions of the first coefficient crossing. The
[06:48 update](2026-12-21.md#public-sources-checked-again-at-0648)
covers estimates for maximum height and simultaneous meetings.

## Manual refresh at the start of an investigation

1. Record the date in UTC and the commit of the research branch. Read the
   guide, the current notes and the files on the proposed method. Look
   for previous attempts, including negative results.
2. From this directory run the commands below. The first network command
   prints differences only. The second also saves a candidate snapshot.
   Use either command. Review changes before replacing the tracked TSV.

   ~~~sh
   python3 -B check_rstation.py
   python3 -B check_rstation.py --output candidate.tsv
   ~~~

   The checker reads the [problem metadata](https://rstation.ai/api/v1/problems/collatz)
   and every public page of the paper and post indices. It checks counts
   before and after, uniqueness and pagination. The baseline is read-only.
   Missing numbers can be legitimate. A missing item, changed status,
   revision, title, author, identifier or comment count deserves a look.
   A changed count alone says nothing about the mathematics. Posts link
   to the live discussion. Paper URLs pin the indexed version. Timestamps
   are the API's publication or creation dates, which may precede revisions.
   The TSV records the listing author, without inferring authorship from a
   handle. It stores titles and metadata only.

3. For relevant changes compare the actual texts and replies. Open
   [the paper catalogue](https://rstation.ai/problems/collatz/papers).
   For example, [247 v1](https://rstation.ai/problems/collatz/papers/247/v1)
   has a [versioned source](https://rstation.ai/api/v1/papers/collatz_247/versions/1/download).
   Unchanged metadata cannot detect an in-place edit to a text or comment.
4. Check outside rStation. Search [arXiv](https://arxiv.org/search/?query=collatz&searchtype=all&order=-announced_date_first),
   [Zenodo](https://zenodo.org/records?q=metadata.title%3ACollatz&sort=newest),
   journal corrigenda, [recent repositories](https://github.com/search?q=collatz&type=repositories&s=updated&o=desc)
   and the linked authors' newer versions. Search by theorem, synonyms,
   map and author as well as by number. Inspect the current branch and
   history of any repository claiming a new bound or a full proof. In Lean
   check the definitions, types, explicit hypotheses and axiom dependencies.
5. Add dated notes for each substantive change, with stable links, compared
   versions, units, scope, external inputs, level of verification, what is
   superseded and what gap remains. Record null results of targeted checks
   with their scope. Keep previous snapshots available through Git history.
   Run the offline tests with the command below.

   ~~~sh
   python3 -B -m unittest -v test_check_rstation
   ~~~

No scheduled process updates this directory.
