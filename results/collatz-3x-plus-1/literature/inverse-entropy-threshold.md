# The entropy threshold for inverse Collatz paths from every unit

21 December 2026 · Research manuscript

Let $T$ divide even integers by two and take odd integers to $(3x+1)/2$.
Write $C$ for the ordinary map with odd step $3x+1$.
With natural logarithms put
$$
 H(p)=-p\ln p-(1-p)\ln(1-p),\qquad
 H(p_*)=p_*\ln3,\qquad 0<p_*<1 .
$$
The optimal inverse odd frequency of [Leen, Theorem D](https://doi.org/10.5281/zenodo.23268829)
is $p_*=0.6090897679\ldots$. From **every** ternary unit an infinite
inverse path attains this frequency. The upper bound for all paths is
an almost-everywhere assertion.

For every sufficiently large $X$ there are odd positive starts in
$[X,2X)$ reaching 1 for the first time after at least
$(41.677647\ldots-o(1))\ln X$ shortcut steps, or
$(67.063076\ldots-o(1))\ln X$ ordinary steps. The two statements hold
on the same starts. At every strictly smaller pair of coefficients one
can require a positive power of $X$ such starts, with one common pair of
clocks. The first coefficient is the Lagarias–Weiss model prediction
for the limsup. We prove the lower inequality for the actual map.
An upper bound at this value, convergence of all positive orbits and
exclusion of additional cycles remain open.

We also obtain the growth base $(3+\sqrt{21})/6$ for
[OEIS A005186](https://oeis.org/A005186), the minimum exponential
rate of the tilted Syracuse cylinder density at every tilt, and a
deterministic lower bound on the slowest contraction in every interval
of consecutive integers.

## 1. The word theorem

Write $U=\mathbb Z_3^\times$, $U_i=i+3\mathbb Z_3$ for $i=1,2$ and
$h,h_i$ for normalized Haar probabilities on these sets. A letter
$g\ge1$ sends a unit $z$ to $I_g(z)=(2^gz-1)/3$. A word $w$ is
legal if all states, including the last, are units. For a word of
$n$ letters write
$$
 L_j=\sum_{i=1}^j g_i,\quad L=L_n,\qquad
 B_w=\sum_{j=1}^n3^{j-1}2^{-L_j},\qquad c_w=2^L B_w,\qquad
 I_w(z)=2^L3^{-n}(z-B_w).                                      \tag{1}
$$
Here $I_w$ applies the letters in the indicated order. To require
integrality only, the test is $z=B_w\bmod3^n$. This already forces
all intermediate states to be units, since $2^g z'=1+3z''$.
To require a specified final unit digit $i$, the test becomes
$z=B_w+3^n2^{-L}i\bmod3^{n+1}$. In particular each word is legal
on a set of $h$-measure exactly $3^{-n}$.

Write $\mathcal H(v)=-\sum_g v_g\ln v_g$ for the entropy of a
probability on positive integers.

**Theorem 1.** Suppose $\mathcal H(v)\ge\ln3$ is finite. Let
$f_1,\ldots,f_j$ be any fixed finite list of $v$-integrable,
real-valued functions of a letter. Given $\epsilon>0$, there exist
finite $R,n_0$ such that from **each** $z\in U$, at **each**
$n\ge n_0$, at least
$$
                     \exp\{n(\mathcal H(v)-\ln3-\epsilon)\}       \tag{2}
$$
distinct legal words with letters at most $R$ satisfy, for every $f$
on the list,
$$
       \max_{0\le l\le n}\left|
             \sum_{i=1}^l (f(g_i)-v(f))\right|\le\epsilon n .     \tag{3}
$$
The cap and the threshold may depend on the law, list and tolerance.
In particular if the right side of (2) is less than one, the assertion
still supplies a word.

For an interpretation, the law on gaps of mean $1/p$ with largest
entropy is geometric, of entropy $H(p)/p$. It gives a positive exponent
in (2) exactly for $0<p<p_*$. The loss of $\ln3$ is necessary for
the uniform assertion. For example for any prescribed total $L=t$
the $h$-average of the legal count is $3^{-n}\binom{t-1}{n-1}$.
We will treat exact totals below.

### Inputs and the change in the counting argument

The method begins with the adaptive rectangles of
[singletaps, *Uniform growth of Collatz inverse trees*, §§3–7](https://github.com/singletaps/collatz-inverse-tree-growth/blob/abebb367e66a9bc160b644778bf053689e194212/paper/Uniform-growth.tex)
([v1](https://doi.org/10.5281/zenodo.25312361)).
That argument uses **two** independent supplies of words to cover a
prescribed target. Each supply has to pay for all the ternary digits.
Here the rows are the putative exceptional **targets themselves**.
In a final rectangle the whole row set has size at most one.
This leaves one supply of words to pay once for the ternary digits.
The argument first gives a statement for most roots.

For the passage to all roots we use the local stationary law theorem
and the cylinder regeneration in [Weaver, 127 v1, Theorem 5 and (54)](https://rstation.ai/problems/collatz/papers/127/v1).
We average a random plan over its time positions, preserving its
one-letter averages and retaining at least its entropy per letter.
We mix measures on edges before forming the new transition law. This
allows the stationary theorem to apply to the actual process from an
arbitrary fixed root.

We include proofs of the estimates used from these works. Appendix A
also uses the conditional entropy argument of
[Rényi dimensions, §§2–4](power-dimensions.md). No computation of a
window policy or absolute continuity of a tilted law is required.

## 2. A rectangle estimate and a set of roots

We record the two ingredients of the rectangular construction.
All sets in its finite part carry counting measure.

**Scheduled words.** A schedule specifies, at each of $r$ positions,
a set of $N>3^d$ distinct positive words of length $d$. Within one
position they have the same total, bounded by a fixed $K$. The
sets and totals can change with position. Uniformly in the schedule
and the residue $z$,
$$
          \#\{w:B_w=z\bmod3^{dr}\}\le N^r3^{-dr}\exp(o(r)).       \tag{4}
$$
Here $w$ ranges over concatenations. This is [singletaps, (11)](https://github.com/singletaps/collatz-inverse-tree-growth/blob/abebb367e66a9bc160b644778bf053689e194212/paper/Uniform-growth.tex).
A proof is in Appendix A. Uniformity is important even for the
schedules with many expensive corrections.

**Adaptive rectangles.** Given a rectangle with $S$ pairs, partition
its rows and columns separately by $M\ge2$ labels. Let $S_{ij}$ be
the child sizes. Repeat in each nonempty child for $r$ rounds in total.
Write $J_V$ for the number of unequal labels on a path to a leaf $V$.
Fix an integer $E\ge1$ and set $R_0=(8M)^E$, $P=2R_0^2$.
If every leaf satisfies
$$
            S_V^{P-1}\le 2^r(S/M^{2r})^{P-1},                   \tag{5}
$$
then at least $S/(2(4M)^r)$ pairs have $EJ_V\le r$.

Here and below $S$ in (5) is the initial size. For the proof, within
one rectangle let $u_i,v_i$ be the row and column proportions multiplied
by $M$. Both vectors sum to $M$. Put $b=1/(2R_0)$. If any coordinate
exceeds $1+b$, its $P$-th power is at least $R_0$, and the sum of the
other vector's $P$-th powers is at least $M$. Otherwise summing
$(1+b-u_i)(1+b-v_i)\ge0$ gives $\sum u_iv_i\ge M(1-b^2)$.
Then $\sum (u_iv_i)^P\ge M(1-Pb^2)=M/2$. In either case
$$
             M S^P\le 2M^{2P}\sum_{i,j}R_0^{-1_{i\ne j}}S_{ij}^P
$$
at that rectangle. Iterate and apply (5) to obtain
$S\le(4M)^r\sum_V R_0^{-J_V}S_V$. The contribution of $EJ_V>r$
to the right hand side is at most $2^{-r} S$, proving the assertion.
This is the power inequality of singletaps, (13)–(15).

### 2.1. Words on the columns

Fix a finite rational probability $v$ with $\mathcal H(v)>\ln3$.
Take a sufficiently large multiple $a$ of its denominator. Let
$\mathcal A$ consist of all length-$a$ words with exactly $av_g$
letters $g$, and write $b_0=a\sum g v_g$ for their common total.
Now
$$
 d=a+2,\qquad M=3^d,\qquad
 N=|\mathcal A|=\exp(a\mathcal H(v)+O_v(\ln a))>M.                \tag{6}
$$
We use an integer $E$ divisible by $2M$ and at least $2M$.
It may be arbitrarily large, fixed before taking $r$ large.

Rows will be a set $\mathcal B$ of residues $z\equiv1\bmod3$
modulo $3^{dr+1}$, chosen as ordinary representatives. Columns are
$\mathcal A^r$. For $0\le u<M$, a single group at column letter $X$
is the following concatenation.
$$
 P_u(X)=(2+2u,\ 2+2M1_{u\ne0}-2u,\ X),\qquad
 L(P_u)=b_0+4+2M1_{u\ne0}.                                      \tag{7}
$$
We use $2M$ in the letters even when the penalty parameter $E$
is larger. This keeps the largest correction letter independent
of the allowed fraction of corrections.

A completed prefix $w$ of $n$ letters must leave the state in $U_1$.
Write
$$
          D_z(w)=2^{L(w)}z-c_w-3^n,\qquad
          q_z(w)=D_z(w)/3^{n+1}.
$$
The condition is exactly integrality of $q_z(w)$. It holds initially.
By $c_{wP}=2^{L(P)}c_w+3^n c_P$ the test for the next group is
$$
        2^{L(P)}q_z(w)+D_1(P)/3=0\pmod M .                       \tag{8}
$$
The first letter of (7) is even, so the displayed quotient is integral.
Put $s(z,\mathrm{column})$ equal to the left side for the ordinary
choice $u=0$. Since $2^{2M}=1\bmod 3^{d+1}$ and
$$
        c_{P_u(X)}=2^{b_0}(2^{2+2M1_{u\ne0}-2u}+3)+9c_X ,
$$
the adjustment to that left side is
$-2^{b_0+2}(4^{-u}-1)/3\bmod M$. The quotient is taken using one
extra ternary digit. The order of 4 modulo $3^{d+1}$ is $3^d$
by $v_3(4^{3^j}-1)=j+1$, obtained by cubing. Thus the adjustment is
a permutation of all $M$ residues, zero just for $u=0$.
There is a unique repair, depending only on $s$.

At any rectangle with fixed past choices of $u$, all previous
totals are fixed. The expression $q_z(w)$ is a sum of a row term
and a column term after division. More precisely its four-corner
difference vanishes before division and all four numerators are
divisible by $3^{n+1}$. The same four-corner identity therefore holds
for $s$ modulo $M$. With a reference row $z_0$ and column $Y_0$
give row $z$ the label $s(z,Y_0)$ and column $Y$ the label
$s(z_0,Y_0)-s(z_0,Y)$. Their difference is $s(z,Y)$.
Each child has a common repair, and precisely unequal labels need
a nonzero repair. This constructs all $r$ rounds.

### 2.2. One row in a leaf

Fix a column of a nonempty leaf. The repairs are fixed on that leaf,
so its entire word $w$ is fixed. The last state is in $U_1$. Thus
$$
                z=2^{-L(w)}(c_w+3^{dr})\pmod{3^{dr+1}}.          \tag{9}
$$
This gives **at most one row**. Conversely, fixing the row and the
schedule of repairs, there are $N$ possible groups of the same total
per position. All columns in that leaf have $B_w=z\bmod3^{dr}$.
Apply (4) with $K=b_0+4+2M$. There are at most
$N^rM^{-r}\exp(o(r))$ columns, uniformly over the leaves.

In particular if $|\mathcal B|\ge M^r e^{-\delta r}$, then
$$
             S_V\le \frac{S}{M^{2r}}\exp(\delta r+o(r)),
                    \qquad S=|\mathcal B|N^r .
$$
Choose $\delta>0$ so that $(P-1)\delta<\ln2$. For all sufficiently
large $r$ this proves (5). Some row of $\mathcal B$ has at least
$N^r/(2(4M)^r)$ columns with $EJ_V\le r$. They yield different words
from that row, since deleting the reserved positions recovers the column.

Take for $\mathcal B$ all rows with fewer such words. We have proved
that apart from a set of $h_1$-probability less than $e^{-\delta r}$,
each root admits at least
$$
     \frac12\left(\frac{N}{4M}\right)^r
        \quad\text{words of length }m=dr\text{ ending in }U_1,    \tag{10}
$$
with at most $r/E$ corrected groups. All conclusions are constant on
the source cells modulo $3^{m+1}$. The exponent $\delta$ can be very
small. Only its positivity at fixed parameters is used.

For any fixed test $f$, put
$F_a=\max_{1\le g\le \max(2M,\max\operatorname{supp}v)}|f(g)|$. The average over any word in (10) differs from $v(f)$ by
at most
$$
             \frac{2|v(f)|+2|f(2)|}{d}+\frac{4F_a}{dE}.           \tag{11}
$$
First choose $a$ large, then $E$ large in terms of $a$ and the finite
list. The log count divided by $m$ is at least
$\mathcal H(v)-\ln3-o_{a\to\infty}(1)-(\ln2)/m$.

## 3. From an exceptional set to every starting state

We give the conversion in detail. For an integer cap $R\ge6$, let
$\pi(g\mid x)$ be a probability on the legal letters at most $R$,
strictly positive on all of them, depending on $x\bmod3^W$ for a fixed
$W\ge2$. Let $P_\pi$ be the kernel applying $I_g$ with these probabilities.
We use the following result of Weaver.

**Local stationary law.** There is just one stationary probability
$\mu_\pi$ on $U$. It is positive on every nonempty open set and has
constant density on cells of precision $W-1$. For every continuous
$\phi$,
$$
       \frac1n\sum_{i=0}^{n-1}P_\pi^i\phi(x)\longrightarrow
                   \int\phi\,d\mu_\pi\quad\text{uniformly in }x . \tag{12}
$$
See [127 v1, §§2–9, Theorem 5](https://rstation.ai/problems/collatz/papers/127/v1)
and Appendix B below. In particular (12) applies to functions of the
state averaged over the outgoing label. It is a statement about the
actual root. A Markov assumption on the projection of a fixed-root
process to a finite window would be unjustified.

### 3.1. Stationary edge measures

Start a length-$m$ plan with $X_0\sim h_1$. On every good cell
choose uniformly from the words supplied in (10), using the same
law throughout that cell. On any remaining cell use a single legal
word ending in $U_1$ with all letters at most six. Indeed 2 generates
the units modulo 9, so from any unit there is a $1\le g\le6$ with
$2^gx=4\bmod9$. Repeat this rule. The plan is determined probabilistically
by $X_0\bmod3^{m+1}$.

Write $G_i$ for its $i$-th letter, $X_i=I_{G_i}(X_{i-1})$.
Conditioned on the initial cell and the chosen word, $X_j$ is Haar
on one cell of precision $m+1-j$ by (1). In particular
$X_m\sim h_1$ exactly. Define the measure on state and outgoing letter
$$
          \Gamma=\frac1m\sum_{j=0}^{m-1}\mathcal L(X_j,G_{j+1}).
                                                                    \tag{13}
$$
It has the same incoming and outgoing state marginals by telescoping.
For each label its density is constant on precision-$(m+1)$ cells.
Writing $\mathcal E$ for the conditional label entropy given the
state under an edge measure, concavity and then conditioning give
$$
 \begin{aligned}
 \mathcal E(\Gamma)
 &\ge \frac1m\sum_{j=0}^{m-1}H(G_{j+1}\mid X_j)\\
 &\ge \frac1m H(G_1,\ldots,G_m\mid X_0)\\
 &\ge (1-e^{-\delta r})
        \frac{r\ln(N/(4M))-\ln2}{dr}.                            \tag{14}
 \end{aligned}
$$
For the middle line $X_j$ is determined by $X_0$ and the preceding
letters. The test averages under $\Gamma$ satisfy (11) with the
additional error $2F_a e^{-\delta r}$.

Choose $R=\max(6,2M,\max\operatorname{supp}v)$ and let $\Gamma_0$
be the stationary edge measure of the rule choosing uniformly from
all legal letters at most $R$. It exists and is everywhere positive
on legal cells by (12). For $0<\eta<1$ use
$\Gamma'=(1-\eta)\Gamma+\eta\Gamma_0$. Its two state marginals still
agree. Divide the edge masses on each precision-$(m+1)$ cell by its
positive source mass to define $\pi$. Then $\Gamma'$ is its stationary
edge law, using uniqueness in (12). Its entropy is at least
$(1-\eta)\mathcal E(\Gamma)$ and the additional change in each test
average is at most $2\eta F_a$. Mixing transition rules directly would
not give these identities.

Consequently for any tolerance $\xi>0$ we may choose $a,E,r$ in
that order, then $\eta>0$ small, to get a single positive finite rule
with
$$
         \mathcal E(\Gamma')\ge \mathcal H(v)-\ln3-\xi,\qquad
         |\Gamma'(f)-v(f)|<\xi                                  \tag{15}
$$
for every test on the list. In (15), $\Gamma'(f)$ integrates the
function of the letter.

### 3.2. Words from the supplied root

Run this fixed rule from $x$. For any bounded continuous edge test
$F$, center it at $\Gamma'(F)$. By (12) the expected sum of a block
of length $b$ is $o(b)$ uniformly in the state at its start. Fix $b$
large enough to make this bound at most $\xi b$. Subtract each
successive block's conditional mean. The differences are bounded
martingale differences, of modulus at most $2b\|F\|_\infty$ for the
centered test. The maximal $L^2$ inequality, including a last partial
block separately, gives
$$
 \Pr_x\left(\max_{l\le n}
       \left|\sum_{i=1}^l(F(X_{i-1},G_i)-\Gamma'(F))\right|
                         >2\xi n\right)=o(1)                      \tag{16}
$$
uniformly in $x$. Use this for the given tests and for
$-\ln\pi(g\mid x)$, assigning zero to illegal pairs. The latter
function is bounded for this fixed rule and has mean
$\mathcal E(\Gamma')$. Words satisfying the tests have combined
probability at least $1/2$ for all large $n$ and each of them has
probability at most $\exp[-n(\mathcal E(\Gamma')-2\xi)]$.
This proves (2)–(3) by taking $\xi$ small.

For general $v$, first approximate by a finite rational probability
of entropy strictly greater than $\ln3$, keeping the entropy and all
test means arbitrarily close. At equality first mix in an arbitrarily
small positive fraction of a uniform law on four letters. Concavity
gives the strict gap, and the entropy change is bounded above by
the mixing entropy plus the weighted changes. Truncation with
renormalization and rational approximation then suffice. This
finishes the proof of Theorem 1.

## 4. Exact clocks and small real offsets

Put $\gamma=\log_2 3$, $b(p)=H(p)-p\ln3$, $a(p)=\ln2-p\ln3$.
The ratio $H(p)/p$ decreases strictly from infinity to zero. We have
$1/2<p_*<1/\gamma$, as follows also from $H(1/\gamma)<\ln2$.
In particular $b(p)>0$ and $a(p)>0$ for $0<p<p_*$.

**Theorem 2.** Let $t\to\infty$, $n/t\to p$ with $0<p<p_*$,
and let $h_t\ge0$ be integers with $3^{h_t}=o(t)$. From every unit
$z$, even if varying with $t$, there are at least
$$
                      \exp(t b(p)-o(t))                         \tag{17}
$$
legal words of $n$ letters and **exact** total $t$. One may prescribe
any final unit class modulo $3^{h_t}$ and require, simultaneously,
$$
         0<B_w\le e^{-s_t},\qquad
         \max_{j\le n}|L_j-jt/n|=o(t)                            \tag{18}
$$
for any given $0\le s_t=o(t)$. The first letter may be required to
exceed $s_t$ and avoid any one specified value. A nonunit terminal
class is allowed if only the last state is exempted from the unit
requirement. The exponential lower bound is optimal for the minimum
over roots, by Haar averaging without any of these restrictions.

**Proof.** For two letters of total $D$, taking the last to be $l$,
the terminal state from $y\in U$ is
$(2^Dy-2^l-3)/9$. To end in class $c\bmod3^h$, solve
$$
         2^l=2^D y-3-9c\pmod{3^{h+2}},\qquad
                        1\le l\le 2\cdot3^{h+1}.                 \tag{19}
$$
The right hand side is a unit, and 2 generates the units by the
order calculation of §2. For $D>2\cdot3^{h+1}$ both letters are
positive. The intermediate state is integral by reduction modulo
three, and is a unit by the second step. Use $h=\max(1,h_t)$ with
any consistent choice of the last digit if none was prescribed.
Compare the two-letter adjustment without a prescribed final digit in
[Weaver, 176 v1, §5.4](https://rstation.ai/problems/collatz/papers/176/v1).

Write $A=1/p$. Fix a small $\delta>0$ such that
$A-4\delta>1/p_*$. The first letter has size $\delta n+O(1)$,
chosen legal and avoiding the forbidden value by using at most two
periods modulo 6. For the next $n-3$ letters apply Theorem 1 from
the resulting state, with geometric law of mean $A-4\delta$,
test $g$ and tolerance less than $\delta/4$. Their total leaves
$D=3\delta n+O(\delta n/4)+o(n)$ for (19), so the adjustment is
available. During this middle part $L_j-\gamma j\ge\delta n/2$
for large $n$ by (3), and the same bound with $\delta n/3$ holds
through the last two letters. Thus $B_w\le n2^{-\delta n/3}/3$.
The maximum clock error in (18) is $O(\delta n)+o(n)$.
The middle words remain distinct. Their lower log count per letter
tends from below, as $\delta\downarrow0$ and the tolerance tends to
zero, to $H(p)/p-\ln3$. Choosing the parameters tending to zero
sufficiently slowly proves (17)–(18) uniformly in the root and
the prescribed class. Equivalently one may fix each tolerance before
taking the lower limit. The upper comparison for the minimum follows
from the mean in §1 and Stirling's formula. $\square$

One can prescribe more than the mean in this construction. For example
one may require the empirical frequencies of any fixed finite set of
gaps to converge to their geometric probabilities, by including their
indicators in (3).

### 4.1. Actual integer paths

For a positive integer $z$ coprime to three every integral inverse
step is positive and odd, since the numerator $2^g z-1$ is positive
and odd. Forward iteration from this predecessor takes one odd
shortcut and $g-1$ even shortcuts to reach $z$. The corresponding
ordinary segment takes one odd step and $g$ halvings. Consequently
the clocks of (17) at an odd target are $t$ and $t+n$ respectively.
The first hit is enforced by forbidding at most one initial inverse
letter. Indeed if an inverse path returns to its root then that root
is periodic and the portion up to its first return must be the
reverse of the primitive period by forward determinism. Its first
group through the first odd predecessor is fixed. This also works
at an even root on the shortcut clock, and at any even root on
the ordinary clock for paths of the indicated form. At 1 the
forbidden letter is 2.

At common time $t$ distinct words give distinct positive odd starts
by the forward parity sequence. At the ordinary clock with a fixed
number of odd steps the same injectivity follows either by the
ordinary sequence or by compression. If the target is even the
ordinary paths counted here end in a halving, which is a permissible
restriction for a lower bound. Formula (1) puts all these starts in
$$
          \left[(z-e^{-s_t})2^t3^{-n},\ z2^t3^{-n}\right).        \tag{20}
$$
Thus (17) includes a localization at the real upper endpoint.
The right hand side in (20) is a size, not another stopping time.

### 4.2. Slow terminating starts in every octave

Fix $z$ as above. For every large real $X$ put $K=\log_2(X/z)$.
Choose an integer $n$ within a fixed distance of $pK/(1-\gamma p)$
such that $t=\lceil K+\gamma n\rceil$ gives
$1/4\le t-K-\gamma n\le3/4$. This is possible because a fixed finite
initial segment of the irrational rotation by $\gamma$ is a
$1/8$-net of the circle, and every translate is such a net.
Here irrationality follows from the prime factorizations of 2 and 3.
Then $n/t\to p$, and (20) with $s_t\to\infty$ is inside $[X,2X)$.
For every $0<p<p_*$ this proves the following simultaneous assertions
for a common pair $(t,t+n)$ of first-hit clocks.
$$
 \begin{aligned}
 \#\{\text{odd unit starts supplied in }[X,2X)\}
       &\ge X^{b(p)/a(p)-o(1)},\\
 \frac{t}{\ln X}&\longrightarrow\frac1{a(p)},\qquad
 \frac{t+n}{\ln X}\longrightarrow\frac{1+p}{a(p)}.               \tag{21}
 \end{aligned}
$$
Here “unit” means prime to three. One may also impose the final
class of Theorem 2 on these starts. Taking $z=1$ and $p\uparrow p_*$
proves the two coefficient bounds in the introduction. For the model
comparison see [Leen, §1, after Table 1](https://doi.org/10.5281/zenodo.23268829)
and [Kontorovich–Lagarias, Theorem 4.1](https://arxiv.org/abs/0910.1944). More precisely,
the lower limit over $X$ of the maximum shortcut coefficient among
terminating odd starts in $[X,2X)$ is at least $1/a(p_*)$, and
likewise for the ordinary coefficient $(1+p_*)/a(p_*)$.
Both can be attained up to $o(1)$ in the same lower bound by a
diagonal choice or by the path construction below.

### 4.3. An infinite path at the endpoint

For every root there is a single infinite legal path with $L_n/n\to1/p_*$. To see this, apply Theorem 1 at the geometric law of parameter
$p_*$, test $g$, with tolerances $1/j$. Fix in advance lengths $l_j$
large enough for the theorem. Use successively words of length $l_j$
from the current state. Repeat a stage until the total length before
stage $j+1$ is at least $(j+1)l_{j+1}$, using at least one repetition
at every stage. The sum of completed-word errors divided by length
tends to zero by weighted averaging. By (3) the last incomplete-word
error divided by the elapsed length also tends to zero. Hence
the odd frequency along all physical times tends to $p_*$ by inversion
of the successive clocks.

For an odd positive unit root prepend a sufficiently large legal
inverse letter avoiding the cyclic choice, as specified below. Every
subsequent state $x_n$ has its first hit of the prescribed root at
the stated clocks, and
$$
                 \ln x_n=L_n\ln2-n\ln3+O(1).                     \tag{22}
$$
In fact for the tail path, $L_n/n\to1/p_*>\gamma$ makes the real
series for $B_\infty$ convergent. To ensure strict room uniformly,
one can choose a path from the outset as follows. Use the same
lengths and repetition counts for all starting states, with a fixed
number of repetitions at each stage. The convergence just proved is
uniform over the choices of those words. Thus $B_\infty$ for these
tails has a common finite bound, by eventual geometric domination.
Choose the prepended legal letter large enough that the new initial
state exceeds that bound by one. Formula (1) now gives (22), absorbing
the prepended step in the constant. In particular the path leaves
every bounded real interval in inverse time.

Conversely the $h$-probability of any legal $n$-letter word of total
at most $s$ is bounded, after union over words, by
$3^{-n}\binom{s}{n}$. For $s/n<1/p_*$ bounded away from $1/p_*$ this
is exponentially small, using $b(n/s)<0$ when $s\ge n$. An infinite inverse path
with finitely many odd letters has frequency zero. Otherwise its
upper frequency is the limsup taken at the odd letters.
Borel–Cantelli and a countable choice of bounds prove that
$h$-almost surely **all** paths have upper odd frequency at most $p_*$.
Thus the supremum of lower path frequencies is almost surely $p_*$
and is attained. This proves the equality asked about in
[Leen, §9](https://doi.org/10.5281/zenodo.23268829). It also gives
$$
 \lim_{n\to\infty}\ \max_{z\in U}\ C_n(z)/n=1/p_*,
       \qquad C_n(z)=\min\{L(w):w\text{ legal at }z,\ |w|=n\},   \tag{23}
$$
by the uniform upper estimate of Theorem 1. Hence
$\gamma_W\to p_*$ for the optimal finite window gains by
[127 v1, (51)](https://rstation.ai/problems/collatz/papers/127/v1).
No fixed window attaining this limit is asserted. See
[150 v2, (2)–(3)](https://rstation.ai/problems/collatz/papers/150/v2)
for strict gaps and [154 v2](https://rstation.ai/problems/collatz/papers/154/v2)
for the width-22 certificate.

## 5. The least density, including singular laws

Let $p=(p_g)_{g\ge1}$ be a strictly positive probability with an
exponential tail. For iid gaps of that law put
$$
 \mu_{p,n}=\mathcal L(B_w\bmod 3^n),\qquad
 W_{p,n}(z)=3^n\mu_{p,n}(z),\qquad
 V_{p,n}(z)=\sum_{\substack{|w|=n\\ w\ {\rm legal\ at}\ z}}
                           \prod_{i=1}^n(3p_{g_i}).                \tag{24}
$$
The first density permits a nonunit last state. It is the density
relative to Haar on $\mathbb Z_3$. Its mean on $U$ is $3/2$ for
$n\ge1$. The mean of $V_{p,n}$ on $U$ is 1. Write $D(v\Vert p)$
for relative entropy.

**Theorem 3.** For either $D_n=W_{p,n}$ or $D_n=V_{p,n}$,
$$
 \begin{aligned}
 \lim_{n\to\infty}\frac1n\ln\min_{z\in U}D_n(z)
 &=\lim_{n\to\infty}\frac1n\ln D_n(z)\quad (h\text{-a.e. }z)\\
 &=-J(p),\qquad
 J(p)=\inf_{\mathcal H(v)\ge\ln3}D(v\Vert p)\\
 &=\sup_{0<s\le1}\frac{(1-s)\ln3-\ln\sum_g p_g^s}{s}.             \tag{25}
 \end{aligned}
$$
The variational infimum can be taken over finite-entropy laws.
At level $n$ let $h_n$ be uniform on the units. Then
$D(h_n\Vert\mu_{p,n})/n\to J(p)$. At every negative order $s$
the Rényi entropy computed on the support satisfies
$$
 \lim_{n\to\infty}\frac{\ln\sum_{z\ {\rm unit}\bmod3^n}
                          \mu_{p,n}(z)^s}{n(1-s)}
               =\ln3-\frac{s}{1-s}J(p).                          \tag{26}
$$

**Proof.** Any $v$ of finite divergence has finite mean by the
exponential moment of $p$ and the entropy inequality applied to
$\min(g,K)$, then finite entropy by comparison with a geometric law.
Use Theorem 1 with test $\ln p_g$ for such $v$ in the infimum.
Counting the words and their weights gives, uniformly in the root,
$$
   \liminf_n \frac1n\ln\min_U V_{p,n}
             \ \ge\ \mathcal H(v)+\sum_g v_g\ln p_g=-D(v\Vert p).
$$
Also $V_{p,n}\le W_{p,n}$. For $0<s\le1$, the power of a sum of
nonnegative terms is at most the sum of the powers. Each integrality
test has $h$-probability $(3/2)3^{-n}$, so
$$
           \int_U W_{p,n}^s\,dh\le
           \tfrac32\left(3^{s-1}\sum_g p_g^s\right)^n .           \tag{27}
$$
Markov and Borel–Cantelli give the almost sure upper bound at any
fixed $s$, and hence at the supremum by a countable approximation.

To see duality, put $v_s(g)=p_g^s/\sum p_i^s$. For a law in the
infimum, $D(v\Vert v_s)\ge0$ gives
$s D(v\Vert p)\ge(1-s)\mathcal H(v)-\ln\sum p_i^s$.
If $\mathcal H(p)\ge\ln3$, take $s=1,v=p$. Otherwise the entropy of
$v_s$ is continuous for $s>0$, with derivative
$-s\operatorname{Var}_{v_s}(\ln p_g)<0$. It tends to infinity as
$s\downarrow0$ since the largest atom tends to zero. Thus for some
$s\in(0,1)$ we can take $v=v_s$ with $\mathcal H(v_s)=\ln3$ and
both inequalities are equalities.

For the reverse divergence use dominated convergence. The log
densities divided by $n$ are bounded above by $\ln3$ and below by
$\ln(3\min_{g\le6}p_g)$ using one legal path. For (26) use the
uniform lower bound on the masses to upper bound the negative powers,
and the matching upper bound on a set of $h$-measure tending to one
to lower bound their sum. $\square$

### 5.1. Geometric laws

For $p_g=\theta(1-\theta)^{g-1}$, write $J_\theta=J(p)$.
Formula (25) gives
$$
 J_\theta=\begin{cases}
    0 & 0<\theta\le p_*,\\
    \displaystyle\frac{p_*\ln(p_*/\theta)
      +(1-p_*)\ln((1-p_*)/(1-\theta))}{p_*}
           &p_*<\theta<1 .
 \end{cases}                                                     \tag{28}
$$
Indeed the optimizer in the second case is geometric of parameter
$p_*$. At the critical tilt the normalized reverse divergence is
zero even though the law is singular
([135 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/135/v1)).
Full Shannon dimension alone controls the divergence in the other
direction. The support restriction in (26) is essential. Compare
[First entrance, Theorem 2, (6)](tilted-entrance-moments.md) for positive
orders below one at the entrance tilts.

The matching maximum exponent is
$$
         \lim_n\frac1n\ln\max_U W_{p,n}
                       =\max(0,\ln(3\theta)),                    \tag{29}
$$
by [Rényi dimensions, Theorem 1](power-dimensions.md), also proved
for this case in Appendix A. The exponent is the same for $V$, since
its mean is one and the all-ones path is legal at $-1$.
Consequently for $0<\theta\le1/3$ the local dimension is 1 at
**every** unit, with convergence uniform in the center. For all
$\theta$ the almost sure local dimension at a Haar-typical unit
is $1+J_\theta/\ln3$. These assertions do not imply uniform bounds
on the densities themselves. In particular the boundedness of the
neutral spike at $-1$ is a separate question.

For the quadratic entrance tilt of
[176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1),
the gap probabilities are $3\cdot4^{-g}$. This is $\theta=3/4$,
so the least **$3^n$-normalized** mass has rate $-J_{3/4}$.
It is different from the success parameter $1/4$ used for
unweighted shortcut trees. If one changes the density normalization
from $3^n$ to $2^n$, the log rate changes by $\ln(2/3)$.
The least-mass estimate makes no assertion that the weighted
reciprocal moment at the least positive odd representatives tends
to zero.

## 6. Prescribed clocks, tilted tree growth and A005186

For $t$ shortcut steps with $n$ odd inverse steps let $C_{t,n}(z)$
be the number of inverse paths from $z$, using any number of doublings
at the very end. Every word of $n$ letters and total $L\le t$ is
completed by $t-L$ doublings. We may count all leaves or just the
unit leaves. The upper bound below uses all leaves. The lower bound
works even with a last inverse odd step (no final doublings), a
prescribed final unit digit and the restrictions in Theorem 2.

For $n/t\to p$ with $0<p<p_*$,
$$
         \lim_{t\to\infty}\frac1t\ln\min_{z\in U} C_{t,n}(z)
                          =b(p).                                \tag{30}
$$
The same limit holds for $h$-almost every $z$. The lower bound
is (17), the upper by averaging, since the number of candidate
paths is $\binom{t}{n}$ and the integral test costs at most
$(3/2)3^{-n}$. For the typical upper bound use Markov and
Borel–Cantelli, even simultaneously in $n\le t$ at an arbitrary
fixed exponential tolerance. For $p>p_*$ there are almost surely
eventually no such paths. At $n=p_*t+O(1)$ the mean tends to zero,
so the minimum then vanishes.

For $0<p\le1/3$, (30) holds uniformly in all roots. Indeed every
candidate path with $n$ letters and $L\le t$ costs at least
$(3p)^n(1-p)^{t-n}$ in $W_{p,n}$, with the subscript $p$ now
denoting a geometric parameter. Equation (29) gives the upper bound.
For the unrestricted or unit-leaf count with final doublings allowed
the maximum at larger slopes is exactly described on the exponential
scale.
$$
    \lim_{t\to\infty}\frac1t\ln\max_{z\in U} C_{t,n}(z)
       =\begin{cases}
                b(p) &0<p\le1/3,\\
                (1-p)\ln(3/2)&1/3<p\le1 .
        \end{cases}                                               \tag{31}
$$
Here $0\le n\le t$. Use the tilt $1/3$ in the upper bound.
For the second lower bound start at $-1$ and use $j$ initial gaps
equal to one, returning to $-1$. Choose $j$ so that
$(n-j)/(t-j)\to1/3$ for $p<1$, for instance the nearest integer
to $(3n-t)/2$. Use (17) on the remaining part and
$b(1/3)=(2/3)\ln(3/2)$. For $p=1$ one path suffices. This maximum
argument permits signed roots. Each finite test of integrality and
unit membership can equally be implemented on a positive representative
of the same high ternary precision. Formula (31) alone does not give
an exponential lower bound of that size at one fixed positive integer.

### 6.1. The two physical depths

Let $\beta=0$ for the shortcut clock and $\beta=1$ for the ordinary
clock at an odd root. An inverse odd group costs $g+\beta$ steps.
For ordinary time this is $g$ doublings followed by the odd predecessor
$(2^g z-1)/3$. Thus the path with final doublings has total cost
$d=t+\beta n$. Write $F_d(z;y)$ for the sum of $y^n$ over the
paths at this depth, for $y>0$. For formal ternary roots the ordinary
convention is an odd initial tag. At even integer targets on the
ordinary clock one may first have a group with zero doublings.
That case is addressed below.

Let $q\in(0,1)$ be the unique solution of
$$
            y q^{1+\beta}=3(1-q),\qquad \theta=1-q .             \tag{32}
$$
With this parameter the word weight in (24) is exactly
$y^n q^{L+\beta n}$. This is the coefficient calculation of
[422 v1, (1)](https://rstation.ai/problems/collatz/papers/422/v1).
If $\theta\le1/3$, for every unit root,
$$
                  q^d F_d(z;y)\le\sum_{n=0}^d W_{\theta,n}(z)
                                  \le \exp(o(d)),                \tag{33}
$$
where $W_{\theta,0}=1$. Take $n$ nearest to
$d\theta/(1+\beta\theta)$, $t=d-\beta n$ in (17).
Then $(b(\theta)+\theta\ln y)/(1+\beta\theta)=-\ln q$,
so $F_d(z;y)=q^{-d}\exp(o(d))$ uniformly. This applies to
both leaf conventions, including first hits for positive integer
roots, since the lower bound may avoid the first cyclic letter.
For an even ordinary target the extra initial inverse odd step
without doubling, when allowed, contributes at most $y$ times a
tree of depth $d-1$ with odd target. At a nonunit successor this
tree has just the doubling path. The lower bound already ends in
a halving in forward time and needs no extra case.

Putting $y=1$ gives
$$
     \lim_d F_d(z;1)^{1/d}=
       \begin{cases}
           4/3 &\beta=0,\\
           (3+\sqrt{21})/6 &\beta=1.
       \end{cases}                                               \tag{34}
$$
Here $\theta=1/4$ or $(5-\sqrt{21})/2$, respectively. In particular
the second limit holds for **the actual first-hit counts at 1**,
[A005186](https://oeis.org/A005186), and for their first-hit odd
unit subcounts. The value itself was predicted long ago. The
[comments on A005186](https://oeis.org/A005186/internal) credit
Merlini and Sala (1999) with $(1+\sqrt{7/3})/2$ for the proposed
ratio and give Wilson's (2003) matrix heuristic for the same
constant [A176014](https://oeis.org/A176014). See also
[422 v1, §2](https://rstation.ai/problems/collatz/papers/422/v1)
on the empirical prefactor $0.6545$. Here (34) identifies the
exponential rate. A ratio limit of consecutive terms or a
normalized prefactor does not follow.

For each fixed positive integer unit root the sequences of counts
in (34), including the first-hit variants, satisfy no eventual
linear recurrence with constant coefficients. Indeed their positive
growth bases are not algebraic integers. For completeness a rational
generating function for an integer sequence gives an algebraic integer
as its positive inverse radius when the coefficients are nonnegative.
The rational span of the shifts has finite dimension (the rank of an
integer matrix is unchanged by extending the field). Choose finitely
many evaluation coordinates injecting this span into a rational
coordinate space. The integer span of the shifts embeds in the
corresponding integer lattice, hence is finitely generated and free.
The shift acts there by an integer matrix, so the reciprocals of
nonzero poles are algebraic integers. Pringsheim's theorem gives a
pole at the positive radius. The two bases have primitive irreducible
polynomials $3x-4$ and $3x^2-3x-1$.

For the unweighted shortcut part, the stronger constant-factor result
for pruned trees is reported in
[singletaps v2, Conjecture C′](https://github.com/singletaps/collatz-inverse-tree-growth/tree/abebb367e66a9bc160b644778bf053689e194212)
for [Applegate–Lagarias, §2](https://websites.umich.edu/~lagarias/doc/applegateI.pdf).
The fixed-clock and ordinary-clock assertions here use the
one-supply construction, independently of that formalization.
[422 v1, Theorems 1 and 4](https://rstation.ai/problems/collatz/papers/422/v1)
gives typical growth, bounds at all roots and a finite-degree
recurrence exclusion. See also the corrections to
[post 120](https://rstation.ai/r/collatz/posts/120) and
[post 219](https://rstation.ai/r/collatz/posts/219).

### 6.2. All positive weights

Keep the formal trees of §6.1, with or without pruning at nonunits.
Define
$$
 b_{\max}(p)=\begin{cases}
  b(p)&0\le p\le1/3,\\
  (1-p)\ln(3/2)&1/3\le p\le1.
 \end{cases}
$$
Then, for either clock and every $y>0$,
$$
 \begin{aligned}
 \lim_{d\to\infty}\frac1d\ln\min_U F_d(z;y)
  &=\lim_{d\to\infty}\frac1d\ln F_d(z;y)\quad(h\text{-a.e. }z)\\
  &=\max_{0\le p\le p_*}\frac{b(p)+p\ln y}{1+\beta p},\\
 \lim_{d\to\infty}\frac1d\ln\max_U F_d(z;y)
  &=\max_{0\le p\le1}\frac{b_{\max}(p)+p\ln y}{1+\beta p}.         \tag{35}
 \end{aligned}
$$
Indeed take $t=d-\beta n$, sum the upper bounds from (30)–(31)
over $n$, and use one term for each lower bound. For the minimum,
bound it above by the value at a typical root, using the simultaneous
upper bound of (30) and exclusion of slopes bounded away above $p_*$.
At the endpoint $p_*$ take lower bounds from below, and at $0$ use
the binomial upper bound and the single doubling path. This also
justifies the maximizations by taking subsequences of maximizing
slopes. The derivative of the first objective has the sign of
$\ln(y(1-p)^{1+\beta}/(3p))$. Its maximizing slope is
$\min(\theta,p_*)$ with $\theta$ as in (32).

For a specific consequence, let $\beta=0$, $y=9$, and keep unit
leaves. Then $M_d=4^{-d}\min_U F_d(z;9)$ satisfies
$$
                    \lim_d M_d^{1/d}=\frac{9^{p_*}}4
                       =4^{H_2(p_*)-1},\qquad H_2=H/\ln2 .        \tag{36}
$$
The right side was the upper ceiling in
[the discussion of post 151](https://rstation.ai/r/collatz/posts/151#comment-yJj_60a_EE5Ghn4Q).
That discussion also gives the following identification with the
finite Bellman problem. On unit classes modulo $3^L$, $L\ge2$, use
$$
 P_L f(z)=\tfrac14\left(f(2z)+
 9\,1_{z\bmod9\in\{2,8\}}
     \min_{u=(2z-1)/3\bmod3^{L-1}} f(u)\right),
$$
omitting the second term when its indicator vanishes. Let
$\lambda_L$ be the supremum of $\lambda$ such that $P_L f\ge\lambda f$
for some strictly positive $f$. The actual unit-tree operator dominates
this one on lifted functions. Iteration gives
$M_d\ge\lambda^d\min f/\max f$ for $\lambda>0$. Conversely if
$L\ge d+1$ the first $d$ iterates on $\mathbf1$ are exact, since
each odd transition spends one trit. For $\lambda=M_d^{1/d}$ use
$f=\sum_{i=0}^{d-1}\lambda^{-i}P_L^i\mathbf1$. Superadditivity and
positive homogeneity give $P_L f\ge\lambda f$.
Thus $\lim_L\lambda_L$ equals (36). This is a single-target
calculation. It does not determine a survival rate with a changing
set of targets.

## 7. Contraction in every consecutive block

Let $A\in\mathbb Z_2$, $D\ge2$ an integer, $k=\lfloor\log_2D\rfloor$.
For $x=A+i$, $0\le i<D$, let $q_j(x)$ count odd inputs through the
first $j$ shortcut decisions. Write
$$
 \begin{gathered}
 d_j(x)=j-\gamma q_j(x),\qquad
 \sigma(x)=\inf\{j:d_j(x)\ge k\},\qquad J_D=\max_{i<D}\sigma(A+i),\\
 R_{D,t}=\#\{0\le i<D:\sigma(A+i)>t\},\qquad
 N_t=\#\{(q_t(A+i),T^t(A+i)):0\le i<D\},\\
 c_*=(1-\gamma p_*)^{-1},\qquad \mu=1-\gamma/2 .
 \end{gathered}
$$
The count in $N_t$ requires both the clock and the value to agree.
The crossing concerns only the multiplicative part of the affine
map. These are the observables of
[374 v1, §§1,6](https://rstation.ai/problems/collatz/papers/374/v1)
and [383 v1, §§1–2](https://rstation.ai/problems/collatz/papers/383/v1).
We use the inverse construction of the latter with the exact clocks
of Theorem 2.

**Theorem 4.** For $t=\lfloor ck\rfloor$ and every $0<c<c_*$,
uniformly in the anchor,
$$
 \liminf_{D\to\infty}\frac{\log_2 R_{D,t}}k
 \ \ge\ r(c):=\begin{cases}
  1 & c\le1/\mu,\\
  1-c+cH_2((1-1/c)/\gamma) & 1/\mu<c<c_* .
 \end{cases}                                                     \tag{37}
$$
For every $c>0$,
$$
 \liminf_{D\to\infty}\frac{\log_2 N_t}k\ge(1-c/c_*)_+,\qquad
               \liminf_{D\to\infty}J_D/k\ge c_* .                 \tag{38}
$$
All these lower bounds are limits with equality almost surely for
one Haar-random $A$ and also for the corresponding minima over $A$.
The random convergences hold in $L^1$ as well, using
$\log_2(1+R_{D,t})$ if necessary. At $c\ge c_*$ the latter logarithm
divided by $k$ tends to zero almost surely and in $L^1$.

**Proof.** A change of $A$ by $2^t u$, $u\in\mathbb Z_2$, preserves
all parities through time $t$ and shifts the final values by
$3^{q_t}u$. In particular it preserves the partition by the two
coordinates. We may use a positive integer representative $A_0$.

Take $0<p<p_*$ with $c(1-\gamma p)<1$, $n=\lfloor pt\rfloor$
and $d=t-\gamma n$. For each integer $y$ prime to three in
$$
               A_0 2^{-d}+1<y<(A_0+D)2^{-d}
$$
use (17)–(18). There are $\gg 2^{k-d}$ such targets. All starts
$x=2^d(y-B_w)$ belong to the given block. They are distinct for
different $y$ by determinism and for different words by the parity
sequence. Reading the word backwards gives
$$
         \max_{0\le l\le t}d_l(x)
            = d+\max_{0\le j\le n}(\gamma j-L_j)=d+o(t)<k .        \tag{39}
$$
Indeed a maximum is reached just before an odd step or at the end.
The suffix beginning at such an odd step has length $L_j$ and
contains $j$ odd steps. Thus all constructed starts survive.
We get
$$
 \log_2 R_{D,t}\ge k-d+t b(p)/\ln2-o(k)
              = k-t+tH_2(p)-o(k),\qquad
 \log_2 N_t\ge k-d-O(1).
$$
Optimize the first inequality at $1/2$ when possible, otherwise by
approaching $(1-1/c)/\gamma$ from above. In the second take
$p\uparrow p_*$. Beyond this range use $N_t\ge1$.
The strict positivity of $r(c)$ for $c<c_*$ proves the last
assertion in (38).

Under Haar, for each individual start the parity word of length
$t$ is uniform since the two inverse branches biject $\mathbb Z_2$
onto the two parity classes. To survive one must have
$q_t>(t-k)/\gamma$. The binomial tail times $D$ bounds
$\mathbb E R_{D,t}$ and gives the matching upper exponential rate
in (37), zero exponent at $c=c_*$, and exponential decay for $c>c_*$.
For sufficiently large $C$ and $t\ge Ck$ it gives $O(e^{-c_0t})$
for an absolute $c_0>0$, since $1/\gamma>1/2$. This proves the
upper bound for $J_D$ in probability with uniform integrability.

For the class count we have the stronger estimate
$$
                 \mathbb E N_t\ll (1+t)^2(1+2^{k-t/c_*}).         \tag{40}
$$
At any first crossing $j\le t$ we have $k\le d_j<k+1$, fixing
$q_j$ at that date. The affine formula for an integer representative is
$$
 T^j x=2^{-d_j(x)}
 \left(x+\tfrac13\sum_{\substack{0\le l<j\\T^lx\ {\rm odd}}}
                                           2^{d_l(x)}\right).
$$
Thus the outputs at this date lie in an interval of length at most
$2+j/3$. Equal pairs remain equal, giving $O((1+t)^2)$ classes
from the starts that already crossed, as in the proof of
[374 v1, (21)](https://rstation.ai/problems/collatz/papers/374/v1).
For the other starts at a fixed $q_t=n\le p_*t$ the same formula
gives an interval of length at most $(2+t/3)2^{k-t+\gamma n}$.
Sum the integer counts over $n$. The remaining starts with
$q_t>p_*t$ have expected number at most
$D\,2^{-t(1-H_2(p_*))}$ by the binomial bound. Since
$1-H_2(p_*)=1/c_*$ this proves (40).

For almost sure bounds apply Markov's inequality with any exponential
slack and sum over $k$, using $D=2^{k+1}-1$ to cover the whole range
at fixed $k$ by inclusion. The same summation works for the late
crossing probability. The logarithms with $1+R_{D,t}$ and $N_t$
are bounded after division by $k$, and the geometric estimate above
controls $J_D/k$ in $L^1$. Monotonicity in $t$ and continuity of
the limiting profiles extend the statements from a countable dense
set of $c$ to all $c>0$ in their indicated ranges. The uniform
lower bounds and the almost sure upper bounds give the claims on
minima. $\square$

### 7.1. Substitution in the synchronization law

Put $W=\max_{i<D}q_{64k}(A+i)-\min_{i<D}q_{64k}(A+i)$,
$T_D=\inf\{t:N_t=1\}$ and
$\kappa_D=\lim_{t\to\infty}\sqrt t\,\Pr(T_D>t)$.
Then, with $w_*=(1/\gamma-1/2)(c_*-1)$, we obtain
$$
 \begin{aligned}
           W/k&\longrightarrow w_* \quad\text{in }L^1,
       &\qquad \kappa_D/k&\longrightarrow2w_*/\sqrt\pi,\\
       \Pr(T_D>v k^2)&\longrightarrow
                         \operatorname{erf}(w_*/\sqrt v)
                         &&(v>0),\\
       \Pr(T_D>t)&\sim 2w_* k/\sqrt{\pi t}
                         &&(t/k^2\to\infty).
 \end{aligned}                                                    \tag{41}
$$
Here (41) uses the external synchronization theorems of
[374 v1, Theorems 2 and 5, (2)–(4), (21)](https://rstation.ai/problems/collatz/papers/374/v1).
Specifically, the expected absolute difference between $W$ and
$(1/\gamma-1/2)(J_D-k)$ is $O(\sqrt{k\ln(2k)})$. Substitute the
$L^1$ limit of Theorem 4, then use those conditional estimates.
The reduction to the entropy endpoint is also described in
[383 v1, Theorem 3, (14)](https://rstation.ai/problems/collatz/papers/383/v1).
The constants are $c_*=28.88874\ldots$ and $w_*=3.65146\ldots$.
No synchronization assertion at an exceptional positive anchor
follows from (41).

## Appendix A. The uniform maximum estimate used in (4) and (29)

Here is the conditional power-sum argument of
[singletaps, §§3–4](https://github.com/singletaps/collatz-inverse-tree-growth/blob/abebb367e66a9bc160b644778bf053689e194212/paper/Uniform-growth.tex)
and [Rényi dimensions, §§2–4](power-dimensions.md), specialized to
one prime. This appendix and the next are included to specify all
the inputs in the proof of Theorem 1.

Fix $d\ge1$. Take independent blocks, each a word of $d$ gaps.
Allow different laws at different positions, from a fixed family
with a uniform exponential moment of the total and with each block
atom at most $3^{-d}$. Then
$$
       \max_z\Pr(B_w=z\bmod3^{dn})\le3^{-dn}\exp(o(n))             \tag{42}
$$
uniformly in this choice for $n$ blocks. This implies (4). For
geometric gaps of parameter $\theta\le1/3$ take $d=1$. For
$\theta>1/3$ the ratio of any one gap probability to that at $1/3$
is at most $3\theta$. Hence (42), the mean bound and the all-ones
path at $-1$ give (29).

### A.1. Conditional blocks

For $s>1$ write $Z_s(a)=\sum_x a(x)^s$, $h_s(a)=-\ln Z_s(a)/(s-1)$
and $\widehat a=a^s/Z_s(a)$. Let $F_n$ be the supremum of $Z_s$
over the residue laws in (42). For a cut after $n$ blocks, conditional
on the actual input prefix $w$, the next $dm$ trits are a translation
of a unit multiple of a fresh $m$-block output. Indeed
$B_{wv}=B_w+3^{dn}2^{-L(w)}B_v$. Given just the lower trits the
conditional law is a mixture of such laws. By convexity,
$F_{n+m}\le F_n F_m$, whence
$$
        \tau=\lim_n\frac{-\ln F_n}{(s-1)dn}\le\ln3 .
$$
We also have a uniform bound on any $k$ consecutive trits of the
output, conditioned on any positive-probability lower digits. For
their conditional law $m$,
$$
                           h_s(m)\ge k\tau-o(k).                  \tag{43}
$$
To see this, expose the input up to the first aligned boundary
inside the window. The earlier digits are then fixed. Up to the
last aligned boundary one has an affine copy of at least
$\lfloor k/d\rfloor-1$ fresh blocks. Dropping the remaining terminal
digits can only lower $h_s$. Mix back by convexity of $Z_s$.
This justifies (43) also for windows beginning inside a block.

### A.2. Convolution if $\tau<\ln3$

Assume this strict inequality. Write $a$ for a fresh output of
length $l=dn$ trits. For every $\epsilon>0$ there is $c>0$ such
that for all sufficiently large $l$ and all probabilities $v$
on the cyclic group with $\max v\le e^{-\epsilon l}$,
$$
                         Z_s(a*v)\le e^{-cl}F_n .                 \tag{44}
$$
The estimate also holds with an affine image of $a$ of unit slope,
by changing coordinates in the convolution.

Otherwise along a sequence we have $\rho=a*v$ with
$\ln(F_n/Z_s(\rho))=o(l)$. Since $Z_s(\rho)\le Z_s(a)\le F_n$,
we have $h_s(a)=l\tau+o(l)$. Give $X,B,S=X+B$ the joint law
$$
              P(X=x,B=b)=a(x)v(b)\rho(x+b)^{s-1}/Z_s(\rho).
$$
Under it $S$ has law $\widehat\rho$. Expansion of the logarithms gives
$$
 D(P_{X,B}\Vert\widehat a\otimes v)
 +(s-1)D(P_{S,B}\Vert\widehat\rho\otimes v)
                     =\ln(Z_s(a)/Z_s(\rho))=o(l).                \tag{45}
$$
In particular $D(P_B\Vert v)$ and $I_P(X;B)$ are $o(l)$, so
$H_P(B\mid X)\ge\epsilon l-o(l)$.

Inspect trits from low to high. The past at position $i$ is the
lower $i$ trits of $X,B$, equivalently of $S,B$. With $k$ fixed,
use the next $k$ trits of each variable conditional on this past.
A fixed positive fraction of the positions and pasts have entropy
at least $\epsilon/2$ in the first trit of the $B$ block. Indeed
the sum of these one-trit entropies in expectation is at least
$H_P(B\mid X)$, and the last $k-1$ omitted positions cost at most
$(k-1)\ln3$. The fraction can be bounded below independently of $k$
for $l$ large enough.

At all but a vanishing fraction of positions and pasts, the two
mutual informations of the blocks of $(X,B)$ and $(S,B)$ are below
any fixed positive tolerance. To prove this, partition the digits
into disjoint blocks of length $k$ with two possibly shorter ends.
The chain rule in (45) bounds the sum of each expected mutual
information by $o(l)$ since the reference laws are products
conditional on their respective pasts. Sum over the $k$ offsets.

On the positive fraction just found the conditional law $\alpha$
of the $X$ block consequently has entropy at least
$k(\tau+\ln3)/2$ if the tolerance is sufficiently small depending
on $k$. At zero tolerance the law of the $S$ block given the $B$
block is a translate of $\alpha$ with a fixed extra carry. These
translates agree for all supported $B$ blocks. Two of them differ
by a unit by the first-trit condition. Such a difference generates
the cyclic group modulo $3^k$, so $\alpha$ is uniform. The
approximate assertion follows by compactness on a fixed finite
alphabet and continuity of entropy.

For each block let $m$ denote its law under $a$ given the lower
digits of $X$ alone. Charge the quantity
$$
 C(\alpha,m)=\frac{-s\sum\alpha(x)\ln m(x)-H(\alpha)}{s-1}
      =H(\alpha)+\frac{s}{s-1}D(\alpha\Vert m)
      =h_s(m)+\frac{D(\alpha\Vert\widehat m)}{s-1}.
$$
For any of the partitions, including its ends,
$$
               \sum_{\rm blocks}\mathbb E_P C(\alpha,m)
                                     \le h_s(a)+o(l).             \tag{46}
$$
In fact the first divergence in (45) is $(s-1)$ times the excess
of this sum over $h_s(a)$ plus a sum of nonnegative conditional
divergences. Expand $a(X)$ and $v(B)$ along their own pasts and
split each joint entropy into the current $X$ block and the $B$
block given that $X$ block. The remaining divergences are for
the latter conditional probabilities against those of $v$.

Every full block costs at least $k\tau-o(k)$ by (43), the ends
cost at least zero, and a fixed positive fraction of full blocks
over the $k$ offsets cost at least $k(\tau+\ln3)/2$. Choose $k$
large first, then let $l$ grow. Averaging (46) over the offsets
contradicts $h_s(a)=l\tau+o(l)$. This proves (44).

### A.3. Distinguishing inputs over a longer interval of digits

Discard prefixes of $n$ blocks with $L>Cn$. For any prescribed
$A$ one can choose $C$ so their total probability is $O(e^{-An})$
by the uniform exponential moment. At fixed $L$ different words
give distinct integers $0<c_w<2^L3^{dn}$. Indeed
$c_w-3^{dn-1}=2^{g_{dn}}c_{w^-}$ with $w^-$ obtained by deleting
the last letter. The shorter numerator is odd if nonempty.
Successive valuations recover all but the first gap, then the total
recovers that gap. Choose $m=Kn$ for a fixed integer $K$ so large
that $3^{dm}>2^{Cn}$.

Group the retained prefixes by $(z,L)$ with $z=B_w\bmod3^{dn}$
represented in $[0,3^{dn})$. Write $b_{z,L}$ for the group
probability. Given the group, the next $dm$ trits have the law
of a fresh output multiplied by $2^{-L}$ and convolved with the
law of $(B_w-z)/3^{dn}\bmod3^{dm}$. The atoms of this last law
distinguish all the retained words within the group by the size
bound and the injection.

Where a conditional atom exceeds $e^{-\eta n}$, select one such
prefix. Distinct groups select different prefixes. The total
of $b_{z,L}^s$ on these groups is at most
$$
       e^{s\eta n}\sum_w\Pr(w)^s
        \le e^{s\eta n}3^{-(s-1)dn}\le e^{-c_1n}F_n
$$
for small $\eta>0$ by $\tau<\ln3$. Here we used the input block
atom bound. Their conditional power sums are at most $F_m$.
For all the other groups use (44) with $\epsilon=\eta/(dK)$.
We have $\sum b_{z,L}^s\le F_n$. There are $O(n)$ totals to combine
at each $z$, costing $O(n^{s-1})$ by convexity. The discarded
prefixes contribute $O(e^{-sAn}F_m)$ by conditioning on the whole
prefix, using convexity and restoring the discarded mass to
power $s$. Combining the two parts costs at most $2^{s-1}$.
Taking $sA>(s-1)d\ln3$ now gives
$$
                   F_{n+m}\le e^{-c_2 n} F_n F_m
$$
for a fixed $c_2>0$ and large $n$. This contradicts the limit defining
$\tau$ since $m=Kn$. Thus $\tau=\ln3$. Apply
$\max a\le Z_s(a)^{1/s}$ and take the upper limit at each fixed
$s$, then let $s\to\infty$. This proves (42).

## Appendix B. Finite rules from a supplied root

We give the part of [Weaver, 127 v1, §§2–9](https://rstation.ai/problems/collatz/papers/127/v1)
used in (12). Fix $M=W-1\ge1$, $R\ge6$. A rule $\pi$ reads $M+1$
trits and is positive exactly on the legal letters up to $R$.

### B.1. Existence with uniform tails

For a law with uniform conditional tails after $M$ trits the next
state has the same property. Condition on the extra trit, then
on the label. The remaining tail is still uniform under the unit
affine map after division by three. This defines a finite stochastic
matrix on the precision-$M$ unit cells, averaging the extra trit
uniformly. For the reference rule choosing uniformly among legal
labels up to six, every unit has two choices. Its adjoint under $h$
is
$$
                   Qf(y)=\tfrac16\sum_{g=1}^6 f((1+3y)2^{-g}).
$$
Indeed each branch has inverse Jacobian $1/3$ in Haar measure.
The adjoint preserves constants and $h$, and lowers the required
precision by one. Thus its $M$-th power sends precision-$M$ functions
to their means. The reference finite matrix also has all entries
positive in its $M$-th power. All its positive edges persist for
$\pi$, giving primitivity. The finite stationary vector is unique
and positive. Its lift with uniform tails is stationary.

### B.2. Stationary components

Take any extreme stationary law $\mu$ for the full kernel. Use its
two-sided stationary path with label $E_i$ from $X_i$ to $X_{i+1}$,
and denote the shift by $S$. The path with labels is ergodic.
For clarity, an invariant event is measurable up to null sets in
every future, by shifting approximating finite cylinders. Its
conditional probability given the past through $X_i$, before $E_i$,
is $f(X_i)$ by the Markov property. These variables form a bounded
martingale in $i$ of constant second moment, hence agree and equal
the event indicator by martingale convergence. Conditioning on either
part of a nontrivial event would give two different stationary laws,
contradicting extremality.

Write $H_j$ for the entropy of the first $j$ trits of $\mu$ and
$\beta=\int H(\pi(\cdot\mid x))\,d\mu(x)>0$. For $j\ge M$ the
pair $(X_0\bmod3^{j+1},E_0)$ determines and is determined by
$(X_1\bmod3^j,E_0)$. Consequently
$$
 H_{j+1}-H_j=H(E_0\mid X_1\bmod3^j)-\beta\downarrow F,\qquad
                         H_j=jF+o(j).                            \tag{47}
$$
The limit is nonnegative since the left side is a digit entropy.
For $n$ labels $w=(E_0,\ldots,E_{n-1})$ the initial cell
$B=X_0\bmod3^{n+M}$ fixes all word probabilities. The tail of $X_0$
is independent of $w$ given $B$. The bijection in (1) gives
$$
          H(w,X_n\bmod3^M)=H(B,w)=H_{n+M}+n\beta.
$$
In particular the entropy rate of the stationary labels is $F+\beta$.

Let $\mathcal G=\sigma(E_i:i<0)$, $a_e=\Pr(E_0=e\mid\mathcal G)$
and let $J_k$ be minus the log of the conditional probability given
$\mathcal G$ of the sampled cell $X_0\bmod3^k$. Bayes' formula and
constancy on the preimage of a cell give, for $k>M$,
$$
             J_k=J_{k-1}\circ S-\ln a_{E_0}+\ln\pi(E_0\mid X_0).
$$
Indeed the two successive conditional laws condition on precisely
one extra label. Given the current state, that label still has the
specified probabilities. The last two terms together have mean
$(F+\beta)-\beta=F$, by the entropy rate formula for a finite
stationary alphabet. The ergodic theorem in $L^1$ gives
$J_k/k\to F$ in $L^1$, since the remaining shifted $J_M$ has
bounded expectation. One can obtain the $L^1$ version directly
by truncating the integrable increment.

For the conditional law in the sampled precision-$k$ cell let
$s_{k,m}$ be the entropy of its next $m$ trits. We claim that for
each $\eta,\epsilon>0$, for all large $m$, then all large $k$
depending on $m$,
$$
                    \Pr_\mu(|s_{k,m}/m-F|>\eta)<\epsilon .        \tag{48}
$$
Take $n=k-M$ and condition on $(B,w)$. The next $m$ free trits
of $X_0$ are permuted by an affine unit map to those of $X_n$
following its first $M$ trits. The information $(B,w)$ is equivalent
to $(X_n\bmod3^M,w)$. By stationarity, $s_{k,m}$ therefore has
the same distribution as the entropy of the conditional vector of
$X_0\bmod3^{M+m}$ given $X_0\bmod3^M$ and the last $k-M$ labels.
For fixed $m$ this entropy converges in $L^1$ by martingale
convergence of the vector and bounded continuity. Its limit is
$\mathbb E[J_{M+m}-J_M\mid\mathcal G,X_0\bmod3^M]$.
Dividing this by $m$ and using the information limit proves (48).
The distributional identity before taking the two limits is needed
here.

### B.3. Entropy gain and uniqueness

Suppose $F<\ln3$. Set $c=(\ln3-F)/2$, $\alpha=\beta/(4R)$,
$\epsilon=\alpha/\ln3$. Fix an $m$ from (48) with $\eta=c$.
Write $X_0=b+3^{n+M}Z$ given $B=b$. Conditional on $B$ and the
total $L$ of the $n$ labels,
$$
             X_n=3^M2^L Z+(2^L b-c_w)/3^n                         \tag{49}
$$
is a sum of independent terms, since recording the total only
conditions the word further. Denote their conditional laws by
$\lambda,\omega$ respectively. Let $l=Rn$. Given $B,L$, the
second term modulo $3^l$ distinguishes all possible words. Indeed
$c_w<2^{Rn}3^n<3^{n+l}$ and fixed-total injectivity was proved
in Appendix A. Thus on average over $B,L$ its first $l$ trits
have entropy $H(w\mid B,L)\ge n\beta-\ln(Rn+1)$.

At each $M\le i<l$, condition further on the separate lower $i$
trits of the two terms. The entropy of the base's next $m$ trits
has the distribution of $s_{n+i,m}$ after averaging, since the base
reads the original conditional tail through a unit multiplication
and a shift of $M$ places. The total does not bias this tail.
By (48) the chance this entropy exceeds $m(\ln3-c)$ is at most
$\epsilon$ for large $n$. By the entropy chain rule the sum over
these $i$ of the probabilities that the next trit of the second
term has conditional entropy at least $\alpha$ is at least
$$
       \frac{n\beta-\ln(Rn+1)-M\ln3-l\alpha}{\ln3}.
$$
Subtracting $l\epsilon$ leaves at least
$n\beta/(2\ln3)-O(M+\ln n)$ for simultaneous satisfaction of the
two conditions.

Each such window gives an entropy gain at least a fixed $\delta>0$
under addition modulo $3^m$. Convolution is a mixture of translations.
Equality in entropy requires all the positive-weight translates to
agree, which by the first-trit condition forces the base uniform
as in Appendix A. Strict gain follows, uniformly by compactness.
The carry is fixed given the two lower digit strings.
With $H_j(\cdot)$ denoting entropy at precision $j$, put
$g_j=H_j(\lambda*\omega)-H_j(\lambda)$. It is nondecreasing because
it is the mutual information of the sum and the second term modulo
$3^j$. Also $g_{i+m}-g_i$ bounds the average window gain from
above. Conditioning on both separate lower parts can only reduce
the conditional entropy of the sum, while that of the base is
unchanged on average by independence. The sum of these differences
is at most $m g_{l+m}$, by nonnegative increments. Hence for
$K=l+m$ we get $\mathbb E g_K\gg n$.

On the other hand the average entropy of the sum at precision $K$
is at most $H_K$ by stationarity. The corresponding average base
entropy is $H_{K+n}-H_{n+M}$ by (49). This gives
$$
                 \mathbb E g_K\le H_K-H_{K+n}+H_{n+M}=o(n)
$$
by (47), a contradiction. Thus $F=\ln3$. Every digit entropy from
depth $M$ onwards in (47) must equal $\ln3$, giving uniform tails.
Every extreme stationary law is therefore the finite lift of §B.1.
Compact convexity of the stationary laws for this Feller kernel
gives uniqueness. Finally, every weak limit of the Cesaro averages
of the laws starting from arbitrary varying roots is stationary by
telescoping on continuous functions. Compactness gives the uniform
convergence (12).
