# Linear precision from the distances between carries in Collatz source laws

21 December 2026 · Research manuscript

We bound an unnormalized sum of absolute Fourier coefficients
through frequency height $2^{c n}$, with a polynomial saving
of any prescribed order. The constant $c>0$ can depend on the
order. There are two applications. The first concerns the binary
source of a parity word with positive logarithmic drift. Even when
an arbitrarily large fixed fraction of the last bits is prescribed,
we obtain relative accuracy on exponentially short intervals of
source residues. The second concerns ternary Syracuse residues with
negative logarithmic drift. At small rational frequencies it allows
arbitrary prescribed ends and depths above the native number of
ones by an arbitrarily large fixed multiple of the word length. The inputs for effectiveness and for the faster rates are
stated separately.

## 1. Models and results

Use $\gamma=\log_2 3$, $e(t)=\exp(2\pi\mathrm i t)$ and binary
logarithms except for $\ln$. Let $B_i$, $0\le i<n$, be a binary
word and $J_i=\sum_{l<i}B_l$. Define
$$
 X=-\sum_{i=0}^{n-1} B_i2^i3^{-1-J_i}\pmod{2^n},\qquad
 Y=\sum_{i=0}^{n-1} B_i3^{J_i}2^{-i-1}\pmod{3^h}.                 \tag{1}
$$
The residue $X$ is the possible source modulo $2^n$ for the
ordered parities of the shortcut map
$T(2x)=x,\ T(2x+1)=3x+2$. This follows by solving the affine
composition, using that after $i$ specified steps the two lifts
modulo $2^{i+1}$ have opposite next parities. In the other
formula read the bits as the inverse path. If the ones are at
positions $L_1-1,\ldots,L_j-1$, the sum is
$\sum_{a=1}^j 3^{a-1}2^{-L_a}$ as a ternary integer. At $h=j$
it is the full legal output class of this reverse word. Each odd
shortcut step includes a $3x+1$ and its forced halving. These
word estimates do not imply either part of the ordinary positive
Collatz conjecture.

For a prime $b\in\{2,3\}$ write $\mathcal D_b(L)$ for the distinct
nonzero reduced fractions $r/s$ with $|r|,s\le2^L$, $s>0$ and
$b\nmid s$. For a random residue $Z\bmod P$, a power of $b$,
a unit $U\bmod P$, and a record $\mathcal R$, use the sum
$$
 \mathcal S(Z,U,L)=\sum_{d\in\mathcal D_b(L)}
        \mathbb E\left|\mathbb E[e(UdZ/P)\mid\mathcal R]\right|. \tag{2}
$$
The record retains the counts in all disjoint adjacent pairs,
starting at the first free bit, and a possible unpaired last
free bit. A fixed initial and final string, if present, are
retained exactly. A coarser record also works by conditional
Jensen.

Use the following four settings. Constants can depend on the
fixed compact parameter ranges and margins.

* **Binary with arbitrary unit.** All $N=n$ bits are free,
  $p$ is in a compact part of $(1/\gamma,1)$, and $Z=X$.
  The unit $U$ is arbitrary.
* **Binary with prescribed ends.** Fix the first $a$ and last
  $t$ bits arbitrarily, with $N=n-a-t$ free bits and
  $N\ge\epsilon n$ for fixed $\epsilon>0$. Use the same range
  of $p$, $Z=X$ and $U=1$. The rational factors in (2) still
  range over the entire list.
* **Ternary with arbitrary unit.** All $N=n$ bits are free,
  $p$ is in a compact part of $(0,1/\gamma)$, $Z=Y$, and $U$
  is arbitrary. Assume $pn\le h\le(1/\gamma-\epsilon)n$ for
  fixed $\epsilon>0$.
* **Ternary with prescribed ends.** In that same range of
  probabilities $p$, fix the first $a$ and last $t$ bits
  arbitrarily with $N=n-a-t\ge\epsilon n$, take $Z=Y$, $U=1$
  and assume $J_a+pN\le h\le C n$ for any fixed $C$.
  Either end may be empty. The upper bound on $h$ is relaxed
  in §6. Here $U=1$ still permits every rational in the list
  (2). Uniformity in an arbitrary unit at these larger depths
  is not claimed, see TM (26) below.

The free bits can be independent Bernoulli with parameter $p$,
or uniform with exactly $pN$ ones when integral. In the ternary
case the depth $h$ is fixed before sampling.

**Theorem 1.** In each setting, for every $A>0$ there is
$c_A>0$ with
$$
                    \mathcal S(Z,U,c_A n)\ll_A n^{-A}.            \tag{3}
$$
With the additional input
[Reserving order, Theorem 3](asymmetric-jet-elimination.md) (AJ),
one can take effective bounds in (3). One also has with AJ
$$
        \mathcal S\!\left(Z,U,\frac{c n}{(\ln n)^{1/6}}\right)
                       \ll \exp(-c'(\ln n)^{13/12}).             \tag{4}
$$
For both prescribed-end settings we give a version with $N/n$
tending to zero in §6. None of these bounds costs the reciprocal of the
probability of the prescribed end strings.

One consequence of (3) for binary sources is as follows. Among
the words with any fixed end strings as above and any one
prescribed free total in the given range, let $X$ be the
canonical source. Uniformly in an integer interval $I$ and
a residue $a_0\bmod Q$, with $Q$ odd and $Q2^n/|I|\le 2^{c'_A n}$,
$$
 \mathbb E\#\{x\in I:x\equiv X\bmod 2^n,\ x\equiv a_0\bmod Q\}
        =\frac{|I|}{Q2^n}(1+O_A(n^{-A})).                         \tag{5}
$$
Here $|I|$ is the number of consecutive integers and in the
prescribed-ends case we also require $Q\le2^{c'_A n}$. This
applies in particular to intervals of positive integers.
Section 7 includes record-dependent choices and ternary tests.

### 1.1. Comparison and inputs

[Positive drift](positive-drift-source-mixing.md) (PD), especially
(3), (18), (20), (24) and §8, treats the binary case on many
scales. [Ternary modulation](ternary-modulation.md) (TM), (2)–(4),
(13) and (15)–(20), treats the other direction. We use their
pair recurrences and simultaneous separation by a common product.
TM (4) gives the saving in (4) here with $L$ only of order
$(\ln n)^{13/12}$ at the larger ternary depths. In the ranges
where many scales are available, PD and TM give faster rates
on smaller lists. See those two papers for the history, including
the sparse carry descriptions of
[42 v1, §3](https://rstation.ai/problems/collatz/papers/42/v1),
the quantitative scale arguments of
[174 v1](https://rstation.ai/problems/collatz/papers/174/v1)
and [283 v2](https://rstation.ai/problems/collatz/papers/283/v2),
and [Tao, §7](https://arxiv.org/abs/1909.03562v7).

The obstacle on a single scale is the cost $\ln n$ per specified
carry when counting possible frequencies. We charge the logarithm
of the **distance** to the previous carry, and prove an exponential
moment of this total cost with the Fourier weight. A further initial
term in the arithmetic argument permits prescribed ends of any
fixed total proportion below one for small rational frequencies.
Its ternary form also cancels the size of the modulus in the
product estimate.
The proof of (3) below uses only a classical qualitative arithmetic
input, [Evertse (1984), Theorem 2, (13)–(14)](https://www.numdam.org/item/CM_1984__53_2_225_0/).
We include the two versions of the arithmetic step.

## 2. Pair recurrences

For a fixed frequency $f=Ud$ use the least centered representatives,
taking the negative endpoint in case of a tie. In the binary case
put $r_i=n-i$, and in the ternary case put $r_i=h-J_i$.
For a pair starting at $i$ set $a_i=J_{i+2}-J_i$. The phases and
integer carries at the consecutive pair starts are
$$
 \begin{array}{c|cc}
 &\text{binary}&\text{ternary}\\ \hline
 z_i &[f3^{-1-J_i}]^{\rm cen}_{2^{r_i}} &[f2^{-i-2}]^{\rm cen}_{3^{r_i}}\\
 x_i & z_i/2^{r_i} &z_i/3^{r_i}\\
 &3^{a_i}z_{i+2}=z_i+2^{r_i-2}c_i
 &4z_{i+2}=z_i+3^{r_{i+2}}c_i\\
 &3^{a_i}x_{i+2}=4x_i+c_i &4x_{i+2}=3^{a_i}x_i+c_i .
 \end{array}                                                      \tag{6}
$$
In the ternary case set $x_i=z_i=0$ at $r_i\le0$, and use the
recurrences only if $r_{i+2}\ge0$, putting $c_i=0$ otherwise.
All recurrences follow by reduction to the next modulus.
We have $|c_i|\le6$, and every nonzero carry has a charged
endpoint, where a charge is $|x_i|>1/14$.

The conditional modulus is the product over the pairs of
$$
         F_i=|\cos(\pi x_i)|^{\mathbf1_{\{a_i=1\}}},
$$
with factor one for an unmixed pair. Indeed $10$ and $01$
have equal conditional probability, and swapping them changes
(1) by the indicated unit times the initial power of the
modulus prime, without changing later terms. Their orientations
are conditionally independent. Under the independent free bit
law, the charge is known before reading its pair and the expected
factor at a charge is at most
$\theta=1-2p(1-p)(1-\cos(\pi/14))<1$. Thus
$$
        \prod_{i\ {\rm read}} F_i\,
                 \theta^{-\#\{\text{charged starts read}\}}        \tag{7}
$$
is a nonnegative supermartingale when reading pairs in order.
It starts at one for every fixed preceding history. We can stop
at any bounded stopping time of these pairs. In particular the
expected product on an event with at least $g$ such charges is
at most $\theta^g$. The proof always imposes any total-count
condition **after** these probability estimates.

## 3. The weighted cost of distances

Consider a deterministic segment of pairs with a further right
buffer of $w$ bits, $w\ge n^{1/2}$. Let $F$ be the product over
the segment and the buffer. In the ternary case retain the event
$\mathcal G$ that at the end of the segment $r_i\ge p w$.
In the binary case $\mathcal G$ is the entire space. Index pairs
of the segment by $1,2,\ldots$, and let $j_1<\dots<j_s$ be the
indices with a nonzero carry. Set
$$
       \mathcal C=\sum_{\nu=1}^s\ln(1+j_\nu-j_{\nu-1}),
                        \qquad j_0=0.                            \tag{8}
$$

**Lemma 2.** There are constants $\lambda>0,C<\infty$, independent
of the frequency, such that for all sufficiently large $n$, under
the independent bit law and given any history before the segment,
$$
                   \mathbb E[F e^{\lambda\mathcal C}\ ;\
                                       \mathcal G]\le C.           \tag{9}
$$

### 3.1. The next nonzero carry

Start reading at pair position $i$ in **bits**, after any given
history, and let $j$ be the first subsequent pair start in the
segment with $c_j\ne0$, including $i$ as a possibility. Write
$d=1+(j-i)/2$ in pairs. Stop without a step if no such $j$
remains. For any large dyadic $D$ use $t=2\lceil A_0\ln D\rceil$
bits, with $A_0$ sufficiently large in terms of the compact ranges.
On $D\le d<2D$ read through the pair at $j$ and continue to
$j+t$ exclusive. In the ternary case impose $r_j\ge t$, which
holds on $\mathcal G$ since $t\ll\ln n\ll pw$. We claim the
expected product on this step, restricted to $D\le d<2D$ and
the stated exponent test, is
$$
             \mathbb E\left[\prod_{i\le l<j+t}F_l\ ;\
                            \text{this step}\right]\le C_*D^{-a_*}
                                                                    \tag{10}
$$
with $a_*>0$. The product runs over pair starts. There is no
condition on future bits after this step. The right buffer
supplies all $t$ bits even if $j$ is the last pair start of
the segment. The stopping time for a fixed $D$ uses the first
nonzero carry and then the indicated further pairs when the
test succeeds. On failure one may stop at the failed test or
the segment end. Thus (7) controls the part with more than
$\varepsilon\ln D$ charges by $\theta^{\varepsilon\ln D}$.

Consider the other part. Except on a set of probability
$O(D^{-2})$, the count from $i$ to every candidate $j$ in the
distance range satisfies
$$
 \begin{cases}
   \gamma(J_j-J_i)\ge(1+\gamma p)(j-i)/2 &\text{in the binary case},\\
   \gamma(J_j-J_i)\le(1+\gamma p)(j-i)/2 &\text{in the ternary case}.
 \end{cases}
$$
Moreover in the binary case we can demand $J_{j+t}-J_j\ge pt/2$
for all these candidates. These assertions use binomial tails
and the union bound over $O(D)$ candidates before any carry
conditions, increasing $A_0$ as needed. Zero carries before $j$
therefore imply $|x_j|\le 2^{-1-c(j-i)}$ by (6). For the ternary
case $r_j\ge t$ ensures the required recurrences are valid.

A short description gives all nonzero carries at offsets
$0\le l<t$ from $j$, their values, and the counts
$J_{j+l}-J_j$ in the binary case or $J_{j+l+2}-J_j$ in the
ternary case. It does not specify $j$. There are at most
$D^{1/20}$ descriptions for $\varepsilon$ small enough and $D$
large. Indeed there are at most $2\varepsilon\ln D+1$ entries
since a carry touches a charge, with a possible uncounted right
endpoint. For $m$ entries the number is bounded by
$\binom tm12^m\binom{t+m}m$, using monotonicity of the counts.
The claimed bound follows by the usual factorial bound on each
binomial coefficient.

Here are the two reconstructions, stated to clarify the
difference between the clocks. In the binary case the small
$x_j$ in (6) gives $v_3(c_j)<a_j$, since a nonzero multiple
of $3^{a_j}$ cannot occur. Hence
$$
 v_3(z_j)=v_3(c_j)\le1,\qquad
 J_j-J_i=v_3(z_i)-v_3(c_j),\qquad
 z_j=z_i\,3^{-(J_j-J_i)} .
$$
All values here are determined by the history and description.
Telescoping from $j$ gives
$$
 z_j+2^{n-j-t}
         \sum_l 2^{t-l-2}3^{J_{j+l}-J_j}c_{j+l}
                  \equiv0\pmod{3^{\lfloor pt/2\rfloor}}.         \tag{11}
$$
The sum has valuation $v_3(c_j)$, its first term having
strictly smaller valuation than every later nonzero term.
After canceling, the order of two modulo $3^b$ is
$2\cdot3^{b-1}$ for $b\ge1$, so the congruence fixes $j$
uniquely in the candidate range by taking $A_0$ large.

In the ternary case (6) gives $0<|c_j|<3$, whence
$$
    v_2(z_j)=v_2(c_j)\le1,\qquad
    j=i+v_2(z_i)-v_2(c_j),\qquad z_j=z_i\,2^{-(j-i)}.
$$
Here instead
$$
        z_j+3^{r_j}\sum_l 2^l3^{-(J_{j+l+2}-J_j)}c_{j+l}
                      \equiv0\pmod{2^t}.                        \tag{12}
$$
The rational sum has odd denominator and valuation $v_2(c_j)$.
After cancellation the order of three modulo $2^b$ is $2^{b-2}$
for $b\ge3$, so $r_j$ and hence $J_j-J_i=r_i-r_j$ are determined
in the range of width at most $4D$. Both order formulas follow
by powering, using $v_3(4^{3^a}-1)=a+1$ for $a\ge0$ and
$v_2(3^{2^a}-1)=a+2$ for $a\ge1$.

Thus in either case each description and the preceding history
specify at most one $j$ and one count $J_j-J_i$. The probability
of just this count at this fixed $j$ is $O(D^{-1/2})$ by the
binomial maximum atom bound. We impose neither the description
nor any carry conditions in this upper estimate. Summing over
descriptions proves (10).

### 3.2. Concatenating the steps

Choose a sufficiently large fixed dyadic $D_0$. Starting at the
first pair, take successive steps by the following rule.

* If there is no further nonzero carry in the segment, stop.
* If $d<D_0$, record one symbol $S$ and resume immediately
  after the nonzero carry.
* Otherwise record the dyadic $D\ge D_0$ with $D\le d<2D$,
  consume through $j+t$ exclusive as in §3.1 and resume there.
  If this passes the segment end, stop. In the ternary case
  require the local test $r_j\ge t$ on every such step.

The last possibly unfinished portion of length $t$ is read
in the buffer, which is part of $F$. All nonzero carries in
a skipped part count in (8). For a fixed recorded string of
length $m$, with $s_0$ short symbols, we have
$$
          \mathcal C\le s_0\ln(1+D_0)+
                        C_0\sum_{\text{long symbols}}\ln D.      \tag{13}
$$
Indeed a gap to a recorded carry may begin before the resumed
position. Replace its actual length by the distance counted
from resumption and pay at most the number of extra pairs.
Each long step can thus add at most $t/2$ to the cost of the
next recorded gap. The costs of all its internal gaps sum to
at most $t/2$ since $\ln(1+x)\le x$. The long step's own
distance contributes at most $\ln(1+2D)$ before this adjustment.
The constant $C_0$ is independent of $D_0$.

The expected product on the event of this string with
$\mathcal G$ is at most $\prod_{\rm long} C_* D^{-a_*}$.
Indeed discard $\mathcal G$ keeping the necessary local tests,
and discard the demand that the record stop after the last
symbol. Apply (10) successively at the step starts, bounding
a short step by one. At each resumption only its preceding
bits have been read. This argument can equivalently be made
by induction on the remaining specified symbols. Separately,
every recorded carry touches a charge and a charge touches
at most two recorded carries. Hence (7) bounds the same
expected product by $\theta^{m/2}$, including the buffer.
Using the geometric mean and (13), summation over strings
is bounded by the geometric series with ratio
$$
 \theta^{1/4}\left\{(1+D_0)^\lambda+
    \sqrt{C_*}\sum_{\substack{D\ge D_0\\D\ {\rm dyadic}}}
                       D^{-a_*/2+C_0\lambda}\right\}.
$$
Choose $D_0$ so large that this is below one at $\lambda=0$,
and then choose $\lambda>0$ sufficiently small. This proves
(9). In particular summation over the possible locations
of the distances did not introduce a factor $n^m$.

## 4. Arithmetic on one band

We give a common argument covering the four settings. In formulas
with no prescribed bits take $a=t=0$. Take a sufficiently large
integer $K$, fixed or growing as in §6, and put
$$
    w=2\lfloor N/(2(K+5))\rfloor,\qquad
    i_l=a+lw\quad(1\le l\le K),\qquad
    L=c_1 N/K^2.                                                  \tag{14}
$$
Use the $K$ consecutive windows of $w$ bits starting there, as
the segment in §3, with its right buffer. We will have $w\ge n^{1/2}$,
$K\le\ln n$ and $N$ at least a constant times $n/(\ln n)^{1/4}$.
Take $c_1>0$ sufficiently small. At each window endpoint require
$$
           |J_i-J_a-p(i-a)|\le\eta w                             \tag{15}
$$
for a small fixed $\eta>0$. Under the independent free bit law,
irregularity has probability at most $CK\exp(-c_2 N/K^2)$,
by the binomial tail. In the ternary case (15) implies the
event $\mathcal G$ in (9), since $h\ge J_a+pN$ and at least
$4w$ free bits remain after the segment.

A window description records the two endpoint counts, and
on the pairs with nonzero carry it records the positions, carry
values and $J_i$ (binary) or $J_{i+2}$ (ternary). A window
**separates** if this determines $d$ among
$\mathcal D_b(L)\cup\{0\}$ on all paths satisfying (15).
The paths in a comparison may be different. At least one
nonzero carry is required there for each nonzero factor, by
comparison with zero on the same path.

**Lemma 3.** For some fixed $\delta>0$, at least $\delta K$
windows separate for all sufficiently large $n$ in the
parameter ranges of §6.

### 4.1. Relations at the nonseparating windows

Suppose $s>(1-\delta)K$ windows fail to separate. Reindex their
starts as $i_1<\cdots<i_s$ with gaps $b_l=i_{l+1}-i_l\ge w$.
For each choose a pair of factors with the same description,
ordered to have positive difference $D_l/E_l$ in reduced form.
The numerator and denominator are at most $2^{2L+1}$ and the
denominator is a unit at the modulus prime. Write
$$
          P_0=\prod_l D_l,\qquad M_0=K(2L+1).
$$
Let $v_l$ be the difference of the two final $z$ values in
the window and $u_l=E_l v_lP_0/D_l$. The different windows
can use unrelated pairs of factors. Because the listed
carry terms cancel on telescoping (6), the following relations
hold. In the binary case put $r_l=n-i_l$,
$A_l=1+J_{i_l}$ and $B^*_l=1+J_{i_l+w}$, using the common counts
of the two paths in the comparison. Then
$$
   3^{B^*_l}u_l\equiv U P_0\pmod{2^{r_l}},\qquad
   \log|u_l|\le r_l-\gamma(B^*_l-A_l)+M_0 .                       \tag{16}
$$
Indeed the difference at the start is $3^{B^*_l-A_l}v_l$.
In the ternary case $r_l=h-J_{i_l}$ and
$$
   2^{i_l+w+2}u_l\equiv UP_0\pmod{3^{r_l}},\qquad
   \log|u_l|\le\gamma r_l-w+M_0,                               \tag{17}
$$
since the difference at the start is $2^w v_l$.
These follow also from PD (9) and TM (7). All $u_l$ are nonzero,
since the moduli have binary logarithm greater than $M_0$ for
small $c_1$. Throughout $M_0/w$ can be made as small as needed
by the choice of $c_1$ and the large-$n$ threshold.

In the binary case take $W_l=3^{B^*_l-B^*_1}u_l$ with arbitrary unit,
$W_l=3^{B^*_l}u_l$ with prescribed ends. In the ternary case take
$W_l=2^{i_l-i_1}u_l$ with arbitrary unit,
$W_l=2^{i_l+w+2}u_l$ with prescribed ends. Write $W_l=B^{e_l}u_l$
with $B=3$ in the binary case and $B=2$ in the ternary case. The ternary $r_l$ decrease
strictly by (15), since $r_l-r_{l+1}=p b_l+O(2\eta w)$
with absolute error at most $2\eta w$. In the binary cases
$B^*_{l+1}-B^*_l$ satisfies the same estimate. Subtraction yields
$$
 \begin{aligned}
  W_{l+1}-W_l&=B^{e_l} b^{r_{l+1}} C_l,\qquad C_l\in\mathbb Z,\\
  \log\max(1,|C_l|)
  &\le
  \begin{cases}
      \gamma p(b_l-w)+4\gamma\eta w+M_0+1&\text{binary},\\
      b_l-w+2\gamma\eta w+M_0+1&\text{ternary}.
  \end{cases}                                                     \tag{18}
 \end{aligned}
$$
Here $b$ is the modulus prime. In the binary estimate the two
costs after division, before addition, are at most
$\gamma p(b_l-w)+4\gamma\eta w+M_0$ and
$b_l-\gamma pw+2\gamma\eta w+M_0$. Use $\gamma p>1$.
In the ternary case the costs are at most $b_l-w+M_0$ and
$\gamma p b_l-w+2\gamma\eta w+M_0$. Use $\gamma p<1$.
It follows that for every nonzero difference
$$
 e_l\le v_B(W_{l+1}-W_l)\le e_{l+1}-c_3w,                        \tag{19}
$$
for some $c_3>0$. The last term $W_s$ has valuation at least $e_s$.

### 4.2. The product and the prescribed-end correction

Use the nonzero coordinates of
$$
                (W_1-W_2,\ldots,W_{s-1}-W_s,W_s)
$$
as a vector, except that in either prescribed-end setting we
**prepend** $P_0-W_1$. Write $H$ for the largest absolute entry,
$S$ for the sum, and $d_0$ for the dimension. At $2,3$ use all
coordinate forms. At infinity replace a largest coordinate
by the sum. Denote the product of the absolute values of all
these forms at their indicated places by $\mathcal P$.

First consider the two arbitrary-unit cases. Since $H\ge |W_s|$
and $S=W_1$, removing the indicated powers of two and three gives
$$
 \mathcal P\le\frac{|S|}{H}|u_s|\prod_{l<s}\max(1,|C_l|)
      \le |W_1| B^{-e_s}\prod_{l<s}\max(1,|C_l|).
$$
Taking binary logarithms and using (16)–(18), the upper bounds
are respectively
$$
 \begin{cases}
 r_1-\gamma p s w+O(K\eta w+K(M_0+1))&\text{binary},\\
 \gamma r_1-s w+O(K\eta w+K(M_0+1))&\text{ternary}.
 \end{cases}                                                      \tag{20}
$$
Indeed in the first case $B^*_s-B^*_1=p\sum_{l<s} b_l+O(2\eta w)$
and in the other $e_s=\sum_{l<s} b_l$. In the first case
$r_1\le n$, in the second $\gamma r_1\le \gamma h\le(1-\gamma\epsilon)n$.
Also $Kw/n$ is arbitrarily close to one from below for large
enough $K$ in these two settings. Choose $\delta$ small in terms
of the margins, $K$ sufficiently large, and then $\eta,c_1$
sufficiently small. Both upper bounds are at most $-c_4 N$.

In the two remaining settings $U=1$. Now $r_1$ could be much
larger than the available length $N$. For binary sources we have
$$
   W_1-P_0=2^{r_1}C_0,\qquad
    \log|C_0|\le\gamma A_1+M_0+1,\qquad
    v_3(W_1-P_0)=v_3(P_0)\le B^*_1-c_3w.                           \tag{21}
$$
Indeed (16) gives the size and divisibility, and
$B^*_1\ge p w-\eta w$ while $v_3(P_0)\le M_0/\gamma$.
In particular the added entry is nonzero. The sum is now
$P_0$, so
$$
 \begin{aligned}
 \log\mathcal P
 &\le \log P_0-\gamma B^*_s+\log|C_0|
                           +\sum_{l<s}\log\max(1,|C_l|)\\
 &\le -\gamma p s w+O(K\eta w+K(M_0+1))\le-c_4 N .               \tag{22}
 \end{aligned}
$$
Here $B^*_s-A_1=p(i_s-i_1+w)+O(2\eta w)$. The number of prescribed
ones in the initial string cancels.

For ternary residues (17) gives instead
$$
 W_1-P_0=3^{r_1}C_0,\qquad
 \log|C_0|\le i_1+2+M_0+1,\qquad
 v_2(W_1-P_0)=v_2(P_0)\le M_0\le e_1-c_3w.                     \tag{22a}
$$
Indeed $e_1=i_1+w+2$ and $u_1$ has the saving $w$ in (17).
Now (18) yields
$$
 \begin{aligned}
 \log\mathcal P
 &\le \log P_0-(i_s+w+2)+\log|C_0|
                           +\sum_{l<s}\log\max(1,|C_l|)\\
 &\le -s w+O(K\eta w+K(M_0+1))\le-c_4 N .                      \tag{22b}
 \end{aligned}
$$
The initial position and depth have canceled. In both arguments
the added entry uses the unmodulated rational frequencies.
At a general unit $U$ the small initial sum $P_0$ would no
longer suffice.

In all cases the vector has $d_0\le K+1$ entries with consecutive
exact $B$-adic valuations separated by at least $c_3w$ in
increasing order, by (19), (21) and (22a). No nonempty subsum
vanishes. Write $n_*=n$ for binary sources and $n_*=n+h$ for
ternary residues. Then
$$
                  \mathcal P\le 2^{-c_4N},\qquad
                          \log H\le C_5 n_*,                     \tag{23}
$$
the latter directly by (16)–(18) and the definitions.

### 4.3. Excluding the vector

Divide by the positive gcd $G$ of the entries. This cannot
increase $\mathcal P$, since $G|G|_2|G|_3\ge1$. The new product
is at least $1/H'$ with $H'=H/G$, since each nonzero integral
coordinate contributes a factor at least one before replacing
a largest real coordinate by the nonzero integral sum.
Consequently $d_0\ge2$ by the product formula and
$$
                  c_4 N\le\log H'\le C_5 n_*.                   \tag{24}
$$

For fixed $K$ and $N\ge\epsilon n$ use Evertse's Theorem 2
cited in §1.1 with $\mathbb Q$ and both sets of places equal
to $\{\infty,2,3\}$, on this primitive vector. The finite local
maxima at $2,3$ equal one. Thus for every $\varepsilon>0$ the
product of the parts prime to six of the coordinates and of
their sum is at least $c(K,\varepsilon)(H')^{1-\varepsilon}$.
In the product of forms we divide this by $H'$ and remove
the factors $|\sum x_i|_2|\sum x_i|_3\le1$ for the primitive
coordinates $x_i$. Hence the product is at least
$c(K,\varepsilon)(H')^{-\varepsilon}$. Choosing
$\varepsilon$ so small that $\varepsilon C_5 n_*\le c_4N/2$
contradicts (23) for large $n$, since $n_*/N$ is bounded in
Theorem 1.

For the effective form use AJ Theorem 3. With the natural
logarithmic projective height $\ln H'$ and row-height bound
zero, divide the product by $(H')^{d_0}$. The normalized product
is at most $(H')^{-d_0-\mu_0}$ with $\mu_0=c_4N/(C_5 n_*)$.
AJ (3) gives the required threshold on $\ln H'$ with binary
logarithm at most $C_6(K+1)^{12}(n_*/N)^4$. Thus if
$$
           (K+1)^{12}(n_*/N)^4\le c_6\ln n                         \tag{25}
$$
for a sufficiently small fixed $c_6>0$, (24) passes this
threshold. There is then a nonzero integer relation on the
entries whose coefficient height in natural logarithms is at
most $4^{K+1}(K+2)^2=o(w)$. A nonzero term of minimum $B$-adic
valuation is unique by (19), (21) and (22a), even after multiplication
by those coefficients. This is impossible. Lemma 3 follows.

## 5. Counting descriptions by distances

Let $\mathcal C_{\min}(d)$ be the minimum of (8) on all regular
paths for $d$. If there are none, only the irregular term below
is needed. Every regular path has a carry in each separating
window. Taking at least half of these windows with a whole
window between successive chosen ones, the selected carries
are spaced by at least $w/2$ pairs. The sum of
$\ln(1+d_i)$ over intervening distances is at least
$\ln(1+\sum d_i)$. Therefore
$$
                 \mathcal C_{\min}(d)\ge c_7K\ln n               \tag{26}
$$
for all nonzero factors, using $w\ge n^{1/2}$ and large $K$.

If $\mathcal C_{\min}(d)\le g$, on a witnessing path some
separating window has sum of costs at most $g/(\delta K)$.
Here count only the distances **between** nonzero carries in
the same window. A description of that window determines $d$.
Its location, endpoint counts, number of listed entries and
first entry need $O(\ln n)$ bits. For each later entry with
distance $D$ in pairs, the count increment is an integer in
$[0,2D]$ and the carry takes at most twelve values. The distance,
increment and carry can be written in $O(\ln(1+D))$ bits with
unique parsing, for example by giving the length of the binary
expansion in unary before its digits. Hence
$$
       \#\{d:\mathcal C_{\min}(d)\le g\}
                    \le n^{C_7}\exp(C_8 g/K).                   \tag{27}
$$
All constants here are independent of $K$, including the degree
of the polynomial. This estimate uses separation between paths,
not just uniqueness for a fixed realization.

By (9) the expected product for $d$ on regular paths is at most
$C\exp(-\lambda\mathcal C_{\min}(d))$. Use (26)–(27), grouping
the costs in intervals of length one, to sum the moduli. Provided
$K\ge2C_8/\lambda$ and is large enough in Lemma 3, the resulting
bound including irregular paths is
$$
  \mathcal S(Z,U,L)\ll
   \sqrt n\left(n^{C_7} e^{-c_8 K\ln n}
            + 2^{2L+1} K\exp(-c_2 N/K^2)\right).                \tag{28}
$$
Use the product on the segment and buffer, dropping the other
factors. The initial history may be arbitrary in (9). The
number of rational factors is at most $2^{2L+1}$. For the
fixed-total law, imposing the total costs $O(\sqrt N)$ by
Stirling at its mean. For the independent law this factor
is unnecessary. Decreasing $c_1$ in (14) makes the second
term negligible in all settings.

## 6. Choices of parameters

For (3) take $K$ sufficiently large in terms of $A$ and the
fixed parameters, then take $c_A$ small enough that
$c_A n\le c_1N/K^2$. The qualitative input in §4.3 suffices.
With AJ the threshold is effective by (25). For (4) use
$K=\lfloor c_9(\ln n)^{1/12}\rfloor$ with $c_9$ sufficiently
small for (25). Equation (28) now gives (4).

More generally in either prescribed-end setting replace
$N\ge\epsilon n$ and the upper bound on ternary depth by
$N\ge C_A n_*/(\ln n)^{1/4}$, $C_A$ sufficiently large, keeping
$h\ge J_a+pN$ in the ternary case. With AJ and fixed $K$ as for
(3), (25) holds, giving
$$
                        \mathcal S(Z,1,c'_A N)\ll_A n^{-A}.      \tag{29}
$$
In particular with all bits free this permits
$pn\le h\le c_A'' n(\ln n)^{1/4}$ for a small $c_A''>0$.
If $N\gg n_*/(\ln n)^\alpha$, $0\le\alpha<1/4$, one can take
$K$ a small constant times $(\ln n)^{(1-4\alpha)/12}$,
obtaining the saving $\exp(-c(\ln n)^{1+(1-4\alpha)/12})$
at $L=c_1 N/K^2$. These statements require no regularity of
the two prescribed strings.

## 7. Intervals and compositions

For the record let $\mathcal E$ denote the sum of conditional
moduli in (2) before averaging. If $Q\le2^L$ is a positive
integer prime to $b$, then uniformly for every circle interval
$I$ and integer $v$,
$$
 \left|\Pr([UQ^{-1}Z+v]_P/P\in I\mid\mathcal R)-|I|\right|
      \le C\{\epsilon_1+(|I|+2\epsilon_1)\mathcal E\},
                 \qquad \epsilon_1=\lfloor2^L\rfloor^{-1/3}.      \tag{30}
$$
Brackets give the least nonnegative representative. Indeed
convolve the inner and outer adjustments of the interval by
$\epsilon_1$ with the Fejér kernel
$H^{-1}|\sum_{l=0}^{H-1}e(lt)|^2$, $H=\lfloor2^L\rfloor$.
Its mass at distance greater than $\epsilon_1$ from zero is
$O((H\epsilon_1)^{-1})$, by the geometric sum. Adding and
subtracting that tail gives bounds with any endpoint convention.
The constant terms differ from $|I|$ by $O(\epsilon_1)$.
All nonconstant coefficients have modulus at most
$|I|+2\epsilon_1$, and the factors $l/Q$ for $0<|l|<H$ belong
to the list on reduction. This proves (30).

Thus the expected supremum of relative errors on intervals of
length at least $2^{-L/4}$ is $O(2^{-L/12}+\mathcal S)$, even
allowing the choice of $I,Q,v$ to depend on the record. To count
integers $x$ with one specified residue modulo $Q$ in addition
to $x\equiv UZ\bmod P$, write $x=a_0+Qt$ and remove all full
periods $P$ in the $t$ variable. Equation (30) on the remainder
gives the relative estimate whenever $QP/|I|\le2^{L/4}$ for
the original integer interval. For a fixed $Q$ of arbitrary
size in the arbitrary-unit settings we may absorb $Q^{-1}$
into the unit and use the list with denominator one. This
proves (5) by choosing $c'_A$ sufficiently small. For different
intervals of lengths at most $M$ on all $Q$ classes the sum
of the absolute conditional count errors is at most
$$
          C\left\{\frac{M}{P}\mathcal E+
                         Q\epsilon_1(1+\mathcal E)\right\},      \tag{31}
$$
since the main error for one class is proportional to its
interval length divided by $QP$. In (31) take the unit already
adjusted when using the arbitrary-size version for a fixed $Q$.

For uniform positive compositions $g_1+\cdots+g_j=n$ with
$j/n$ in the stipulated negative-drift range, (3)–(4) hold
for $\sum_{i=1}^j 3^{i-1}2^{-g_1-\cdots-g_i}$ at the ternary
depths of Theorem 1. Indeed impose the last bit one, at cost
$n/j$, after revealing its pair if needed. The argument used
only the segment and its buffer, leaving this last pair free
to be prescribed separately. Conditioning on that last bit
gives exactly the uniform composition. For independent gaps
of mass $p(1-p)^{g-1}$ and depth $j$, the same conclusions
hold with $j$ in place of $n$ by conditioning on their sum.
Outside fixed proportional bounds on the sum, chosen so the
ratio $j/n$ stays in a slightly larger compact part of
$(0,1/\gamma)$ on the retained event, the cost is $O(e^{-c j})$
by the geometric exponential moments. Decrease the linear
list constant to absorb this tail after summing the list.

These precision statements concern high digits at a given
resolution. They do not control all conditional probabilities
after the lower digits have been specified.
