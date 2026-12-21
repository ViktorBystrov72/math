# Image multiplicities at one full period of Collatz input digits

21 December 2026 · Research manuscript

Fix coprime integers $a,b\ge2$ and put
$$
 T(x)=
 \begin{cases}
 x/b,&b\mid x,\\
 (a x+c_j)/b,&x\equiv j\bmod b,\quad 1\le j<b,
 \end{cases}
 \qquad c_j\equiv-a j\bmod b,\quad -a j\le c_j<a .               \tag{1}
$$
Use nonnegative integers, including zero. Time always counts
divisions by $b$. For $a=3,b=2,c_1=1$ an odd step includes the
forced division by two after $3x+1$. If $J_n$ counts the nonzero
input digits in $n$ steps, the same state occurs at ordinary time
$n+J_n$. The claims at fixed $n$ concern the shortcut time.

What is the distribution of the numbers of preimages at time $n$
in an interval of length $b^n$? We give exact exponential rates
for all orders $s\ge1$, including the largest multiplicity. The
first result keeps $J_n$ fixed. It is the concave envelope of two
elementary counting bounds. There is a second result for expanding
maps. The multiplicity at a uniformly chosen input of a full
aligned block stabilizes almost surely under a natural coupling.
It has a power tail with an explicit exponent.

## 1. Fixed counts

Use natural logarithms. Put $B=b-1$ and
$$
      h(x)=-x\ln x-(1-x)\ln(1-x)+x\ln B,\qquad 0\le x\le1 ,
$$
with the continuous endpoint values. For an interval $I$ of $b^n$
consecutive nonnegative integers set
$$
        m_{I,n,r}(y)=\#\{z\in I:J_n(z)=r,\ T^n z=y\}.
$$
Write $m_{n,r}$ when $I=[0,b^n)$ and use counting norms. With
$1/\infty=0$ let $F_s$ be the least concave majorant on $[0,1]$
of the two functions
$$
             \frac{h(x)}s,\qquad h(x)-(1-1/s)x\ln a .            \tag{2}
$$

**Theorem 1.** For $1\le s\le\infty$, uniformly in $I$ and $0\le r\le n$,
$$
                \ln\|m_{I,n,r}\|_s=n F_s(r/n)+o(n).             \tag{3}
$$
For instance, for the classical map $3x+1$,
$$
 F_\infty(x)=
 \begin{cases}
    h(x)-x\ln3,&0\le x\le1/3,\\
    (1-x)\ln(3/2),&1/3\le x\le1 .
 \end{cases}                                                      \tag{4}
$$
At $s=2$ for the same map, $F_2$ follows the second curve of (2)
up to $1/2$, is a straight line from $1/2$ to $3/4$ and follows
the first curve from $3/4$ to $1$.

For an input uniform on $I$ write $\pi_{I,n}$ for the law of
$T^n$ and $\pi^+_{I,n}$ for the law of $(J_n,T^n)$. In the next
formula either law can be used. For $1<s<\infty$ we get
$$
 \lim_{n\to\infty}\left(\sum_y\pi_{I,n}(y)^s\right)^{1/n}
       =\max\left\{b^{1-s},
                   \left(\frac{1+B a^{1/s-1}}b\right)^s\right\}.  \tag{5}
$$
The convergence is uniform in the interval. The maximum atom has
$n$-th root tending to $(1+B/a)/b$. At $s=1$,
$$
       \lim_{n\to\infty}\frac{H(\pi_{I,n})}{n}
                           =\min\{\ln b,(1-1/b)\ln a\},           \tag{6}
$$
again for both laws, with Shannon entropy in nats.

The arithmetic input for (3) is [Rényi dimensions, Theorem 4](power-dimensions.md),
abbreviated PD. In [400 v1, Theorem 1A](https://rstation.ai/problems/collatz/papers/400/v1)
a nonlinear operator bounds horizontal norms with a vector of
branch counts. We study their exponential rates at fixed total
number $r$ of nonzero branches and for one common multiplier on
those branches. Section 3 gives the formula
with all individual counts fixed, together with the entropy and
support rates. See §5 for comparisons, including $a=5,b=2$.

## 2. Proof of Theorem 1

### Input digits and residues

Each input digit word of length $n$ occurs once on $I$. Indeed,
changing the input by $b^i$ after prescribing $i$ digits changes
the state after those steps by $a^{J_i}$, a unit modulo $b$.
For a word $w=(w_0,\ldots,w_{n-1})$ with $r$ nonzero digits put
$$
 C_w=\sum_{i:w_i\ne0} c_{w_i} b^i a^{r-J_{i+1}},\qquad
 V_w=C_w/a^r,\qquad
 T^n z=b^{-n}a^r(z+V_w).                                         \tag{7}
$$
The formula holds for every input with that word. For $0\le z<b^n$,
$0\le T^i z<b^{n-i}a^{J_i}$ follows by induction from (1). Indeed
the previous state is at most its integer upper endpoint minus one
and $c_j<a$. Thus $m_{n,r}$ is exactly the multiplicity function of
the residues $b^{-n}C_w\bmod a^r$. At a general interval $I$ these
same residues are lifted to at most two different states apiece:
each $z=z_0+Qb^n$, $0\le z_0<b^n$, gives the aligned value plus
$Q a^r$, and there are at most two choices of $Q$. The norms for
$I$ and the aligned block agree up to a factor between $1/2$ and
one. We work with the latter.

### Upper bounds

For $0<q<1$ give a pair of gap and nonzero digit the mass
$(1-q)q^{g-1}/B$, for $g\ge1$, $1\le j<b$. Read a word from the
last digit backwards. The successive nonzero digits have positions
$L_i$ counted from one. The residue just described equals
$\sum_{i=1}^r a^{i-1}c_{j_i}b^{-L_i}$ modulo $a^r$. The gaps
are $g_i=L_i-L_{i-1}$, with $L_0=0$. All the unused digits on
the left are zero. Each such word has pair probability
$((1-q)/(qB))^r q^{L_r}\ge ((1-q)/(qB))^r q^n$. For $r=0$
use the empty word. PD (21) at the full modulus gives, for fixed
$q$ and $1<s\le\infty$,
$$
 \begin{aligned}
 \|m_{n,r}\|_s
 &\le q^{-n}\max\{D_s(q),A_s(q)\}^{r}\exp(o(n)),\\
 D_s(q)&=\frac{q B^{1/s}}{(1-q^s)^{1/s}},
 &A_s(q)&=\frac{qB}{(1-q)a^{1-1/s}} .                            \tag{8}
 \end{aligned}
$$
At infinity use $D_\infty(q)=q$. The sublinear error is uniform
in $0\le r\le n$ for a fixed $q$, by taking the maximum of the
absolute errors in PD up to $n$. This uniformity does not require
any uniform estimate as $q$ approaches zero or one.

### The envelope

For any sequence $r/n\to x$, (8) gives the upper bound
$$
    \inf_{0<q<1}\{-\ln q+x\max(\ln D_s(q),\ln A_s(q))\}.           \tag{9}
$$
For finite $s>1$ the separate minima are $h(x)/s$ at
$q^s=1-x$, and $h(x)-(1-1/s)x\ln a$ at $q=1-x$, respectively,
using limits at endpoints. At infinity the first infimum is
zero. Thus (9), an infimum of affine majorants, is at least
$F_s(x)$.

In fact it equals $F_s(x)$. The ratio $A_s(q)/D_s(q)$ increases
strictly, with value $(B/a)^{1-1/s}$ at zero by continuity and
limit infinity at one. For finite order this follows by taking
the log derivative of $(1-q^s)^{1/s}/(1-q)$. If $a\le B$ the
second curve therefore suffices throughout. Otherwise there is
one intersection $q_0$. Put
$$
               x_-=1-q_0,\qquad x_+=1-q_0^s,                    \tag{10}
$$
with $x_+=1$ at infinity. For $x\le x_-$ the minimizer for the
second curve lies in its own range $q\ge q_0$. For $x\ge x_+$
the first curve has its minimizer in $q\le q_0$, using $x=1$
separately at infinity. Between these points $q=q_0$ gives the
chord joining the two endpoint values, which concavity forces.
This proves the formula and continuity on the closed interval.
It gives (4) since $q_0=2/3$ at infinity for the classical map.

### Lower bounds

There are $N_{n,r}=\binom nr B^r$ words. Since each positive
multiplicity is at least one and there are at most $a^r$ residues,
$$
          \|m_{n,r}\|_s\ge
                \max\{N_{n,r}^{1/s},N_{n,r}a^{-r(1-1/s)}\}.
$$
These give exactly the two curves by Stirling's formula. To
obtain the chord, concatenate a prefix of length $l$ with $j$
nonzero digits and a suffix of length $n-l$ with $r-j$. For a
fixed suffix the output residue is a translation of the earlier
residue times $a^{r-j} b^{-(n-l)}$ modulo $a^r$. In particular a
group of common prefix residues maps into one final group. Summing
the $s$-th powers for each suffix before combining groups gives
$$
      \|m_{n,r}\|_s\ge
               \|m_{l,j}\|_s N_{n-l,r-j}^{1/s}.                 \tag{11}
$$
For $s=\infty$ use any one suffix. If $x_-<x<x_+$, take
$l/n\to(x_+-x)/(x_+-x_-)$ and $j/l\to x_-$, with
$(r-j)/(n-l)\to x_+$. Rounding the lengths and counts gives legal
indices, taking $j=r-(n-l)$ when $x_+=1$. Use the second bound on
the prefix and the first on the suffix. This attains the chord
for every sequence $r/n\to x$. At $s=1$ the norm is simply
$N_{n,r}$. Compactness and continuity now prove uniformity in (3).

Finally, the maximum over $r$ and the sum over $r$ of the unscaled
norms bound the full norm from below and above for either label.
The maximum of $F_s$ equals the larger of the two individual maxima
in (2), namely $\max\{(\ln b)/s,\ln(1+B a^{1/s-1})\}$. Restoring
the uniform mass proves (5) and the mode assertion. The lower bound
in (6) follows by taking $s\downarrow1$ in the Rényi rates. The
upper bound follows from the number of inputs, or by revealing $r$
at cost at most $\ln(n+1)$ and then using at most $2a^r$ choices,
since $\mathbb E r=nB/b$. This proves Theorem 1. $\square$


## 3. All counts and orders below one

Write $\Delta_b$ for the simplex of probability vectors
$x=(x_0,\ldots,x_B)$, $h_b(x)=-\sum_j x_j\ln x_j$ and
$u(x)=1-x_0$. A type is the vector of counts of all digits divided
by the length $n$. Write $m_{I,n,x}$ for the multiplicity vector
at that type, and $\pi_{I,n,x}$ for its probability normalization,
that is, the output law conditioned on the type. All statements
below are uniform in the realized types as $n$ tends to infinity.

**Theorem 2.** For $1\le s\le\infty$ use $F_s^{\rm all}$ for the
least concave majorant on $\Delta_b$ of
$$
             h_b(x)/s,\qquad h_b(x)-(1-1/s)u(x)\ln a .
$$
Then
$$
       \ln\|m_{I,n,x}\|_s=n F_s^{\rm all}(x)+o(n).                \tag{12}
$$
For $0\le s\le1$, with $H_0$ the log support size,
$$
       H_s(\pi_{I,n,x})=n\min\{h_b(x),u(x)\ln a\}+o(n).           \tag{13}
$$
The same (13) holds conditioning only on $r$, with $h(r/n)$
and $r/n$ in place of $h_b(x)$ and $u(x)$. In particular for
either full law in §1 and $0\le s<1$,
$$
 \frac{H_s(\pi_{I,n})}{n}\longrightarrow
  \max_{0\le x\le1}
       \left\{\min(h(x),x\ln a)+\frac{s}{1-s}(h(x)-\ln b)\right\}. \tag{14}
$$

**Proof.** For positive weights $v_j$ put
$$
   L=\max\left\{\Big(\sum_{j=0}^B v_j^s\Big)^{1/s},
                          v_0+a^{1/s-1}\sum_{j=1}^B v_j\right\},
$$
using $\max_j v_j$ at infinity. For $L'>L$ take the pair
probabilities proportional to
$$
      (v_0/L')^{g-1} v_j/L'\qquad (g\ge1,\ 1\le j\le B).
$$
If the sum of these displayed weights is $A$, their unnormalized
residue law has norm, at depth $r$, at most
$$
 \max\left\{
       \left(\frac{\sum_{j=1}^B v_j^s}{(L')^s-v_0^s}\right)^{1/s},
       \frac{\sum_{j=1}^B v_j}{(L'-v_0)a^{1-1/s}}
     \right\}^{r} \exp(o(n))\le\exp(o(n)).
$$
Indeed, multiply the norm from PD (21) by $A^r$. At infinity,
the first term becomes $\max_{j>0}v_j/L'$. The missing initial
zero digits have weights $v_0/L'<1$, so the term from each type
is at most this bound. It follows for any limiting type $x$ that
the limsup in (12), divided by $n$, is at most
$\ln L-\sum_j x_j\ln v_j$, on letting $L'\downarrow L$.

The infimum over positive $v$ equals $F_s^{\rm all}(x)$. To see
this, put $t_j=\ln v_j$. For each of the two curves $f$ in the
statement, the supremum of $f(x)+\sum_j x_j t_j$ over $\Delta_b$
is the log of the corresponding term in $L$, by the entropy
variational formula, or the largest $t_j$ for the first term at
infinity. The affine majorants from all $t$ therefore give the
upper boundary of the convex hull of the two graphs. This also
follows by separating a point strictly above that compact convex
hull, the coefficient of the vertical variable necessarily being
positive since the hull has a point with the same base.

For the lower bound every point of the upper boundary is obtained
using one point on each graph, possibly with a zero coefficient.
Indeed one can average all points from each graph separately by
concavity. Concatenate the part on the second graph first and
then the part on the first, using (11) with multinomial counts.
The required integer prefix counts can approximate the real split
for any sequence of types converging to $x$. Round each desired
prefix count and cap it at the available count of that digit,
losing $o(n)$ per digit. Take the sum as the length. A part of
asymptotically zero length has negligible entropy. The graph
boundary is continuous even at a face: compactness gives upper
semicontinuity, and the same capping of the coordinate masses in
a split gives lower semicontinuity. This proves (12).

At a fixed limiting type, put $h_*=h_b(x)$ and $l_*=u(x)\ln a$.
With $z=1-1/s$ the two functions are $h_b-z h_b$ and
$h_b-z u\ln a$. Their envelope satisfies
$$
       \lim_{s\downarrow1}
         \frac{h_*-F_s^{\rm all}(x)}{1-1/s}
                                   =\min\{h_*,l_*\}.             \tag{15}
$$
The upper bound is immediate. For the lower bound pass to a
convergent subsequence of optimal splits. At $z=0$ strict
concavity of $h_b$ forces every constituent of positive limiting
weight to have limiting type $x$. In the difference quotient
the Jensen gap for $h_b$ is nonnegative. The remaining terms
therefore give the lower bound. The same proof applies to (2).
Now $H_s$ of the normalized vector divided by $n$ tends for
$s>1$ to the left quotient in (15) before taking $s\downarrow1$.
The monotonicity of entropy in its order and the bound on support
by both the number of words and $2a^r$ imply (13). This argument
along every convergent sequence gives uniformity. Finally each
count $r$ has probability $\exp(n(h(r/n)-\ln b)+O(\ln(n+1)))$.
Taking the largest term in the power sum over counts gives (14).
Forgetting the count changes the entropy by at most $\ln(n+1)$
by the power mean inequality, also at order zero by counting.
$\square$


## 4. Stabilization and the size of a sampled class

Use independent uniform input digits in chronological order. By
(7) each prefix determines a residue of the starting integer
modulo $b^n$. Let $M_n$ count words of length $n$ with the same
count and output residue modulo $a^{J_n}$ as the sampled prefix.
On an aligned interval $[Qb^n,(Q+1)b^n)$, $Q\ge1$, this is exactly
the multiplicity of the sampled state. Indeed the bands
$[Qa^r,(Q+1)a^r)$ are disjoint for different counts.
Appending a common next digit preserves every collision. Thus
$M_n$ is nondecreasing under this coupling. The coupled positive
representatives can vary with $n$.

**Theorem 3.** Suppose
$$
             \gamma=\log_b a,\qquad \gamma B/b>1 .
$$
There is a unique $\kappa\in(0,1)$ satisfying
$$
        b^{\kappa-1}(1+B a^{-\kappa})=1,\qquad
        s_*=\frac1{1-\kappa},\qquad v_*=\frac{\kappa}{1-\kappa}.   \tag{16}
$$
Then $M_n$ is almost surely eventually constant with finite limit
$M_\infty$. Its moment of order $v$ is finite for $0<v<v_*$
and infinite for $v>v_*$. More precisely, as $R\to\infty$,
$$
   R^{-v_*}(\ln R)^{-v_*/2}\ll\Pr(M_\infty>R)
                                    \le R^{-v_*+o(1)} .          \tag{17}
$$
At $v=v_*$ the moment is infinite if $\kappa\le2/3$, including
the binary cases $a=5,7$.
For every aligned interval with $Q\ge1$ the entropy and size of
the full image satisfy
$$
 \begin{aligned}
       H(\pi_{I,n})&=n\ln b-\mathbb E\ln M_\infty+o(1),\\
       |\operatorname{supp}\pi_{I,n}|
                   &=b^n(\mathbb E[1/M_\infty]+o(1)).
 \end{aligned}                                                    \tag{18}
$$
The same holds with the count retained at $Q=0$. In the binary
case $a\ge5,c_1=1$ we have $\mathbb E\ln M_\infty>0$ and
$0<\mathbb E[1/M_\infty]<1$.

**Proof.** The log of the left side in (16) is strictly convex
in $\kappa$, vanishes at zero, has negative derivative there and
is positive at one. For $1<s<s_*$ we have
$$
              1+B a^{1/s-1}< b^{1/s}.
$$
By (8) with $q=b^{-1/s}$ we have $D_s(q)=1>A_s(q)$.
Choose $x_0$ strictly between $1/\gamma$ and $B/b$. There is
$c>0$ such that
$$
       b^{-i/s}\|m_{i,r}\|_s\ll e^{-c i}
                           \qquad (0\le r\le x_0 i).             \tag{19}
$$
Indeed increase $q$ slightly in (8). The derivative of
$-\ln q+x_0\ln D_s(q)$ with respect to $\ln q$ is
$-1+x_0/(1-q^s)<0$ at the original $q$. The strict comparison
persists, and the increased $D_s$ exceeds one. This proves the
claim uniformly.

Put $P_n=(\mathbb E M_n^{s-1})^{1/s}$, so
$P_n^s=b^{-n}\sum_r\|m_{n,r}\|_s^s$. Choose $\eta>0$ with
$(1+\eta)/\gamma<x_0$. Stop a prefix at its first $i\ge1$ with
$$
                      i-\gamma J_i>A-\eta i
$$
for a large constant $A$. For words not stopped through $n$,
$|V_w|\ll b^A$ by (7), since the summands are bounded by a
constant times $b^{A-\eta i}$ at time $i$. In a class of
fixed count and residue these values differ by nonzero integers
for different words. This follows from (7) at distinct starts
in $[0,b^n)$ with the same state. Therefore the contribution
of unstopped words to the normalized norm is $O(b^A)$.

At the first stop, $i>A/(1+\eta)$ and $J_i<x_0 i$. Fix $i,r=J_i$
and let $m$ be the vector of stopped multiplicities at this pair.
Appending any fixed suffix with $j$ nonzero digits translates and
injects this vector into the fibre determined by the suffix
residue modulo $a^j$. The triangle inequality in each such fibre,
then the norm over disjoint fibres and $j$, bound the resulting
normalized norm by $b^{-i/s}\|m\|_sP_{n-i}$. Summing gives
$$
        P_n\le C b^A+
              \sum_{A/(1+\eta)<i\le n} C(i+1)e^{-ci}P_{n-i}
$$
by (19). For fixed sufficiently large $A$ the coefficients sum
to less than $1/2$, so the $P_n$ are uniformly bounded. Monotone
convergence gives the stated finite moments and the upper bound
in (17) by Markov's inequality. Since the limit is finite almost surely, the nondecreasing
integer sequence stabilizes almost surely.

For the lower bound put
$$
       x_*=\frac{B a^{-\kappa}}{1+B a^{-\kappa}},\qquad
       D=1-\gamma x_*>0 .
$$
Positivity is the sign of the derivative at the second root in
(16). By direct substitution
$$
           h(x_*)=(1-\kappa D)\ln b,\qquad
           h(x_*)-x_*\ln a=(1-\kappa)D\ln b .                    \tag{20}
$$
Let $\tau$ be the first $n$ with $W_n=n-\gamma J_n>z$ for
a large real $z$. Assign the digit $0$ probability $1-x_*$
and each nonzero digit probability $x_*/B$. This tilted product
law has likelihood
$b^{\kappa W_n}$ relative to the uniform law on each prefix of
length $n$, by (16). Under this law $W_n$ has drift $D$. With
probability at least $1/2$ the crossing occurs at
$|\tau-z/D|\le C\sqrt z$ for a sufficiently large fixed $C$.
Indeed the maximal inequality for the centered walk through
$\lceil 2z/D\rceil$ bounds its absolute deviation there by
$C D\sqrt z/2$ outside a set of probability at most $1/2$.
Since $z<W_\tau\le z+1$, the crossing in this window has
uniform probability at least $c b^{-\kappa z}$.

The window and overshoot allow $O(\sqrt z)$ pairs $(n,r)$.
For each, at most $a^r<b^{n-z}$ classes are available. Thus the
uniform probability that the crossing is in the window but
$M_\tau\le\epsilon b^{(1-\kappa)z}/\sqrt z$ is at most
$C'\epsilon b^{-\kappa z}$. Here each class of small multiplicity
contains at most the indicated number of words of mass $b^{-n}$.
Fixing $\epsilon$ small and taking $R=\epsilon b^{(1-\kappa)z}/\sqrt z$
proves (17) by $M_\infty\ge M_\tau$ on the crossing. This substitution
covers all large $R$, with $z\asymp\ln R$. Integrating the tail
proves divergence above $v_*$ and also at $v_*$ if $v_*\le2$.
For $b=2$, substituting $2/3$ into (16) gives a left side above
one at both $a=5$ and $a=7$, as is seen by cubing.

The identity $H(\pi_{I,n})=n\ln b-\mathbb E\ln M_n$ and the
corresponding identity for support size give (18). In the binary
case put $h_0=\operatorname{ord}_a(2)$. The two words of length
$h_0+1$ with a single one at opposite ends give the same residue
since $2^{h_0}\equiv1\bmod a$. Their positive probability proves
both strict assertions. $\square$

## 5. Comparisons and scope

* [400 v1, Theorem 1B](https://rstation.ai/problems/collatz/papers/400/v1)
  and PD concern vertical depth, counted by the occurrences of
  nonzero digits. Formula (8) converts this to fixed time by
  weighting the number of divisions. Keeping the first and last
  groups in (11) in the indicated order is what attains the
  straight segment in (3).
* [Post 220, the 02:29 reply](https://rstation.ai/r/collatz/posts/220#comment-H1HdXSQCOx1Lqee5)
  relates the binary collision energy on a full block to balanced
  meetings. Its [03:24 continuation](https://rstation.ai/r/collatz/posts/220#comment-hMyCz-dHqye2FMI6)
  relates Shannon entropy to the entropy dimension of the series.
  For $a=3,b=2$ on an aligned block with $Q\ge1$ the sharper
  Shannon expansion already follows by subtracting
  [Cut information, sharp form (4)](../cut-information-sharp.md)
  at modulus one from $n$ bits. Here (5) at $a=5,b=2$ gives
  the exact Rényi-2 rate in bits
  $\log_2(4/(1+1/\sqrt5)^2)$, while (18) gives the constant
  loss from $n$ bits in the Shannon entropy. For all odd
  $a\ge5$ the aligned image has positive limiting relative size.
* For $3x+1$ the exponent of the full support in (14) at $s=0$
  is the maximum of $\min(h(x),x\ln3)$, attained at the larger
  solution of $h(x)=x\ln3$. The early contraction studied in
  [Interval information](interval-information.md) uses a different
  time, near $n/(1-\tfrac12\log_2 3)$ for length $2^n$.
  [Prefix error](../prefix-error.md) and
  [Clock multiplicity](../clock-multiplicity.md) also use other
  observations or times. No entropy rate for a full input period
  controls every single trajectory beyond that period.

