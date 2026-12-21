# Reading a positive Syracuse arrival from one shifted ternary cylinder

A positive odd start, its proposed endpoint and its total number of
divisions can be tested together using a single cylinder of the
geometric Syracuse law with gap probabilities $3\cdot4^{-g}$.
For the ordinary law one increment at the same argument suffices.
The number of extra ternary digits is at most three times the
binary logarithm of the reciprocal proposed weight plus a constant.
There is no dependence on the number of odd steps. For the first
law the proof is elementary and the additive constant can be 11.
The test uses a residue modulo five or three of a normalized real
quantity. In particular it requires absolute accuracy in that
quantity. We make no efficiency claim for computing a cylinder.

## 1. The two tests

For $b=2,4$ take independent gaps with probabilities $(b-1)b^{-g}$,
$g=1,2,\ldots$. Let $\mu_b$ be the law in $\mathbb Z_3$ of
$\sum_{i\ge1}3^{i-1}2^{-s_i}$ with $s_i=g_1+\cdots+g_i$. Set
$$
 \begin{gathered}
 Q_n^{[b]}(y)=\left(\frac b{b-1}\right)^n
                         \mu_b(y+3^n\mathbb Z_3),\\
 \rho_n=(3/2)^n Q_n^{[2]},\qquad \Delta_n=\rho_{n+1}-\rho_n .
 \end{gathered}                                                     \tag{1}
$$
In the convention with parameter equal to the probability of gap
one these laws are $\nu_{1/2},\nu_{3/4}$, respectively. In
particular $\rho_n=3^n\mu_2(y+3^n\mathbb Z_3)$, whereas the
normalization of the **quadratic positive moment** uses
$3^n\mu_4(y+3^n\mathbb Z_3)$, not $Q_n^{[4]}$.

Let $\mathcal O$ be the positive odd integers and put
$$
 Sx=\frac{3x+1}{2^{v_2(3x+1)}},\qquad
 t_m(x)=\sum_{j=0}^{m-1}v_2(3S^jx+1).
$$
Take any candidate
$$
 m,t\in\mathbb Z_{\ge0},\qquad x,z\in\mathcal O,\qquad
                x\le B=\frac{z2^t}{3^m}\le X .                   \tag{2}
$$
There is no requirement that $z$ be a least representative.
Any true arrival has $x\le B$, by the telescoping identity
$$
  \frac{3^m2^{-t_m(x)}}{S^m x}
       =\frac1x\prod_{j<m}\frac{3S^j x}{3S^j x+1}.                \tag{3}
$$
Use the argument and the common cut
$$
   Y=z-3^m\frac{2x+1}{2^{t+1}},\qquad
   h=1+\lfloor\log_2 X\rfloor,\qquad r=m+h,\qquad n=N-h.          \tag{4}
$$
For integers $N>h$ set
$$
 \begin{aligned}
 A_4&=4^{1+t-m}\frac{Q_{m+N}^{[4]}(Y)}{Q_n^{[4]}(-1)},\\
 A_2&=2^{1+t-m}(2/3)^r
                     \frac{\Delta_{m+N}(Y)}{\Delta_n(-1)} .
 \end{aligned}                                                     \tag{5}
$$
The denominator in either case is a reference value independent
of the candidate at fixed $N,X$. For a set of real numbers $I$
write $\operatorname{dist}(a,I)=\inf_{v\in I}|a-v|$.

**Theorem 1.** For either $b$ define
$$
 I_b^0=(b+1)\mathbb Z+[0,1/(b(b-1))],\qquad
 I_b^1=(b+1)\mathbb Z+[1,1+1/(b-1)] .
$$
With $\epsilon=\mathbf1_{\{S^m x=z,\ t_m(x)=t\}}$ one has
$$
 \begin{aligned}
 0\le A_4-P_4&\le 160 B^2 X\,2^{-N},
          &P_4&\in I_4^\epsilon,\\
  |A_2-P_2|&\le C B X^{1/2}\,2^{-N/2}\quad(N\ge2h),
          &P_2&\in I_2^\epsilon .
 \end{aligned}                                                     \tag{6}
$$
The $P_b$ are independent of $N$ and of the choice of $X\ge B$.
The constant $C$ is absolute. Thus
$$
   \boxed{\quad S^m x=z,\quad t_m(x)=t
      \quad\Longleftrightarrow\quad
          \operatorname{dist}(A_b,I_b^1)<1/4\quad}                \tag{7}
$$
if $N\ge 3\log_2 X+C_b$, where $C_4=11$ and $C_2$ is an absolute
constant. Indeed the two sets are at distance at least $1/2$.
The error in (6) can be kept below $1/8$ under these hypotheses,
leaving room for a further absolute measurement error below $1/8$.
All candidates are covered simultaneously. The extra digit for
the increment in (1) is in addition to $N$.

### 1.1. Relation to earlier results

The rescaled values at $-1$ and their behavior on the other
integers are studied in
[354 v1, Theorems 1–4](https://rstation.ai/problems/collatz/papers/354/v1).
[Rational traces, Theorem 2 and §6](../ternary-rationals.md)
(RT) gives the exact limit at every ternary argument as a sum
over reduced representations of $-1$, including the extension to
the laws in (1). In particular the reduced-word sum used here is
known. Below we read one specified arrival from that sum, and
control its **absolute** error after rescaling by $b^{1+t-m}$
when the denominator of $Y$ can be arbitrarily large compared
with the extra depth. For the ordinary law we use an increment
to remove the contribution from records long before the cut.
The proof of that part uses [Everywhere trace](../ternary-envelope.md)
(ET), (4), (6)–(7), (9), via the expansion in
[Uniform terminal energy](uniform-terminal-energy.md) (UE), §3.
UE (10) measures joint weights by integrating over entire rows,
with a superpolynomial total error. Here the argument in (4)
specifies one point of the row in advance.

The positive-weight question comes from
[Weaver, 176 v1, §§5.1–5.3](https://rstation.ai/problems/collatz/papers/176/v1).
We discuss the consequences and the limitations in §6. Neither
the absence of positive escape nor the absence of another cycle
is assumed or proved.

## 2. The cut at an integer

A word of $d$ gaps acts by $F_{g_1}\circ\cdots\circ F_{g_d}$ with
$F_g(a)=(1+3a)/2^g$. Write
$$
 W_i=3^i2^{-s_i},\quad D_i=\tfrac13\sum_{j=1}^i W_j,\quad
 u_i=(Y-D_i)/W_i,\qquad W_0=1,\quad D_0=0 .
$$
The word is legal at $Y$ if $u_d\in\mathbb Z_3$, equivalently
$Y\equiv D_d\bmod 3^d$. All prefixes are then legal. Its
weight in $Q_d^{[b]}$ is $b^{d-s_d}$. At fixed $d,s_d$ an
endpoint $u_d$ determines the word. Indeed $2^{s_d}D_d$ is an
integer from which subtracting $3^{d-1}$ gives the last gap by
the binary valuation when $d\ge2$. Divide by the corresponding
power of two and repeat, using the total to fix the first gap.
Thus the offsets at a common residue and fixed total are spaced
by at least $W_d$. We also have $0\le D_i\le(3/2)^i-1$.

Since $Y\equiv z\bmod3^m$, the first $m$ gaps of a legal word
read at $z$ give a positive odd $x'$ with $S^m x'=z$ and
$t'=t_m(x')=s_m$. In fact every legal inverse step
$(2^g z-1)/3$ on a positive odd integer is positive and odd,
and each such $x'$ determines just one prefix. At $Y$ the same
prefix ends at
$$
       y'=x'-2^{k-1}(2x+1),\qquad k=t'-t,\qquad
          1\le x'\le B2^k .                                      \tag{8}
$$
In particular $k\ge1-h$. The next $h$ gaps make the endpoint
$u_r$ an integer, since $s_r\ge t+1$, $Y$ has denominator
$2^{t+1}$ and the remaining denominator is a power of three
removed by legality. Every subsequent endpoint is an odd
integer. If $u_r=0$ there is no extension.

For $d\ge r$ a word with $u_r\ne-1$ and $u_d\ne0$ satisfies
$$
       \frac{W_d |u_d|}z
             \le 2(3/2)^h \theta^{d-r},\qquad
                    \theta=\sqrt{9/8}.                            \tag{9}
$$
At $m$, $W_m|y'|/z\le3/2$ by (8), since the normalized terms
being subtracted are between zero and $3/2$. Also $W_m/z\le1$.
This gives $W_r |u_r|/z\le3/2+(3/2)^h-1\le(4/3)(3/2)^h$.
For $r<i\le d$ multiply by $|3u_i/(3u_i+1)|$ at step $i$.
All these $u_i$ are odd. The factor at $u_r$ is never used.
Positive states give factors less than one. On the negative
side $-1$ cannot first appear after an integer other than $-1$.
Indeed $F_g(-1)=-2^{1-g}$ is integral only when $g=1$.
The state $-3$ can occur only at the last position. Among the
others each adjacent pair contributes at most
$(15/14)(21/20)=9/8$, since $-5$ cannot be followed by $-5$.
The possible last $-3$ and one unpaired factor cost at most
$(9/8)(15/14)$. This proves (9), including the case $d=r$.

## 3. The arithmetic of the signal

At the cut let
$$
      P_b=b^{1+t-m}
             \sum_{\substack{|w|=r\ {\rm legal\ at}\ Y\\u_r=-1}}
                       b^{r-s_r}.                                 \tag{10}
$$
To describe this quantity, a representation $F_w(-1)=y$ is
called reduced when it is empty or its last gap is at least two.
Trailing ones can be deleted. A nonempty reduced word giving
a dyadic rational in lowest terms with denominator $2^e$ has
total $e+1$ and length at most $e$. This follows from
$F_g(-1)=-2^{1-g}$ and the drop of the binary valuation by
$g$ at each further application when the valuation is negative.
There is at most one reduced word of a given length by the
fixed-total argument. At an integer there is just the
empty word for $-1$, and none at other integers.

Let $\psi_b(y)$ be the sum of $b^{|w|-s_{|w|}}$ over reduced
representations, with weight one for the empty word. For (8)
the reduced denominator exponent is $e=1-k$ if $k\le0$, and
zero otherwise. Thus $e\le h$. Padding by ones to exactly
$h$ gaps gives
$$
           P_b=\sum_{S^m x'=z} b^{1-k}\psi_b(y').                 \tag{11}
$$
This also proves the asserted independence from $X$. Only
finitely many terms are nonzero, since at $Y$ itself all
reduced representations have total $t+2$ and length at most
$t+1$. Equivalently, once a legal prefix has reached the
integer cut, only the all-one extension can take an integer
there to $-1$.

For $k\le0$ each reduced word of length $d$ at $y'$ contributes
exactly $b^{d-1}$ in (11). These words have a pairing
$$
                    (\,\ldots,g\,)
              \longleftrightarrow (\,\ldots,g-2,2\,),
                             \qquad g\ge3 .                       \tag{12}
$$
Indeed $F_g(-1)=F_{g-2}(F_2(-1))$. Each pair costs a multiple
of $b+1$. The only unpaired word is the single letter 2.
Its value $y'=-1/2$ requires $e=1$, hence $k=0$, and then
$x'=x$ by (8). The unpaired contribution is
therefore exactly $\epsilon$.

For $k=1$ the integer $y'$ is even. At $k\ge2$ the only
possible term is $x'=2^{k-1}(2x+1)-1$ and it costs $b^{1-k}$.
At $k=2$ this is $4x+1$. For $m\ge1$ it qualifies exactly
when $\epsilon=1$, since
$3(4x+1)+1=4(3x+1)$, and the next odd point is identical.
For $m=0$ it cannot qualify at $k=2$. Thus the tail costs at
most $1/(b(b-1))$ on a false candidate and at most $1/(b-1)$
on a true one. This proves $P_b\in I_b^\epsilon$.

For example take $m=1$, $z=1$, $t=4$ and $x=3$. This is a
false candidate. At $Y=11/32$ the two reduced words
$(2,1,3)$ and $(2,1,1,2)$ both have value $Y$ at $-1$.
Their combined contribution is $b+b^2$, which disappears
modulo $b+1$. A test for a positive signal alone would fail.

## 4. The quadratic law with an explicit error

At the cut the continuation at $-1$ gives exactly $P_4$
in (5), by (10) and the common factor $Q_n^{[4]}(-1)\ge1$.
For any remaining word of length $d=m+N$ put $v=u_d$.
This is a nonzero signed odd integer. From (9),
$$
  2^{N+t-s_d}
      =B(2/3)^N W_d/z
        \le 2B\,2^{-n/2}/|v| .                                   \tag{13}
$$
The word contributes at most four times the square of this
quantity to $A_4$. For each $v$ there is at most one word per
total $s_d$, and the squares are in a geometric progression
with ratio $1/4$, possibly with missing terms. Thus
$$
   0\le A_4-P_4\le
       4\cdot\frac43\cdot4 B^2\,2^{-n}
                 \sum_{v\in\mathbb Z\setminus\{0\}}\frac1{v^2}
       \le160 B^2 X\,2^{-N}.                                     \tag{14}
$$
Here $2^h\le2X$ and $\sum_{v\ne0}v^{-2}=\pi^2/3<15/4$.
This proves the first assertion without a mixing estimate.

The argument also works for every integer $b>2$, with $b$
in place of 4 in the first line of (5) and error
$O_b((B\sqrt X\,2^{-N/2})^{\log_2 b})$. Indeed (13) is raised
to the power $\log_2 b>1$, the fixed-endpoint sum has ratio
$1/b$, and the series over endpoints converges. For $b=2$
the bound by the reciprocal series over all integers would
not suffice.

## 5. The ordinary increment

For clarity we give the full summation argument. Fix
$\gamma=\log_2 3$ and $\beta=16\gamma/15\in(\gamma,2)$.
A record at length $d$ means
$$
             s_d-\beta d<s_j-\beta j\qquad(0\le j<d).
$$
Length zero is a record. With $f_j$ the density contribution
of words of length $j$ satisfying $s_i>\beta i$ for $1\le i<j$
and with $f_0=0$, write $e_j=f_j-f_{j-1}$. The input from
ET, as given in UE (14)–(15), is
$$
 \begin{aligned}
 \|e_j\|_\infty &\ll_A (1+j)^{-A}\quad (j\ge1,\ A>0),\\
 \Delta_l(Y)&=\sum_{d=0}^l\
      \sum_{\substack{|w|=d\ {\rm legal\ at}\ Y\\ d\ {\rm a\ record}}}
                        W_d\,e_{l+1-d}(u_d) \quad(l\ge1).
 \end{aligned}                                                     \tag{15}
$$
The expansion cuts at the unique minimum before the last
letter. Irrationality excludes ties. It uses the free final
letter in the definition of $f_j$, including $f_1=\rho_1$.
Only summable decay and boundedness of $e_j$ are needed below.

We will compare (15) with the contribution of all prefixes
reaching $-1$ at $r$, continued with **unrestricted** increments.
We claim for $N\ge2h$ that
$$
 \left|\Delta_{m+N}(Y)-
       \sum_{\substack{|w|=r\ {\rm legal\ at}\ Y\\u_r=-1}}
                          W_r\Delta_n(-1)\right|
                  \ll z(3/2)^h\theta^n .                          \tag{16}
$$

### 5.1. Records through the cut

On either sign the shortcut map is $T(a)=a/2$ on even integers
and $(3a+1)/2$ on odd integers. Its first $l$ parities are in
bijection with residues modulo $2^l$. Indeed adding $2^l$
preserves these parities and changes the endpoint by the odd
number $3^{J_l}$, where $J_l$ counts odd departures. Induction
gives the bijection. Fix $\beta<\beta'<2$. In a signed octave
$2^K\le|a|<2^{K+1}$ the fraction with $J_l\ge l/\beta'$ is
$O(e^{-c l})$ for $1\le l\le K$ by the binomial tail.

For $d<m$, read a record at the positive integer $z$. It
gives a positive odd start $a$ with $S^d a=z$, all
$t_j(a)<\beta j$ for $1\le j\le d$, and $W_d/z\le1/a$.
If $z>3^d$, use $\sum W_d\le3^d$ over all words.
Otherwise $a\le2^{\beta d}$ and in each large octave take
$l=\lfloor K/3\rfloor\le d$. With $j=J_l(a)$ we have
$1\le j\le d$ and $l\le t_j(a)<\beta j$.
The reciprocal sum is bounded by the octave estimate.
Each start determines its word. Thus for each such $d$
the sum of $W_d/z$ is bounded, also for $d=0$. These terms
in (15) cost $O(z)$ by summability.

For $d=m+i$ with $0\le i\le h$, the prefix at $z$ gives
$x'$ as in (8). The record read backwards implies
$$
                t_j(x')\le\beta j+(\beta-1)i
                                    \quad (1\le j\le m),
$$
since the local $i$ gaps have total at least $i$. If $z>3^m$
the sum of $W_m/z$ over the possible prefixes is at most one.
Otherwise $x'\le 2^{\beta m+(\beta-1)i}$. Octaves
$K\le C_0(i+1)$ cost $O(i+1)$ in the reciprocal sum.
In larger octaves take $l=\lfloor K/4\rfloor\le m$.
With $j=J_l(x')$ the inequality
$l\le\beta j+(\beta-1)i$ implies $j\ge l/\beta'$ for a
fixed sufficiently large $C_0$. This proves
$\sum W_m/z\ll i+1$. The case $m=0$ just uses one prefix.
For the remaining $i$ gaps bound the unrestricted density at
any argument by $O((i+1)^2(3/2)^i)$. Indeed for each total
through $8i$ use the spacing of the offsets and
$D_i\le(3/2)^i-1$. Larger totals contribute at most
$[6(3/4)^8]^i$ by the gap moment at $4/3$ under the ordinary
law. The empty word needs only the bound one. Thus all records
through $r$ cost $O(z(h+1)^3(3/2)^h)$, which is allowed in
(16) since $n\ge h$ and $\theta>1$.

### 5.2. Later records away from the chosen integer

Let $d=r+j$ with $1\le j\le n$, $u_r\ne-1$ and $v=u_d$.
For $2^K\le |v|<2^{K+1}$, (9) gives
$$
       2^{h+j+t-s_d}
         =B(2/3)^{h+j}W_d/z
         \le 2B\,2^{-j/2}/|v| .
$$
Since $B<2^h$,
$$
                      s_d-t-1\ge K+\tfrac32j-2.                  \tag{17}
$$
The first $l=\lfloor K/2\rfloor$ shortcut bits of the reversed
gap word are therefore true parities from the signed integer
$v$ for large $K$. To see this, choose any integer in the
residue class of the prescribed word modulo $2^{s_d}$. The
affine shortcut formula at this integer has integer output,
while its formal output at $v$ is $Y$ with denominator
$2^{t+1}$. Subtraction, using the odd numerator multiplier
$3^d$, gives congruence of the inputs modulo $2^{s_d-t-1}$.

The reversed record puts the total of the first $j'$ reversed
gaps below $\beta j'$ for every $1\le j'\le d$. With
$j'=J_l(v)$ this total is at least $l$, since the bits start
with one and the $j'$-th gap extends to or beyond position $l$.
Consequently the possible $v$ have bounded reciprocal sum
by the octave estimate, including the bounded small octaves.
For each $v$ the weights $W_d$ are distinct with successive
ratios at most $1/2$ in decreasing order, by numerator
injectivity. Summing (9) now gives $O(z(3/2)^h\theta^j)$
at this length. Summing over $j$ proves the required bound for
these terms by (15).

### 5.3. Completing the contribution at the chosen integer

For each fixed prefix $A$ of length $r$ with $u_r=-1$ put
$\nu=\beta-\gamma$ and
$$
       b_A=\max_{0\le l\le r}
                \{s_r-s_l-\beta(r-l)\}\ge0 .
$$
At a positive length $i$ after this prefix, a full record is
a local record whose local total $s'_i$ satisfies
$s'_i-\beta i<-b_A$. Thus the records at lengths strictly
greater than $r$ with this prefix give $W_r\Delta_n(-1)$
up to omission of length zero and those local records with
$s'_i-\beta i\ge-b_A$. On each omitted word all local prefix
gains are bounded by $2^{b_A}$. At fixed $i$ their sum is
$O((i+1)^2 2^{b_A})$ at the point in question. Indeed the
total is at most $\beta i$ for a nonempty record and the
offsets are spaced by the final gain in an interval of length
at most $i2^{b_A}/3$. This covers length zero as well.

It remains important to sum over $A$ without paying for $m$.
If the reduced length is $p$ then every gap after $p$ is one.
Also $\max_{l\le r} W_l\le z(3/2)^h$, by positivity at $z$
up to length $m$. Since $\beta>1$,
$$
 W_r2^{b_A}=\max_{l\le r}W_l2^{-\nu(r-l)}
       \le W_r+z(3/2)^h2^{-\nu(r-p)} .
$$
For a given $p$ there is at most one prefix. Moreover $W_r$
for these prefixes has successive ratios at most $1/2$ in
decreasing order, since the totals are $t+2+r-p$.
Both terms sum to $O(z(3/2)^h)$. Hence completing the
increments costs at most $O(z(3/2)^h(n+1)^3)$, sufficient
for (16). This proves (16).

Finally $Q_{n+1}^{[2]}(-1)\ge Q_n^{[2]}(-1)\ge1$ by
prepending a one. Thus $\Delta_n(-1)\ge(3/2)^n/2$.
Inserting (16) in (5) gives the main term (10) and an
error $O(B(2/3)^n\theta^n)=O(B\,2^{-n/2})$, as claimed.

## 6. Consequences for positive trajectories

### 6.1. A fixed precision through the first repeat

Let $C$ be the ordinary map, with odd step $3x+1$ and even
step $x/2$. Starting at an odd integer,
$S^m x=T^{t_m(x)}x=C^{t_m(x)+m}x$. Any even start reaches an
odd integer by initial halvings. The intermediate values between
two odd states are at least the second odd state. Every cycle
contains odd states and the omitted steps between them are
forced. Thus the two questions about escape and other positive
cycles transfer separately, with $S(1)=1$ giving $1,4,2$ for $C$.

There is a fixed $C_*>1$ such that
$$
        S^0 x,\ldots,S^{m-1}x\ \text{distinct}
       \quad\Longrightarrow\quad
        x\le \frac{S^m x\,2^{t_m(x)}}{3^m}\le C_* x.              \tag{18}
$$
Here one may include the first repeat at the endpoint. We
recall the simple path argument of RT §2,
[Valbuena](https://doi.org/10.5281/zenodo.23025885) and
176 §5.1. The odd states in question are contained in a
shortcut segment with no repeated state, except possibly for
a short final part after its first repeated even state. More
precisely, stop just before the first repeated shortcut state.
A repeated even state forces a repeated next odd state, so
all the distinct odd states before the repeated odd endpoint
have already been included. In an octave $[2^K,2^{K+1})$
take $l=\lfloor K/2\rfloor$. The starts with more than $3l/5$
odd steps in $l$ shortcuts have count $O(2^K e^{-c l})$ by
the parity bijection. All other images lie below
$2^{K+1-l}3^{3l/5}+(3/2)^l$. They are distinct on the simple
segment after omitting its last $l$ positions. Since
$(3/5)\gamma<1$, the octave count is $O(2^{(1-c')K})$
for some $c'>0$. This bounds the reciprocal sum absolutely
and proves (18) by (3).

Consequently all starts $x\le R$ and all dates through the
first repeat can be read by (7) with $X=C_* R$ and the same
$N=\lceil3\log_2 X+C_b\rceil$, however large the dates.
At each date the proposed list is finite by (2). On an
escaping start one fixed precision in this sense suffices at
**every** date. On an eventually periodic start, at any fixed
$X$, all tests in (2) for this start are eventually negative
because (3) loses a fixed factor per lap. An unbounded positive
orbit must tend to infinity, since revisiting any integer
would force eventual periodicity. This distinguishes the
two outcomes using shifted ternary data but gives no bound on
the date beyond which to reject a start.

### 6.2. Returns and the logarithmic precision scale

Suppose a positive odd cycle has least odd period $m$ and
minimum $x$. Write $t=t_m(x)$. From (18) and (3),
$$
  0<t\ln2-m\ln3
       =\sum_{j<m}\ln(1+1/(3S^j x))
       \le\min(\ln C_*,m/(3x)).
                                                                    \tag{19}
$$
Thus $t$ has only a bounded number of possibilities at each $m$.
Even $t=\lceil\gamma m\rceil$ for sufficiently large minima,
since the octave sum in (18) restricted to states at least $x$
is $O(x^{-c'})$. By
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24)
the left side of (19) is $\gg m^{-13.3}$, by applying the
bound for $\log_3 2$ with multiplier $t\asymp m$.
In particular $x\le C_1 m^{14.3}$ with a fixed $C_1$.
Only the existence of a fixed power is needed here.

To detect **all possible least periods through $M$** one can
therefore use the diagonal $z=x$ in (7) with
$X=C_* C_1 M^{14.3}$ and $N=O(\log(M+2))$. Require $x>1$
for an additional cycle. A positive test certifies a return
and the least period divides its date. Every additional
cycle of least period at most $M$ has such a test at its
minimum and its least period. One can check smaller divisors
at the same $x$ to distinguish a primitive return, since the
least return of this $x$ is covered by (18). This statement
does not assert that all the tests are negative. The
constants in the auxiliary inputs have not been optimized.

### 6.3. Uniform approximation of the positive moments

Fix any $s>1$. With $\mathcal O_m=\{1,3,\ldots,2\cdot3^m-1\}$
define
$$
 a_{s,m}(z)=\sum_{S^m x=z}\left(\frac{3^m2^{-t_m(x)}}z\right)^s,
 \qquad z\in\mathcal O_m.
$$
In particular by inversion at $s=2$ this is
$3^m\mu_4(z+3^m\mathbb Z_3)/z^2$. Form $\widehat a_{s,m}$ by
adding $B^{-s}$ for the candidates passing (7) under (2).
The exact separation comes **before** summing over candidates.
Then
$$
 \sum_{z\in\mathcal O_m}|a_{s,m}(z)-\widehat a_{s,m}(z)|
       \le\sum_{x\ge1}\min(x^{-s},X^{-s})\ll_s X^{1-s}.           \tag{20}
$$
The same estimate holds retaining the source and time, or
using all positive odd endpoints. Thus at $s=2$ the ordinary
increments alone give the quadratic moment to absolute
accuracy $O(2^{-N/3})$ uniformly in $m$, by taking
$X=2^{(N-C_2)/3}$ when $N\ge C_2$. The equivalence of its
vanishing limit with absence of escape is 176 (23).

There is also an exponential error in $N$ after taking
fractional powers above the threshold in
[Fractional moments, (3)–(4)](tilted-entrance-moments.md)
(FM). Indeed for $p_c(s)<p<1$ put
$\tau=(p-p_c(s))/(1-p_c(s))$. By subadditivity, Hölder,
the bounded sum of $a_{s,m}^{p_c(s)}$ in FM, and (20),
$$
 \sum_{z\in\mathcal O_m}
       |a_{s,m}(z)^p-\widehat a_{s,m}(z)^p|
                         \ll_{s,p} X^{(1-s)\tau}.                \tag{21}
$$
For $p\ge1$ the Lipschitz bound on a fixed bounded interval
gives (20) up to a constant.

For $s=2$ at $p=p_c(2)$ one still has the uniform bound
$$
 \sum_{z\in\mathcal O_m}
       |a_{2,m}(z)^p-\widehat a_{2,m}(z)^p|
               \ll (1+\log_2 X)^{1-3\lambda_*/2},                 \tag{22}
$$
where $\lambda_*>7/10$ is as in FM. In fact separate the
omitted starts by their first entrance at $i$ into
$\mathcal O_i$ as in FM (2), (10). Membership persists,
the weights decrease and later aggregation cannot increase
a sum of $p$-th powers. The contribution from
$i>c\log_2 X$ is bounded by (22) using the tail in FM (7).
The remaining omitted starts project at depth $m$ to at most
$\sum_{i\le c\log_2 X}3^i$ endpoints, since all later images
are determined by the entrance point and date. By (20) their
total mass is $O(1/X)$. Concavity gives a power saving in $X$
for this part if $c>0$ is sufficiently small. This completes
the proof at the critical exponent.
