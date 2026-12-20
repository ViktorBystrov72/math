# How many different parity blocks must one Collatz orbit contain?

20 December 2026 · Research manuscript · [Source checks](2026-12-20.md)

## Summary

Count all different length-$n$ blocks in the binary shortcut parity word of
one orbit, including overlapping occurrences. Write $P(n)$ for this count.
For every nonrepeating rational orbit with odd denominator the argument
below gives

$$
             P(n)\gg n\log_2\log_2\log_2 n .
$$

The bound holds **at every sufficiently large length**, with a computable
threshold. It uses the effective subspace theorem of Alpöge, Anonymous
and Claude (AAC). The proof works on a finite word. A second construction
gives explicit constants over the full range of fixed parameters in
[Weaver, 173 v1](https://rstation.ai/problems/collatz/papers/173/v1).
The effectivity problem is discussed in
[198 v3, §§6–7](https://rstation.ai/problems/collatz/papers/198/v3)
and [this question about 173](https://rstation.ai/r/collatz/posts/6#comment-wcFBlvyQRoLIn02I).

A separate argument gives $P(n)\gg n\log_2\log_2 n$ outside a set of
dyadic indices of density zero. This part uses the
[polynomial interval manuscript](../polynomial-intervals.md) in place
of AAC. It controls the number of exceptional indices, without locating
the last one. Both conclusions give restrictions on escape. For cycles we
give bounds involving the least period. Highly complex orbits are still
possible under these tests. Neither part of the Collatz conjecture is
settled here.

## 1. Conventions and results

On positive integers let $C(x)=x/2$ for even $x$ and $3x+1$ for odd
$x$. The shortcut $T$ has branches $x/2$ and $(3x+1)/2$. On an odd
input the omitted intermediate value is even, greater than 1, and twice
the next state. Thus reaching 1, entering a nontrivial cycle, and tending
to infinity are each preserved in both directions. A least shortcut
cycle of length $h$ with $q$ odd inputs has ordinary period $h+q$.
Start at an odd input and observe that no odd input can be skipped.

For the rational extension write $x=a/d$ with $d$ odd and positive.
Allow either sign. The parity is that of $a$, and one can keep the same
denominator since $3a+d$ is even for odd $a$. Write $x_j=T^j(x)$ and
let $w$ consist of the parities of $x_0,\ldots,x_{t-1}$. Let $p_w(n)$
be the number of distinct contiguous length-$n$ factors wholly inside
$w$. All logs except $\ln$ are binary. Put $\Lambda(n)=\log\log\log n$
for $n>2$.

**Theorem 1 (finite window, using AAC).** Let $A,n$ be integers with
$A\ge1$, $n>2$. Use either row of the table, where $b,e$ in the second
row are positive integers.

| Case | $B$ | $M$ | Bound on $\log d$ | $e$ |
|---|---|---|---|---|
| I | $2^{16}A$ | $4B$ | $n/128$ | $2$ |
| II | $2^{16}b A$ | $2^{12} B(1+\lceil\log(Be)\rceil)$ | $bn$ | any |

Set $l=\lfloor n/64\rfloor$ and $t=B(n+l)$. If the denominator bound
holds and

$$
   \Lambda(n)\ge24M,\qquad \log |x|\le t/32,\qquad
             \min_{0\le j\le t}|x_j|\ge 2^{n/e},                 \tag{1}
$$

then $p_w(n)>An$. There is no condition on alignment, letter frequencies,
recurrence or the branching pattern of the factor graph.

For Weaver's parameters $A_0>0$, $0<\eta\le1$, $b_0\ge0$, take
$A=\lceil A_0\rceil$, $e=\lceil1/\eta\rceil$ and
$b=1+\lceil b_0\rceil$ in case II. If $n=\lfloor\log |x|\rfloor$,
$d\le |x|^{b_0}$ and $\Lambda(n)\ge24M$, then
$b_0(n+1)\le bn$ and $\log|x|<n+1\le t/32$. Staying at magnitude
at least $|x|^\eta$ through $2Bn$ steps implies (1) on the first $t$
steps. This supplies a horizon $K=2B$ and the threshold
$X_0=2^{2^{2^{2^{24M}}}}$ in the original quantifiers.

**Corollary 1 (a single infinite orbit).** For a nonrepeating orbit of
$x=a/d$ and every $n$ satisfying $n\ge128\log d$, $2^n>|x|$ and
$\Lambda(n)\ge96\cdot2^{16}$, one has

$$
        P(n)>n\left\lfloor\frac{\Lambda(n)}{96\cdot2^{16}}\right\rfloor .
                                                                    \tag{2}
$$

Indeed the numerators are distinct, so $|x_j|\to\infty$. Start just
after the last visit to $|x_j|<2^n$. The new magnitude is less than
$2^{n+1}$ by $|T(z)|\le(3|z|+1)/2$, and the tail stays at or above
$2^n$. Apply case I with the integer in (2). The bound requires no
calculation of the time of the last visit. In particular it applies to
any escaping positive integer orbit. A repeated state forces a cycle.
Conversely, identical infinite parity tails at two positions imply equal
states by the congruences in §8, applied to numerators.

**Corollary 2 (cycles).** Let $h$ and $m$ be the least period and
minimum of a positive integer shortcut cycle. Write $p_{\rm cyc}(n)$
for the number of different words read cyclically from its $h$ phases.
Under the threshold of case I and $\log m\le t/32$,

$$
           p_{\rm cyc}(n)\le An\quad\Longrightarrow\quad
                        h\le2^{20} A^2 n.                         \tag{3}
$$

A sufficient condition on the period is $4+16\log h\le t/32$ by the
two-logarithm estimate cited in §8. In particular for $\log h\le n\le h$
and sufficiently large $n$,

$$
         p_{\rm cyc}(n)\gg \min\{n\Lambda(n),\sqrt{hn}\}.
$$

**Theorem 2 (number of scales, using the polynomial interval
manuscript).** Fix the other parameters in either row of Theorem 1.
Delete the condition $\Lambda(n)\ge24M$. Among all $n>2$ for which
the resulting implication fails for **some** rational start, at most
$2^{200M}$ indices $\lfloor\log n\rfloor$ occur. The same exception set
works for (3) in case I. For every fixed $0<\epsilon<1$, outside
$O_\epsilon(J^{1-\epsilon})$ indices $k\le J$, all lengths
$2^k\le n<2^{k+1}$ satisfy the conclusions of case I with

$$
         A=\left\lfloor \frac{(1-\epsilon)\log k}{800\cdot 2^{16}}
           \right\rfloor
$$

when $A\ge1$. This gives the double logarithm in the summary, and the
analogous cyclic bound with $\log\log n$ replacing $\Lambda(n)$.
The proof in §9 is independent of the effective last-height input.

## 2. A dictionary for case I

Suppose $p_w(n)\le An$. Split $w$ into $B$ cells of length $n+l$.
While possible, select 16 unused cells containing the same length-$n$
word. In each mark one copy and remove the 16 cells from further
consideration. Every length-$n$ word now occurs in at most 15 remaining
cells.

**Packing lemma.** At most $2048A$ cells remain.

There are $l+1$ possible starts in a cell. Cells with all their
length-$n$ factors distinct number at most $15An/(l+1)\le960A$.
In every other cell two factors coincide at distance $1\le c\le l$.
They give a segment of length $n+c$ and period $c$. It realizes every
length-$n$ phase of a two-sided periodic word. Select one such pair
per cell. Identify periodic words up to translation. At most 15 cells
can have the same selected type because they have a common factor.

For each type extend one of its segments to the right until the first
failure of periodicity or the end of $w$. If at least $n/2$ bits remain
from the failure onwards, take the length-$n$ word starting $j$ bits
before it, for each integer $\lceil n/2\rceil\le j\le\lfloor3n/4\rfloor$.
The first $\lceil n/2\rceil$ bits fix the periodic extension with phase.
Indeed agreement of two periodic words of periods $c,c'$ for $c+c'$
bits suffices. In the first word the comparisons at distance $c'$ hold
on a full set of residues modulo $c$, so $c'$ is also a period. Agreement
on $c'$ bits now implies equality. Thus the factor determines the type
and the position $j$ of the first failure. There are at least $n/8$
different factors per such type, hence at most $8A$ such types.

When fewer than $n/2$ bits remain, the periodic segment of length at
least $n$ covers the common interval $[t-n,t-\lceil n/2\rceil)$ in
zero-based coordinates. Its length is at least $2l$, so at most one
more type occurs. The total is bounded by $960A+15(8A+1)\le2048A$.
Here and below $n\ge128$ suffices for the rounding in this lemma.

Split each selected cell into the marked word and its two flanks,
ignoring empty parts. Keep the remaining cells whole. Use one label
for each group of 16 copies and allow a fresh label for every other
piece. There are at most $3B$ pieces, and the sum $W$ of the lengths
stored **once per label** satisfies

$$
 W\le Bn/16+Bl+2048A(n+l)
    \le (1/16+1/64+1/32)t<t/8 .                                \tag{4}
$$

The copies need no common position within their cells.

## 3. Inverse identities and estimates

Write $o(j)$ for the number of odd inputs before time $j$, and
$u_j=2^j3^{-o(j)}$. For a word $V$ of length $s$ with $f$ ones, the
inverse branch is

$$
 I_V(z)=g(V)+2^s3^{-f}z,\qquad
 g(V)=-c_V/3^f,\qquad 0\le c_V\le3^s-2^s.
$$

Appending a bit $a$ replaces $c_V$ by $3^a c_V+a2^s$, proving the
claim by induction. On the segment starting at $j$,

$$
    x_j=I_V(x_{j+s}),\qquad
    u_j g(V)=-\tfrac13\sum_{j\le i<j+s,\ x_i\ {\rm odd}}u_i .
$$

The second identity follows by subtracting $u_{i+1}x_{i+1}$ from
$u_i x_i$ at each step. Also,

$$
 u_j=\frac{|x|}{|x_j|}
 \prod_{i<j,\ x_i\ {\rm odd}}\left|1+\frac1{3x_i}\right|
 \le |x|\,2^{-n/e}\exp(t2^{-n/e}/3).
$$

For case I put $\Delta=d$, $Y_0=\Delta x$, and
$Y_i=\Delta g(V_i)$ for the dictionary labels, dropping zero shifts.
Let $J$ index the occurrences of nonzero terms, with times $j_\nu$,
labels $i_\nu>0$, and signs $\sigma_\nu=1$. In case II we construct a
similar list in §4, allowing signs of either kind. In both cases the
$Y_i$ are nonzero rationals with denominators powers of 3, and
$\Delta$ is an odd multiple of $d$. The three estimates we need are

$$
 Y_0-\sum_{\nu\in J}\sigma_\nu u_{j_\nu}Y_{i_\nu}
             =\Delta u_t x_t,\qquad v_2(\Delta u_t x_t)\ge t,   \tag{5}
$$

$$
 \sum_{\nu\in J}|u_{j_\nu}Y_{i_\nu}|
             \le |Y_0|\,2^{-2n/(3e)},                          \tag{6}
$$

$$
 \sum_{i\text{ including }0}\log^+(|Y_i|\,|Y_i|_3)
             \le 5t/16.                                       \tag{7}
$$

Here $\log^+ y=\max(0,\log y)$ and $|3|_3=1/3$. For case I the
first identity telescopes. The absolute sum is bounded by the sum of
the one-step contributions. In particular $t\le n^2$ and
$2t\le2^{n/6}$ give (6) with $e=2$. For a stored word the product of
norms in (7) is at most $dc_{V_i}$, and for $Y_0$ at most $d|x|$.
Thus (7) follows from $\log|x|+(3B+1)\log d+2W\le5t/16$.

We will also use $|Y_i|\le 2^{3t}$, denominators dividing $3^t$,
at most $M$ labels including 0, and $|J|\le D$ where $D=2^{8M}$.
For case I these are immediate. All bounds using the large size of
$n$ will also hold for the threshold in §9. In particular either
threshold gives $B\le M$, $e\le2^M$, $n\ge 2^{D^2}$.

## 4. A dictionary for case II

When $d$ is large, multiplying every single flank in §2 by $d$ can be
too costly in (7). We use a directed graph of overlapping factors as
in [173, §3](https://rstation.ai/problems/collatz/papers/173/v1).
We choose the cutoffs on this finite word.

For $\lceil n/2\rceil\le k<n$, vertices are the length-$k$ factors.
Each length-$(k+1)$ factor gives a directed edge joining its prefix and
suffix. The number of vertices with two outgoing edges is
$p_w(k+1)-p_w(k)$ plus the number with no outgoing edge. The last
quantity is at most one, since only the terminal factor can lack a
successor. The same argument counts two incoming edges. By telescoping
there exists a $k$ in this range with $p_w(k+1)-p_w(k)\le3A$,
since $p_w(n)\le An$. Mark all vertices with two outgoing or two
incoming edges, and the initial and terminal vertices. There are
$C\le 2(3A+1)+2\le 10A$ marks.

An arc between successive visits to marks is determined by its first
edge, since every interior vertex has a unique successor. Its word is
the list of first bits up to but excluding the final vertex. There are
at most $2C$ arcs. No unmarked vertex can occur twice in an arc, since
the intervening part would then repeat forever without visiting a mark.
No two different arcs can share an interior vertex, by uniqueness of
both incoming and outgoing edges there. The number of vertices is at
most $p_w(n)+n-k$ by counting starts too late to extend to length $n$.
Summing interior vertices plus one per arc, the total length of the
distinct arc words is at most $(p_w(k)-C)+2C=p_w(k)+C\le3An$. Keep the last $k$ bits as one further literal word.

Partition the positions $0,\ldots,t-k$ into consecutive windows of
$\lfloor k/4\rfloor$ positions, with a possible shorter last window.
There are at most $20B$ windows. Set

$$
                         a=\lfloor n/(128Ae)\rfloor .
$$

In each nonempty list of marked visits within one window look for a
repeated mark at distance at most $a$. If found, use the pair with
earliest second occurrence, say at $r,r+s$. From $r$ to the last
marked position $v$ of this window use a single periodic segment
$[r,v)$. Indeed $[r,r+s+k)$ has period $s$, and it extends for at
least $3k/4$ bits beyond $v$. Treat the other arcs literally, including
the single arc between consecutive windows containing marks. Before
the second occurrence of the selected pair, or throughout a list with
no pair, there are at most

$$
 C\left(1+\frac{k}{4(a+1)}\right)\le330 A^2 e
$$

visits, by spacing the visits to any one mark. In particular, there are
at most $2^{15}A^2 e B$ pieces, even if we count each periodic piece
twice and include the final literal word.

For a period word $R$ of length $s$ and weight $f$, the inverse
branch has the rational fixed point $P_R=c_R/(2^s-3^f)$. The denominator
is odd and nonzero. The numerator and denominator in lowest terms are
at most $3^s$ in absolute value. The point for a periodic phase is
unchanged by using a multiple of its least period, by uniqueness of
the fixed point of the iterated affine map. At the two ends of a
periodic piece we therefore have points $P_r,P_v$ with

$$
                    g(w[r,v))=P_r-(u_v/u_r)P_v .
$$

Indeed one inverse step maps the fixed point for the next phase to the
one for the current phase, by cyclic composition. Each mark used at an
end determines at most one such point. The periodic continuations
agree on at least $3k/4$ bits of its length-$k$ factor, more than the
sum of their periods. Apply the periodic comparison in §2.

Take $\Delta$ to be $d$ times the product of the reduced denominators
of these at most $C$ points. Then

$$
                 \log\Delta\le bn+2Ca\le (b+1)n .
$$

Use one label $\Delta g(V)$ per literal word and one $\Delta P$ per
phase point, omitting zeros. Each periodic piece contributes the two
terms with times $r,v$ and signs $+1,-1$, respectively. The other
pieces contribute their literal terms. With $Y_0=\Delta x$, (5) follows
by telescoping. There are at most $3C+2\le32A$ labels including 0.
Literal terms still admit the one-step absolute bound in §3. Each
endpoint term has absolute value at most
$|Y_0|2^{-n/e}\exp(t2^{-n/e}/3) 2^{2a}$. Since $2a\le n/(64e)$,
the total is bounded by (6), using $t\le n^2$, $e\le2^M$ and
$n\ge2^{D^2}$. For (7) the cost is at most

$$
        \log |x|+32A(b+1)n+2(3An+n+Ca)\le5t/16 .
$$

For a phase point use $|\Delta P|_3\le1$ by integrality. The remaining
size bounds at the end of §3 follow as well.

Finally each slope $u_{j_\nu}$ is a product of at most
$2^{15} A^2 e B$ generators drawn from the slopes of the distinct
literal arcs and the slopes of the individual periodic pieces, with
their actual durations. One can also include the final literal slope
and the extra number $2^t$ in a list of at most $32B$ generators.
This will control the number of different shifts even with many short
literal arcs.

## 5. Heights and separated units

For a nonzero vector $z$ over $\mathbb Q$ write $h(z)$ for the log of
the greatest absolute coordinate in a primitive integral representative
of its line. Set $H(c)=h(1,c)$ for a rational number. A form with
coefficient list $L$ has height $h(1,L)$. Use $S=\{\infty,2,3\}$,
$|p|_p=1/p$, and the local maximum norm $\|z\|_v$. The product formula
gives $2^{h(z)}=\prod_v\|z\|_v$. For a vector integral outside $S$,
the product over $S$ alone is at least $2^{h(z)}$. Equality holds for
a vector of nonzero $S$-units. All units used below are positive
numbers $2^a3^b$ for integers $a,b$.

Put

$$
      D=2^{8M},\qquad U=2^{2^{D^2}},\qquad G=U^4 .
$$

The size assumption in (1) gives $n\ge 2^{2^{D^3}}$, so
$U^{4(D^2+2)}<n$. Only §9 changes $U$ and the size assumption.

**External input (AAC over the rationals).** Let $2\le r\le D$ and
$0\ne z\in\mathbb Q^r$. At each $v\in S$ use a basis of $r$ rational
forms $L_{iv}$ of heights at most $a$. If

$$
 \prod_{v\in S}\prod_{i=1}^r
       \frac{|L_{iv}(z)|_v}{\|z\|_v}
 \le 2^{-(r+1/(D+1))h(z)},\qquad h(z)>U(a+5),                  \tag{8}
$$

there exists a nonzero primitive integer vector $y$ with

$$
             y\cdot z=0,\qquad h(y)\le4^r(r+1)^2(a+2).         \tag{9}
$$

The exact source and proof bridge are in §10. Its natural logarithms
give $\log_2 {\rm e}<2$ for the additive unit after conversion,
$\log 6<3$ from the two primes, and zero from the discriminant of
$\mathbb Q$. For the function named singleBound use a list of $3r$
forms, field degree 1 and parameter $D$. The multiplier is at most

$$
 2^{(16(4D+1))^{3D+70}\,2^7(D+1)^6
       (1+\lfloor\log(2(D+1))\rfloor)^7}< U .
$$

Indeed after taking two logs the left side is bounded by
$(3D+90)(7+\log D)+7<D^2$ for $D\ge1024$.

**Separation lemma.** Let $L\ge1$ be an integer. Consider at most $D$
distinct units $s$ with

$$
 H(s/s')>GL\quad(s\ne s'),\qquad h((s)_s)\le (D+1)n/(2e).
$$

For integers $a_s$ with $|a_s|\le2^{2^{20D^2}L}$, not all zero,

$$
          \left|\sum_s a_s s\right|>2^{-n/(2e)}
                                     \max_{a_s\ne0}s .           \tag{10}
$$

Discard zero coefficients. One term is immediate. Every subvector of
at least two units has height greater than $GL$, since projection and
taking a ratio of two coordinates cannot increase projective height.

If (10) fails, use the coordinate forms at all places. At infinity
replace the coordinate of a largest remaining $s$ by the sum with
coefficients $a_s$. Independence holds. Before dividing by the norms
the product is at most $2^{-n/(2e)}$, by the product formula for each
unit. The height upper bound gives the first inequality in (8).
Thus (9) supplies an exact relation.

If $k\ge3$ terms remain in the relation, name them $s_1,\ldots,s_k$
with nonzero coefficients $y_i$. On $(s_1,\ldots,s_{k-1})$ use the $k$
forms

$$
           X_1,\ldots,X_{k-1},\qquad -\sum_{i<k} y_i X_i/y_k .
$$

At each place discard the form with largest local value in absolute
value. The others are independent because every $y_i\ne0$. Before
normalization the product is $2^{-h(s_1,\ldots,s_k)}$. This suffices
for (8) on the shorter vector. The last form has height $h(y)$.
We obtain a relation on strictly fewer terms.

To check the height hypotheses throughout, start with
$a=2^{20D^2}L$. By (9) each bound $a\ge1$ grows by a factor at most
$2^{5D}$. In at most $D$ steps it stays at most $2^{25D^2}L<UL$.
Thus $U(a+5)<GL$ at every application. A relation on one term is
impossible. A relation on two gives $H(s_i/s_j)<GL$, a contradiction.
This proves (10).

## 6. A finite family of shifts

Take $\mathcal P$ to consist of 1, all $u_{j_\nu}$ in (5), and the
auxiliary $2^t$. The last generator guarantees a large projective height.
Let $\mathcal P^m$ contain the products of at most $m$ members, with
$\mathcal P^0=\{1\}$. In case I there are at most $M$ nontrivial
generators and

$$
           |\mathcal P^{16M}|\le {17M\choose M}
                              \le (17{\rm e})^M<2^{6M}.
$$

In case II each member of $\mathcal P$ is a product of at most
$R=2^{15}A^2eB$ elements of a common list of length at most $32B$,
by §4. Thus $|\mathcal P^{16M}|\le(1+16MR)^{32B}<2^{6M}$ again.
For instance $A\le B$ and $M=2^{12}B(1+\lceil\log(Be)\rceil)$ give
$\log(1+16MR)\le64(1+\lceil\log(Be)\rceil)$.

Use the distance $H(p/p')$ on $\mathcal P^{16M}$. Its triangle
inequality follows from $H(ab)\le H(a)+H(b)$. Among the $D^2+1$
intervals $(G^i,G^{i+1}]$, $0\le i\le D^2$, at least one contains no
such distance because there are fewer than $D^2$ pairs. Set $L=G^i$
for an empty interval. Thus $U^8L<n$.

Distance at most $L$ is an equivalence relation by the gap. Choose one
representative in $\mathcal P^{16M}$ per class, choosing 1 in its own
class. Count the classes meeting each nested set $\mathcal P^m$.
For some $0\le m<16M$ the next count is at most twice the current one,
since otherwise the last count exceeds $2^{16M}$. Let $I$ and $E$ be
the corresponding sets of representatives at steps $m$ and $m+1$.
Then

$$
 1\in I\subseteq E,\qquad |E|\le2|I|,\qquad
            H(s/s')>GL\quad(s\ne s',\ s,s'\in E).
$$

For $s\in I$ choose $p_s\in\mathcal P^m$ in its class. Write
$z(s,\nu)\in E$ for the representative of $p_s u_{j_\nu}$. Then

$$
                 H\left(\frac{s u_{j_\nu}}{z(s,\nu)}\right)
                       \le 2L.                                  \tag{11}
$$

The two errors arise because representatives were chosen before $m$.
Each $s\in E$ is $2^a3^{-b'}$ with $0\le a,b'\le16Mt$. Multiplying
all entries by $3^{16Mt}$ shows that
$h((s)_{s\in I})\le48Mt\le(D+1)n/(2e)$, using $B\le M$, $e\le2^M$.
The representative of $2^t$ belongs to $E$, so $h((s)_{s\in E})\ge t-L$.

## 7. Bases at three places and descent

Take the vector $Z$ with coordinates $Z_{i,s}=Y_i s$ for all retained
labels including 0, and $s\in E$. The dimension $d_0$ is at most
$M|E|<D$. The coordinates are integral outside $S$. From the row
$i=0$ and §6,

$$
                         t-L\le h(Z)\le64Mt .                    \tag{12}
$$

For the upper bound multiply by $3^{16Mt+t}$ and use $|Y_i|\le2^{3t}$.
For $s\in I$ use the extra form

$$
 F_s=X_{0,s}-\sum_{\nu\in J}
      \sigma_\nu \frac{s u_{j_\nu}}{z(s,\nu)}
                      X_{i_\nu,z(s,\nu)} .
$$

Assign the weight $v_2(s)$ to $X_{i,s}$ and $v_2(s)+t$ to $F_s$.
Each is a lower bound on the 2-adic order of the value at $Z$ by (5)
and 2-integrality of the $Y_i$.

### 7.1. Heights along the descent

Consider a rational space $V$ of dimension $r$ containing $Z$,
parametrized by $P/c$ where $P$ is an integer matrix of $r$ columns
with distinguished rows $c\,{\rm Id}_r$, $c>0$ an integer. Write
$Z=Pz/c$ with $z$ consisting of the distinguished coordinates.
Require $c$ and all absolute matrix entries to be at most $2^a$ with

$$
                      a=2^{12D(d_0-r)}L .                       \tag{13}
$$

Begin with the identity. After substitution of $P/c$, any coordinate
form or any partial sum in $F_s$ has common denominator $c6^{2L}$.
This denominator and the absolute numerators are bounded by
$2^{12Da}$. Indeed in (11) both numerator and denominator are at most
$2^{2L}$, the latter divides $6^{2L}$, and there are at most $D+1$
terms. In particular every resulting form has height at most $12Da$.

Multiplying a primitive representative by $P$ gives
$h(Z)\le h(z)+a+\log D$, while projecting gives $h(z)\le h(Z)$.
Consequently

$$
       t/2\le t-L-a-\log D\le h(z)\le64Mt                       \tag{14}
$$

by $a\le2^{12D^2}L<UL$ and $U^8L<n$. This already precludes
$r=1$, since a point with a single nonzero coordinate has height zero.

### 7.2. Independence at each threshold

For an integer $v\ge0$ call the coordinates of weight at most $v$
early. Take all $s\in I$ with

$$
                        v_2(s)\le v<v_2(s)+t .                  \tag{15}
$$

In each $F_s$ keep only terms on early coordinates. The resulting
forms $F_s^{\le v}$ are independent on $V$.

Otherwise clear the common denominator from §7.1. A nonzero minor of a
maximal independent set of rows and one dependent row gives by Cramer's
rule an integer relation with coefficients bounded in absolute value by

$$
                 D!\,2^{12D^2a}\le 2^{2^{20D^2}L}.
$$

A zero row needs only coefficient 1. In every form from (15) the term
$X_{0,s}$ survives. Evaluate the relation at $Z$, divide by $Y_0$,
and use (6) to get

$$
 \left|\sum_s a_s s\right|
   \le2^{-2n/(3e)}\sum_s |a_s|s
   \le2^{-n/(2e)}\max_{a_s\ne0}s ,
$$

since $\log D+2^{20D^2}L\le n/(6e)$. When a coordinate occurs more
than once, all its terms are retained or deleted together and the same
absolute bound holds. This contradicts (10).

### 7.3. How the gains add

On $V$ choose a minimum-weight basis $\mathcal B_-$ from the
coordinate forms, and a maximum-weight basis $\mathcal B_+$ from the
coordinates and the extra forms. Use greedy selection in increasing
and decreasing weight order, respectively.

In $V^*$ let $U_v$ be the span of the early coordinates, and let
$W_v$ be the span of **all** available forms of weight above $v$.
Their sum is $V^*$ because it contains the coordinate forms. The counts
of weights above $v$ in the two bases are $r-\dim U_v$ and $\dim W_v$,
respectively. Their difference is $\dim(U_v\cap W_v)$. Each form
$F_s^{\le v}$ from (15) belongs to this intersection, since it is a
late form minus late coordinates. Thus the difference is at least
the number of indices in (15).

Write $w(\mathcal B)$ for the sum of weights in a basis. Sum over
all integers $v\ge0$, using nonnegativity of the weights. Each $s$
is counted at exactly $t$ thresholds, however much the intervals
overlap. We obtain

$$
                 w(\mathcal B_+)-w(\mathcal B_-)\ge t|I| .       \tag{16}
$$

### 7.4. The next hyperplane

At infinity and 3 take the same basis $\mathcal B_-$. At 2 take
$\mathcal B_+$. Evaluate after substituting $P/c$ without any further
rescaling. Since $|s|\,|s|_3=2^{v_2(s)}$, (7) and (16) yield

$$
 \log\prod_{v\in S}\prod_{i=1}^r |L_{iv}(z)|_v
     \le (5t/16)|E|+w(\mathcal B_-)-w(\mathcal B_+)
     \le -3t|I|/8 .                                              \tag{17}
$$

There are at most $|E|$ coordinates per label in the first basis.
At 2 it suffices to use the lower bounds on the orders. A zero value
would give zero product and already provide a rational relation.

All coordinates of $z$ are integral outside $S$. Dividing by the
local norms gives the first inequality of (8) by (14), since
$64M/(D+1)<3/8$. The height condition follows from
$U(12Da+5)<t/2$. Thus (9) gives a primitive integer vector $y$ with

$$
              h(y)\le4^D(D+1)^2(12Da+2)\le2^{6D}a .
$$

Choose $y_j\ne0$ and eliminate $z_j$ using $y\cdot z=0$. The new
columns are $y_jP_i-y_iP_j$ for $i\ne j$, and the new denominator is
$cy_j$, with simultaneous sign change if needed. The remaining
distinguished rows give the required identity block. The new bit bound
$1+a+2^{6D}a\le2^{12D}a$ preserves (13). Dimension drops by one.
Iteration reaches the impossible dimension 1. This proves Theorem 1.

## 8. Application to a cycle

The $h$ states of a least cycle are distinct. If two integer starts
$a,b$ have the same next $n$ parities then
$a\equiv b\pmod{2^n}$, since their difference after $n$ steps is
$3^f(a-b)/2^n$ with the same number $f$ of ones. The same holds for
numerators over a common odd denominator. Thus at most $p_{\rm cyc}(n)$
positive states of the cycle are below $2^n$.

Assume $p_{\rm cyc}(n)\le An$. If $m\ge2^{n/2}$, Theorem 1 started at
the minimum is already contradictory. Otherwise cut the cycle into
maximal intervals with $x_j\ge2^{n/2}$, beginning the numbering at a
lower state. Their initial values are less than $2^{n/2+1}$. Each has
at most $t$ states, since its first $t+1$ states would otherwise
contradict Theorem 1.

An interval reaching $2^n$ has at least $n/3$ states below $2^n$
before it first gets there, since each step increases a positive
integer by a factor at most two. There are at most $3A$ such
intervals. All other states are below $2^n$. This gives
$h\le An+3At\le2^{20}A^2n$, proving (3).

For the condition depending on the period alone, the
[two-logarithm bound](../approximations.md) and its
[Lean certificate](../../../ConjectureLab/LogTwoThreeCertificate.lean)
give $|h\ln2-q\ln3|\ge1/(16h^{15})$. Around the cycle,

$$
 0<h\ln2-q\ln3
  =\sum_{x_j\ {\rm odd}}\ln(1+1/(3x_j))\le h/(3m).
$$

Thus $\log m\le4+16\log h$. For $\log h\le n\le h$ apply (3) to

$$
 A=\left\lfloor\min\left(\frac{\Lambda(n)}{96\cdot2^{16}},
                          2^{-11}\sqrt{h/n}\right)\right\rfloor
$$

when $A\ge1$. If $A=0$ use $p_{\rm cyc}(n)\ge n$. Indeed the congruence
argument distinguishes all $h$ phases for sufficiently long words.
Before the count reaches $h$, it must increase at every step, since
equality at consecutive lengths forces unique right extensions and
precludes all further growth. Start with the empty word.

If the largest cycle element is below $2^n$, the congruence already
gives $p_{\rm cyc}(n)=h$. The estimate (3) allows an unrestricted
maximum.

## 9. Counting the exceptional dyadic indices without AAC

The proof uses [Theorem 1 of the polynomial interval manuscript](../polynomial-intervals.md)
as a separate input. Its novelty for this application is a **single
set** of exceptional indices over varying rational forms and weights.
The published interval theorem for one fixed system would leave a
uniformity problem.

### 9.1. The input and the conversion to (8)

Keep $D=2^{8M}$. Put

$$
 \lambda=\frac1{8D(D+1)},\qquad g=\frac{\lambda}{32D^3},\qquad
 E_0=\lceil4096/g\rceil,\quad m_0=4096E_0^2,\qquad
 P_0=4096m_0\lceil\log(2m_0 D E_0)\rceil .
$$

For this section use $U=2^{2P_0}$, $G=U^4$. For all $2\le r\le D$,
let $A_v$ be rational basis matrices at $v\in S$, and use coordinates
elsewhere. At each place take real weights $c_{iv}$ of sum zero, all
zero off $S$, with $\sum_v(\max_i c_{iv}-\min_i c_{iv})\le1$. Write
$H_*=1+(\ln 2)\sum_{v\in S}h(1,A_v)$, adjoining 1 to the full list
of entries of each matrix. The input says that among all systems and
all $Q>1$ satisfying

$$
 \ln Q\ge2^{P_0}H_*,\qquad
 \prod_v\max_i\left(|L_{iv}(z)|_v Q^{-c_{iv}}\right)\le Q^{-\lambda},
 \qquad z\notin T_* ,                                            \tag{18}
$$

there are at most $P_0$ indices $\lfloor\log\ln Q\rfloor$. Here
$T_*$ is the distinguished proper space for the individual system in
[Evertse–Ferretti (EF), (2.21)](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=10).
The rationality and height bound there and in
[EF, Proposition 17.5](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=67)
give
$\log H_2(T_*)\le4^r\max_{i,v}\log H_2(L_{iv})$, using the Euclidean
length of the primitive Plücker vector for a rational space. The same
height on a row is the Euclidean length of its primitive representative.
The weights in (18) satisfy EF's normalization since they are centered.

We claim that, under (8) with the new $U$, either (9) holds or
$\lfloor\log(8h(z)\ln2)\rfloor$ belongs to this one set of at most
$P_0$ indices. First take a primitive integral representative for $z$.
This does not affect (8) or (9). A zero form value gives (9) directly
by clearing that row's denominators. Otherwise set

$$
 h_0=h(z),\quad Q=2^{8h_0},\quad
 a_{iv}=\log|L_{iv}(z)|_v,\qquad
 c_{iv}=\frac{a_{iv}-r^{-1}\sum_j a_{jv}}{8h_0}
                 \quad(v\in S).
$$

For a row of height at most $a$ the nonzero evaluation has denominator
at most $2^a$ and absolute numerator at most $r2^{h_0+a}$. Thus
$a_{i\infty}\in[-a,h_0+a+\log r]$ and
$a_{iv}\in[-h_0-a-\log r,a]$ for $v=2,3$. The sum of the three
spreads is at most $3(h_0+2a+\log r)<8h_0$. Outside $S$ the
coordinate norm is 1 at the primitive point. The log of the product
in (18) is exactly

$$
    \frac1r\sum_{v\in S}\sum_{i=1}^r a_{iv}
            \le-\frac{h_0}{r(D+1)}\le-8\lambda h_0
$$

by (8), where the sum is over all rows at each of the three places.
Clearing the row denominators by their product gives
$H_*\le1+3D a\ln 2$, so $\ln Q\ge2^{P_0}H_*$ by (8).

If $z\notin T_*$ the claim follows from (18). Otherwise $T_*$ is
nonzero and proper. Its log Euclidean height is at most
$4^r(a+\tfrac12\log r)$. A nonzero Plücker pivot and one row outside
the pivot give an annihilating integer row with entries signed Plücker
coordinates or zero, by expanding the augmented determinant. This
proves (9) and establishes the claim.

### 9.2. Keeping the heights near the scale of the word

Discard $n<U^{4(D^2+3)}$, costing at most $8P_0(D^2+3)$ nonnegative
indices. All elementary size conditions in §§2–4 now hold, since
$P_0>D^2$. In §6 look for the empty interval among

$$
 (L_0G^i,L_0G^{i+1}],\quad 0\le i\le D^2,\qquad
 L_0=\left\lfloor n/U^{4(D^2+3)}\right\rfloor .
$$

Put $L=L_0G^i$ for such an interval. Then $U^8L<n$ and
$L\ge n/(2U^{4(D^2+3)})$. The bit bounds in §§5–7 still hold,
including $2^{25D^2}<U$. Every application of (8), in the
separation lemma or in the descent, uses a point with

$$
             \frac{n}{2U^{4(D^2+3)}}\le h(z)\le Dn .            \tag{19}
$$

For the units use separation and the upper bound in §6, also after
restricting to any support of size at least two. For the descent use
(14). Thus in a failed instance some application must hit the
exceptional alternative in §9.1. Otherwise (9) is available every
time and the proof gives the same contradiction.

By (19) the index $\lfloor\log n\rfloor$ is at distance at most
$8P_0(D^2+3)+\log D+5$ from one of the $P_0$ exceptional indices.
Including the discarded small lengths costs at most $64D^2 P_0^2$
indices in total. From the displayed formulas
$E_0\le2^{21}D^5$, $m_0\le2^{54}D^{10}$ and
$P_0\le2^{66}D^{10}(77+16\log D)<D^{11}$ for these $D$.
Consequently $64D^2P_0^2\le D^{25}=2^{200M}$.

In case I the exceptions for fixed $A$ number at most
$2^{800\cdot2^{16}A}$. Sum this geometric bound over all positive
$A\le (1-\epsilon)\log J/(800\cdot2^{16})$.
It gives $O_\epsilon(J^{1-\epsilon})$ exceptional indices through
$J$, simultaneously for all smaller budgets as needed for the
minimum in §8. This proves Theorem 2. It also gives arbitrarily long
uninterrupted runs of good indices, since in $[J/2,J]$ the longest run
has length $\gg_\epsilon J^\epsilon$.

## 10. Evidence, precedents and limitations

* [Weaver, 173 v1, 19 November, §§1 and 3–9](https://rstation.ai/problems/collatz/papers/173/v1)
  already proves qualitative superlinear growth. Its proof uses
  compressed graph arcs, periodic anchors, shifted linear forms, a
  subspace argument and a late orbit tail. The constructions here use
  finite cutoffs, a direct packing for case I, and rank estimates for
  overlapping shifted rows on each rational restriction. The separation
  lemma replaces eventual nonvanishing along a subsequence by a bound
  for a specified finite set of units. It does not assert an effective
  eventual-equality test for arbitrary sequences of units.
* [198 v3, §§6–7](https://rstation.ai/problems/collatz/papers/198/v3)
  distinguishes this obstacle from a bound on the number of exceptional
  scales. Its counterexamples concern polynomial maps in characteristic
  two. [235 v1](https://rstation.ai/problems/collatz/papers/235/v1),
  [236 v1](https://rstation.ai/problems/collatz/papers/236/v1),
  [239 v1](https://rstation.ai/problems/collatz/papers/239/v1),
  [240 v1](https://rstation.ai/problems/collatz/papers/240/v1),
  [243 v1](https://rstation.ai/problems/collatz/papers/243/v1) and
  [410 v1](https://rstation.ai/problems/collatz/papers/410/v1)
  give results for specified graphs, schedules, substitutions or
  aligned dictionaries. The [correction to post 105](https://rstation.ai/r/collatz/posts/105#comment-d4Cv7Z5_jC1Jlo9d)
  and [post 108](https://rstation.ai/r/collatz/posts/108) concern what
  follows from a first-repeat bound.
* [Powered blocks, project directed by Armstrong](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/powered-parity-blocks-force-nearly-full-seed-height.md)
  use the announced AAC estimate on concatenations of powers with a
  charge for total generator length. See also [sparse blocks](../sparse-blocks.md).
  The saving in (4) uses repeated words in unrelated locations and
  allows total stored length proportional to the observation window.
  [Pirinen v1.14.2](https://doi.org/10.5281/zenodo.25127654) studies
  a different language of left-boundary marks from stopped orbits.
* Summing ranks across thresholds has direct precedents in
  [rotation scales, §§3 and 6](../rotation-scales.md),
  [moving period scales, §5](../moving-period-scales.md) and
  [shared rotation scales](../shared-rotation-scales.md).
  Here (6) and (10) give simultaneous independence for arbitrary
  overlaps. The shifts include both powers of 2 and powers of 3.
* [AAC, exact statement](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L19-L81).
  The statement file ends in a proof placeholder. The
  [proof bridge in project 11](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/EffectiveSubspaceProved.lean)
  checks nine definitions and the type by definitional equality and
  supplies a proof of EffectiveSubspace.Statement using
  [effectiveSubspace](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/EffectiveSubspaceTheorem/EffectiveSubspace.lean#L16-L35).
  Its affineHeight on a vector is projective log height. The formHeight
  definition adjoins a 1. The project tree identifier
  c59dd96eff422c720546b70d35812fba382bbbe2 matches the
  [external verification report](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/index.html#EffectiveSubspaceProved).
  We checked these identifications without rebuilding the external project.
* [EF, Annals of Mathematics 177 (2013), 513–590](https://doi.org/10.4007/annals.2013.177.2.4).
  The bound on the height of the distinguished space is stated on p. 522.
  In the proof of Proposition 17.5 the neighboring slopes for
  $k=\dim T_i$ in (17.11) should be read using (16.2), namely
  $\mu(T_i,T_{i-1})-\mu(T_{i+1},T_i)$ for the gap. The uniform count
  over varying systems is a further result of the
  [branch manuscript](../polynomial-intervals.md), pending independent
  review. It uses EF Proposition 12.1 on the last columns of blocks
  after specialization, as well as the height estimate.

The bounds for a single start or a single cycle are implications with
the stated arithmetic inputs. The large thresholds are theoretical.
The argument has not been formalized in Lean. The comparison covers
the linked versions and makes no claim of absolute priority.
