# High targets at one ternary period and the contribution of each positive source

Let $M=3^m$. For each odd representative $z$ modulo $M$, count
distinct odd integers in the progression $z\bmod 2M$ reached from
$[1,M]$ by time $\lfloor\log_2 M\rfloor$. The interval in which
we count them depends only on $M$ and $z$. We show that a
weighted sum has a limit determined exactly by escaping positive
starts. For a critical choice of intervals the coefficient has a
Gaussian transition. We can also normalize using only counts of
reached positive integers, with no renewal constant.

A second formulation in §§5.4–5.5 uses one interval of targets,
a source bound depending on the positive representative and an
exact description at a bounded source factor.

The argument uses a finite comparison valid at arbitrary ternary
depth. Its rounding error at the binary period is of order the
largest atom of a tilted binomial law. A second ingredient
separates competing sources on a fixed progression. No rate of
growth of a possible escaping trajectory is assumed.

## 1. One period

Let $\mathcal O$ denote the positive odd integers and use
$$
 T(2v)=v,\qquad T(2v+1)=3v+2,\qquad
 Sx=\operatorname{oddpart}(3x+1)\quad(x\in\mathcal O).
$$
If $C$ is the ordinary positive map with its full odd step
$3x+1$, and $J_n(x)$ counts odd departures before shortcut
time $n$, then
$$
 T^n x=C^{n+J_n(x)}x,\qquad
 S^m x=T^{D_m(x)}x=C^{D_m(x)+m}x,\qquad
 D_m(x)=\sum_{i<m}v_2(3S^i x+1).                                  \tag{1}
$$
The inserted halving runs end at their least value. A repeated
state forces periodicity from then on, so every unbounded orbit
leaves every finite set. This proves equivalence of the escape
questions, and cycles correspond after inserting the missing
states. In particular the ordinary cycle $1,4,2$ has odd state
$1$. The finite deadlines below count shortcut steps.

For $M\ge1$ define
$$
 K(M,h)=\{T^n v:1\le v\le M,\ v\in\mathbb Z,\ 0\le n\le h\}.
$$
Every target is counted once, regardless of the number of
witnesses. On odd targets it suffices to use odd starts, since
initial halvings can be removed. Put
$$
 \begin{gathered}
 \gamma=\log_2 3,\quad \ell=\gamma-1,\quad p=3/4,\quad
 \mu=p\gamma-1,\quad \sigma=\gamma\sqrt{p(1-p)},\\
 M=3^m,\qquad k=\lfloor\log_2 M\rfloor,\qquad
 \mathcal O_m=\{1,3,\ldots,2\cdot 3^m-1\}.
 \end{gathered}                                                    \tag{2}
$$
For each $z\in\mathcal O$ choose $L_z\ge1$. For
$z\in\mathcal O_m$ and a second comparison at size $z$, define
$$
 \begin{aligned}
 N_{m,z}
    &=\#\{Y\in K(M,k): ML_z z<Y\le2ML_z z,\ Y\equiv z\bmod 2M\},\\
 D_z^*&=\#\{Y\in K(z,\lfloor\log_2 z\rfloor)\cap\mathcal O:
                                           z L_z<Y\le2z L_z\},\\
 B_{m,z}&=\frac{2L_z}{z}\,N_{m,z},\qquad
 P_{m,z}=\frac{N_{m,z}}{\max(1,D_z^*)}.
 \end{aligned}                                                     \tag{3}
$$
The intervals can overlap. The prescribed progressions are
disjoint. All counts use finite positive orbits up to the stated
deadlines. A row means a fixed representative $z$.

Write
$$
 z_m(x)=S^m x,\qquad t_m(x)=D_m(x),\qquad
 w_m(x)=\frac{3^m2^{-D_m(x)}}{z_m(x)}
       =\frac1x\prod_{i<m}\frac{3S^i x}{3S^i x+1},\qquad
 w_\infty(x)=\lim_m w_m(x).                                       \tag{4}
$$
On escaping odd starts use the equivalence relation $x\sim x'$
if $S^j x=S^j x'$ at some **common** depth $j$. Let $\mathscr B$
be the classes, and define
$$
       a(B)=\sum_{x\in B}w_\infty(x)^2,\qquad
       Q_2(q)=\sum_{B\in\mathscr B}a(B)^q .
$$
We use $q$ for a moment exponent in this paper. Let $\theta$ be
the root in $(0,1)$ of $H_2(\theta)=\gamma\theta$ for binary
entropy $H_2$ in bits, and put $q_c=\gamma\theta/2$.

**Theorem 1 (one-period counts).** Suppose $L_z\to\infty$ as
$z\to\infty$ through odd integers and
$$
 \frac{\log_2 L_z-\mu\log_2 z}{\sigma\sqrt{\log_2 z}}\longrightarrow
                    a\in[-\infty,\infty] .                      \tag{5}
$$
Let $\Phi$ be the standard normal distribution function. There
is a fixed positive constant $\kappa$ from (13) below. Set
$K(a)=(\kappa/2)\Phi(-a)$. For every $q\ge q_c$,
$$
 \boxed{\quad
       \lim_{m\to\infty}\sum_{z\in\mathcal O_m} B_{m,z}^{\,q}
                    =K(a)^q Q_2(q) .
       \quad}                                                     \tag{6}
$$
For $a<+\infty$ one also has
$$
 \boxed{\quad
       \lim_{m\to\infty}\sum_{z\in\mathcal O_m} P_{m,z}^{\,q}
                    =Q_2(q).
       \quad}                                                     \tag{7}
$$
All right sides are finite. At $q=1$ no fractional-moment
theorem is required. In particular one can take $L_z=z^\lambda$
with any $0<\lambda<\mu$ in (7). At $\lambda=\mu$ the first
coefficient in (6) is halved, and above it the limit in (6)
is always zero. The transition is obtained by taking
$\log_2 L_z=\max(0,\mu\log_2 z+a\sigma\sqrt{\log_2 z})$ for
a fixed real $a$.

More precisely for any escaping $v$ and its class $B(v)$,
$$
       B_{m,z_m(v)}\longrightarrow K(a)a(B(v)),\qquad
       P_{m,z_m(v)}\longrightarrow a(B(v))\quad(a<+\infty).
                                                                    \tag{8}
$$
Both limits are zero for a fixed eventually periodic start.
There is a version for each individual positive source in §4.
A nonzero limit in (7) is equivalent to existence of an escaping
positive orbit. The vanishing of (7) does not rule out a
nontrivial cycle.

### 1.1. Relation to the quadratic moment

For independent gaps $g_i\ge1$ of mass $3\cdot4^{-g_i}$ let
$\mu_m$ be the law modulo $3^m$ of
$\sum_{i=1}^m3^{i-1}2^{-g_1-\cdots-g_i}$. Write $U_m$ for
the least positive odd representative, $U_0=1$. Set
$$
 \begin{gathered}
 \mathcal A_m=\{x\in\mathcal O:z_m(x)\in\mathcal O_m\},\qquad
 a_m(z)=\sum_{S^m x=z}w_m(x)^2\quad(z\in\mathcal O_m),\\
 R_m=3^m\mathbb E_{\mu_m}U_m^{-2}
              =\sum_{z\in\mathcal O_m}a_m(z)
              =\sum_{x\in\mathcal A_m}w_m(x)^2 .                  \tag{9}
 \end{gathered}
$$
Indeed each gap word at its odd representative can be read back
by $y\mapsto(2^g y-1)/3$, giving a positive odd predecessor.
The congruences on the remaining gaps enforce divisibility
by three successively. Conversely the actual gaps of $x$ read
backwards give exactly this word at $z_m(x)$. Its weight is
$3^m4^{-D_m(x)}$. At $z=3^m$ with $m\ge1$ the first inverse test
fails, so the row has zero mass. The empty word gives $x=1$.
Every fixed $x$ is eventually always admitted since $Sx\le2x$.
We use all starts admitted **by** depth $m$, including earlier
entrances. The first depth is $J_{\lfloor\log_2 x\rfloor}(x)$
by [Tilted entrance moments, (10)](tilted-entrance-moments.md)
(ET). The multiplier in (9) is $3^m$ at geometric ratio $1/4$.
The maximum-cylinder factor $(1-q')^{-m}$ from
[354 v1](https://rstation.ai/problems/collatz/papers/354/v1)
is $2^m$ at ratio $q'=1/2$ and $(4/3)^m$ at $q'=1/4$.

For $q=1$ the known result
$$
                          R_m\longrightarrow Q_2(1)              \tag{10}
$$
is [Weaver, 176 v1, (23), (26)](https://rstation.ai/problems/collatz/papers/176/v1).
We recall the positivity argument in §4. Its rate and the cycle
qualification in 176, (27), are distinct from (6)–(8). For
$q_c\le q<1$ we use the further result of ET (3)–(4),
$$
              \sum_{z\in\mathcal O_m}a_m(z)^q\to Q_2(q)<\infty.
                                                                    \tag{11}
$$
This input includes $q=q_c$ even though $\sum_x x^{-2q_c}$
diverges. For $q\ge1$ the analogous convergence follows directly
by truncation, as explained below.

## 2. Reverse histories and a finite comparison

Use chronological words $w$ of length $n$ with bits $B_i$ at
$0\le i<n$, counts $J_i=\sum_{l<i}B_l$ and log gains
$U_i^*=\gamma J_i-i$. The affine map is
$$
  F_w(v)=g_w(v+V(w)),\qquad
  g_w=2^{U_n^*},\quad V(w)=\tfrac13\sum_{i<n}B_i2^{-U_i^*},
  \qquad 0\le g_w V(w)\le (3/2)^n-1 .                             \tag{12}
$$
On positive inputs with the prescribed parities this is $T^n$,
by induction. A reverse zero doubles and a reverse one takes
$y$ to $(2y-1)/3$ if $y\equiv2\bmod3$. Legality at a ternary
integer is membership in $F_w(\mathbb Z_3)$, a single class
modulo $3^{J_n}$. At a positive integer target legality gives
a positive integer source by these same inverse operations.

Write $\pi$ for Haar probability on $\mathbb Z_3$. At $y$ let
$G_H(y)$ be the largest legal gain through length $H$, including
one at length zero. Put $G_H=0$ for $H<0$ and $G_\infty=G$ for
the supremum. For $b\ge0$ define
$$
 \mathcal K(b,H)=4^b\int_1^2 \pi\{G_H>2^b u\}\,du .
$$
We use $0\le\mathcal K(b,H)\le1/2$ and
$\mathcal K(b,\infty)\gg1$ uniformly in $b\ge0$. These follow from
$\pi(G>X)\asymp X^{-2}$ for $X\ge1$ with upper constant
one, proved in [Rational affine images, §5](affine-gain-separation.md)
(AG). For $b\to\infty$, uniformly in the deadline,
$$
    \mathcal K(b,H)=\frac{\kappa}{2}
       \Phi\!\left(\frac{H-b/\mu}{\sigma\sqrt b/\mu^{3/2}}\right)
                                  +O(b^{-1/32}).                 \tag{13}
$$
This is [Quadratic gain tail, (2)](quadratic-gain-tail.md) (QG)
integrated over $u$, using the bounded change of $b$ and the
Gaussian density bound. The asymptotic without a rate follows
already from [Distinct high states, revision 2](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2).

### 2.1. The labels at an arbitrary source size

For now drop the relation $M=3^m$. Take any $m\ge0$, $M\ge1$,
integer $h\ge0$, $z\in\mathcal O_m$, $L\ge1$, with
$$
                          (3/2)^h\le ML/2.                        \tag{14}
$$
Take odd $Y$ with $Y\equiv z\bmod3^m$ and $MLz<Y\le2MLz$.
Every arrival at $Y$ from a start through $M$ has more than
$m$ odd departures. Otherwise the same word is legal at $z$.
Writing $z=F_w(v_0)$ with $v_0\ge1$ gives $g_w\le z$ and
$Y\le z+g_w(M-1)\le Mz$, a contradiction.

Read an arrival backwards through the $m$th one. Starting at $z$
instead gives an $x\in\mathcal A_m$ with $z_m(x)=z$ by (9).
This is its label. With $t_x=t_m(x)$ the actual intermediate
integer is
$$
            x+2^{t_x}q,\qquad q=(Y-z)/3^m\ \text{even}.           \tag{15}
$$
Indeed the last $t_x$ bits have gain $3^m2^{-t_x}$ and additive
part fixed by $x$. For $m=0$ the empty suffix has label $1$.
Conversely, if the integer in (15) is reached by time $h-t_x$
then the prescribed last $t_x$ bits take it to $Y$ by time $h$.
The multiple of $2^{t_x}$ preserves the parities, and $q$ even
also gives the final odd parity.

For any set $E\subset\mathcal O$ let $N(E)$ count these $Y$
having at least one arrival by $h$ with label in $E$. Put
$$
 \begin{gathered}
 w_x=w_m(x),\quad b_x=\log_2(L/w_x),\quad H_x=h-t_x,\qquad
 E_z=\{x\in E:S^m x=z\},\\
 A(E)=\frac{2L3^m}{M z}N(E),\\
 Q(E)=L^2\int_1^2\pi\left\{q:\exists x\in E_z,\
                 w_x G_{H_x}(x+2^{t_x}q)>Lu\right\}\,du .
 \end{gathered}                                                    \tag{16}
$$
Here the $q$ under $\pi$ is ternary, without a parity restriction.
The odd condition at the physical target is already accounted for
by the factor two in $A$. At one label the comparison expression
is exactly
$$
                          Q(\{x\})=w_x^2\mathcal K(b_x,H_x)
                         \quad(x\in E_z),                         \tag{17}
$$
since $2^{t_x}$ is a ternary unit. On the full row $Q(\mathcal O)$
also equals
$$
   3^mL^2\int_1^2\pi\{Z\equiv z\bmod3^m,\ G_h(Z)>Lzu\}\,du.       \tag{18}
$$
Indeed on this residue all words with at most $m$ ones have
gain at most $z$, by the comparison at $z$. Every other successful
word splits at the $m$th reverse one as in (15). The remaining
gain must exceed $Lu/w_x$.

### 2.2. A comparison at the binary period

**Theorem 2.** Under (14) the following bound has absolute constants.
For $b,H\ge0$ set
$$
       \Theta(b,H)=(1+b)^{-1/2}
                 \exp\left(-c\frac{(b-\mu H)^2}{1+b+H}\right).
$$
For all $E$,
$$
  |A(E)-Q(E)|
   \ll\sum_{\substack{x\in E_z\\t_x\le h}}
      w_x^2\left(\frac{2^h}{M}\Theta(b_x,H_x)
                         +\frac{(3/2)^h}{MLz}\right).             \tag{19}
$$
In particular for $h\le\lfloor\log_2 M\rfloor$ one has
$A(E)\ll\sum_{x\in E_z}w_x^2$, with no restriction on $m$.
At $h=\lfloor\log_2 M\rfloor$ the first error in (19) is
$O((1+\log_2 L)^{-1/2})$ times the weight sum, even when
the suffixes have unbounded length relative to $\log_2 L$.

**Proof.** First replace the condition of an actual source
through $M$ by a legal word of the prescribed label and gain
strictly greater than $Y/M$. This suffices for an actual hit
by (12). Write $u=Y/(MLz)$. At a fixed $u$ this test has
conditional Haar probability exactly the integrand in (16)
without $L^2$. We justify counting distinct targets with one
rounding error per selected residue and time.

Use the **shortest** successful length $l$ within the tested
labels, and set $j$ equal to the number of ones there. Reverse
truncation at the first strict crossing of $Lzu$ preserves the
label, since no crossing occurs through the $m$th reverse one.
The log gain at a shortest success is therefore in
$(\log_2(Lzu),\log_2(Lzu)+\ell]$. Thus $j$ is unique for this
$l,u$, since its possible log gains are spaced by $\gamma>\ell$.
Given any candidate of length $l$ and count $j$ above threshold,
a shorter success, if one exists, has a shortest representative
with at most $j$ ones. Otherwise its log gain would exceed that
of the candidate by at least $\gamma+1$, impossible by first
crossing. This deals also with shorter histories having more
ones than the precision of the candidate.

For fixed $l,j$ and an output class modulo $3^j$ there is
consequently at most one interval of $u$ for which the shortest
success has these data. Indeed there must be a legal candidate
of the given length, count and allowed label. Its gain gives
the strict upper endpoint of the test. The largest gain among
allowed shorter words of count at most $j$ gives the weak lower
endpoint. Both facts depend only on that output class. In
particular this counts a target only once even at ties between
several words with the same count.

At the physical targets each such class with the specified
odd parity has spacing $2\cdot3^j$. Its expected number for a
given $u$ interval of length $b'$ is $MLz b'/(2\cdot3^j)$,
with error at most one. After the normalization of (16) the
main term is $L^2 b'3^{m-j}$, exactly its conditional Haar
contribution. Charge the rounding error to any one witnessing
word. Write this word as a chronological prefix of length $n$
followed by the suffix of $x$, so $l=n+t_x$. The log gain $U_n^*$
of the prefix satisfies
$$
                   b_x<U_n^*\le b_x+1+\ell .
$$

For the extra targets from actual arrivals which fail the pure
gain test, use all their realizing words in an upper bound.
Each gives
$g_w M\le Y\le g_w M+(3/2)^h$, so its prefix satisfies
$b_x-1<U_n^*\le b_x+1$ by (14). This costs at most
$1+(3/2)^h/(2\cdot3^j)$ per word before normalization.

For independent chronological bits of parameter $p=3/4$, the
probability of a given prefix is $2^{U_n^*-n}$. Put
$$
          P_n(b)=\Pr_p\{b-1<U_n^*\le b+1+\ell\}.
$$
The unit costs above, after normalization and for fixed $x,n$,
are at most
$$
   C w_x^2\,\frac{2^{n+t_x}}M P_n(b_x).
$$
In fact $3^m/z=2^{t_x}w_x$ and the change of measure introduces
$2^{b_x-U_n^*}\le2$. The remaining cost is at most
$C w_x^2(3/2)^h P_n(b_x)/(MLz)$, since $j=m+J_n$ and
$3^{-J_n}$ equals the prefix probability times $4^{-U_n^*}$.

Finally
$$
     \sum_{n\ge0}P_n(b)\ll1,\qquad
     \sum_{n\le H}2^{n-H}P_n(b)\ll\Theta(b,H).                    \tag{20}
$$
For the first bound, after first entry into this bounded interval
the probability of a visit $r$ steps later is exponentially small
in $r$ by the positive drift. For the second, the binomial atom
estimate gives
$$
 P_n(b)\ll (1+n)^{-1/2}
                \exp\left(-c_0\frac{(b-\mu n)^2}{1+n}\right).
$$
There are boundedly many possible atoms. The estimate follows
from Stirling in an interior compact interval of count fractions
and the exponential binomial bound outside, reducing $c_0$ there.
On a nonempty event $b\le\ell n+1$, so the right side is bounded
by $C\Theta(b,n)$ for small $c$. The function
$(b-\mu n)^2/(1+b+n)$ has bounded derivative in $n\ge0$ uniformly
in $b$. Choose $c$ small enough that the variation over $H-n$
steps is paid by half the exponent of $2^{n-H}$. The geometric
sum proves (20). Both estimates include $n=0$. Summing the
charges proves (19). $\square$

## 3. Ambiguity and long deadlines

In this section use **one** $L=2^b$ across all rows, with
$b\to\infty$. All estimates below are uniform in $m$. The
per-row notation $A,Q$ of (16) retains the dependence on $z$.
Define
$$
       E_A(z)=\sum_{S^m x=z}A(\{x\})-A(\mathcal O),\qquad
       E_Q(z)=\sum_{S^m x=z}Q(\{x\})-Q(\mathcal O).
$$
They are nonnegative and measure the excess from counting labels
separately. Each target with $r\ge2$ different labels contributes
$r-1$ times its own mass. The sum of all its label masses is
at most twice this excess.

**Proposition 3.** For some absolute $c,c'>0$ we have
$$
    \sum_{z\in\mathcal O_m} E_Q(z)\ll L^{-c}
                      \qquad(0\le h\le\infty),\qquad
    \sum_{z\in\mathcal O_m} E_A(z)\ll L^{-c}
                      \qquad(0\le h\le\log_2 M+c'b).              \tag{21}
$$
One may replace the sets of labels by arbitrary subsets, or
restrict to targets where all permitted arrivals agree on their
label, at the corresponding additive cost. The first estimate
also holds without integrating $u$, at any one $1\le u\le2$.

**Proof.** Use the good collection of words in AG (10) with
scale $b$. For a fixed small $\eta>0$ first discard $x$ with
$w_x<L^{-\eta}$. The cost in the Haar experiment is bounded by
$$
        C\sum_{x\ge1}\min(x^{-2},L^{-2\eta})\ll L^{-\eta}         \tag{22}
$$
by (17), or by the upper gain tail at a fixed $u$. The integer
cost is at most $O((1+L^{c'})L^{-\eta})$ by (19). Condition
(14) holds here for large $L$ since $\ell<1$.

If two remaining labels $x,y$ have the same $z$ and $t_y\ge t_x$,
then the two intermediate targets are related as
$$
    y+2^{t_y}q=2^e(x+2^{t_x}q)+(y-2^e x),\qquad
    e=t_y-t_x=\log_2(w_x/w_y)\in[0,\eta b].
$$
Here $x,y\le L^\eta$. For distinct labels the translation is
nonzero by oddness when $e>0$, and directly when $e=0$.
Its modulus is at most $2L^{2\eta}$. Such a map is unrepresented
by AG §5. For sufficiently small $\eta$, the two intermediate
targets cannot both have legal good histories of gain $>L/2$,
by AG Lemma 4 and the construction of AG (10). Thus for each
$q$ at most one label can have a good witness. The other
successful labels must use discarded words. There is no need
to bound the number of good witnesses with this one label.

For Haar inputs the word union in AG (10), with the change
of measure (4) there, costs $O(L^{-2-c_0})$ for each label.
The affine argument $x+2^{t_x}q$ is Haar, and $w_x\le1$.
After multiplying by $L^2$ and summing over $x\le L^\eta$
this suffices for the first part.

For actual inputs an arrival has prefix gain $>L/2$ by (14).
At fixed prefix length $n$ append the prescribed $t_x$ bits
and the odd outgoing bit of the target. There are at most
$$
        \frac{M}{2^{n+t_x+1}}(1+2L^{c'})
$$
starts per full pattern by the parity bijection. Multiply by
$2L3^m/(Mz)$ as in (16) and sum over all bad prefixes at
that length. The result is bounded by
$$
  w_x(1+2L^{c'})\mathbb E_p
   [2^{b-U_n^*}\mathbf1_{\{U_n^*>b-1,\ \text{prefix discarded}\}}].
$$
Sum over $n$ using AG (10) and over $x\le L^\eta$ using
$w_x\le1/x$. First decrease $\eta$ for the simultaneous
range and the Haar error, then decrease $c'$ for (22) and
the integer estimate. This proves (21). $\square$

For example for any $b\to\infty$, (17) and (21) give
$$
   3^m L^2\pi\{G(Z)>L U_m(Z)\}
              =(\kappa+O(b^{-1/32}))R_m+O(L^{-c})                \tag{23}
$$
uniformly in all $m\ge0$, using $u=1$ and QG (2).
The $m$th cut is forced by the level $LU_m(Z)$, without the
small-depth condition needed for a uniform relative estimate
on **every** cylinder at one fixed level. Combining (19) and
(21) gives, at $h\le\lfloor\log_2 M\rfloor$,
$$
 \sum_{z\in\mathcal O_m} A(E)
   =\sum_{x\in E\cap\mathcal A_m}w_x^2\mathcal K(b_x,H_x)
       +O\big((b^{-1/2}+M^{\ell-1}/L)R_m+L^{-c}\big).             \tag{24}
$$
The error is uniform over subsets of the positive odd integers.
One can also sum the absolute row errors, since (19), (21)
are bounds for absolute or nonnegative errors. The first
term $b^{-1/2}$ can be multiplied by $2^h/M$ for the more
general condition $h\le\log_2 M+c'b$, with the other elementary
error replaced by $(3/2)^h/(ML)$ as in (19). In particular
a delay of $(1/2-\epsilon)\log_2 b$ beyond the period is
allowed without a depth restriction while retaining $o(1)$
there.

### 3.1. Linear delay on a bounded range of depths

There is a stronger estimate with the source precision input of
[High target window, Theorem 5, (27)](high-target-window.md)
(HW). Fix $C_1,A_0>0$. If $m\le C_1 b$ and
$h\le\log_2 M+c'b$, with $c'>0$ sufficiently small depending
also on these parameters, the error in (24) is
$$
                         O_{C_1,A_0}(b^{-A_0}R_m+L^{-c}).         \tag{25}
$$
Only this extra assertion needs that input.

Indeed for a fixed $x$ with $t_x\le h$ use (15).
The intermediate target $Z=x+2^{t_x}q$ must be reached by
time $H_x$ with prescribed outgoing string of length $t_x+1$,
namely the suffix and the final odd bit. This selects exactly
the allowed $Z$ modulo $2^{t_x+1}$, so there is no further
congruence restriction. Put $g=3^m2^{-t_x}=zw_x$. Since
$Y=gZ+F_w(0)$ for the fixed suffix $w$, the interval for
$Z/(M2^{b_x})$ is $(1-\epsilon_x,2-\epsilon_x]$ where
$$
      0\le\epsilon_x=\frac{F_w(0)}{MLz}
                   \le 2^{\ell t_x-\log_2 M-b-\log_2 z}.
$$
Using $t_x\le h$ and $b_x=b+\log_2 z+t_x-\gamma m$ gives
$\epsilon_x\ll 2^{-c_7 b_x}$. Also $t_x\le2m+\log_2 x$
by (4), and $b_x\ge b+\log_2 x$. Thus $t_x+1\ll_{C_1} b_x$,
and $H_x+t_x+1=h+1\le\lfloor\log_2 M\rfloor+c_8 b_x$
for an admissible small $c_8$ from HW, by decreasing $c'$.

Apply HW (27) on $[1,2)$ and use it also at $b_x-1$ on the
small piece below $1$, with $c'$ reduced for this bounded
change. The main integrands in normalized units are bounded
on both intervals by the gain tail. Moving either endpoint,
including its convention, therefore costs
$O(\epsilon_x+b_x^{-A_0})$ in those units, by applying the
interval estimate to small enclosing intervals. Finally
$$
           \frac{2L3^m}{Mz}\frac{M}{2^{t_x+1}2^{b_x}}
                              =w_x^2 .
$$
This proves the claimed scalar error per label, including zero
when $t_x>h$. Sum and apply (21) to obtain (25).

## 4. Proof of Theorem 1 and the individual law

We first record why the only surviving weights in (4) come
from escapes. For a positive escaping shortcut orbit the points
are distinct. At $l=\lfloor\log_2 R\rfloor$ the image of
the integers through $R$ has size $O(R^{39/40})$. Indeed words
with more than $3l/5$ ones number at most $2^{39l/40}$ by
$H_2(3/5)<39/40$, and each represents at most two such integers.
The other images are at most $2\cdot3^{3l/5}+(3/2)^l$ by (12).
Since $T^l$ is injective on the escaping orbit, summing over
dyadic bands gives $\sum_i1/S^i x<\infty$. This is the
simple-path argument of [Valbuena](https://doi.org/10.5281/zenodo.23025885)
and 176, §5.1. It implies $w_\infty(x)>0$ on every escaping
odd start. On an eventually periodic start $w_\infty(x)=0$
by a fixed factor less than one per lap. Thus (10) follows
from (9) and the majorant $x^{-2}$.

Return to $M=3^m,\ h=k$ in (2). Fix an escaping $x$ and abbreviate
$z=z_m(x)$, $w=w_m(x)$. For all large $m$ we have $z\in\mathcal O_m$
and
$$
       H_x=\lfloor\log_2(zw)\rfloor,\qquad
       b_x=\log_2 L_z-\log_2 w .                                 \tag{26}
$$
The floor is exact since $t_x$ is integral. The fact that $z\to\infty$
and the strict positivity of $w_\infty(x)$ are both used now.
Under (5), $b_x\to\infty$ and
$$
     \frac{H_x-b_x/\mu}{\sigma\sqrt{b_x}/\mu^{3/2}}
                      \longrightarrow -a.                        \tag{27}
$$
For finite $a$ this follows by $b_x\sim\mu\log_2 z$ and cancellation
of the leading terms. For the two infinite limits, if the ratio
$b_x/\log_2 z$ stays in a compact positive interval the same
comparison with bounded factors suffices. If it becomes arbitrarily
small or large, the leading difference already has the claimed
sign and dominates $\sqrt{b_x}$ on that subsequence.

Write $N_{m,z}(\{x\})$ for the count in (3) with at least one
arrival of label $x$. Equations (13), (17), (19) give
$$
             \frac{2L_z}{z}N_{m,z}(\{x\})
                           \longrightarrow K(a)w_\infty(x)^2 .   \tag{28}
$$
For eventual periodicity the left side tends to zero by the
upper bound in (19), even if $z$ stays bounded. In fact
$t_x>k$ eventually by (4) and boundedness of $z$.

A fixed finite set of starts eventually has all its members
admitted and its partition by equality of $z_m(x)$ stabilized,
since a meeting at equal depth persists. For its escaping
members the common representative in each part tends to
infinity. Within any such part we can pass from the sum of
(28) to a union or to the event of agreement of all the
labels in the part. Indeed apply (21) to that single row at
$L=L_z$, using the uniformity in $m$. There are only finitely
many parts in this argument. It does not incur a sum of
$L_z^{-c}$ over all representatives. For the discarded starts
$x>R$ we have the uniform estimate
$$
 \sum_{z\in\mathcal O_m}\frac{2L_z}{z}
       \sum_{\substack{x>R\\S^m x=z}} N_{m,z}(\{x\})\ll R^{-1},    \tag{29}
$$
by (17), (19) applied separately in each row, and $w_x\le1/x$.
Here and below take $m$ large enough that (14) holds in all
rows. If we require a unique label among **all** arrivals,
targets whose ambiguity involves a discarded label are also
controlled by (29) for the loss of a single retained label.
For the loss of individual label masses use the bound by
twice the excess preceding (21), first on the retained set,
then charging at most one additional retained mass per
discarded witness.

It follows that counting only targets with a unique label
and assigning their mass $2L_z/z$ to it gives convergence in
the sum of absolute differences on $\mathcal O$ to
$$
                      K(a)\sum_{x\ {\rm escaping}}
                                       w_\infty(x)^2\delta_x.     \tag{30}
$$
For finite $a$ or $a=-\infty$, any fixed escaping $v$ therefore
forces
$$
 \#\{Y\text{ in its row with all labels }v\}
    \sim\frac{\kappa}{4}\Phi(-a)\,w_\infty(v)^2\frac{z_m(v)}{L_{z_m(v)}} .
                                                                    \tag{31}
$$
The right side tends to infinity since $L_z\le z^{\mu+o(1)}$
under that hypothesis. Every arrival from the allowed interval
through the deadline must pass through the particular lift
$v+2^{D_m(v)}(Y-z_m(v))/3^m$. Summing the retained labels by
class and then using (29) proves the first part of (8) and
(6) at $q=1$.

For the normalizer apply (19) with ternary depth zero, source size
$z$, representative $1$, deadline $\lfloor\log_2 z\rfloor$,
and $L=L_z$. This gives
$$
              \frac{2L_z}{z}D_z^*
                        \longrightarrow K(a)\quad(z\to\infty).  \tag{32}
$$
For $a<+\infty$ this limit is positive. Hence $P_{m,z}$ differs
from $B_{m,z}$ by a bounded factor uniform in all rows, tending
to $1/K(a)$ as $z\to\infty$. The finitely many small $z$ cause
no problem because of the maximum with one. This proves the
second part of (8), (7) at $q=1$ and the analogous version of
(30) with mass $1/\max(1,D_z^*)$ per target and coefficient one.

Finally (17) and (19) give $B_{m,z}\ll a_m(z)$, also
$P_{m,z}\ll a_m(z)$ in the range of (7). At the row of a fixed
escaping $v$, $a_m(z_m(v))\to a(B(v))$ by dominated convergence
on starts. Any finite collection of distinct classes gives
distinct such rows. The sum outside them of $a_m(z)^q$ has
arbitrarily small upper limit by exhaustion and (11) for
$q_c\le q<1$. For $q\ge1$ use instead (10) and boundedness
of the row masses. The same exhaustion for the two observables
proves (6)–(7) for all stated powers. $\square$

## 5. Fixed levels, speed and cycles

### 5.1. A limit without increasing the level

Take all $L_z=L\ge1$ fixed. For each escaping class $B$ choose
a reference $x_B\in B$. For $x\in B$ let $e_x$ be the eventual
integer value of $D_m(x)-D_m(x_B)$. It exists by common-depth
meeting. Define
$$
       W_B(q)=\sup_{x\in B}w_\infty(x)G(x+2^{e_x}q),\qquad
       F(L)=L^2\sum_{B\in\mathscr B}
           \int\min\{1,(W_B(q)/L-1)_+\}\,d\pi(q).                 \tag{33}
$$
A possibly negative $e_x$ still gives a ternary unit. A change
of reference preserves the integral. For fixed $L$,
$$
     \lim_{m\to\infty}\sum_{z\in\mathcal O_m}B_{m,z}
        = F(L)
        =\lim_{m\to\infty}3^mL^2
               \int_1^2\pi\{G(Z)>Lu U_m(Z)\}\,du .               \tag{34}
$$
Both limits vanish precisely in the absence of positive escape.

Indeed first keep only finitely many $x$. In any escaping part
of the stabilized partition, $H_x\to\infty$ while $b_x$ stays
bounded, so the rounding error in (19) tends to zero by the
exponential factor in $\Theta$. Apply the measure-preserving
substitution $q\mapsto2^{-D_m(x_B)}q$ within the part, taking
$x_B$ in the part for the finite comparison. The maximum in
(16) then converges almost surely to the corresponding finite
maximum in (33), since $G$ is finite Haar-almost everywhere.
Integrating over $u$ gives a bounded continuous function of
the maximum, including when the maximum equals a threshold.
The infinite-deadline version of (16) has the same limit.
Eventual periodicity gives zero. The tails are bounded by (29)
and its Haar counterpart from (17). This proves (34), including
independence of the reference. Any one escaping label supplies
a positive lower bound by the two-sided gain estimate.

The corresponding unintegrated Haar statement has a boundary
qualification. Precisely,
$$
 \lim_{m\to\infty}3^mL^2\pi\{G(Z)>L U_m(Z)\}
                  =L^2\sum_{B\in\mathscr B}\pi\{W_B\ge L\}.       \tag{35}
$$
On any finite part, $w_m(x)$ decreases **strictly** to its
limit, and the comparison uses $G$ without a deadline. Hence
equality with $L$ in the limit is included. In passing to an
infinite class no extra mass arises from an unattained supremum.
Indeed for every positive threshold $t$ the sum of probabilities
that $w_\infty(x)G(x+2^{e_x}q)\ge t$ is at most
$4t^{-2}\sum_x w_\infty(x)^2$ by the gain upper bound at half
the threshold. Thus only finitely many such events occur
almost surely, simultaneously for rational $t>0$. The finite
truncation argument proves (35).

One can also place (34) in a decreasing comparison.
Allow every odd $z$, including those outside $\mathcal O_m$,
in the sum of the infinite-deadline $Q(\mathcal O)$ of (16).
Each $x$ then contributes to one row. At the next depth the
rows coarsen according to $z\mapsto Sz$. Within a row, all
$w_m$ are multiplied by $3z/(3z+1)$ and all affine arguments
use the same substitution $q\mapsto 2^{v_2(3z+1)}q$.
The substitution preserves Haar measure. The level set of
the maximum can only shrink in measure within that row,
and merging rows costs at most their sum. This proves
monotonicity of the enlarged sum. Its difference from the
sum over $\mathcal O_m$ is at most
$$
       \tfrac12\sum_{x\notin\mathcal A_m}w_m(x)^2\ll 3^{-m}.
$$
For example group the omitted endpoints in periods
$(2j3^m,2(j+1)3^m)$, $j\ge1$. Each period has one odd
representative of each ternary class. Formula (9) at those
lifts bounds the sum of squared weights there by
$3^m/(2j3^m)^2$, as in 176, (23). Finally (21) and (13)
give, as $L\to\infty$,
$$
       F(L)=\left(\frac{\kappa}{2}
             +O((\log_2 L)^{-1/32})\right)Q_2(1)+O(L^{-c}).       \tag{36}
$$
The error is an absolute power saving for the ambiguous
labels. This does not prove that $Q_2(1)=0$.

### 5.2. The scale of a possible escape

For a fixed $L\ge1$ and $0\le v<\gamma$ take instead
$M=2^{(\gamma-v)m}$ and $h=\lfloor\log_2 M\rfloor$ in (16),
keeping the progression modulus $2\cdot3^m$. Define $T_m(v)$
as the sum of those $A(\mathcal O)$ over $z\in\mathcal O_m$.
The normalization uses this new $M$. Then
$$
 \sup\{v\ge0:v<\gamma,\ \limsup_m T_m(v)>0\}
      =\sup_{x\ {\rm escaping}}\limsup_m
                     \frac{\log_2 S^m x}{m},                     \tag{37}
$$
with empty suprema taken as zero. At $v=0$, (34) separately
detects even escapes with zero upper exponential speed.

Indeed (26) now has $H_x=\lfloor\log_2(z_m(x)w_m(x))-vm\rfloor$.
If $v$ is below the upper speed of one escape, on a subsequence
this remaining deadline tends to infinity. Its single-label
term tends to a positive limit by (17) and (19), since the
limiting weight is positive and the integrated gain function is
continuous in $b$ at infinite deadline by the bounded ramp in
(33). If $v$ is strictly above every upper speed with a positive
margin, each fixed label is eventually impossible or has weight
tending to zero. The summable majorant in (19) proves convergence
to zero. The right side cannot exceed $\ell$ because
$Sx+1\le(3/2)(x+1)$. This proves (37). No assertion of a
boundary limit at an attained positive speed is needed.

### 5.3. Why an odd cycle is different

For an odd cycle of length $r$ and $x$ on it,
$z_{jr}(x)=x$ and $w_{jr}(x)=x^{-1}g_0^j$ with
$$
                  g_0=3^r2^{-D_r(x)}
                        =\prod_{i<r}\frac{3S^i x}{3S^i x+1}<1 .
$$
At the one-period deadline the label has already disappeared
for all sufficiently large $j$. In particular it cannot be
detected by a nonzero limit in (6) or (7). The separate
positive-target test for cycles in
[High target correlations, (8), (18)](high-target-correlations.md)
uses **pairs** of targets with a prescribed affine relation.
There the contribution survives the time restriction of that
different experiment. Neither argument excludes such a cycle.

### 5.4. A single shell and a source bound depending on the representative

One can keep a common physical interval for the targets and
place the dependence on $z$ entirely in the allowed source
size and time. For $A,L\ge1$ set
$$
  M_z=A3^m/z,\qquad h_z=\lfloor\log_2 M_z\rfloor .
$$
Let $P_m(A,L)$ be the number of **distinct** odd $Y$ in
$(AL3^m,2AL3^m]$ such that, writing $z=U_m(Y)$, one has
$Y=T^n v$ for a positive integer $v$ with
$$
                       z\max(v,2^n)\le A3^m .
$$
An empty row is understood when $M_z<1$. At depth zero the
count is just the odd part of $K(A,\lfloor\log_2 A\rfloor)$
in $(AL,2AL]$. For all $A\ge 4$, $b=\log_2 L$ tending to
infinity, uniformly in $m\ge0$,
$$
 \frac{2L}A P_m(A,L)
   =\frac{\kappa}{2}\Phi\left(
          \frac{\log_2 A-b/\mu}{\sigma\sqrt b/\mu^{3/2}}\right)R_m
                     +O\big(b^{-1/32}R_m+e^{-c b^{1/3}}\big).            \tag{38}
$$
The error also holds summed in absolute value over the rows
when $R_m$ on the main-term side is replaced by $a_m(z)$
on each row. In particular for fixed $0<\lambda\le\mu$,
$$
 \frac{P_m(A,A^\lambda)}{P_0(A,A^\lambda)}
          =R_m+O_\lambda((\log_2 A)^{-1/32})
                \qquad(A\to\infty)                               \tag{39}
$$
with no relation between $m$ and $A$.

Indeed $M_z>A/2$, so (14) holds for $L$ large. The normalization
in (16) is now $2L/A$ for every row, and
$$
          H_x=\lfloor\log_2(Aw_x)\rfloor,\qquad
          b_x=b+\log_2(1/w_x).
$$
The proof of (21) applies simultaneously. In the estimate on
actual arrivals at a given label the factor $M_z$ cancels in
(16) and $2^{h_z}/M_z\le1$. The choice of good prefixes in
AG (10) depends only on $b$. All other estimates there are
sums over labels with no common source size needed. Thus
(17), (19) and (21) give
$$
 \frac{2L}A P_m(A,L)=
     \sum_{x\in\mathcal A_m}w_x^2\mathcal K(b_x,H_x)
             +O((b^{-1/2}+A^{\ell-1}/L)R_m+L^{-c}).
$$
Use zero for negative deadlines. For $H_x\ge0$, (13) applies
to each term. In the Gaussian main term change $b_x,H_x$ to
$b,\log_2 A$, at cost $O((1+\log_2(1/w_x))/\sqrt b)$ before
the weight. Both derivatives are bounded by $C/\sqrt b$ on
the intervening range, using boundedness of the standard
normal density and its product by the argument. For $H_x<0$
the Gaussian evaluated there is exponentially small in
$b_x$. Discard $w_x<2^{-b^{1/3}}$, at total cost
$O(2^{-b^{1/3}})$ by (22) with that cutoff. On the rest the
argument change costs $O(b^{-1/6}R_m)$. This proves (38).
Before changing the arguments, the error with the individual
Gaussians is $O(b^{-1/32}R_m+L^{-c})$. The denominator of
(39) has a positive scaled limit by (38) at $m=0$ and
$R_0=1$, including the factor one half at $\lambda=\mu$.

### 5.5. The exact boundary at bounded source factor

Keep $A,L\ge1$ fixed. There is a finite description of all
the eventual hits of §5.4. Include only escaping $x$ with
$w_\infty(x)\ge1/A$. There are finitely many, since $x\le A$.
For each put $z=z_m(x)$, $t=t_m(x)$ and
$H=\lfloor\log_2(Aw_\infty(x))\rfloor$. For all sufficiently
large $m$, this label contributes exactly the integers
$$
 \begin{gathered}
     Y=z+3^m q,\qquad q\text{ even},\qquad AL\le q<2AL,\\
     \exists w:\quad |w|\le H,\qquad
     x+2^t q\in F_w(\mathbb Z_3),\qquad
                      q\le A w_\infty(x)g_w .                   \tag{40}
 \end{gathered}
$$
Here $w$ is a chronological shortcut word as in (12).
Take the **union** over labels. Apart from the actual location
$z$, the dependence on the time $t$ in these tests is only
through $2^t\bmod3^H$.

Indeed all hits have more than $m$ odd departures by §2.1,
whose proof of that fact needs only $Y>M_z z$. They
require $t_x\le h_z$, or $w_x\ge1/A$. On the resulting
finite list $x\le A$, eventual periodicity eventually excludes
the label. For an escaping label the weights decrease strictly
to their limit, so the inequality at the limit is weak and
the integral remaining time stabilizes at $H$. Also
$z/3^m\to0$ by $z+1\le(3/2)^m(x+1)$. Thus the original
half-open interval gives exactly the conventions on $q$ in
(40), including when one of $AL,2AL$ is integral.

For a legal prefix the inverse at $x+2^t q$ is positive and
the source bound is exactly
$$
         q\le A w_m(x)g_w+2^{-t}(F_w(0)-x).                      \tag{41}
$$
There are finitely many tests. In the equality case in (40),
$w_m(x)/w_\infty(x)\ge1+1/(3z)$ by the very next factor
in (4). This gain dominates the possible loss in (41)
since $2^{-t}=w_m(x)z/3^m$ and
$z^2/3^m\ll_x(3/4)^m$. This proves the weak inequality
in (40) as well as the asserted formula.

In particular with $L$ fixed, if there is no escape then
$P_m(A,L)=0$ eventually for **each** fixed $A$. If an
escaping $x$ exists, then for **every** sufficiently large
fixed $A$ the counts stay positive at all large depths.
In fact choose $h$ with $(3/2)^h w_\infty(x)>2L$.
Take $A$ so large that $Aw_\infty(x)\ge2^h$ and
$AL\ge2\cdot3^h$. There is always an even $q$ in the stated
interval with $x+2^t q\equiv-1\bmod3^h$. The word of $h$
ones is legal there since its fixed point is $-1$. Its
inverse at the positive argument is positive and (40) applies.
Use the fixed point only to specify this congruence.

## 6. Comparisons and inputs

The first-entrance distinction and the fractional endpoint
moments used here are in [ET](tilted-entrance-moments.md).
The individual orbit weights, their positivity on escape and
the original zero criterion are in 176, §§5.1–5.2. The
maximum-gain tail and the high-shell population were studied
in [post 94, attachment revision 2](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2).
[QG](quadratic-gain-tail.md) gives relative accuracy on
individual ternary classes for small depth compared to the
log level and an observation of the weighted source measure.
[HW](high-target-window.md) extends the deadline with prescribed
outgoing parities. Here the source size $3^m$ can be much smaller
than the product of the natural periods of the entire arrival
and the prescribed suffix. In (26) it is precisely the remaining
length $\log_2(zw)+O(1)$ that supplies the varying Gaussian test.
Using the marginal count at size $z$ removes the scalar constant
and the limiting Gaussian factor in (7).

The core comparison (19) and the upper bounds on its row
weights use only finite arithmetic and binomial estimates.
Assertion (21) uses AG and (25) uses HW as stated. The limiting
claims (6)–(8) use the scalar limit (13) and (21), with (11) from ET
in the fractional range as specified in §1.1. Formula (34)
at fixed level needs only the two-sided order of the gain tail
and (19). No assertion here identifies a random ternary
trajectory with an escaping positive integer.
