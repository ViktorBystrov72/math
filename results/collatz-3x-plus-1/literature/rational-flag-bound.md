# A height bound from a flag of successive minima, with two Collatz applications

21 December 2026 · Research manuscript

## 1. The result and the external inputs

Let $\mathcal S=\{\infty,2,3\}$ with $|p|_p=p^{-1}$. Use maximum norms.
Here $h(z)$ is the **natural** logarithm of the largest absolute
coordinate in a primitive integral representative of the line through
a nonzero rational vector $z$. For a form $L$ use the affine height
$h(1,L)$ of the row. The number of variables is $n$.

**Theorem 1.** For integers $n\ge2$ and $T\ge0$ set
$$
                  \mathcal B(n,T)=2^{(256n(T+1))^{32}}.
$$
At each $v\in\mathcal S$ let $L_{vi}$, $1\le i\le n$, be a basis
of rational linear forms, with $h(1,L_{vi})\le a$. Let $x$ be a
nonzero rational vector. If
$$
 \prod_{v\in\mathcal S}\prod_{i=1}^n
      \frac{|L_{vi}(x)|_v}{\|x\|_v}
   \le \exp(-(n+1/(T+1))h(x)),\qquad
             h(x)>\mathcal B(n,T)(1+a),                         \tag{1}
$$
there is a nonzero integral row $b$ with
$$
                 b x=0,\qquad h(b)\le 4^n(n+1)^2(1+a).         \tag{2}
$$

The point is the polynomial dependence of $\log\mathcal B$ on
**both** the dimension and the inverse margin. The hypotheses may
vary at each application. The estimate locates a last possible height
for an exception to the small-row conclusion.

For the Collatz map the consequences in §8 are as follows, now using
binary logarithms.

* If a positive integer orbit escapes, its shortcut parity word must
  have at least $c N\log_2\log_2 N$ different overlapping length-$N$
  factors for **every** sufficiently large $N$. A finite initial
  segment suffices.
* On a primitive positive cycle with $q>1$ distinct odd states, every
  nonidentity shift of its word of odd-step exponents must change at
  least $c'\log_2\log_2 q$ letters. This includes order two. The
  constants and thresholds are effective.

These are necessary conditions. We do not prove that all positive
integer orbits reach 1, and do not construct any counterexample.

### Relation to earlier bounds

[Alpöge, Anonymous and Claude (AAC)](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L49-L81)
give a general number-field result. Its multiplier has a factor
$(16(n+R+1))^{3n+70}$ in the exponent for a list of $R$ forms.
The [proof bridge](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/EffectiveSubspaceProved.lean)
distinguishes the proof from the file specifying the target.
[Luke Sernau's edition](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16)
has a different [threshold](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/Main.lean#L35-L48)
whose exponent still grows exponentially in $n$. Its
[passage to exterior powers](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/HyperplaneOfGap.lean#L226-L270)
makes the wedge below a gap a single short vector. The dimension
becomes $\binom nk$ at a gap after the $k$th vector.

We use intermediate results in **Sernau's edition** directly. In
particular (1)–(2) with this $\mathcal B$ is not the statement
checked by any of the external verification reports on AAC. The
argument here works in the original dimension up to a late,
elementary height estimate. The main observation is in §5. An upper
triangular change preserves small coefficients below a given weight.
For a lower triangular change, subtracting the gap from the weights
of the last $n-k$ variables leaves the weights ordered. This gives
high order along a whole $k$-plane. The one-variable elimination
theorem then controls every entry of its graph.

The [polynomial interval estimate](../polynomial-intervals.md) uses
matrix variables in a different argument for the **number** of
exceptional scales. It need not be assumed here. See §9 for the exact
external lemmas and scope of the checks.

## 2. A rational lattice and a gap

Scale $x$ to a primitive integer vector and put $H=h(x)$,
$\tau=T+1$, $D=n(a+\ln n)$ and $\Lambda=16(1+a+\ln n)$.
A zero value already proves (2), by clearing a row. Otherwise clear
each row by the denominator of its affine coefficients, an integer
at most $\exp a$. Write $A_v$ for the resulting integral matrices.
Their entries have absolute value at most $\exp a$, and
$1\le|\det A_v|\le e^D$. Define
$$
 \ell_{vi}=\max\{0,\ln(\|x\|_v/|(A_vx)_i|_v)\},\qquad
 V=\sum_{v,i}\ell_{vi},\qquad
 M_v=\max_i\ell_{vi},\qquad M=\sum_v M_v .
$$
For finite $v=p$ we have $\ell_{pi}=d_{pi}\ln p$ with nonnegative
integral $d_{pi}$. Clearing the rows can cost at most $na$ in total
proximity at infinity, and costs nothing at the finite places.
The integer values have ordinary size at most $n\exp(H+a)$, so
$$
 (n+1/\tau)H-na\le V\le 3nH+2D\le4nH.                          \tag{3}
$$
Throughout we can use $H>2^{10n}n^{10}\tau^2\Lambda$ from (1).

Use the full lattice of $y\in\mathbb Z^n$ satisfying
$p^{d_{pi}}\mid(A_py)_i$ at $p=2,3$ and the real body
$|(A_\infty y)_i|\le e^{-\ell_{\infty i}}$.
The index is at most $\exp(\sum_{p,i}\ell_{pi})$, by mapping to the
product of the residue rings. Let $\lambda_1\le\cdots\le\lambda_n$
be the logarithms of the successive minima. Choose independent
integral columns $Y_i$ attaining them and set $Y=(Y_1,\ldots,Y_n)$.
Each $\lambda_i\ge0$ by integrality at infinity. We have
$$
      V-3D\le\sum_i\lambda_i\le V+D.                            \tag{4}
$$
The upper bound follows from Minkowski's second theorem with volume
$2^n\exp(-\sum_i\ell_{\infty i})/|\det A_\infty|$. At the two
finite places, $\log|\det Y|_p\le D-\sum_i\ell_{pi}$, since
$|\det A_p|_p\ge e^{-D}$. At infinity,
$|\det Y|\le n!\exp(\sum_i\lambda_i-\sum_i\ell_{\infty i})$.
The lower bound follows by the product formula and $\ln(n!)\le D$,
using that $Y$ is integral outside the two indicated primes.

Set $H_*=H+a+\ln n=H+D/n$ and $\gamma=V/(64n^3\tau)$.
The vector $x$ qualifies at log length $H_*$. Where
$\ell_{\infty i}>0$ this follows from the definition, and where
it vanishes we use $|(A_\infty x)_i|\le \exp(H_*)$. Thus
$\lambda_1\le H_*$. Equations (3)–(4) give
$$
 n\lambda_n\ge nH+H/\tau-na-3D\ge nH_*+H/(2\tau)>nH_*+n^2\gamma.
$$
Hence some $1\le k<n$ satisfies
$$
       \lambda_{k+1}>H_*,\qquad \lambda_{k+1}-\lambda_k\ge\gamma.   \tag{5}
$$
Indeed start at the last minimum at most $H_*$ and sum the subsequent
gaps. Necessarily $x$ belongs to the span $U$ of $Y_1,\ldots,Y_k$,
by the definition of the next minimum.

Permute the ambient coordinates so that the leading minors of $Y$
are all nonzero and adjust the columns of $A_v$ accordingly. Such a
permutation follows by extending an independent selection of rows
one column at a time. Write $U$ as the graph of a rational
$(n-k)\times k$ matrix $D_0$ over the first $k$ coordinates.

## 3. The external tools and their parameters

We specify the parts of the external Witt-vector results needed
here. The links in §9 identify the declarations. We use the ring
of integers of $\mathbb Q$, with its canonical identification with
$\mathbb Z$. The modulus in the atlas is `top`, as in the range
lemma below, so being near the subring at a prime is integrality.

Set
$$
 \begin{aligned}
   W&=nM-V,\quad t_i=\lambda_i-M,\quad J=2nV,\\
   X&=2^{12}n^5\tau,\qquad
   z=1+\lfloor\log_2\max(9n,X)\rfloor,\qquad A=45n^2 .
 \end{aligned}                                                    \tag{6}
$$
Here $0\le W\le nV$, $W+\sum_i t_i\le D$, and $|t_i|\le2V$.
In particular
$$
 (2n+1/8)J\le(X+1)\left(\gamma-W-\sum_i t_i\right).               \tag{7}
$$
In fact $D\le\gamma/2$ and $X\gamma/2=32 n^2 V$.

We use `AuxiliaryParameters.exists_inVanishingRange` with the two
counts $q=f=8$, dimension $n$ and inverse margin $X$, allowing spare
width. Its threshold is
$$
                     J\ge 2^{\,2^{48} A X^4 z^3}\Lambda .
$$
This follows from (1). For example $z\le20n\tau$,
$2^{48} A X^4 z^3\le2^{117} n^{25}\tau^7$ and
$\Lambda/(1+a)\le16(1+n)$. The field term
$8(1+\ln[\mathbb Q:\mathbb Q])+\ln|\operatorname{disc}\mathbb Q|$
is $8\le\Lambda$. The lemma supplies an integer $m\ge0$ such that
with
$$
 B=64(X+1)\,9(n+1)(m+1),\quad C=B^{m+4},\quad K=C^2,\quad
             \delta=1/(X+1),                                    \tag{8}
$$
we have $C\Lambda\le J$ and the two-round vanishing theorem applies
with width $A$, depth $m+1$, size $C$, coefficient bound $\Lambda$
and height bound $8J$. The parameters include
$18n<\exp((m+1)/(5X^2))$. No uniform bound on primes of good
reduction is needed.

### 3.1. What we use from Witt vanishing

We state a specialization of `Atlas.affineAbsLogHeight_lt`. Include
ordinary variables, inverses of specified polynomials in those
variables, and one family of charts with common coordinate weights
and a common weight bound $-J$. Each chart gives polynomials for its
coordinates and multiplier. The width is the number of ordinary and
inverse variables, plus 3, plus the sum over charts of their coordinate
counts plus 2 each. A further $2l+3$ places of width are reserved for
$l$ test functions. All these polynomials, including those inverted
and the test functions, have size at most $C$. This means one can
write them using integer polynomials of degree at most $C$ and
coefficient $\ell^1$ norm at most $2^C$, substituting variables and
integer constants of size at most $e^\Lambda$.

At the rational point the ordinary variables have individual affine
log heights at most $8J$. Inverses must exist. Coordinate weights
have absolute value at most $8J$. The family bound meets the
condition `abs_γ_le` because $|-J|=J\le8J$. At each place there is a chart
where all coordinates are integral at a finite place or bounded by
the exponential of their weights at infinity, and the multiplier is
nonzero. The sum of the local log absolute values of these multipliers
is at least $-J+8J/K$.

For all sufficiently large primes $p$ consider any two-round
vanishing chain for these data. We describe only the properties used
below. Let $F=\overline{\mathbb F}_p$ and $P=p^m$. The chain has a
point in $p$-typical Witt vectors over a commutative $F$-algebra $R$
of characteristic $p$, obeying the prescribed inverse equations.
Constants come from $W(F)$. The first $m+1$ Witt coordinates are used.
A polynomial in these coordinates has **degree** counting coordinate
$j$ with weight $p^j$. A block is the set of coordinates of one Witt
vector. For block weights $\omega_i$ the corresponding weight of a
monomial of block degrees $d_i$ is $\sum_i d_i\omega_i$.
At a real multiplicative non-Archimedean valuation $v$ of $R$,
a Witt vector has log size at most $c$ if
$v(u_j)\le\exp(c p^j)$ for $0\le j\le m$. The valuations are trivial
on $F$. Sizes in a sum are bounded by the maximum, and in a product
by the sum, from the weighted homogeneity of Witt arithmetic.

The chain has sets of valuations $\mathcal T_0,\mathcal T_1$. A member
of either set comes with a bound $b\ge0$ for the log sizes of all
variables of the point, **including** the inverses. The following
implication is part of the definition of a chain.

* Take a function $G$ of the point that is a polynomial over $F$ in
  the Witt coordinates of degree at most $KP$. At every valuation of
  $\mathcal T_0$, in **every** chart and for all $\alpha,s\ge0$,
  suppose that log size at most $\alpha w_i+s$ for each coordinate
  of weight $w_i$ implies
  $v(\lambda_0^P G)\le\exp((- \alpha J+K s)P)$, where $\lambda_0$
  is the first Witt coordinate of the multiplier in that chart.
  Then $v(G)\le\exp(-K bP)$ on $\mathcal T_1$.

If for every such chain the first Witt coordinate of each test
function has value at most 1 everywhere on $\mathcal T_1$, then
the affine height of their joint tuple at the rational point is
less than $8J/K$. This last implication is the external theorem.
It quantifies over the chains as defined in the source. Their other
properties need not be assumed for the local estimates below.

### 3.2. Three additional tools

We use the following results from the same source.

1. **Balanced polynomial.** For any at most nine $n\times n$ matrices
   over $W(F)$ there is a nonzero polynomial $Q$ over $F$ in $n$
   blocks such that after each of these matrix substitutions every
   monomial has every block degree in $[(1-2\delta)BP,BP]$.
   The substitutions use Witt addition and multiplication, including
   in the notation $Q(YZ)$ below.
2. **Denominators.** Suppose $\widetilde Q$ has block degrees at most
   $BP$, $u_i$ have log sizes at most $\theta_i$ and
   $u_i^B G_{ij}$ have log sizes at most $B\theta_i+b_j$.
   In $\widetilde Q(G Z)$ let $c$ be a coefficient of block degrees
   $d_j$. With $\lambda=\prod_i u_i^{(B+m)B}$ one has
   $$
      v(\lambda_0^P c)
       \le\exp\left((B+m)B P\sum_i\theta_i+\sum_j d_j b_j\right).
   $$
   This version uses the $m$th ghost component, equal in
   characteristic $p$ to $\lambda_0^P$.
3. **One-variable elimination.** Put
   $\kappa=((m+1)(nB+1)+2)^{m+3}$ and take $p>\kappa$.
   Suppose $Q$ has block degrees at most $BP$, $Q(y)\ne0$ for
   $y\in W(F)^n$, and $x'$ over $W(R)$ has log sizes at most $c\ge0$.
   Fix a block $i$. If $x'$ agrees with $y$ outside that block and a
   set of $l$ further blocks, and every coefficient of $Q(x'+Z)$ of
   degree strictly below $(lB+1)P$ has value at most
   $\exp(-(\kappa+1)cP)$, then $v((x'_i)_0)\le1$. Indeed the
   elimination theorem gives a nonzero polynomial over $F$ in one
   variable taking value at most $\exp(-c)$ at $(x'_i)_0$. A value
   of the argument greater than 1 is impossible by the leading term
   and the bound $\exp c$ on the argument, including the case of a
   constant polynomial.

In addition we use the elementary rules for matrix substitutions.
The sum of the block degrees cannot increase under an affine
change. For a linear change whose row $i$ uses only new variables of
weight at most $\omega_i$, a monomial cannot gain weight. With the
inequalities reversed it cannot lose weight. This also works with
translations in rows of weight zero. These statements follow by
giving coordinate $j$ the weight $p^j$ times the weight of its
block. In the coefficient of any new monomial obtained by a change
of log size at most $c\ge0$, the additional log cost is at most $dc$
for old total degree at most $d$. This follows by homogeneity in the
matrix entries and the ultrametric inequality. In particular an upper
bound for coefficients in a lower set of weights is carried forward
with this cost whenever the substitution cannot decrease weights.

## 4. From the lattice to small weighted coefficients

Let $M_*=\exp(M_2+M_3)$, a positive integer, and use the rational
point $Y'=Y/M_*$, together with the integers
$$
 u_i=\prod_{p=2,3}p^{\lceil(\max_j d_{pj}-d_{pi})/B\rceil},\qquad
 \theta_i=\frac1B\sum_{v\in\mathcal S}(M_v-\ell_{vi})+\ln 6 .
$$
The ordinary variables are the $n^2$ entries of $Y'$ and the $n$
numbers $u_i$. Invert all $n$ leading principal minors of $Y'$.
For the test functions use the entries of the graph matrix of the
first $k$ columns. These are $k$-row minors times the inverse of the
leading minor of order $k$, by Cramer's rule.

Use the following three charts, indexed by the matrices $A_v$.
Write $\mathcal Y$ for the matrix variable. In one common family the
coordinates, weights and multiplier are
$$
 \begin{array}{c|c}
 \text{coordinate}&\text{weight}\\ \hline
 u_i&\theta_i\\
 u_i^B (A_v\mathcal Y)_{ij}& B\theta_i+t_j
 \end{array}
 \qquad \lambda=\prod_i u_i^{(B+m)B},\qquad
 \text{weight bound}=-J .                                        \tag{9}
$$
At the primes 2 and 3 use the corresponding chart. The ceiling
in $u_i$ gives integrality. At other finite places use the infinity
chart, which is integral there. At infinity $\ln u_i$ is at most
$\theta_i-(M_\infty-\ell_{\infty i})/B$, so
$u_i^B |(A_\infty Y')_{ij}|\le \exp(B\theta_i+t_j)$.
The multiplier is the same nonzero integer at every place and its
log sum is zero.

Here are the remaining size checks.

* The width including the test functions is at most
  $n^2+2n+3+3(n^2+n+2)+2n^2+3\le45n^2$.
  The sizes of the determinant polynomials are bounded using
  degrees at most $n+1$ and coefficient sums at most $n!$.
  For the coordinates one can use $B+2$ and $n$, treating entries
  of $A_v$ as allowed constants. The multiplier has degree
  $n(B+m)B\le B^3$. These fit in $C$.
* By the adjugate bound at infinity every entry of $Y$ has size at
  most $\exp(D+\lambda_n)$. Hence all entries of $Y'$ have affine
  heights at most $2V$. Also
  $0\le B\theta_i\le W+B\ln6\le2J$.
  This gives the ordinary height and weight bounds of §3.1, and
  $K>8$ suffices for the surplus.

Now work in any chain at a sufficiently large prime $p$ so that
$p>\kappa$ and all three integral matrices are invertible over $W(F)$.
In the chain write $Y^*$ for the value of $\mathcal Y$. Use the
balanced polynomial $Q$ for the identity and $A_v^{-1}$ for all
three $v$. Write
$$
      P_* = B\left(\sum_i t_i-\gamma\right)+\gamma+2\delta nBJ .
$$
A coefficient of $Q(Y^*Z)$ is called light when its monomial has
$t$-weight at most $P_*P$. We claim that every such coefficient
satisfies
$$
                          v(c)\le e^{-K bP}\quad
                 \text{on }\mathcal T_1 .                       \tag{10}
$$

First, each coefficient has degree at most $nBP\le KP$ in the
coordinates of $Y^*$ by Witt homogeneity. In any chart write
$Q(Y^* Z)=\widetilde Q(A_vY^* Z)$, using
$\widetilde Q(Z)=Q(A_v^{-1} Z)$. For $\alpha,s\ge0$ as in §3.1
use the denominator estimate with $\alpha\theta_i+s$ and
$b_j=\alpha t_j+s$, since
$\alpha(B\theta_i+t_j)+s\le B(\alpha\theta_i+s)+b_j$.
The resulting upper bound for $P^{-1}\ln v(\lambda_0^P c)$ is
$$
 \alpha\left((B+m)W+n(B+m)B\ln 6+P_*\right)
           +s\left(n(B+m)B+nB\right).
$$
The $s$ coefficient is at most $K$. By (7),
$$
 (B+m)W+P_*
   \le -\delta BJ/8 +m W+\gamma\le -4J
$$
since $\delta B\ge64(m+1)$ and $W,\gamma\le2J$.
The rounding error $n(B+m)B\ln 6$ is at most $C\Lambda\le J$.
Thus §3.1 applies and proves (10).

## 5. Triangular changes and order along a plane

Fix $v$ on $\mathcal T_1$ with bound $b$. The ring $W(R)$
need not be a field. Every leading minor of $Y^*$ is a unit by
the inverse equations in the chain. Thus Gaussian elimination
gives
$$
                 Y^*=L U_1,\qquad
             L=\begin{pmatrix}L_{11}&0\\L_{21}&L_{22}\end{pmatrix},
 \qquad D^*=L_{21}L_{11}^{-1},                                   \tag{11}
$$
with $L$ unit lower triangular and $U_1$ upper triangular with
invertible diagonal entries. The split is
after $k$. The test functions have values $D^*$. All inversions
can be accounted for explicitly.

* Entry $L_{ij}$ for $i\ge j$ is the minor on columns $1,\ldots,j$
  and rows $1,\ldots,j-1,i$, divided by the $j$th leading minor.
  The first $j$ entries of column $j$ of $U_1^{-1}$ solve the first
  $j$ rows of $Y^* U_1^{-1}=L$ with right hand side the last unit
  vector of length $j$. The entries therefore have Cramer formulas
  with the same denominator. All these log sizes are at most
  $(n+1)b$, by the size bound for every variable and every inverted
  minor.
* The same bound holds for $D^*$ by its minor formulas. For
  $L^{-1}$ use $\sum_{j=0}^{n-1}(I-L)^j$, giving log size at most
  $n(n+1)b$, also for $L_{11}^{-1}$.

These arguments use only identities of matrices over a commutative
ring with the specified units.

**First change.** In $Q(Y^* Z)$ substitute $U_1^{-1} Z$ for $Z$.
This cannot decrease $t$-weight, because $(t_i)$ is nondecreasing.
By (10), for every monomial of $Q(L Z)$ of $t$-weight at most
$P_*P$ the coefficient has value at most
$$
                   \exp\{(-K+nB(n+1))bP\}.                     \tag{12}
$$

**Second change of weights.** Give block $i$ the weight
$t'_i=t_i-\gamma{\bf1}_{i>k}$. The new weights are still
nondecreasing by (5), and $|t'_i|\le J$. The lower triangular
substitution $Z\mapsto LZ$ cannot raise these weights. Since
$Q$ is balanced in the identity frame, each monomial of $Q(L Z)$
has $t'$-weight at most
$$
             BP\left(\sum_i t_i-(n-k)\gamma+2\delta nJ\right).
$$
Indeed a block of nonnegative weight uses the upper degree bound,
and a block of negative weight uses the lower bound. Restoring the
original weights adds $\gamma$ times the degree in the last $n-k$
blocks. Thus **all** monomials of degree strictly below
$$
                          d_* = ((n-k-1)B+1)P                   \tag{13}
$$
in those blocks are covered by (12). This is a one-sided degree
bound in the variables transverse to the plane. There is no
assumption on the spread within either group of lengths.

**Order at a graph point.** Given any $y\in W(F)^n$, take
$a'$ to be the first $k$ entries of $y$ viewed in $W(R)$, and set
$$
               x'=(a',D^* a'),\qquad
               \xi=(L_{11}^{-1} a',0),\qquad L\xi=x'.
$$
Replace the argument of $Q(L Z)$ by $\xi+L^{-1}Z$. A monomial of
degree $d$ in the last $n-k$ blocks cannot produce a term of total
degree less than $d$. For the old weights use zero on the first $k$
blocks and one on the rest, and for the new ones use one throughout.
The translation has no component of positive old weight.
Consequently every coefficient of $Q(x'+Z)$ of total degree below
$d_*$ has value at most
$$
 \exp\{(-K+nB(n+1)+n^2B(n+1))bP\}
          \le\exp\{-(\kappa+1)(n+1)bP\}.                         \tag{14}
$$
To check the last inequality, put $u=m+1$. We have
$u(nB+1)+2\le B^2$, so $\kappa\le B^{2m+6}$, and
$nB(n+1)^2+(\kappa+1)(n+1)\le B^{2m+8}=K$ by (8).
All log sizes of $x'$ are at most $(n+1)b$.

**Recovering each entry.** If $Q(y)\ne0$, take any of the last
$n-k$ blocks as the chosen block for one-variable elimination.
The number of further possibly changed blocks is exactly the
allowance $l=n-k-1$. Thus (13)–(14) imply that each first Witt
coordinate of $D^* a'$ has value at most 1. This includes $k=n-1$,
where no further block is needed.

Choose $k$ such points $y$ whose first Witt coordinates in the
first $k$ blocks form an invertible $k\times k$ matrix over $F$.
The determinant polynomial times the product of $k$ copies of $Q$
in disjoint variables is nonzero and $F$ is infinite. Arbitrary
choices of the first $m+1$ coordinates extend to Witt vectors.
The first-coordinate map is a ring homomorphism, so multiplication
by the inverse constant matrix gives $v((D^*_{ij})_0)\le1$ for
every entry. This proves the condition on all the test functions
in §3.1. In particular,
$$
                         h(1,D_0)< 8J/K .                        \tag{15}
$$

There is also a two-point proof of the last step. Fix a desired
constant input $u\in W(F)^n$. The translate $Q(u+Z)$ is nonzero
because the substitution has inverse translation by $-u$. Its
product with $Q(Z)$ is a nonzero polynomial in the Witt coordinates.
Choose $y$ over the infinite field $F$ so that $Q(y)Q(u+y)\ne0$.
Apply elimination at $y$ and at $u+y$. The graph map is additive,
as is reduction to the first Witt coordinate. Subtraction and the
ultrametric inequality give the same bound at $u$. Taking standard
unit inputs in the first $k$ blocks gives every required entry.
The Lean check below follows this version.

## 6. From small height to a row of bounded height

The final argument uses all the minors but no application of Witt
vanishing in their dimension. Let $w$ be a primitive integral
representative of the wedge of the first $k$ columns, writing
$Y_1\wedge\cdots\wedge Y_k=d w$ for some nonzero integer $d$.
Representing the same plane by the columns of $(I,D_0^{\mathsf T})^{\mathsf T}$
gives
$$
       h(w)\le \ln(k!)+k h(1,D_0)\le D+8nJ/K<\gamma/16.           \tag{16}
$$
For the last inequality $D<\gamma/64$ follows from (1),(3), and
$8nJ/\gamma=1024 n^5\tau$, whereas $K\ge X^2$.

For each $v\in\mathcal S$ take the rows of $\bigwedge^k A_v$ that
kill $w$. Together they are an integer matrix with $\binom nk$
columns and entries bounded by $e^D$ in absolute value. By Cramer's
rule it has a nonzero integer null vector $w'$ of log height
$$
 h(w')\le \binom nk\left(D+\ln\binom nk\right)
             \le 2^n(D+n\ln2)<\gamma/16.                        \tag{17}
$$
Take a primitive representative, including when the matrix has no
rows. To see the bound choose a maximal rank square minor and one
free column and use signed minors. No decomposability of $w'$ is
needed.

We claim $w'$ is a multiple of $w$. Otherwise some $k$-set $I$
different from $I_0=\{1,\ldots,k\}$ has nonzero coefficient in
$w'$ written in the wedge basis from $Y$. Therefore the integer
$$
                   E=d\,w'\wedge\bigwedge_{j\notin I}Y_j
$$
is nonzero, identifying the top exterior power with scalars.
For any row $r$ of $\bigwedge^k A_v$ that does not kill $w$ we have
$$
 \frac{|r w'|_v}{|r w|_v}
 \le
 \begin{cases}
   \exp(h(w')+2D), & v=\infty,\\
   \exp(h(w)+2D), & v=2,3.
 \end{cases}                                                     \tag{18}
$$
At infinity $|r w|\ge1$ and
$|r w'|\le\binom nk e^{D+h(w')}$. At a prime the numerator is
integral and the denominator has ordinary absolute value at most
$\binom nk e^{D+h(w)}$. If the row kills $w$ it kills $w'$ too.

Multiply $E$ at each place by $\det A_v$ and expand by the first
$k$ rows selected in the exterior pairing. The corresponding
coordinate of $d(\bigwedge^k A_v)w'$ is bounded, using (18), by the
same local factor times the absolute value of the minor of
$A_vY$ on those rows and columns $I_0$. Bound the other minor
using columns outside $I$. At infinity the factorials and the
number of terms cost at most $\binom nk k!(n-k)!=n!$. At either
finite prime use the ultrametric inequality. We obtain
$$
 \begin{aligned}
  \ln|E|_\infty
    &\le\sum_{j\in I_0}\lambda_j+\sum_{j\notin I}\lambda_j
          -\sum_i\ell_{\infty i}+h(w')+3D,\\
  \ln|E|_p &\le-\sum_i\ell_{pi}+h(w)+3D\qquad(p=2,3).
 \end{aligned}
$$
Here $|\det A_\infty|\ge1$ and $|\det A_p|_p\ge e^{-D}$. Since
$I\ne I_0$, the two sums of lengths together are at most
$\sum_j\lambda_j-\gamma$. The product formula and (4) now yield
$$
                0\le-\gamma+h(w')+2h(w)+10D<0 .
$$
This contradiction proves the claim. Since the null vector was
taken primitive, it equals $w$ up to sign and their heights agree.
Thus $w$ itself satisfies (17).
Take any $(k+1)$-row alternating coordinate of $w\wedge z$ that
is nonzero as a linear form in $z$. It vanishes on $U$, hence on
$x$, and its coefficients are signed coordinates of $w$ or zero.
Its height is at most $2^n(D+n\ln2)\le 4^n(n+1)^2(1+a)$.
This proves Theorem 1.

## 7. Conversion to binary heights

In the rest of the paper $\log$ denotes $\log_2$ and $h_2=h/\ln2$.
Take $2\le r\le D$ and $T\ge0$. Theorem 1 with dimension $r$
applies under
$$
 \prod_{v\in\mathcal S}\prod_{i=1}^r
   \frac{|L_{vi}(x)|_v}{\|x\|_v}\le 2^{-(r+1/(T+1))h_2(x)},
 \qquad h_2(x)>\mathcal B(D,T)(a_2+\log{\rm e}),                 \tag{19}
$$
if $h_2(1,L_{vi})\le a_2$. The row has bit height at most
$4^r(r+1)^2(a_2+\log{\rm e})$. These statements follow by taking
$a=(\ln2)a_2$ and using monotonicity of $\mathcal B$. In particular
one may retain both the extra $\log6$ on the input side in the
rotation argument and the rounding to 2 in the output of the
factor argument.

## 8. Applications to the two parts of the Collatz problem

For an even positive integer both the ordinary map and shortcut map
send it to half its value. On an odd one the ordinary map sends it to
$3x+1$ and the shortcut to $(3x+1)/2$. This skips one even value
above 1, twice the next state. From an odd input one can also
pass to $(3x+1)/2^{v_2(3x+1)}$ in a finite number of ordinary steps.
All skipped values are even and at least as large as the next odd
state. These observations preserve visits to 1, eventual cycles and
escape in both directions. A positive integer orbit avoiding all
cycles has distinct states, hence tends to infinity because every
finite interval contains only finitely many integers.

We use two preceding manuscripts for their finite combinatorial and
height arguments. We spell out the dependence on their arithmetic
inputs, so the substitution in each can be checked separately.

### 8.1. Factor counts on finite prefixes

Use $N$ for word length and $A_0\ge1$ for the integer complexity
parameter called $A$ in [Parity factors on one orbit](factor-complexity.md).
In **both rows** of Theorem 1 there, replace the threshold
$\log\log\log N\ge24M$ by
$$
                         \log\log N\ge560M .                     \tag{20}
$$
Every other hypothesis and the conclusion stay the same. In fact,
in §§5–7 of that manuscript take
$$
              D=2^{8M},\qquad U=2^{D^{66}},\qquad G=U^4 .
$$
We have $D\ge2^{144}$ and
$$
 \mathcal B(D,D)\le 2^{\,2^{288}D^{64}}\le U,\qquad
 2^{25D^2}<U,\qquad U^{4(D^2+2)}<2^{D^{70}}\le N.
$$
Thus (19) gives exactly the implication (8) to (9) used there.
The coefficient growth in the separation lemma is at most
$2^{25D^2}$ times the chosen scale $L$. The empty interval in §6
still has $U^8L<N$ by the last inequality, and the two descents
use no further comparison involving the old value of $U$. This
proves the claimed finite-window bound without invoking the interval
manuscript or its exceptional indices.

**A deadline from the original start.** In row I put
$B_0=2^{16}A_0$, $M=4B_0$, $t=B_0(N+\lfloor N/64\rfloor)$.
Consider any shortcut orbit with common odd denominator $d$,
including signed rationals using the parity of the numerator.
Suppose $\log d\le N/128$, $|x_0|\le2^{t/32}$ and (20) holds.
Write $w$ for the first $H_0$ parities. Then
$$
 \begin{gathered}
 x_0,\ldots,x_{H_0-1}\ \text{distinct},\qquad
 p_w(N)\le A_0N\\
 \Longrightarrow\qquad H_0\le 2^{20} A_0^2 N.                   \tag{21}
 \end{gathered}
$$
Here $p_w(N)$ counts all distinct length-$N$ contiguous factors inside
$w$, with overlapping occurrences allowed.

Indeed, two equal factors imply that the corresponding numerators
are congruent modulo $2^N$, by the affine formula for the difference
after $N$ shortcut steps. All numerators at states with
$|x_i|<2^{3N/4}$ lie in an interval of length
$2d\cdot 2^{3N/4}<2^N$. The number of these states is therefore at
most $A_0N+N-1\le2A_0N$, allowing the last $N-1$ incomplete starts.

Cut the segment into maximal intervals with $|x_i|\ge2^{N/2}$.
Each contains at most $t$ states, since otherwise the first $t+1$
states contradict row I. Its initial magnitude is bounded as
required either by the initial hypothesis or by $2^{N/2+1}$, from
$|T_{\rm short}(x)|\le(3|x|+1)/2$. Each interval reaching magnitude
$2^{3N/4}$, except possibly the one at the start, spends at least
$N/5$ states below that level before first reaching it, since
growth at magnitude at least 1 is by a factor at most two per step.
Hence $H_0\le2A_0N+(10A_0+1)t\le2^{20}A_0^2N$, as claimed.

For any fixed start on a nonrepeating orbit, take
$$
                 A_0=\left\lfloor
                  \frac{\log\log N}{560\cdot4\cdot2^{16}}
                  \right\rfloor
$$
as soon as $A_0\ge1$ and the two explicit height conditions hold.
Already among the first $2^{20}A_0^2N+1$ parities the count is
greater than $A_0N$. This gives the first assertion in §1 without
waiting for a last visit to a bounded interval.

### 8.2. Cyclic factors and all exponent shifts

For the shortcut word of a least positive cycle of period $h_0$,
start at its minimum $m_0$ and put $H_0=h_0$ in (21). Its cyclic
factor count is at least the ordinary count inside that segment.
The bound $\log m_0\le4+16\log h_0$ used in
[the cycle argument, §8](factor-complexity.md#8-application-to-a-cycle)
is enough whenever $4+16\log h_0\le t/32$. This condition permits
some $N<\log h_0$ when $A_0$ is large. In particular, uniformly for
$\log h_0\le N\le h_0$ and sufficiently large $N$,
$$
             p_{\rm cyc}(N)\gg
                \min\{N\log\log N,\sqrt{h_0 N}\}.                \tag{22}
$$
For this take the floor of the smaller of the preceding choice before
rounding and $2^{-11}\sqrt{h_0/N}$. When the floor is zero, use
$p_{\rm cyc}(N)\ge N$, as follows from strict increase of factor
counts before the full period is distinguished. The quadratic cost
in (21) remains in this argument.

Now number the distinct odd inputs of the same cycle by $i\bmod q$,
write $e_i=v_2(3X_i+1)$ and let $q>1$. For $0<h<q$ put
$s(h)=\#\{i:e_i\ne e_{i+h}\}$. The shortcut and ordinary periods
are $\sum_i e_i$ and $\sum_i(e_i+1)$ respectively. Use equations
(2)–(3) of [the rotation manuscript](effective-exponent-rotations.md)
with **every** occurrence of $\mathcal A(N,T)$ replaced by
$\mathcal B(N,T)$, including in $Q_0$. Denote the resulting integer
threshold by $Q_1(S)$. By (19) the implication (4)–(5) there holds
with this replacement. The remaining uses of $\mathcal A$ are
monotonicity, the definition of $\mathcal Q$, and the asymptotic
calculation. In particular the two-variable comparison for the
minimum in §4 still holds. Hence
$$
  s(h)\le S\ \Longrightarrow\ q<Q_1(S),\qquad
  s(h)\ge F_1(q):=\max\{2,1+\max(\{-1\}\cup
                \{S\ge0:Q_1(S)\le q\})\}.                       \tag{23}
$$
The maximum over $S$ uses integers. Distance zero forces identical
phases by the common affine map over one circuit. Distance one
contradicts equality of the two sums of exponents.

In the notation of (2)–(3) there,
$\log N=99S/200+O(\sqrt{S+1}+\log(S+2))$.
Also $\log V=O(\sqrt{S+1}+\log(S+2))$ and
$c=S+O(1)$. Thus
$$
 \log\log\mathcal B(N,2^{20}V)
       =\frac{32\cdot99}{200}S+O(\sqrt{S+1}+\log(S+2)).
$$
The factors $G_*$ and $2^{10N^2}$ have combined log
$O(cN^2+c^2\log(2c))$, negligible in comparison with
$\log\mathcal B(N,2^{20}V)$. With the new multiplier the inner
$\log\log Q_0$ is $O(\sqrt{S+1}+\log(S+2))$, also negligible.
Consequently $\log\log Q_1(S)$ has the same leading term as the
display. Inversion of these bounds gives
$$
                 F_1(q)=\left(\frac{200}{32\cdot99}+o(1)\right)
                              \log\log q .                       \tag{24}
$$
This asymptotic describes a constructed lower bound. There is no
upper estimate on the true minimum distance implied by (24).


### 8.3. A smaller threshold and its effect on the constants

We record a refinement separately so that the checks for the coarser
threshold can be used independently. Set $\tau=T+1$ and define
$$
 \begin{aligned}
 X&=2^{12}n^3\tau,\qquad z=1+\lfloor\log_2 X\rfloor,\\
 \mathcal B_{\rm red}(n,T)&=
      2^{\,2^{103}n^{14}\tau^4 z^3+2^{10}n\tau}.                 \tag{25}
 \end{aligned}
$$
Theorem 1 and (19) hold with this smaller multiplier. We give the
changes in the proof. In §§2–6 retain natural logarithms for heights,
and take $J=8H$, with $X,z$ as in (25).

* The estimate on the absolute values of the nonzero integers
  $(A_v x)_i$ gives $M\le3H+2D/n\le4H$. The $n$ independent vectors
  $M_* e_j$, where $M_*=\exp(M_2+M_3)$ as in §4, belong to the
  lattice and qualify at log length $M+a$. Thus $\lambda_n\le M+a$,
  $|t_i|\le4H$ and $|t'_i|\le5H$. Also $W\le4nH=nJ/2$.
* By (3) we have $V\ge nH$. In (7) we can use
  $X\gamma/2\ge32nH>(2n+1/8)J$. The threshold exponent in §3 is
  $2^{48}A X^4 z^3=45\cdot2^{96}n^{14}\tau^4 z^3$.
  The extra $2^{10}n\tau$ in (25) covers both the factor
  $\Lambda/(1+a)$ and the elementary lower bound on $H$ after (3).
* In §4 each entry of $Y'$ has affine height at most
  $\max\{D+\lambda_n,M_2+M_3\}\le8J$.
  For the individual weights use
  $B\theta_i\le M+B\ln6\le2J$ by $C\Lambda\le J$.
  In the proof of (10) the old estimate $W\le2J$ is replaced by
  $$
      -\delta BJ/8+mW+\gamma
         \le \big(-72(n+1)(m+1)+mn/2+1\big)J\le-4J,
  $$
  directly from (8).
* In (16) we now have $8nJ/\gamma\le4096n^3\tau=X$, again sufficient
  since $K\ge X^2$. The remaining inequalities are unchanged.

For §8.1 take $U=2^{D^{20}}$ and replace $560$ by $192$ in (20) and
in the choice of $A_0$. Indeed for $D\ge2^{144}$ we have
$z(D,D)\le14+4\log_2 D$, so the exponent of 2 in (25) at $(D,D)$ is
at most $D^{20}$, and $U^{4(D^2+2)}<2^{D^{24}}\le N$. In §8.2 use
(25) throughout the definition of $Q_1$ and call the resulting
bound $F_{\rm red}$. The dependence on $V$ and $z$ contributes
$O(\sqrt{S+1}+\log_2(S+2))$ to the double logarithm of the threshold.
Thus (23) holds with the new thresholds and
$$
            F_{\rm red}(q)=\left(\frac{200}{14\cdot99}+o(1)\right)
                            \log_2\log_2 q.                       \tag{26}
$$


## 9. Sources and scope of verification

The specific source for the arithmetic inputs is
[Luke Sernau's edition](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16)
of the AAC project, pinned throughout to revision
`6b1a33c1a32933e35fb9584b09ac00f74f4eea16`. Its
[toolchain](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/lean-toolchain)
is Lean 4.36.0. Here is a list of the inputs with the instantiations
that matter for the argument.

* For (6)–(8) see the [threshold, degree and chart parameters](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/AuxiliaryParameters.lean#L90-L142)
  and [`exists_inVanishingRange`](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/BoxInequality.lean#L82-L87).
  Both frame counts are upper bounds, so we can use 8 throughout.
  The comparison in (10) uses the [formula for the light cutoff](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/AuxiliaryParameters.lean#L277-L308).
  We calculate that comparison directly in §8.3.
* For §3.1 see [clearing poles](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/Atlas/Basic.lean#L142-L149),
  [the chain and its characteristic](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/Atlas/Basic.lean#L209-L237),
  [width and input bounds](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/Atlas/Basic.lean#L270-L308),
  [bounded valuations and decay](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/Atlas/BoundedValuation.lean#L137-L154)
  and [`Atlas.affineAbsLogHeight_lt`](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/Main.lean#L228-L235).
  Use $s=1$, so there are two rounds. The source height parameter
  is $8J$, the size parameter is $C$, and its test functions are the
  $k(n-k)$ graph entries. All charts use the same multiplier.
* The two polynomial results used for (10) are
  [`exists_isBalanced`](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/AuxiliaryPolynomial.lean#L118-L131)
  for four matrices and
  [`ghostComponent_mul_coeff_frameExpansion_mem`](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/IntegralSlopes.lean#L263-L269)
  with $r=B$. The latter allows real column bounds of either sign.
* The [composition law](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/WittJet/Expansion.lean#L70-L80),
  [upper bound for weights](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/WittJet/Expansion.lean#L93-L100)
  and [transport of small terms](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/WittJet/Expansion.lean#L170-L175)
  give the two changes of frame in §5. We use the closed lower set
  ending at $P_*P$ and the open lower set ending at $\gamma d_*$,
  dividing weights by $\gamma>0$ in the latter.
* In [`exists_aeval_mem_ball_of_eval_ne_zero`](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Vojta/TangentVectors/Jet/Elimination.lean#L47-L55)
  use a one-element index type, the other $n-k-1$ transverse indices
  as the set of free variables, and $d=B$. The
  [elimination degree](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/JetElimination/Defs.lean#L151)
  then equals $\kappa$. The final valuation step is
  [`le_one_of_aeval_mem_ball`](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/Valuation/Ball.lean#L92-L95).

The [external reports on the original AAC statement](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/index.html#EffectiveSubspaceProved)
concern a different revision and a different conclusion. The
[expository account by Rubinstein](https://math.uwaterloo.ca/~mrubinst/alpoge_41_statements/#st-EffectiveSubspace)
is useful background. The declarations linked here give the precise
input used in this manuscript.

### Local Lean checks

On 21 December 2026 we built the dependency tree for
`New.Corollaries.Subspace.BoxInequality` in the revision above, using
Lean 4.36.0 and the pinned dependencies, with cached Mathlib objects.
We compared the archive of the arithmetic source with the Git tree
and used local paths for its archived dependencies. The build compiled
596 modules of the arithmetic source. We did not build all targets of
that project.

* [FlagInputs.lean](FlagInputs.lean) prints the types and axiom
  dependencies of the nine external declarations used above. This
  checks availability and signatures. Instantiations in the written
  argument still need to be checked against their hypotheses.
* [FlagGap.lean](FlagGap.lean) proves the balanced weight bound, the
  two changes of variables, the precise transverse order from the gap
  (`order_at_gap`) and the two-point argument. Its transverse blocks
  are indexed by an arbitrary nonempty finite subset.
* [FlagPole.lean](FlagPole.lean) combines that order with elimination
  of a single coordinate. In `graph_integral_of_gap` take $T$ to be
  the last $n-k$ indices, $U=U_1^{-1}$, $W=L^{-1}$, and $\xi$ as
  above. Its parameters are $r=-KbP$, $c_1=c=(n+1)b$ and
  $c_2=n(n+1)b$. Taking $u$ to be a standard unit vector in the
  first $k$ coordinates bounds the corresponding entry.

All six new lemmas and the nine external declarations reported only
`propext`, `Classical.choice` and `Quot.sound` in `#print axioms`.
The new lemmas **assume** the identities and support conditions on
the matrices, the size and cost inequalities and the initial small
coefficients. The lattice, construction of the atlas and matrices,
verification of these assumptions, height argument and applications
remain written proofs. This check does not formalize Theorem 1.

To repeat the check, set `NOTES` to the absolute path of this
directory. In a checkout of the specified Sernau revision with its
manifest dependencies available, run the following commands. The
temporary directory holds the local module and leaves the checkout's
sources unchanged.

~~~sh
export NOTES
export CHECK_DIR="$(mktemp -d)"
lake build +New.Corollaries.Subspace.BoxInequality:olean
lake env sh -eu -c '
  cp "$NOTES"/FlagGap.lean "$NOTES"/FlagPole.lean "$NOTES"/FlagInputs.lean "$CHECK_DIR"
  export LEAN_PATH="$CHECK_DIR:$LEAN_PATH"
  cd "$CHECK_DIR"
  lean --version
  lean -j 1 -o FlagGap.olean FlagGap.lean
  lean -j 1 FlagPole.lean
  lean -j 1 FlagInputs.lean
'
~~~

The independent [entrance check](Entrance.lean) uses only the Lean
toolchain. Run `lean +leanprover/lean4:v4.36.0 -j 1 Entrance.lean`
in the directory containing that file.

