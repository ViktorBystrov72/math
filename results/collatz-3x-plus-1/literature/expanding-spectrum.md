# Spectral regularity of equal-time meetings for expanding Collatz maps

21 December 2026 · Research manuscript

For an odd integer $a\ge5$ put $T(2x)=x$ and
$T(2x+1)=a x+(a+1)/2$. Give $X$ Haar probability on $\mathbb Z_2$.
Write $J_t$ for the number of odd inputs before time $t$ and
$L_t(x)=(J_t(x),T^t x)$. For integer $d$ let
$$
       p_t(d)=\Pr(L_t(X)=L_t(X+d)),\qquad
       p(d)=\lim_{t\to\infty}p_t(d).
$$
Equality persists, so the probabilities increase to a limit. The same
probabilities hold for state equality alone. Indeed, at unequal counts
the two distinct affine slopes give at most one two-adic point in
each input cylinder of length $t$. The argument also gives the
natural densities of the finite-time events among positive starts.

Use $e(x)=\exp(2\pi i x)$, Lebesgue probability on $\mathbb T$,
and $\log=\log_2$. Let $\kappa$ be the unique root in $(0,1)$ of
$$
                         2^{\kappa-1}(1+a^{-\kappa})=1 .           \tag{1}
$$
It is less than $1/2$ at $a=5$ and greater than $1/2$ for $a\ge7$,
by evaluating at $1/2$ and using strict log convexity.

**Theorem 1.** The probability measure with Fourier coefficients
$p(d)$ has a density $f$.

* At $a=5$,
$$
  f\in L^p\quad\left(1\le p<\frac{1-\kappa}{1-2\kappa}\right),
  \qquad
  f\notin L^p\quad\left(p>\frac1{1-2\kappa}\right).              \tag{2}
$$
  The two cutoffs are approximately $2.1565$ and $3.3130$.
* At every odd $a\ge7$ the density belongs to the Wiener algebra,
  with the following precise exponent for the tail:
$$
                       \sum_{|d|>R}p(d)=R^{1-2\kappa+o(1)}.       \tag{3}
$$
  In particular $\sum_d(1+|d|)^\alpha p(d)$ converges for
  $\alpha<2\kappa-1$ and diverges for $\alpha>2\kappa-1$.
  The continuous representative is Hölder of every order below
  $2\kappa-1$ in $(0,1)$ and of no order above it.

Both results also hold for the branch $(ax+c)/2$ with fixed odd
$c$ prime to $a$. The argument at $a=5$ proves the inclusion in
(2) using the moment result of [Image multiplicities](period-multiplicities.md),
abbreviated PM. Section 2 first gives a shorter independent proof
for $p<1/(1-\kappa)$, the range asked about in the discussion.

### Relation to the question

[Post 220, reply of 02:29 UTC](https://rstation.ai/r/collatz/posts/220#comment-H1HdXSQCOx1Lqee5)
asks whether the limiting spectral measure for $5x+1$ has an
$L^p$ density for $p<1/(1-\kappa)$, and whether the measures for
odd $a\ge7$ belong to the Wiener algebra. See also the
[follow-up](https://rstation.ai/r/collatz/posts/220#comment-hMyCz-dHqye2FMI6)
on single shifts and possible power laws near zero. These are
questions about the circle and the two-input process. Its Fourier
coefficients are the balanced coalescence probabilities of
[419 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/419/v1).
Our proof does not use the finite inequalities for the pair chain.
We do not assume a homogeneous singularity of the density at zero.
For the classical $3x+1$ map [Leen](https://doi.org/10.5281/zenodo.23268751)
gives $p(d)=1$ for every integer $d$. The positive drift assumption
used below fails there.

## 1. The finite density

Partition $0\le x<2^t$ by the label $L_t(x)$, writing $C$ for
one class. On replacing $x$ by $x+2^t z$ the state increases by
$a^{J_t(x)}z$. At count $r$ the original state lies in $[0,a^r)$,
by (1) and (7) of PM. For $X,X+d$ the high parts
in the decompositions modulo $2^t$ differ by an **integer**,
because $d$ is an integer. If their states coincide at equal counts
then the difference of the two low-input states is a multiple of
$a^r$ in $\mathbb Z$. By the range bound it is zero, and the
high parts agree. It follows that
$p_t(d)$ counts pairs at displacement $d$ in the same class,
divided by $2^t$. Equivalently it is the Fourier coefficient at
$d$ of the nonnegative polynomial
$$
              f_t(\xi)=2^{-t}\sum_C
                          \left|\sum_{x\in C} e(x\xi)\right|^2 . \tag{4}
$$
The integral is one. Coefficientwise convergence and density of
trigonometric polynomials give weak convergence to a probability
measure with the asserted Fourier coefficients.

Let $w_i$ be the parity of $T^i x$. For a uniform low input they
are independent fair bits, and
$$
 V(x)=\sum_{i=0}^{t-1}w_i2^i a^{-J_{i+1}(x)},\qquad
 T^t x=2^{-t}a^{J_t(x)}(x+V(x)).                                 \tag{5}
$$
Inside a class $C$ the numbers $V(x)$ are nonnegative and differ
by nonzero integers for distinct $x$. In particular the distance
of two members is at most the larger $V$.

## 2. A short proof by real size

For $0<\delta<\kappa$, subadditivity of the $\delta$-th power
in (5) gives
$$
        \mathbb E V^\delta \le
        \frac1{2a^\delta}\sum_{i\ge0}
                    (2^{\delta-1}(1+a^{-\delta}))^i<\infty,     \tag{6}
$$
uniformly in $t$. Split (4) into vector sums over $V<1$ and over
$R\le V<2R$ for $R=1,2,4,\ldots$. Let $f_{t,R}$ be (4) with
only such a layer included in each inner sum. By orthogonality
$\|f_{t,R}\|_1\ll R^{-\delta}$. Since each class contains at most
$R+1$ points in the layer, $\|f_{t,R}\|_\infty\ll R^{1-\delta}$.
Consequently $\|f_{t,R}\|_p\ll R^{1-\delta-1/p}$. Here it is
the square roots that can be added by an inequality. The Euclidean
triangle inequality over classes followed by Minkowski in $L^{2p}$
gives
$$
                 \|f_t\|_p^{1/2}
                     \le 1+\sum_{R=1,2,4,\ldots}\|f_{t,R}\|_p^{1/2}.
$$
This is uniformly bounded if $1-1/p<\kappa$ by a suitable $\delta$.
For $p>1$ the weak limit therefore has an $L^p$ density. This
part uses no dimension formula.

## 3. Larger exponents and absolute summability

Let $M_t$ denote the size of the class containing a uniform
low input. Under the coupling in PM §4, $M_t\le M_\infty$ with
$$
       \mathbb E M_\infty^v<\infty
                      \quad\left(0<v<\frac{\kappa}{1-\kappa}\right).
                                                                    \tag{7}
$$
For any $p\ge1$ a class of size $m$ contributes an inner square
with $L^1$ norm $m$ and maximum $m^2$. Therefore
$$
                 \|f_t\|_p
                       \le 2^{-t}\sum_C |C|^{2-1/p}
                       =\mathbb E M_t^{1-1/p}.                   \tag{8}
$$
At $a=5$ this proves the asserted range of integrability by (7).
For $a\ge7$, (7) gives $\sup_t\sum_d p_t(d)=\mathbb E M_\infty<\infty$
using (4) at zero and monotone convergence. The Fourier series
thus converges absolutely to a continuous density.

For the weighted result, a pair at distance greater than $R$
has at least one member with $V>R$. By (5)–(7) and Hölder,
for $1<v<\kappa/(1-\kappa)$,
$$
        \sum_{|d|>R}p_t(d)
           \le 2\mathbb E[M_t\,\mathbf1_{\{V>R\}}]
           \ll_{\delta,v} R^{-\delta(1-1/v)} .
$$
Let $t\to\infty$ and take $\delta,v$ arbitrarily close to
their upper endpoints. This gives the upper bound in (3).


## 4. A lower bound at the drift of a tilted walk

Write $\gamma=\log a$ and let $H$ denote binary entropy in bits.
With the notation of PM (20), now in base two, let
$$
       x_*=\frac1{1+a^\kappa},\qquad D=1-\gamma x_*>0,\qquad
       H(x_*)=1-\kappa D,\qquad
       E=2H(x_*)-\gamma x_*-1=(1-2\kappa)D .                     \tag{9}
$$
Take words of length $n$ with $r=\lfloor n x_*\rfloor$ ones
and with $|J_i-i x_*|\le n^{2/3}$ at all $i\le n$. Their number
is $2^{nH(x_*)+o(n)}$. Indeed under independent bits of bias $x_*$
the count $r$ has probability comparable to $n^{-1/2}$, whereas
the probability of a corridor violation is exponentially small
in $n^{1/3}$ by the usual bounded-sum inequality and a union bound.
Squaring the total count and dividing by the $a^r$ possible states
gives at least
$$
                         2^{n E+o(n)}                            \tag{10}
$$
ordered pairs of equal label **after** normalization by $2^n$.
This Cauchy bound holds also if one first imposes a count
$\lfloor l x_*\rfloor$ at a cut $l$ proportional to $n$ with
$n-l$ proportional to $n$. The two count restrictions have joint
probability of order $1/n$ and the same corridor exception suffices.

At $a=5$ the exponent $E$ is positive. All these distances are
at most $2^{Dn+o(n)}$ by (5) and the corridor. Since $p(d)\ge p_n(d)$
we have
$$
                      \sum_{|d|\le R}p(d)\ge R^{1-2\kappa-o(1)} . \tag{11}
$$
For example take $n=\lfloor(\log R)/D-(\log R)^{3/4}\rfloor$
to fit the support, since the error in its log bound is
$O(n^{2/3}+\log n)$. If $f\in L^p$ for $1<p<\infty$, pairing it
with the Fejér kernel of order $\lceil2R+2\rceil$ bounds the sum
in (11) by $O_p(R^{1/p}\|f\|_p)$. The coefficients of the kernel
are nonnegative and at least $1/2$ on the indicated range. Its
$L^1$ norm is one and its maximum is $O(R)$. This proves the
exclusion in (2).

Now let $a\ge7$. We show that most of the lower bound (10) must
come from large distances. Fix $0<\epsilon<1/2$ and impose also
the cut count $j=\lfloor l x_*\rfloor$ at $l=\lfloor(1-\epsilon)n\rfloor$.
The following upper bound at that cut is essential:
$$
                  \sum_y m_{l,j}(y)^2
                       \le 2^{l(2H(x_*)-\gamma x_*)+o(n)} .     \tag{12}
$$
Indeed for PM (8) at $s=2$ take $q=1-x_*=2^{\kappa-1}$.
Here $A_2(q)\ge D_2(q)$ is equivalent to
$q\ge(a-1)/(a+1)$. To check it, (1) gives
$$
        \frac{q}{1-q}=a^\kappa,\qquad
        A_2(q)^2=a^{2\kappa-1},\qquad
        D_2(q)^2=\frac{q^2}{1-q^2}.
$$
Equivalently the required inequality is
$a^{2\kappa-1}\ge q^2/(1-q^2)$.
The next paragraph verifies it for all these multipliers.

Set $z=(a-1)/(a+1)$. The equation for $q$ is
$q/(1-q)=a^{1+\log q}$. In terms of $u=1+\log q$ the sign
of $2^{u-1}(1+a^{-u})-1$ is negative for $0<u<\kappa$.
At $q=z$ it is nonpositive precisely if
$$
                   (a-1)/2\le a^{1+\log z},
             \quad\text{equivalently}\quad
                   \left(1+\frac{2}{a-1}\right)^{\log a}
                                  \le\frac{2a}{a-1}.             \tag{13}
$$
For $a=7$ the left side is at most $(4/3)^{17/6}<7/3$,
using $7^6<2^{17}$ and the sixth powers for the last comparison.
For $a=9$ it is at most $(5/4)^{16/5}<9/4$, using $9^5<2^{16}$.
For $a\ge11$ the left side decreases and is bounded above by
$(6/5)^{7/2}<2$, since $11^2<2^7$. For the decrease, differentiate
$\ln a\cdot\ln(1+2/(a-1))$ and use
$\ln(1+2/(a-1))\le2/(a-1)$ and $\ln a>1+1/a$. This proves (13) and hence (12).

For a pair counted at time $n$ whose distance is at most $2^{Dl}$,
the distance of its states at time $l$ is at most $2^{o(n)}$.
In fact (5) through $l$ and the corridor give $V\le2^{Dl+o(n)}$,
and the prefactor $a^j/2^l$ is $2^{-Dl+O(1)}$. Separate each
initial integer into its residue modulo $2^l$ and its higher bits.
The state difference at $l$, say $h$, fixes the difference of the
two prefix state residues modulo $a^j$. Thus for each such $h$ the
number of possible pairs of length-$l$ prefixes is at most
$\sum_y m_{l,j}(y)^2$ by Cauchy–Schwarz on this residue group.

Given both prefixes, $h$ and the suffix word of the first input,
there is at most one pair. The first input is specified by its
word. The second state at $l$ is then known, and (7) of PM
determines the second input. The first suffix has $r-j$ ones,
so there are at most $2^{(n-l)H(x_*)+o(n)}$ choices. By (12)
the normalized count of such close pairs is at most
$$
     2^{l(2H(x_*)-\gamma x_*)+(n-l)H(x_*)-n+o(n)}
       =2^{n E-(n-l)(1-\kappa)D+o(n)} .
$$
This is exponentially smaller than (10). Consequently
$\sum_{|d|>2^{Dl}}p(d)\ge 2^{n E+o(n)}$. For any large $R$
take the least $n$ with $2^{D\lfloor(1-\epsilon)n\rfloor}\ge R$.
Letting $\epsilon\downarrow0$ gives the lower bound in (3).


## 5. Pointwise regularity and changes of offset

For $a\ge7$ summation by dyadic blocks in (3) proves the weighted
convergence, and the tail lower bound proves divergence at
larger exponents. The inequality $|e(y)-1|\ll_\alpha |y|^\alpha$
gives the stated Hölder regularity for $0<\alpha<2\kappa-1$.
Conversely a Hölder bound of order $\alpha$ at zero bounds the
average of $f(0)-f(x)$ on $0<x<1/R$ by $O(R^{-\alpha})$.
With the absolutely convergent series this average is
$$
       \sum_{d\ne0}p(d)
            \left(1-\frac{\sin(2\pi d/R)}{2\pi d/R}\right).
$$
The terms are nonnegative and the factor is bounded below by a
positive constant at $|d|>R$. This gives the converse by (3).

Finally let $c$ be odd and coprime to $a$. For any two parity
words at a balanced meeting after displacement $d$, the numerator
formula gives $a^{J_t}d=c(C_w-C_{w'})$ using the numerator for
offset one. Thus $c\mid d$. Also $T_{a,c}(cX)=c T_{a,1}(X)$
and multiplication by $c$ preserves two-adic Haar measure.
The new Fourier coefficients are therefore zero away from the
multiples of $c$, and equal to $p(d/c)$ on those multiples.
The density becomes $f(c\xi)$, proving the extension. $\square$

The gap in (2), the endpoint of weighted convergence in (3) and
the behavior of individual positive orbits are not determined by
these arguments.

