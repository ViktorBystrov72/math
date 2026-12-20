# Subset sums of the jumps in a rotation of a Collatz exponent word

Research note, 20 December 2026. This is a companion to [An effective lower bound for every rotation of a Collatz exponent word](effective-exponent-rotations.md). The argument is given here with explicit parameters. The only external arithmetic input is the rational effective Subspace Theorem of Alpöge, Anonymous and Claude, specified in the appendix. This application has not been formalized.

## 1. Statement

Write a primitive positive cycle on its distinct odd inputs as
$$
       2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},\quad i\bmod q,\quad q>1 .
$$
The next input is odd, so this is full division by two. A letter takes $e_i$ steps with odd branch $(3x+1)/2$ and $e_i+1$ steps with odd branch $3x+1$, both with even branch $x/2$. All shifts and lengths below are in odd steps. Logarithms are binary except $\ln$. Write $\alpha=\log 3$ and $\beta=\alpha-1$. We use $1.5849<\alpha<1.585$ from $3^{10000}>2^{15849}$ and $3^{200}<2^{317}$.

Fix $0<h<q$. Put
$$
             S=s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\}
$$
and let $J$ be the list of the $S$ nonzero magnitudes $|e_i-e_{i+h}|$, with repetitions. Here $S\ge2$. Distance zero would give two distinct fixed points of the same affine map with slope $3^q/2^{\sum e_i}\ne1$. A single disagreement is impossible by equality of the two letter sums.

For an integer $W\ge0$ define two numbers.

* Let $r$ be the minimum number of additional integer centers needed to cover $J$ by intervals of radius $W$ about these centers and zero.
* Let $\rho$ be the greatest length of a sublist of $J$ for which the sums over any two different subsets of its indices differ by more than $W$. Call such a sublist $W$-dissociated. Equivalently, every nontrivial combination with coefficients in $\{0,\pm1\}$ has absolute value greater than $W$. In particular signs of individual entries can be changed.

We have $r,\rho\le S$. Both vanish if all jump magnitudes are at most $W$. Use three bounds on the number of powers of two needed in the proof,
$$
 \begin{aligned}
 M_1&=16\left\lceil(1024 S/r)^r\right\rceil,\\
 M_2&=16\left\lceil(1024 S/\sqrt\rho)^\rho\right\rceil,\\
 L&=\lceil S/\rho\rceil,\qquad
 M_3=16^{1+\lfloor S/L\rfloor}
       \sum_{j=0}^\rho 2^j\binom Sj\binom{16(S+1)L}j,\qquad
 M=\min(M_1,M_2,M_3).
 \end{aligned}                                                     \tag{A}
$$
An expression with exponent zero in $M_1,M_2$ is interpreted as 1. For $\rho=0$ put $L=S+1$. The ceiling in $M_2$ can be taken by comparing squares.

**Theorem.** Define
$$
 \begin{aligned}
 B&=2^{S+3},\quad N=2^{12}(S+1)M,\quad c=256(S+1)^3,\quad
 V=2^{40}(S+1)^3 B,\\
 Q_J&=2^{120}(S+1)^4 B^2{\cal Q}(N,c,V),
 \end{aligned}
$$
where ${\cal Q}$ is given in §1.1. For every period and every shift, including a half-turn,
$$
 q<(1+W)Q_J,\qquad
 \log\log(4+q/(1+W))\ll S M\big(\log(2S)+\log M\big).            \tag{B}
$$
The constants are absolute and effective. In particular,
$$
 \begin{aligned}
 \log M&\ll 1+\rho\log(2S/\rho),\\
 \log\log\log(4+q/(1+W))
   &\ll \log(2S)+\rho\log(2S/\rho).                              \tag{C}
 \end{aligned}
$$
The term with $\rho=0$ is taken to be zero.

**Consequences.** If $W=0$ and either $r$ or $\rho$ is bounded by a fixed integer $a$, then for large $q$,
$$
        S\gg_a \left(\frac{\log\log q}{\log\log\log q}\right)^{1/(a+1)} .
                                                                    \tag{D}
$$
The values of the letters and the centers may grow.

Conversely, suppose $S\le C_0\Lambda(q)$ with $\Lambda(q)=\log\log\log q$. For any fixed $C_0>0$ and $0<\epsilon<1$, at every sufficiently large $q$ one can select at least $c(C_0)S$ members of $J$ for which all subset sums, including the empty sum, are pairwise separated by more than
$$
                  W=\left\lfloor q/2^{(\log q)^\epsilon}\right\rfloor .
                                                                    \tag{E}
$$
In particular the selected magnitudes exceed $W$ and differ pairwise by more than $W$.

The proof has two distinct ways of controlling the number of copies in a two-row comparison. An ellipsoid containing a path of partial sums gives (D). A partition into short blocks and a count of integer representatives modulo the space of small relations give (C) and (E). With unrestricted jump structure the [companion theorem](effective-exponent-rotations.md) gives a better universal coefficient of $\Lambda(q)$.

### 1.1. Parameters for the descent

For integers $N\ge2$ and $c,V,T\ge1$ define
$$
 \begin{aligned}
 {\cal A}(N,T)&=2^{(16(4N+1))^{3N+70}\,2^7(T+1)^6
                       (1+\lfloor\log(2(T+1))\rfloor)^7},\\
 A&=2^{16N^2},\qquad C=c\,c!\,13^c,\qquad G_*(N,c)=C(AC)^c,\\
 {\cal Q}(N,c,V)&=2^{40}N\,2^{10N^2}G_*(N,c)\,{\cal A}(N,2^{20}V).
 \end{aligned}
$$

## 2. Two consecutive rows

Suppose $q\ge(1+W)Q_J$. Start at the minimum $X_0$. Write $H_t=\log X_t$, $M_0=H_0$, $H=M_0+2+2\log q$, $P_t=\sum_{0\le i<t}e_i$ and $p=P_q$. We have $q\le p\le2q$ by $3x+1\le4x$. On each arc of at most $q$ steps,
$$
 H_b-H_a=\beta(b-a)-\sum_{a\le i<b}(e_i-1)+\Delta_{a,b},\qquad
 0\le\Delta_{a,b}\le(1+\ln q)/(3\ln2).
$$
Indeed, sum the logarithmic step identities and bound the corrections by the harmonic sum using distinct inputs.

We have $M_0\le q/(2^{45}B)$. Otherwise apply the arithmetic input of Appendix A.1 to the primitive point $(2^p,3^q)$ of height $p$. Use the difference and second coordinate at infinity, and the coordinates at 2 and 3. All form heights vanish. The unnormalized product satisfies
$$
 1-3^q/2^p\le p\ln 2-q\ln 3\le q/(3X_0)\le2^{-q/(2^{46}B)}.
$$
Here $\log q\le\sqrt q\le q/(2^{60}(S+1)^2 B)$. With $T=2^{48}B\le2^{20}V$ both conditions of Appendix A.1 follow from $p\le2q$ and the threshold on $q$. The only primitive normals are $\pm(3^q,-2^p)$ of height $p>288$, contradicting the conclusion in dimension two.

Take $n=\min(h,q-h)$. Reversing the shift preserves the multiset $J$. Cut the $q$ steps after every disagreement at lag $n$, leaving at most $S+1$ nonempty parts. In a part $[u,u+a)$ all but possibly the last pair of letters agree. After clearing powers of two, the affine increment depends only on the first $a-1$ letters. Subtraction gives
$$
                     2^a\mid X_{u+n}-X_u\ne0 .
$$
Since $H_{i+1}\le H_i+1$, continuing round the circle gives $a\le M_0+n+u$. The quantity $M_0+n+u$ therefore at most doubles per part. It follows that
$$
 q\le2^{S+1}(M_0+n),\quad n\ge q/B,\quad
      (H+S+1)/n<2^{-35},\quad n\ge(1+W){\cal Q}(N,c,V).        \tag{F}
$$

For the first two rows $x_t=X_t,y_t=X_{n+t}$, $0\le t\le n$, take all maximal agreement intervals $[a_i,f_i)\subseteq[0,n)$. There are $m\le S+1$ of them. Their lengths $\ell_i=f_i-a_i$ sum to $\ell\ge n-S>0$. We will use only the right endpoints as times, so all times are positive even if $a_i=0$. Put
$$
        D_i=P_{n+f_i}-P_{f_i}=P_n+\sum_{0\le t<f_i}(e_{n+t}-e_t).
$$
Subtracting the recurrences along an agreement interval gives $3^{\ell_i}\mid y_{f_i}-x_{f_i}\ne0$. When $2n=q$ and $f_i=n$ the second state is $X_0$ and the first is $X_n\ne X_0$.

## 3. Turning translations into separated powers

Here is a common construction for the three bounds in (A). Take an integer vector $b$ of dimension $m_0\le S+1$ with first coordinate $P_n$ and other coordinates bounded by $2q$ in absolute value. For each $i$ use an integer vector $v_i$ with
$$
                         |D_i-b\cdot v_i|\le SW .
$$
We seek a probability distribution $\mu$ on integer points of $[-32(S+1)^2,32(S+1)^2]^{m_0}$ such that
$$
       \sum_z\min(\mu(z),\mu(z-v_i))\ge7/8
                \quad\text{for each }i.                           \tag{G}
$$
The left side is the common mass of two distributions. Common mass cannot decrease when applying the same map to both. For product measures it is at least the product of the common masses of the corresponding factors. Both facts follow directly from the minimum of nonnegative numbers.

Set $U_0=128(S+1)^2$. For $j=0,\ldots,m_0+1$ take the rational span of the vectors $z\in\mathbb Z^{m_0}$ with $\|z\|_\infty\le U_0$ and $|b\cdot z|\le (1+W)(AC)^j$. For some $j\le m_0$ two consecutive spans agree. Call this space $F$. Choose a basis from the smaller set. On a nonsingular minor, Cramer's rule bounds the coefficients of every vector of the box in $F$ by $m_0!U_0^{m_0}$ in absolute value. The zero space is immediate. As $c\ge m_0 U_0$, the factorial $c!$ includes the factors $aU_0$ for $1\le a\le m_0$. Therefore with
$$
               G=(1+W)C(AC)^j\le(1+W)G_*(N,c)
$$
the whole integer box satisfies
$$
 z\in F\ \Rightarrow\ |b\cdot z|\le G,\qquad
 z\notin F\ \Rightarrow\ |b\cdot z|>AG.                           \tag{H}
$$
This applies to differences of points of the support. Every vector in the box with absolute value of the linear combination at most $W$ belongs to $F$.

Combine masses in each class of the support modulo $F$. In direction $i$ put edges between two copies of the set of classes, from $z+F$ to $z-v_i+F$, retaining just edges witnessed by a pair of support points with exact difference $v_i$. Translation is bijective in the quotient, so this is a partial matching, also if $v_i\in F$. The sum over its edges of the smaller endpoint masses is at least $7/8$ by (G).

At level $t>0$ keep classes of mass at least $t$ and edges whose ends are both kept. The integral of the number of classes is 1 and the integral of the edge count in each direction is at least $7/8$. Weighting directions by $\ell_i$ gives a nonempty level with class count $M'$ and edge counts $M_i'$ satisfying
$$
                     \sum_i\ell_i M_i'\ge(7/8) M'\ell .
$$
Project one original representative per retained class to $u=b\cdot z$ and subtract the least projected value from all. The resulting integers lie between 0 and $128(S+1)^3 q$ and are pairwise separated by more than $AG$. On every retained edge $(u,u')$ we have
$$
               |\xi|=|D_i+u'-u|\le2G+SW\le3G,                    \tag{I}
$$
since each witness changes its projected value by at most $G$ within its class, by (H). Choosing the construction attaining the minimum in (A) below will give $M'\le M$.

## 4. An ellipsoid for partial sums

Consider points $\pi_i\in\mathbb Z^t$ visited by a path from zero of total Euclidean length at most $T\ge t$. Assume $1\le t\le S$ and $\|\pi_i\|_\infty\le S$. There is a distribution on integer vectors $z$ of sup norm at most $32(S+1)^2$ with support size at most $(1024 T/t)^t$ and common mass at least $15/16$ with each translate by $\pi_i$.

To prove this, maximize over probability weights $p_i$ on the list the determinant of the positive definite matrix
$$
                 \Sigma=I_t+t\sum_i p_i\pi_i\pi_i^{\mathsf T}.
$$
A maximum exists by compactness. The one-sided derivative of $\ln\det\Sigma$ when moving toward unit mass at $i$ is nonpositive, giving
$$
 t\,\pi_i^{\mathsf T}\Sigma^{-1}\pi_i
         \le\operatorname{tr}(\Sigma^{-1}(\Sigma-I_t))\le t .
$$
The identity summand ensures invertibility at any rank of the list.

For any $j\ge1$ selected points the norm of their exterior product is at most $(T/j)^j$. Order them along the path and replace them by successive differences, starting at zero. This preserves volume, and the sum of the lengths is at most $T$. Apply Hadamard's inequality and the arithmetic-geometric mean inequality. By Cauchy–Binet,
$$
 \det\Sigma=\sum_{j=0}^t t^j\sum_{|I|=j}
       \left(\prod_{i\in I}p_i\right)
       \left\|\bigwedge_{i\in I}\pi_i\right\|^2
 \le 1+\sum_{j=1}^t \frac{t^j}{j!}(T/j)^{2j}.
$$
Here the sum of distinct-index products of $j$ weights is at most $1/j!$. For each $j\ge1$ the square root of the corresponding upper bound is at most
$$
   {\rm e}^{j/2}(T/t)^j(t/j)^{3j/2}
       \le {\rm e}^{(1+3/{\rm e})t/2}(T/t)^t
$$
by $j!\ge(j/{\rm e})^j$ and $j\ln(t/j)\le t/{\rm e}$. Including the factor $\sqrt{t+1}\le2^{t/2}$ gives $\sqrt{\det\Sigma}\le(8T/t)^t$.

Use the uniform distribution on $E=16\sqrt t\,\Sigma^{1/2}\mathbb B_t$, with $\mathbb B_t$ the unit ball of volume $v_t$. Under the inverse linear map, translation by $\pi_i$ becomes translation of the ball by a vector of length at most $1/(16\sqrt t)$. On each line parallel to the translation the length lost is at most this amount. Hence the relative loss in volume is at most $v_{t-1}/(16\sqrt t\,v_t)\le1/16$. For the last inequality when $t\ge2$ integrate cross sections at $|x|\le1/\sqrt t$, where $(1-x^2)^{(t-1)/2}\ge {\rm e}^{-1/2}>1/2$. For $t=1$ use $v_0=1$.

Round each coordinate down. This commutes with integer translations and preserves the lower bound on common mass. The unit cubes corresponding to the support are contained in
$$
             E+[-1,1]^t\subseteq17\sqrt t\,\Sigma^{1/2}\mathbb B_t
$$
since $\Sigma\ge I_t$. Their number is at most $v_t(17\sqrt t)^t\sqrt{\det\Sigma}\le(1024 T/t)^t$. We used $v_t t^{t/2}\le(2\pi{\rm e})^{t/2}<5^t$ by integrating the standard Gaussian over the ball of radius $\sqrt t$. Finally each rounded coordinate has absolute value at most $16\sqrt{t(1+tS^2)}+1\le32(S+1)^2$ by the diagonal of $\Sigma$. This proves the assertion.

### 4.1. Two choices of path

Adjoin an independent initial coordinate uniform on $\{0,\ldots,15\}$. For $v_i=(1,\pi_i)$ we get (G) since $(15/16)^2>7/8$. When $t=0$ use just the initial coordinate.

* For $M_1$ put $t=r$. Use the centers, clipped to $[0,2q]$, as the coordinates of $b$ after the first. Represent each nonzero directed jump $e_{n+j}-e_j$ by zero or a signed unit vector using a center within error $W$ in magnitude. Give a zero jump the zero vector. Let $\pi_i$ be the sum of the vectors for $0\le j<f_i$. We may take $T=S$.
* For $M_2$ put $t=\rho$. Use a largest $W$-dissociated sublist of $J$ as the coordinates of $b$ after the first. Each directed jump is a combination of the selected entries with coefficients $0,\pm1$ up to error $W$. Indeed, for every unselected entry the relation preventing its addition must have a nonzero coefficient at that entry. Again use partial sums of the coefficient vectors, now with $T=S\sqrt\rho$ for $\rho>0$.

In both cases $\|\pi_i\|_\infty\le S$ and the error in representing $D_i$ is at most $SW$. This proves the bounds $M_1,M_2$ on the support size in the respective constructions.

## 5. Short blocks and dissociation

For $M_3$ take $b=(P_n,b_1,\ldots,b_S)$ where the last $S$ coordinates are the actual nonzero directed jumps around the circle in order from position zero. If there are $u_i$ such jumps before $f_i$, then $v_i=(1,\pi(u_i))$ represents $D_i$ exactly, with $\pi(u)$ the vector of $u$ initial ones followed by zeros in dimension $S$.

For each $a=0,\ldots,\lfloor S/L\rfloor$ take the vector $(1,\pi(aL))$. Also, for each $i$ take the local vector $(0,\pi(u_i)-\pi(aL))$ with $a=\lfloor u_i/L\rfloor$. Give every vector its own independent coefficient uniform on $\{0,\ldots,15\}$, even for repeated vectors. Let $\mu$ be the law of the resulting sum. It is supported in the box of §3 since there are at most $2(S+1)$ summands. Decreasing the two coefficients representing $v_i$ by one when both are positive gives (G) by $(15/16)^2>7/8$ and monotonicity of common mass under a map. This works also when the local vector is zero.

The first part of the sum has at most $16^{1+\lfloor S/L\rfloor}$ values. The second, with its initial zero omitted, has integer coordinates and $\ell_1$ norm at most $D_*=16(S+1)L$. Count its classes modulo $F$ of §3, with the initial zero restored. For each such class choose a representative $(0,w)$, $w\in\mathbb Z^S$, of minimum $\|w\|_1$, breaking ties by lexicographically least $w$. This exists because integer balls are finite. Its norm is at most $D_*$.

The support of $w$ has size at most $\rho$. Otherwise there is a nonzero vector $a$ with entries $0,\pm1$ supported there and with $|\sum_j a_j b_j|\le W$. Then $(0,a)\in F$ by the definition of $F$. Both $w+a,w-a$ represent the same class with an initial zero. Their norms sum to $2\|w\|_1$ since $|w_j|\ge1$ on the support. Either one norm is smaller or both are equal to the original norm and one of the two vectors is lexicographically smaller. This is a contradiction.

For support size $j$ there are $\binom Sj$ choices of support, $2^j$ sign assignments and $\binom{D_*}j$ choices of positive magnitudes with sum at most $D_*$, by taking their strictly increasing partial sums. Multiplying the count of representatives by the bound for the first part gives $M'\le M_3$. No numerical errors accumulate when selecting representatives. The minimization is in one exact rational quotient and (I) uses only original support points.

For $\rho\ge1$ we have $S/L\le\rho$, $L\le2S/\rho$ and $16(S+1)L\le48S^2/\rho$. Each summand for $1\le j\le\rho$ in (A) is at most
$$
          (2{\rm e}^2 S D_*/j^2)^j
            \le (2{\rm e}^2 S D_*/\rho^2)^\rho
            \le (96{\rm e}^2(S/\rho)^3)^\rho .
$$
Use $\binom aj\le({\rm e}a/j)^j$ and the increase of $(2{\rm e}^2 S D_*/x^2)^x$ on $1\le x\le \rho\le S\le D_*$. This proves the first bound in (C), including the immediate case $\rho=0$.

## 6. The arithmetic comparison

Use Appendix A.1 with the extra factor $1+W$ in the upper bound on $G$ and lower bound on $n$. These bounds hold by §§2–3.

For each retained $u$ and time $f=f_i$ take the coordinates below, with $K=32$,
$$
 \begin{aligned}
 U_{kfu}&=3^{kn-f}2^{P_f+u}x_f,             &&2\le k\le K+1,\\
 Y_{kfu}&=3^{kn-f}2^{P_{n+f}+u}y_f,         &&1\le k\le K+1 .
 \end{aligned}
$$
Attach to each coordinate its $R=\alpha(kn-f)$ and its exponent of two $W'=P_f+u$ or $P_{n+f}+u$. The dimension is at most $(2K+1)(S+1)M\le N$. Each log coordinate is bounded by $\alpha(K+1)n+(4+128(S+1)^3)q\le Vn$ by (F).

At infinity for fixed $u$ follow the first row in layer $k$ by the second row in layer $k-1$, in chronological order within each row. The remaining second row in layer $K+1$ forms a chain by itself. Use each coordinate minus its successor, keeping the final coordinate unchanged. The parameter $R$ strictly decreases, also at a join since all times are positive. On a link from absolute time $a$ to $f$ the sums are continuous and
$$
  0<2^{P_f-P_a}3^{a-f}X_f-X_a
    =\sum_{j=a}^{f-1}2^{P_j-P_a}3^{a-j-1}
        <2^{\sum_{a\le j<f}(e_j-1)} .
$$
The last inequality follows by factoring out all excesses over one and summing a finite geometric progression. Thus the log absolute value of the form is at most $R+W'$ plus a cost equal to the sum of excesses on the link. At a final point the cost is the log of its state. The costs on any chain sum to at most $2\beta n+H$ by adding any unpaid initial excesses from time zero and applying the identity of §2 up to its last time. For the separate second row we also start this estimate at time zero of the first row.

At 2 take coordinates with bound $-W'$. At 3 take coordinates with bound $-R$ with one replacement per $i$, common layer $k=2,\ldots,K+1$ and edge $(u,u')$ in that direction. In place of $Y_{k f_i u'}$ use
$$
  Y_{k f_i u'}-2^\xi U_{k f_i u}
       =3^{kn-f_i}2^{P_{n+f_i}+u'}(y_{f_i}-x_{f_i}) .            \tag{J}
$$
The value is nonzero and its log absolute value at 3 is at most $-R-\alpha\ell_i$ by §2. For fixed $k,i$ these forms are one group in Appendix A.1. Indeed the $u'$ do not repeat by the matching property and are separated by more than $AG$. The coefficient bounds follow from (I), including when $\xi$ is negative.

On any rational section through the point where each individual group (J) stays independent, select a coordinate basis at 2 greedily in order of increasing $R$. Use the same indices at infinity. They give a basis because successors have strictly smaller $R$. The $W'$ terms cancel. At 3 select a basis greedily by decreasing weight $b'$, equal to $R+\alpha\ell_i$ for (J) and $R$ otherwise. For $z\ge0$ let $A_z$ be the span of coordinates with $R\le z$ and $B_z$ the span of forms at 3 with $b'>z$, both restricted to the section. Together they span its dual since the triangular replacements are invertible at every level $R>z$. For a section of dimension $d'$ the excess of the sum of selected $b'$ over the sum of selected $R$ is
$$
    \int_0^\infty (\dim B_z+\dim A_z-d')\,dz
          =\int_0^\infty\dim(A_z\cap B_z)\,dz .
$$
The first integral counts the selected weights above each level in the two greedy bases, taking the difference. For $\alpha(kn-f_i)\le z<\alpha(kn-a_i)$ the intersection contains the full independent group (J) with these $k,i$. These intervals have disjoint interiors for different pairs $k,i$, including the case $a_i=0$. Hence the excess is at least $K\alpha\sum_i M_i'\ell_i$.

The logarithm of the product over the three places is therefore at most
$$
 KM'\left[(1+1/K)(2\beta n+H)-\tfrac78\alpha(n-S)\right]
            \le -2^{-20}n
$$
by (F), $1.5849<\alpha<1.585$ and $K=32$. This proves the required bound on every such section. The descent lemma gives a contradiction, proving the first part of (B).

## 7. Rates and scope

By §1.1 we have $\log G_*=O(cN^2+c^2\log(2c))$. Thus
$$
    \log\log Q_J
       =O(N\log(2N)+\log(2V)+\log(2c)+S)
       =O(SM(\log(2S)+\log M)).
$$
This proves the second part of (B) and gives the second part of (C) by §5. If $r\le a$ or $\rho\le a$ then $M\ll_a S^a$ by $M_1$ or $M_2$ in (A). With $W=0$, (B) implies (D) by taking the immediate case $S\ge\log\log q$ first, then bounding $\log(2S)$ from above in the remaining case.

For the value in (E),
$$
  \log\log\log(4+q/(1+W))=\Lambda(q)+\log\epsilon+o(1).
$$
If $S\le C_0\Lambda(q)$ then (C) implies $S\to\infty$ and $\rho\log(2S/\rho)\gg_{C_0} S$ since $\log(2S)=o(S)$. As $x\log(2/x)\to0$ for $x\downarrow0$, we get $\rho\ge c(C_0)S$, proving the assertion.

The [rotation-distance question](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/cycles/questions/rotation-distance-growth.md) in the project directed by Santiago Armstrong concerns the full alphabet. The [largest-letter reduction](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/cycles/results/largest-letter-rho-reduction.md) uses total variation to force at least one large letter under low rotation distance. See also [rStation 414 v1, §3](https://rstation.ai/problems/collatz/papers/414/v1) on variation. Here (E) forces simultaneous separation of subset sums of many jump magnitudes. The arguments on the separation of powers and ranks in [rotation-scales](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/rotation-scales.md) underlie §§3 and 6. The present bounds allow cycles with sufficiently many disagreements. They give no exclusion of divergent trajectories.

## Appendix A. Arithmetic input and descent

### A.1. A scaled descent lemma

For a nonzero rational vector $z$ write $h(z)$ for the log of the maximum absolute entry of a primitive integral representative of its line. For a form with coefficients $a_i$ use $h(1,a_1,\ldots,a_r)$. Take the usual maximum norms $\|z\|_v$ at infinity, 2 and 3, with $|p|_p=p^{-1}$.

**External input.** Let $2\le r\le N$. At each of these three places take a basis of rational forms $L_{iv}$ in $r$ variables, each of height at most $a$. Let $z\ne0$. If
$$
 \prod_{v,i}\frac{|L_{iv}(z)|_v}{\|z\|_v}
     \le 2^{-(r+1/(T+1))h(z)},\qquad
 h(z)>{\cal A}(N,T)(\log_2{\rm e}+a+\log 6),
$$
then there exists a nonzero primitive integral $y$ with
$$
           y\cdot z=0,\qquad
           \log\|y\|_\infty\le4^r(r+1)^2(\log_2{\rm e}+a).
$$
Here ${\rm e}$ is the base of the natural logarithm. For sources see Appendix A.2.

**Descent lemma.** Suppose $n\ge(1+W){\cal Q}(N,c,V)$ and $1\le G\le (1+W)G_*(N,c)$. Let $Z$ be a nonzero integral point of dimension $d\le N$ with $h(Z)\le V n$. At each of the three places take a list of forms nonzero at $Z$. Each form has at most four nonzero rational coefficients and admits a common positive denominator, with this denominator and all numerators at most $2^{4G+2}$ in absolute value. Designate groups of forms whose values in each group are of the form $w2^u$ for a common nonzero $w$ and integer exponents separated by more than $AG$. Suppose that on every rational linear subspace $E$ containing $Z$ and preserving the independence of each individual group after restriction, one can select a basis of $E^*$ from each list with
$$
                  \log\prod_{v,i}|L_{iv}(Z)|_v\le -2^{-20}n .
$$
Then no such data exist.

**Proof.** After $j$ reductions write $E$ as the image of $z\mapsto Pz/a_0$ from dimension $r=d-j\ge1$, with integral $P,a_0$, $a_0>0$ and $r$ designated rows forming $a_0 I_r$. Maintain $Z\in E$ and $a_0,|P_{ij}|\le2^b$ with
$$
         b=6G\,2^{8Nj}\le b_*=2^{10N^2}(1+W)G_*(N,c).
$$
Start with the identity. The corresponding $z$ is an integral coordinate projection of $Z$, so $h(z)\le h(Z)$. Conversely $h(Z)\le h(z)+b+\log N$ by applying $P$ to a primitive representative.

The restricted rows $LP/a_0$ have a denominator and numerators at most $2^{4b}$ in absolute value because $4G+2\le b$. If any group were dependent, clear row denominators and use a maximal independent minor and one further row. Cramer's rule, restoring the row denominators, would give a nonzero integral relation with coefficients bounded by
$$
                    N!2^{4(N+1)b}<2^{AG},
$$
since $b\le6G 2^{8N^2}$ and $N\ge2$. Evaluation at $z$ and cancellation of $w$ are impossible because the remaining nonzero terms have distinct 2-adic orders. Thus the product bound applies.

Write $z=g_0 z_0$ with $g_0$ a positive integer and $z_0$ primitive. Over the three places
$$
        \prod_v|g_0|_v=g_0\,2^{-v_2(g_0)}3^{-v_3(g_0)}\ge1,\qquad
        \prod_v\|z\|_v\ge2^{h(z)}.
$$
On $z_0$ each restricted form has real absolute value at least $2^{-4b}$ and absolute value at either finite place at least $2^{-h(z)-4b-\log N}$ by the size of its nonzero integer numerator. Passing to $z$ multiplies the product by $(\prod_v|g_0|_v)^r$. By the product bound and the threshold in §1.1,
$$
      h(z)\ge\frac{n}{2^{21}N}-6b-\log N
                      >{\cal A}(N,2^{20}V)(5+4b).
$$
This already rules out $r=1$.

Use the external input with $T=2^{20}V$, since the restricted form heights are at most $4b$ with 1 adjoined, and the normalized product is at most $2^{-rh(z)-2^{-20}n}$ by the product bound. The resulting relation has $\log\|y\|_\infty\le2^{4N+3}b$. Eliminate a coordinate $z_i$ with $y_i\ne0$. The new columns are $y_iP_j-y_jP_i$ for $j\ne i$ with denominator $a_0y_i$, changing the common sign if needed. Drop the designated row for $i$. The remaining designated rows give the new scalar identity block, and the bit bound is at most $b+1+2^{4N+3}b\le2^{8N}b$. Descent reaches dimension one, a contradiction. $\square$

### A.2. Exact source of the arithmetic input

In the [statement of the effective Subspace Theorem of Alpöge, Anonymous and Claude](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L19-L75) take $\mathbb Q$ of degree 1 and discriminant 1, finite places 2 and 3, and the combined list of $3r$ forms with repetitions allowed. The function called affineHeight is the logarithm of the product of local maximum norms in this case, equal to $(\ln 2)h(z)$ by the product formula. Only formHeight adjoins 1. The two finite places contribute $\ln 6$. Replace $r,3r$ by $N,3N$ in singleBound and divide logarithmic inequalities by $\ln2$ to get Appendix A.1.

The statement file contains a proof placeholder. See the [proved target and definitional identification](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/EffectiveSubspaceProved.lean), the [Project 11 proof](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/EffectiveSubspaceTheorem/EffectiveSubspace.lean#L16-L35) and [Andrew Sutherland's external verification report](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/index.html#EffectiveSubspaceProved). The proof dependencies have not been rebuilt for this note.
