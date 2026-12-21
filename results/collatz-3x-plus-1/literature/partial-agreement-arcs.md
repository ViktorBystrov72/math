# Partial agreement of rotations of a Collatz exponent word

Research note, 21 December 2026.

## 1. Agreement on a union of arcs

Consider a positive cycle on $q>1$ distinct odd inputs, with
$$
        2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},\qquad i\bmod q.
$$
The next input is odd, so the division is complete. A letter takes $e_i$ steps if the odd branch is $(3x+1)/2$, or $e_i+1$ steps if the odd branch is $3x+1$, with even branch $x/2$ in both cases. Here lengths, arcs and shifts count odd steps. Write
$$
  \alpha=\log 3,\qquad \beta=\alpha-1,\qquad p=\sum_{i\bmod q}e_i,
  \qquad A_q=\log\log q .
$$
All logarithms are binary except $\ln$. Fix $0<h<q$ and put
$$
   \mathcal D=\{i\bmod q:e_i\ne e_{i+h}\},\qquad S=|\mathcal D|,
    \qquad D_t=\sum_{j=0}^{h-1}e_{t+j}.
$$
Thus $D_{t+1}-D_t=e_{t+h}-e_t$. A nonempty arc $[a,f)$ consists of successive steps, with cyclic indexing. On an arc of agreement $D_t$ is constant from $t=a$ through $t=f$. All results allow unbounded letters and arbitrary rotation order, including two.

**Theorem 1.** For any $\epsilon>0$ and sufficiently large $q$, if $r$ arcs cover $\mathcal D$ and the size of their union is at most
$$
                     (2/\alpha-1-\epsilon)q,
$$
then $r\gg_\epsilon A_q$. In particular this holds with $0.2618q$ as the length allowance. The arcs may each contain arbitrarily many disagreements.

More precisely, let $I_1,\ldots,I_m$ be the components of any nonempty union of steps of agreement. Take maximal components within the chosen set, even if there are additional agreements outside it. Put
$$
  \ell_i=|I_i|,\qquad B_i=\sum_{t\in I_i}(e_t-1),\qquad
           w_i=\alpha \ell_i+B_i=\sum_{t\in I_i}(e_t+\beta).
$$
For any set $Z$ of additional steps outside these arcs define
$$
       C_Z=2(p-q)-\sum_{t\in Z}(e_t-1+e_{t+h}-1).                  \tag{1}
$$
If $m=o(A_q)$ and $|Z|\le(\log q)^{1/12-\delta}$ with fixed $0<\delta<1/12$, then
$$
                     \sum_i w_i\le C_Z+o(q).                     \tag{2}
$$
In particular the weight of all omitted steps, with weight $e_t+\beta$ at $t$, is at least $q-o(q)$. None of these assertions imposes a bound on $S$. For example $Z$ can be empty.

**Theorem 2.** Suppose $S\le(\log q)^{1/12-\delta}$, with $0<\delta<1/12$ fixed. For every $0<\sigma<12\delta$ put
$$
              W=\left\lfloor q/2^{(\log q)^{1-12\delta+\sigma}}\right\rfloor .
$$
For any fixed $\epsilon>0$ and all sufficiently large $q$, every set of at least $(2\beta/\alpha+\epsilon)q$ positions has the following two properties.

1. Covering its values of $D_t$ by radius-$W$ intervals requires $\gg_{\epsilon,\delta,\sigma} A_q$ intervals.
2. One can select $\gg_{\epsilon,\delta,\sigma} A_q/\log(2A_q)$ of its values of $D_t$ with **all subset sums pairwise separated by more than $W$**.

In fact if $\rho$ is the greatest size in part 2, then $\rho\ge1$ and
$$
              \rho\log\big(2\min\{\rho,S/\rho\}\big)
                          \gg_{\epsilon,\delta,\sigma} A_q .
$$
In particular one can take $\gg_{\epsilon,\delta,\sigma,C_0} S$ values when $S\le C_0 A_q$. These statements hold after removing the disagreement positions from the given set, and we use the maximum on the remaining positions for $\rho$. This ensures $\rho\le S$.

The second assertion concerns a list of individual sliding sums, with arbitrary subfamilies of positions of the specified density. The jump result in [Partial sums of degrees, §7](collective-flag-weights.md) concerns the magnitudes of the changes $|D_{t+1}-D_t|$. The two assertions here also hold if the values $D_t$ are first translated by an arbitrary fixed integer, the same for all positions.

**Theorem 3.** Suppose $S\le(\log q)^{1/16-\delta}$, with $0<\delta<1/16$ fixed. One may discard any $J\le (\log q)^{1/16-\delta}$ further positions among the agreements. Over the remaining agreements one necessarily has
$$
                     \sum (e_t-1)\gg_\delta q\, A_q/S             \tag{3}
$$
for all sufficiently large $q$. This includes discarding the $J$ greatest common letters. More generally the same conclusion holds if $S\ge2$ and $(1+S+J)^{12}S^4\le (\log q)^{1-\delta}$ with fixed $0<\delta<1$.

The constants and thresholds are effective. An explicit finite statement appears in §2. These are necessary conditions on a cycle. They leave open both the existence of a nontrivial cycle and escape to infinity.

### 1.1. Inputs and comparison

The [effective rotation theorem](effective-exponent-rotations.md) bounds the total number of disagreements from below. At one shift they can in principle lie in a small number of short arcs even when there are many disagreements. We shall select only some agreement arcs and retain the real cost of the entire cycle. Repeating both rows through several laps makes the cost of their two terminal states negligible. The small number of pieces in (2) counts only the selected arcs. A separate choice of shifts with small additive complexity yields Theorem 2. For (3) the two rows can instead end at the same minimum.

We use [Partial sums of degrees, Theorem 1 and (22)–(23)](collective-flag-weights.md) with [Large margins, Lemma 2](large-margin-rotations.md). Together these give a single-point descent with the explicit threshold $\mathcal Q_\Sigma(D,U,c,V)$. Their arithmetic dependency is the argument from intermediate results in [Sernau's edition](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src) of the work of Alpöge, Anonymous and Claude. This note is a written proof using those manuscripts. External verification of the final effective Subspace Theorem alone does not cover this quantitative version.

The local removal of one affine increment per matched pair comes from the [shared-rotation construction, §§2–3](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/shared-rotation-scales.md) and [§3 of the effective rotation theorem](effective-exponent-rotations.md). The projection of translation sets uses [Subset sums of the jumps, §§3–5](rotation-jump-structure.md) and [Large margins, §6.2](large-margin-rotations.md). We specify the required variants below.


## 2. A finite inequality

Associate to each selected arc its constant value $D_i^*$ of $D_t$. All these directions lie in $[1,p]$. Write $j=|Z|$. Let $T\ge2$ and $W\ge0$ be integers. Choose one of the following two descriptions of the directions.

* Give each direction an integer center within distance $W$ and give each of the $r\le m$ centers an integer width $1\le d_s\le T$. If arc $i$ is assigned to center $s$ set $\omega_i=1-1/d_s$. Use $U=\prod_{s=1}^r d_s$.
* Fix any integer $z$. Write $\rho$ for the greatest size of a sublist of the $D_i^*+z$ having all subset sums mutually more than $W$ apart. Use
  $$
      \omega_i=1-1/T,\qquad U=2T\min\left\{(2T\max(1,\rho))^\rho,
        \sum_{l=0}^\rho 2^l\binom ml\binom{2Tm}l\right\}.
  $$
  When $\rho=0$ the exponent zero has its usual value.

Use the parameters
$$
 \begin{aligned}
     L&=32T,\qquad D=8L(m+j+1),\qquad V=2^{10} T,\\
     c&=256 T(m+1)^2,\qquad
     Q=\mathcal Q_\Sigma(D,U,c,V).                               \tag{4}
 \end{aligned}
$$
Here and below the argument $D$ of $\mathcal Q_\Sigma$ bounds a dimension per copy. It is distinct from the sliding sums $D_t$. We claim
$$
           q\ge (1+W)Q\quad\Longrightarrow\quad
                 \sum_i \omega_i w_i<C_Z+q/T.                    \tag{5}
$$
In particular,
$$
       \log Q\ll T^{16}(m+j+1)^{12}U^8
                       \log(2T(m+j+1)U).                        \tag{6}
$$
For (6), use (23) of [Partial sums of degrees](collective-flag-weights.md). The extra terms $O(c(DU)^2+c^2\log(2c))$ are absorbed by the right side of (6).

If one original run is cut into pieces by deletions, the pieces can use the same center. They contribute separately to $m$, and their common center contributes just one factor to the product for $U$.

### 2.1. Bounds for a single circuit

The cycle has $q\le p\le 2q$ by $3x+1\le4x$. Multiplication of the odd-step identities gives
$$
       0<p-\alpha q=\sum_i\log(1+1/(3X_i))
           \le\frac{1+\ln q}{3\ln 2}.                            \tag{7}
$$
The last inequality follows by distinctness. For every phase $t$,
$$
 (2^p-3^q)X_t
     =\sum_{u=0}^{q-1}3^{q-1-u}2^{e_t+\cdots+e_{t+u-1}}
     < 2^p(3/2)^q .
$$
Indeed the last $q-u$ letters have sum at least $q-u$ and the geometric sum after division by $2^p$ is at most $(3/2)^q-1$. The denominator $2^p-3^q$ is a positive integer. Consequently $\log X_t<3q$ everywhere. Also $S\ne0$ since two distinct inputs would otherwise be fixed points of the same return map of slope $3^q/2^p\ne1$. One disagreement is impossible by equality of letter sums, so $S\ge2$.

### 2.2. Small translation sets

For clarity put
$$
 N=DU,\qquad A=2^{16N^2},\qquad C=c\,c!\,13^c,\qquad G_*=C(AC)^c.
$$
We use a list of integer vectors $v_i$ in dimension $a\le m+1$, an integer vector $b$ and a probability $\mu$ on finitely many integer vectors $x$ in that dimension. They satisfy
$$
 \begin{split}
  |b\cdot v_i-D_i^*|&\le W,\qquad
  \sum_x \min(\mu(x),\mu(x-v_i))\ge\omega_i,\\
              \|x\|_\infty&\le 2T(m+1)\quad(x\in\operatorname{supp}\mu).
 \end{split}                                                       \tag{8}
$$
For the first description use the centers as $b$, the corresponding unit vector for each $v_i$ and the product of uniform measures on $\{0,\ldots,d_s-1\}$.

For the second take a largest separated sublist $b_1,\ldots,b_\rho$ of the translated directions. Every translated direction has distance at most $W$ from a sum of these with coefficients $0,\pm1$. For an entry outside this sublist, a relation preventing its addition must involve that entry, and subtracting the two subset sums gives the representation. For an entry in the sublist use the entry itself. This also works for the empty sublist. Put $b=(-z,b_1,\ldots,b_\rho)$ and use the vectors of coefficients with a leading 1 as $v_i$. Use a uniform box of width $2T$ in the first coordinate and $2T\max(1,\rho)$ in each remaining one. The common mass with the translate has loss at most $1/(2T)+\rho/(2T\max(1,\rho))\le1/T$ by the union bound. This proves (8). There is no size restriction on $z$.

For the binomial alternative in $U$ use $b=(-z,D_1^*+z,\ldots,D_m^*+z)$ with the vectors $v_i$ supported at the leading coordinate and coordinate $i$, both entries 1. Give each coordinate the uniform distribution on $\{0,\ldots,2T-1\}$ independently. The overlap in (8) is at least $(1-1/(2T))^2\ge 1-1/T$. We use the construction corresponding to the smaller bound in $U$. In the binomial case the bound on the cardinality will hold after passing to classes.

For integers $l=0,\ldots,a+1$ take the rational span of the vectors $x$ of sup norm at most $R=8T(m+1)$ with $|b\cdot x|\le(1+W)(AC)^l$. Two consecutive spans agree, say at $l,l+1$ with $l\le a$. Call this span $F$. Using a basis from the smaller defining set and a nonsingular minor, Cramer's rule bounds every coefficient expressing a vector in the box in $F$ by $a! R^a$ in absolute value. If the span vanishes the assertion is immediate. We have $a\,a! R^a\le C$ since $aR\le c$ and the factors $R,2R,\ldots,aR$ occur in $c!$. With $G=(1+W)C(AC)^l\le(1+W)G_*$ this gives, inside the box,
$$
       x\in F\Rightarrow |b\cdot x|\le G,\qquad
       x\notin F\Rightarrow |b\cdot x|>AG .
$$

The support has at most $U$ classes modulo $F$. Only the binomial case requires verification. Fix its leading coordinate in $2T$ ways. For each class of tails modulo $\{x:(0,x)\in F\}$ choose an integer representative $v$ minimizing $\|v\|_1$, breaking ties lexicographically. Its norm is at most $2Tm$. Its support has size at most $\rho$, since otherwise there is a nonzero vector $a'$ with entries $0,\pm1$ supported there, satisfying $|b\cdot(0,a')|\le W$. Then $(0,a')\in F$. Both $v+a'$ and $v-a'$ represent the same tail class and their norms sum to $2\|v\|_1$ because $|v_j|\ge1$ on the support. One would contradict minimality or the tie break. For support size $l$ there are $\binom ml$ choices of support, $2^l$ sign choices and $\binom{2Tm}l$ choices of positive magnitudes of sum at most $2Tm$, by taking the strictly increasing partial sums. This proves the count.

Combine support masses modulo $F$. In direction $i$ match each class to its translate by $-v_i$ when a pair of original support points witnesses this exact displacement. These are partial matchings of two copies of the class set. The sum of the smaller endpoint masses in direction $i$ is at least $\omega_i$ by (8), since each source and each target belongs to at most one class edge in that direction. At level $t>0$ keep classes of mass at least $t$ and their internal edges. The class count integrates to 1 and the edge count in direction $i$ integrates to at least $\omega_i$. Some nonempty level therefore has total edge count weighted by $w_i$ at least the class count times $\sum_i\omega_i w_i$.

Project one representative per retained class by $x\mapsto b\cdot x$. Pairwise distances of the resulting integers exceed $AG$. On each retained edge $(u,u')$ in direction $i$,
$$
                 |D_i^*+u'-u|\le 2G+W\le3G .
$$
Indeed the two representatives differ from the witnesses in projection by at most $G$ each. The hypothesis on $q$ in (5) implies $3G\le q$ by the prefactor in $\mathcal Q_\Sigma$. Hence the length of any edge is at most $p+q\le3q$ even if the list of projected values has a very large range.

Partition the integers into cells of length $64Tq$ with a uniformly random initial offset modulo the cell length. Each edge is internal with probability at least $1-3/(64T)$. Some partition attains the corresponding lower bound on total weighted count. Averaging over its occupied cells with the number of vertices as weight yields one cell with $1\le u\le U$ vertices and $m_i$ internal edges in direction $i$ satisfying
$$
             \sum_i m_i w_i\ge u(1-3/(64T))\sum_i\omega_i w_i .    \tag{9}
$$
Subtract the least retained integer in that cell from all the retained integers. Denote the resulting set by $\mathcal U\subset[0,64Tq)$. Separation, edge errors and all the internal matchings are unchanged.


## 3. Repeated comparisons

Choose the origin at a disagreement. Then the selected arcs are ordinary intervals in $[1,q)$, allowing the right endpoint $q$. Use two separate rows of length $n=Lq$,
$$
        x_t=X_t,\quad y_t=X_{t+h},\quad
        P_t^x=\sum_{a=0}^{t-1}e_a,\quad
        P_t^y=\sum_{a=0}^{t+h-1}e_a .
$$
Thus $P_t^y-P_t^x=D_t$, including on later laps. Each of the $L$ repetitions of arc $i$ uses exactly the same matching in (9). Both rows have distinct inputs at a common offset since $0<h<q$. Within one row an input repeats after a lap. Only the single-circuit estimate (7) uses distinctness within a row.

In each row take times $1,n$ and all positive endpoints of the repeated arcs and of the steps in $Z$ on all laps. The time lists have at most $2+2L(m+j)$ entries each. No selected arc contains another chosen time in its interior. There is at least one omitted step between consecutive selected arcs, including at the joins of the laps.

For the chronological chain of either row $s=x,y$ use the identity
$$
  0<2^{P_f^s-P_a^s}3^{a-f}s_f-s_a
      =\sum_{t=a}^{f-1} 2^{P_t^s-P_a^s}3^{a-t-1}
      <2^{P_f^s-P_a^s-(f-a)}\qquad (a<f).                       \tag{10}
$$
The last bound uses the finite geometric sum after taking out the total excess on the link. Charge this excess as an upper bound for the log of the left side. For single steps from $Z$ charge zero, since the value in (10) is $1/3$. The first step is outside both chains and its cost may always be omitted. On a selected arc charge the full excess $B_i$ even for length one. Charge the log of the last state on each chain. By (1) and §2.1 the total of these nonnegative costs is at most
$$
                                L C_Z+6q.                         \tag{11}
$$
There is no separate terminal cost for intermediate laps.

### 3.1. Coordinates and product

We include the local argument to explain precisely how the two contributions to $w_i$ enter (9). For each time $t$ and $v\in\mathcal U$ take in the respective row the integral coordinates
$$
        X_{tv}'=3^{n-t}2^{P_t^x+v}x_t,\qquad
        Y_{tv}'=3^{n-t}2^{P_t^y+v}y_t .
$$
We also use the symbols for coordinate forms. Write $R_t=\alpha(n-t)$ and $W_{tv}^s=P_t^s+v$. At infinity take each coordinate minus its successor at the same $v$, keeping the last unchanged. All values are nonzero by (10) and their logs are bounded above by $R_t+W_{tv}^s$ plus the charge at that link or final state. Each successor has strictly smaller $R_t$.

In any copy $[a,f)$ of arc $i$ and on each edge $(v,v')$ of its matching put $\xi=D_i^*+v'-v$. The common increments give
$$
       Y_{fv'}'-Y_{av'}'=2^\xi(X_{fv}'-X_{av}') .               \tag{12}
$$
Delete the coordinate $Y_{av'}'$ and its real form. In its predecessor form if present substitute the expression for $Y_{av'}'$ from (12). These substitutions are simultaneous, because the matchings are injective and no final endpoint is a start. Each new term has strictly smaller $R_t$ than the predecessor. All remaining form values are unchanged. This deletes exactly the charge $B_i$ on each such edge and copy.

At 2 use the remaining coordinates with bounds $-W_{tv}^s$. At 3 use the remaining coordinates with bounds $-R_t$, except for replacing $Y_{fv'}'$ by
$$
       Y_{fv'}'-2^\xi X_{fv}'
               =3^{n-f}2^{P_f^y+v'}(y_f-x_f).                   \tag{13}
$$
This nonzero value has log absolute value at 3 at most $-R_f-\alpha\ell_i$ since subtracting the common recurrences shows $3^{\ell_i}\mid y_f-x_f$. For a fixed copy of a fixed arc the forms (13) form one group. Their values are the same nonzero number times $2^{v'}$ with separated exponents. No independence across copies is required.

On any rational section through the point preserving independence of each individual group take a coordinate basis greedily in order of increasing $R_t$. Use it at 2 and take the same indices at infinity. The extra terms at infinity are in the span of earlier selected coordinates, so those forms give a basis too. The $W_{tv}^s$ contributions cancel. At 3 take a basis greedily in decreasing order of $R_t$ raised to $R_a$ on (13). Let $A_z$ span the restricted coordinates with $R_t\le z$ and $B_z$ span the restricted forms at 3 with raised or original weight greater than $z$. Together they span the dual of the section because the replacements are triangular at each original level. The excess in the sum of weights selected at 3 over the sum of the $R_t$ at 2 is therefore
$$
          \int_0^\infty(\dim A_z+\dim B_z-\dim E)\,dz
                          =\int_0^\infty\dim(A_z\cap B_z)\,dz ,
$$
where $E$ is the section. The first integral counts the difference between the two greedy bases above each level. On $[R_f,R_a)$ the intersection contains the full independent group (13). The intervals have disjoint interiors for distinct arc copies. This gives an excess of at least $L\alpha\sum_i m_i\ell_i$.

Combining this gain, the deletion in (12), (11) and (9) bounds the binary logarithm of the product of all selected form values at the three places by
$$
      u(L C_Z+6q)-L\sum_i m_i w_i
          \le u\bigg[L\bigg(C_Z-\Big(1-\frac3{64T}\Big)
                                  \sum_i\omega_i w_i\bigg)+6q\bigg].       \tag{14}
$$
If the conclusion of (5) fails this is below $-u q$ since $\sum_i\omega_iw_i\le\alpha q+p-q<3q$ and $L=32T$.

### 3.2. Arithmetic check

The dimension before the deletions is at most $(4+4L(m+j))u\le Du$. Every coordinate has log at most
$$
       \alpha L q+2(L+1)q+64T q+3q<Vq .
$$
Each form has at most four nonzero coefficients and can be written with a common positive denominator and numerators of absolute values at most $2^{4G+2}$, including the denominator, since $|\xi|\le3G$. A deletion in (12) only affects a predecessor and no substitution needs to be iterated. The separation is greater than $AG$ with $1\le G\le(1+W)G_*$. Thus [Large margins, Lemma 2](large-margin-rotations.md), with the threshold (22) of [Partial sums of degrees](collective-flag-weights.md), applies at scale $b_0=q$ to (14). This proves (5).


## 4. Consequences for arcs and sliding sums

For (2) fix any integer $T\ge2$. Give each arc its own exact center and width $T$, taking $W=0$. If $m=o(A_q)$ and $j\le(\log q)^{1/12-\delta}$, (6) gives
$$
         \log Q\le(\log q)^{1-12\delta+o(1)}=o(\log q)
$$
because $T^m=2^{o(A_q)}$. Thus (5) gives $\sum_i w_i<C_Z+4q/T$ using $\sum_i w_i<3q$. Letting $T$ be arbitrarily large proves (2). The full weight is $p+\beta q$. Its excess over $2(p-q)$ is $q-(p-\alpha q)=q-O(\log q)$ by (7).

For the covering assertion take the complement of the covering arcs. It consists of $m\le r$ agreement arcs, since the cover is nonempty and the circle has no boundary. We may assume $0<\epsilon<2/\alpha-1$, the other cases being impossible. Its total weight is at least $(2\beta+\alpha\epsilon)q$. Set $Z=\varnothing$ and fix an integer $T>16/\epsilon$. For all large $q$,
$$
        (1-1/T)(2\beta+\alpha\epsilon)q>2(p-q)+q/T
$$
by (7). If $r\le A_q/(16\log T)$, then $U^8\le2^{A_q/2}$ and (6) gives $Q<q$ for all sufficiently large $q$. This contradicts (5) and proves Theorem 1. In particular $2/1.585-1>0.2618$ and $\alpha<1.585$ by $3^{200}<2^{317}$.

For Theorem 2 assume the chosen set exists, so $\epsilon\le1-2\beta/\alpha$. Discard its at most $S=o(q)$ disagreements and take the whole agreement component containing each remaining position, counting each component only once. Now $m\le S$. This enlargement is important since the original set need not be a union of few intervals. The directions in the enlarged set are unchanged, and every selected component has a witness among the original positions. Its total union has weight at least $(2\beta+\alpha\epsilon/2)q$ for large $q$.

Use $Z=\varnothing$ and $T>32/\epsilon$ fixed. In the first case of §2 give every center width $T$, discarding unnecessary centers. A real center covering integer values within integer radius $W$ may be replaced by an integer one, since the feasible interval has integer endpoints. In the second case use the specified translation $z$. In either case, if $\log U\le \sigma A_q/16$, (6) gives
$$
     \log Q\le (\log q)^{1-12\delta+\sigma/2+o(1)}
                             <\log(q/(1+W)).
$$
Here $0<1-12\delta+\sigma<1$, so the final quantity is $(\log q)^{1-12\delta+\sigma}+o(1)$. But (5) is impossible by the lower bound on the weight and (7). Thus $r\log T>\sigma A_q/16$ in the first case. In the second case $\rho=0$ is excluded and $\log(2T)+\rho\log(2T\rho)>\sigma A_q/16$, giving the claimed lower bound by first considering $\rho>A_q$. Each separated value has a witness in the original set outside $\mathcal D$.

For the stronger assertion, each nonconstant summand of the binomial bound for $U/(2T)$ is at most $(4{\rm e}^2 Tm^2/l^2)^l$ by $l!\ge(l/{\rm e})^l$. This is increasing for $1\le l\le m$. Hence $\log U\ll_T \rho\log(2m/\rho)$ as well as $\log U\ll_T\rho\log(2\rho)$. Use $m\le S$ and $t\log(2/t)\to0$ as $t\downarrow0$ to obtain both remaining claims. This proves Theorem 2.

## 5. Common excess after deleting large letters

We prove a finite version of Theorem 3. Let $1\le k\le S$ be an integer and let $J\ge0$. Define
$$
 \begin{aligned}
  D'&=64(S+J+1),\quad U'=2^k,\quad c'=k,\quad
                       V'=2^{20}\lceil S/k\rceil,\\
  Q'&=2^{40}(S+J+1)^2\mathcal Q_\Sigma(D',U',c',V').
 \end{aligned}                                                     \tag{15}
$$
Let $E$ be the sum of $e_i-1$ over the agreements after deleting at most $J$ of them. We claim
$$
                         q\ge Q'\quad\Longrightarrow\quad
                              E>q k/(8S).                         \tag{16}
$$
The parameter $k$ counts original runs, including when some are split many times by the deletions.

### 5.1. Ending both rows at the minimum

Write $M_0=\min_i\log X_i$ and $b_0=q k/S$. We have $M_0\le b_0/2^{10}$ under the hypothesis of (16). Indeed otherwise take the primitive point $(2^p,3^q)$ with the difference and second coordinate at infinity and coordinates at 2 and 3. The product before division by norms is
$$
             1-3^q/2^p\le q\,2^{-M_0}/3\le 2^{-b_0/2^{11}}
$$
by the product identity in (7), $1-e^{-x}\le x$ for $x\ge0$, and $\log q\le\sqrt q\le b_0/2^{20}$ from (15). Since $q\le p\le 2q$ this supplies at least the margin $1/(2^{20}V')$ in [Partial sums of degrees, Theorem 1](collective-flag-weights.md). Its height threshold in dimension two is covered by (15) and (22) of that note, using affine form heights zero. The primitive normal would have binary height at most $4^2\cdot9\log{\rm e}<288$, whereas its actual height is $p$.

Start the second row at a minimum and the first $h$ steps earlier. Make this first start time zero and reindex the cycle, the original agreement runs and the deletions accordingly. Use
$$
     x_t=X_t\ (0\le t\le q+h),\qquad
     y_t=X_{t+h}\ (0\le t\le q)
$$
with sums $P_t^x,P_t^y$ as in §3. Both final states are the same minimum. In the common offsets $[1,q)$ the two states are different. At most $S$ original cyclic runs of agreement exist, since $S\ge2$. Count for each its retained length in $[1,q)$ after the deletions. Choose the $k$ longest by this count, or all nonempty ones if there are fewer. Their pieces have total length
$$
             \ell\ge(k/S)(q-S-J-1)\ge0.99 b_0 .                  \tag{17}
$$
A run crossing the origin has the same direction on both sides since $D_t$ is periodic. Merge adjacent pieces before the construction.

For both rows take the times $1$ and the final time, the endpoints of the selected pieces and all positive endpoints of the steps lying at a disagreement or a deleted position in the comparison. For the second row this last rule refers to the common offset $t$, so a disagreement is at $e_t\ne e_{t+h}$. In the extension of the first row from $q$ to $q+h$ use the marks of the first row periodically, and include time $q$. All marked steps between selected times can be charged zero by (10). The total remaining cost, including both terminal states, is at most
$$
                              3E+2M_0 .                           \tag{18}
$$
Indeed on unmarked steps inside the comparison the two letters are equal. Each row contributes at most one full circuit of retained excess there. The extension contributes at most one more. The number of selected pieces is at most $S+J+1$. In either row at most $2(S+J)$ marked steps occur, including any in the extension. Therefore the number of coordinates before any removals is at most $D'u$ for $u$ shifts.

### 5.2. Using only the chosen directions

Use §2.2 with the exact center of each chosen run of positive retained length and width two, $W=0$, and parameters from (15). Use length as the weight. For clarity, in that construction only unit vectors and a box with entries 0 and 1 are needed now. Take the relation box of radius 1 in at most $k$ variables. The proof uses $a\le k=c'$ and $a\,a!\le c'\,c'!\,13^{c'}$. It gives the same separation and edge bounds for these parameters. In place of the cells of §2.2 use length $2^{10}q$. With edges of length at most $3q$ the resulting $u\le2^k$ shifts retain weighted count at least
$$
                    (1-3/2^{10})u\ell/2 > 0.49u\ell .            \tag{19}
$$
All pieces of the same original run use its matching. The hypothesis $q\ge Q'$ gives $b_0\ge\mathcal Q_\Sigma(D',U',c',V')$.

Use the coordinates of §3.1 with $n=q+h$ as the common top time in the powers of 3. The shorter row stops at $q$. No deletion (12) is needed now. At infinity use each coordinate minus its successor, keeping the final ones. At 2 use all coordinates. At 3 make the replacements (13) on the selected pieces. The same rank integral with their disjoint time intervals applies, including when the first row has additional later times. The shifts lie in $[0,2^{10}q)$, the sums of letters are at most $2p$ and the log states are below $3q$. Thus all coordinate logarithms are below $V'b_0$. If $E\le b_0/8$, the log product on each allowed section is bounded by
$$
         u(3E+2M_0-0.49\alpha\ell)
          \le u b_0(3/8+2^{-9}-0.49\cdot1.5849\cdot0.99)
          <-2^{-20}u b_0 .
$$
Here $\alpha>1.5849$ by $3^{10000}>2^{15849}$. The same descent as in §3.2 proves (16).

Finally $S\gg A_q$ for large $q$ by Theorem 1 using one singleton for every disagreement, with the case $S>q/8$ immediate. More explicitly, use $\epsilon=1/10$ and $T=256$ in §4 when $S\le q/8$ to get $S>A_q/128$. Under the general hypothesis of Theorem 3 choose $k=\lfloor\delta A_q/256\rfloor$. This lies in $[1,S]$ for large $q$. From (23) of [Partial sums of degrees](collective-flag-weights.md),
$$
   \log Q'\ll (S+J+1)^{12}(S/k)^4\,2^{8k}
                       \log\big(2(S+J+1)S\,2^k\big)
            \le(\log q)^{1-\delta+\delta/32+o(1)} .
$$
Thus (16) applies and proves (3). The first regime in Theorem 3 implies its general hypothesis for large $q$, for instance with $8\delta$ in place of $\delta$. $\square$

