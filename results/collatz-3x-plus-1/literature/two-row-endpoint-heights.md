# Endpoint heights and extra divisions in two Collatz segments

Research note, 21 December 2026.

## 1. Results

Write $\log=\log_2$, $\alpha=\log 3$, $\beta=\alpha-1$ and $\gamma=1-\beta$. A row $z$ satisfies $2^{a_i}z_{i+1}=3z_i+1$ with positive odd states and positive integral letters of unrestricted size. This row records the successive odd inputs of the classical Collatz map. A step consists of one odd and $a_i$ even steps of the map with odd branch $3z+1$, or of $a_i$ steps for the odd branch $(3z+1)/2$.

Consider two rows $x,y$ of length $n$ with letters $e_i,f_i$. Assume $x_i\ne y_i$ for $0\le i<n$. The final states may agree. Repetition within each row and sharing states at different offsets are allowed. Let
$$
 \begin{aligned}
   H_x&=\log x_0,\qquad H_y=\log y_0,\qquad v=\nu_3(y_0-x_0),\\
   s&=\#\{0\le i<n:e_i\ne f_i\},\qquad C_s=\frac{\gamma}{1-\beta^{s+1}},\\
   E^\#&=\sum_{i<n}(\max(e_i,f_i)-1)
                +\sum_{\substack{i<n\\e_i\ne f_i}}(\min(e_i,f_i)-1).
 \end{aligned}
$$
Thus $E^\#$ counts the excess above one once on a common step and in both rows on a mismatch.

**Theorem 1.** Suppose $H_x,H_y=O(n)$ and $s=o(\log\log n)$. Then
$$
       H_x+H_y\ge
         \alpha v+C_s\big(n+E^\#+\beta^s\min(H_x,H_y)\big)-o(n).
                                                                     \tag{1}
$$
For **adjacent** rows, $y_0=x_n$, we also have
$$
 \begin{aligned}
     H_x&\ge\gamma n+\max(E^\#,\beta v)-o(n),\\
     H_y&\ge n+\sum_{\substack{i<n\\e_i\ne f_i}}(f_i-1)-o(n).
 \end{aligned}                                                       \tag{2}
$$
In particular, approaching $H_x/n=\gamma$ in the adjacent case forces $v=o(n)$ and the **entire** excess of both rows to be $o(n)$, including arbitrarily clustered discrepancies. If $z$ denotes their concatenation, then $\log z_i=\gamma n+\beta i+o(n)$ uniformly for $0\le i\le 2n$.

There is an effective finite version below. For fixed $s$ the errors in (1)–(2) are $O_s(n/(\log n)^{1/(64(s+1))})$, with constants also depending on the bound on the starting heights divided by $n$. In the second line of (2) the hypothesis on $H_x$ can be relaxed.

**Corollary 2.** Fix $0<\epsilon<1$ and $0<\delta<1/4$. If $y_0=x_n$,
$$
        H_y\le(1-\epsilon)n,\qquad H_x\ll n(\log n)^{1/4-\delta},
$$
then $s\gg_{\epsilon,\delta}\log\log n$ for all sufficiently large $n$. For fixed $s$ and $H_y\le(1-\epsilon)n$ the stronger conclusion on the predecessor is
$$
                H_x\gg_{s,\epsilon}
                           n\left(\frac{\log n}{\log\log n}\right)^{1/4}.
                                                                     \tag{3}
$$
All thresholds are effective, with dependence on the given height bounds.

In a primitive positive integer cycle of odd period $q>1$ let $X_i$ be the odd states and $a_i$ the corresponding letters, indexed modulo $q$. At **every** index $u$ and length $1\le n<q$ satisfying
$$
       \log X_u\le(1-\epsilon)n,\qquad
                        q/n\le(\log n)^{1/4-\delta},
$$
we obtain, for all sufficiently large $n$,
$$
           \#\{0\le i<n:a_{u-n+i}\ne a_{u+i}\}
                         \gg_{\epsilon,\delta}\log\log n.          \tag{4}
$$
This includes the minimum and allows $2n>q$. Only the two blocks on opposite sides of $u$ enter the count.

### 1.1. Inputs and comparison

The proof uses the three-place descent of [Large margins, Lemma 2](large-margin-rotations.md) with the explicit threshold $\mathcal Q_\Sigma$ in [Partial sums of degrees, (22)–(23)](collective-flag-weights.md). The arithmetic input there uses intermediate results from [Luke Sernau's edition](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src) of the AAC project. This is a written argument. The machine checking of the final AAC Subspace Theorem alone does not verify the refined quantitative threshold. The construction extends the two chains in [Effective exponent rotations, §3](effective-exponent-rotations.md).

For comparison the following references are pinned to one revision.

* [Affine blocks, (1) and §6](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/affine-blocks.md) gives the minimum of $C_{S-1}n$ and $C_S(n+E)$ up to $o(n)$ for fixed $S\ge s$, $S\ge1$, with $E$ the first sum in $E^\#$. Its separated version keeps finer affine data. Formula (1) above removes the cutoff in the general case, under the displayed height bound. It uses the same geometric weighting, now with inequalities valid at every prefix on one scale.
* [Affine adjacent segments, (1), (3), (9), (10), (16)](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/affine-adjacent.md) obtains $\gamma n+E+\alpha v-o(n)$ under separation and nonresonance hypotheses. In the presence of clusters it bounds a sum of smaller excesses. Our bound with $E^\#$ in (2) works without separation. We do not obtain the full additive $\alpha v$ there under arbitrary resonances.
* [Terminal scales, Theorem 2](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/terminal-scales.md) uses a small state at the **beginning** of two blocks. It allows much shorter lengths outside exceptional scales. Here (4) uses a small state at the **join** and has no exceptional scales.

These statements concern necessary conditions for positive trajectories. They do not exclude every nontrivial cycle or prove boundedness of all trajectories.

## 2. Finite endpoint inequalities

Use a scale $n\ge1$ and a comparison length $1\le t\le n$. In the separate case we need both rows only up to $t$. In the adjacent case the first row has length $n$ and the second starts at $x_n$ and has length $t$. We require $x_i\ne y_i$ for $0\le i<t$. Let $s$ now bound the number of mismatches before $t$. Mark all mismatches, step zero, and up to $j$ additional positions before $t$. Take as common pieces the maximal nonempty intervals $I=[a,f)$ of unmarked steps. Thus $1\le a<f\le t$ and successive pieces have at least one intervening step. Let $\ell$ be their total length. In particular $t-\ell\le s+j+1$.

For a row $z$ let $P_i^z$ be the sum of its first $i$ letters, starting at $P_0^z=0$. On an interval $I=[a,f)$ define
$$
 \begin{aligned}
    B_z(I)&=P_f^z-P_a^z-(f-a),\\
    d_z(I)&=2^{P_f^z-P_a^z}3^{a-f}z_f-z_a
            =\sum_{i=a}^{f-1}2^{P_i^z-P_a^z}3^{a-i-1},\\
    c_z(I)&=\log\max(1,d_z(I)).
 \end{aligned}                                                       \tag{5}
$$
For a nonempty interval, $0<d_z(I)<2^{B_z(I)}$ by bounding each partial excess by the whole excess and summing the geometric series. On a single step $d_z=1/3$. On a common piece the two rows have the same $d,c,B$. Write $C=\sum_I c(I)$ over these pieces. In the adjacent case put $C_{\rm tail}=c_x([t,n))$, taking it as zero when $t=n$.

An optional integer $L\ge0$ permits terminal comparisons at rational ratios. For a nonzero integer $m$ put $\lambda(m)=\log(|m|/2^{\nu_2(m)})$ and put $\lambda(0)=0$ by convention. Define
$$
 \begin{aligned}
     L_t&=\min_{1\le a,b\le 2^L,\ a,b\in\mathbb Z}\lambda(a y_t-b x_t),\\
     G_t&=\max(0,\log y_t-L_t).
 \end{aligned}                                                       \tag{6}
$$
In the separate case interchange rows if necessary so that $y_t\ge x_t$. Then $L_t\le \log y_t$ by $a=b=1$. The basic applications use $L=0$.

Take integers $T\ge2$ and $B\ge V\ge2$. Assume $H_y\le Vn$ and $H_x\le Bn$, with $B=V$ in the separate case. Set
$$
 \begin{aligned}
   D&=32(T+2)(s+j+3),\qquad U=T^s,\qquad c_0=8T(s+2),\\
   V_*&=64(B+2)T^2,\qquad
   Q=T(1+L)\mathcal Q_\Sigma(D,U,c_0,V_*).
 \end{aligned}                                                       \tag{7}
$$
The subscript in $c_0$ distinguishes the arithmetic parameter from link costs. The bound (23) of [Partial sums of degrees](collective-flag-weights.md) gives
$$
 \log\frac{Q}{1+L}\ll
    (B+2)^4(s+j+3)^{12} T^{20+8s}
       \big(\log(2B(s+j+3))+(s+1)\log T\big).                       \tag{8}
$$

**Proposition 3.** If $n\ge Q$, the following inequalities hold. For separate rows,
$$
        \log\min(x_t,y_t)+L_t+C
                    \ge\alpha(\ell+v)-16Vn/T.                      \tag{9}
$$
For adjacent rows put $v'=\min(v,n-t)$. Then
$$
        \min(\log y_t,L_t)+C+C_{\rm tail}
                    \ge\alpha(\ell+v')-16Vn/T.                     \tag{10}
$$
In particular, a potentially much larger height of the first input in the adjacent case enters only the threshold. In the proof let $v'=v$ for separate rows.

## 3. The construction

### 3.1. Directions and matchings

Use directions
$$
                 D_i=P_i^y-P_i^x,\qquad 0\le i\le t.
$$
They change only at mismatches, and $D_0=0$, so at most $s$ different nonzero directions occur. They satisfy $|D_i|\le (B+2)n$ by $3z+1\le4z$ and positivity of the last state in each prefix. Assign weight $\alpha(f-a)+c(I)$ to direction $D_f=D_a$ on each common piece, weight $\alpha v'$ to zero and weight $G_t$ to $D_t$. Add weights for equal directions. Their total satisfies
$$
            W=\alpha\ell+C+\alpha v'+G_t\le5Vn.                    \tag{11}
$$
Indeed $C\le B_y([0,t))\le(V+1)n$. For separate rows $\alpha v'\le Vn$ by the initial difference, and for adjacent rows $v'\le n$. Also $G_t\le H_y+t\le(V+1)n$.

Use $N=DU$, $A=2^{16N^2}$, $C_0=c_0 c_0!13^{c_0}$, $G_*=C_0(AC_0)^{c_0}$ as in (22) of the arithmetic input. We need integers $1\le G\le(1+L)G_*$ and a set $\mathcal U$ of $1\le u\le U$ integers in $[0,4T(B+2)n)$, mutually separated by more than $AG$. For each direction $d$ there is a partial matching between two copies of $\mathcal U$ with
$$
                  |\xi|=|d+z'-z|\le 2G
                        \qquad\text{on every edge }(z,z').
$$
Use the identity matching for zero. If $m(d)$ denotes the edge count in direction $d$ and $w(d)$ its weight, require
$$
               \sum_d m(d)w(d)\ge u(1-2/T)W .                     \tag{12}
$$

Here are the details, including the effect of $L$. Let $b$ list the $r\le s$ nonzero directions. If there are none use the singleton $\{0\}$ and $G=1+L$. Otherwise, for $h=0,\ldots,r+1$ take the rational span of all integral vectors $a$ of sup norm at most $T$ with $|a\cdot b|\le(1+L)(AC_0)^h$. Some two consecutive spans agree, at $h,h+1$ with $h\le r$. Use $G=(1+L)C_0(AC_0)^h$. In the box, vectors inside the common span satisfy $|a\cdot b|\le G$ by Cramer's rule on a basis from the smaller set and $r\,r!T^r\le C_0$. Indeed the factors $T,2T,\ldots,rT$ occur in $c_0!$. Vectors outside have $|a\cdot b|>AG$.

On the integer box $[0,T)^r$ take uniform mass and combine classes modulo this span. Subtracting the corresponding unit vector when possible gives a partial matching of classes in each nonzero direction. The sum of the smaller endpoint masses on these edges is at least $1-1/T$ by the injective transport on box points. Retain classes of mass at least a level $z_*>0$ and the edges internal to them. The integral of the number of classes over levels is 1 and that of the weighted edge count is at least $(1-1/T)W$. Some nonempty level attains at least this ratio of weighted count to class count. Project one representative of each retained class by $a\mapsto a\cdot b$. The separation follows from the bound outside the span. On an edge the two representatives each differ in projection from the original witnesses by at most $G$, giving the bound on $\xi$.

Finally choose a uniformly translated partition into integer cells of length $4T(B+2)n$. Every edge has length at most $(B+2)n+2G\le2(B+2)n$ by (7), hence is retained inside a cell with probability at least $1-1/(2T)$. Taking a partition achieving at least the average and then a cell by the number of retained vertices gives (12). Subtract the least vertex in this cell. All edge errors, the zero matching and the separation are preserved, and $u\le T^r\le U$.

### 3.2. Coordinates and the join

In each row take the times $0,t$ and the endpoints of all marked steps and common pieces. In the first adjacent row include $n$ as well. Count a time once in each row. For separate rows take layer $k=1$, put $p_k=0$ and use one chain for each row. There is $K'=1$ common layer. For adjacent rows put $K=T$. Use the first row in layers $2,\ldots,K+1$ and the second in layers $1,\ldots,K+1$. There are $K'=K$ common layers. Set
$$
                   p_k=(K+1-k)P_n^x
$$
in **both** rows of layer $k$. For every chosen time $i$ and every $z\in\mathcal U$ use the respective integral coordinates
$$
        U_{kiz}=3^{kn-i}2^{p_k+P_i^x+z}x_i,\qquad
        Y_{kiz}=3^{kn-i}2^{p_k+P_i^y+z}y_i .                       \tag{13}
$$
Denote their coordinate forms by the same letters. Give them levels $R_{ki}=\alpha(kn-i)$ and exponents $W_{kiz}^w=p_k+P_i^w+z$ for $w=x,y$.

For adjacent rows **identify**
$$
                   U_{k,n,z}=Y_{k-1,0,z}\qquad(2\le k\le K+1).
$$
These have identical values, levels and exponents since $p_{k-1}=p_k+P_n^x$. They form one coordinate. The first row of layer $k$ continues into the second row of layer $k-1$ in one chain, and the second row of layer $K+1$ forms one additional chain. At a fixed $z$ levels strictly decrease along each chain after the identifications.

At infinity take each coordinate minus its successor in its chain, keeping the last coordinate unchanged. By (5) the log absolute value is at most $R_{ki}+W_{kiz}^w$ plus a nonnegative charge. Charge $c(I)$ on common pieces, zero on marked steps, $C_{\rm tail}$ on the possible extra link in the first row and the log of the terminal state on the last coordinate of a chain. Every value is nonzero by (5) and positivity. Before any deletions the sum of charges is
$$
 \begin{cases}
   u(2C+\log x_t+\log y_t) &\text{for separate rows},\\
   uK(2C+C_{\rm tail}+\log y_t)+u(C+\log y_t)
                                           &\text{for adjacent rows}.
 \end{cases}                                                       \tag{14}
$$
The extra chain in the second case costs at most $3uVn$.

### 3.3. Common increments and final heights

In every common layer for every common piece $I=[a,f)$ and every edge $(z,z')$ of direction $D_f=D_a$, use
$$
          Y_{kf z'}-Y_{ka z'}=2^\xi(U_{kf z}-U_{ka z}),
                \qquad \xi=D_f+z'-z.                              \tag{15}
$$
This follows by (5), since the increments depend on the same letters. Delete the coordinate $Y_{ka z'}$ and its real form, substituting the expression from (15) in the real form of its predecessor. This removes exactly the charge $c(I)$ per edge. Piece ends are never piece starts, starts are positive, and the edges form matchings, so these deletions are simultaneous. At the remaining indices take the coordinates as leading forms, used at 2, with logs $-W_{kiz}^w$. Every real form is its leading form plus terms of strictly smaller level. The added terms may include an identified endpoint, which retains its stated level.

If $G_t>0$ choose positive integers $A_t,B_t\le 2^L$ attaining (6), and write $m=A_t y_t-B_t x_t$. For every edge of direction $D_t$ in each common layer perform the following operation.

* If $m\ne0$, replace the terminal $Y_{kt z'}$ as a leading form at 2 and as its own real form by
  $$
                     A_tY_{kt z'}-B_t2^\xi U_{kt z}.              \tag{16}
  $$
  This is an invertible change at its original level. The two logs at infinity and 2 now sum to $R_{kt}+L_t$, since the value is $3^{kn-t}2^{W_{ktz'}^y}m$. The corresponding charge decreases by $G_t$ and stays nonnegative. Other forms, including predecessors, are unchanged.
* If $m=0$, delete the terminal $Y_{kt z'}$ and its own real form. In other real forms substitute $Y_{kt z'}=(B_t/A_t)2^\xi U_{kt z}$. This removes the charge $\log y_t=G_t$. If a piece ends at $t$, the matching on that piece is exactly the terminal matching. Its start has already been deleted on the same edge. The only additional use of the substitution is then in (15), where the two final terms combine to $(B_t/A_t-1)2^\xi U_{kt z}$. If no piece ends there the terminal substitution affects only its immediate predecessor. In either case the changes preserve all surviving real values and use only lower levels in a predecessor.

If $G_t=0$ no terminal change is needed. In particular no zero-valued real or 2-adic form has been introduced.

### 3.4. Forms at 3

Start with all remaining coordinates. For each piece and edge in (15) use, in place of the final $Y_{kf z'}$, the form
$$
       Y_{kf z'}-2^\xi U_{kf z}
                      =3^{kn-f}2^{W_{kfz'}^y}(y_f-x_f).           \tag{17}
$$
Its value is nonzero, since the recurrences agree on the piece and $y_a\ne x_a$. Subtracting them shows $3^{f-a}\mid y_f-x_f$. Give the form weight $R_{ka}$ in place of $R_{kf}$. If $f=t$ and the terminal coordinate was deleted in the zero case of §3.3, use the form $(B_t/A_t-1)2^\xi U_{kt z}$ **in place of** $U_{kt z}$ at 3. Its value is precisely (17) and is nonzero for the same reason. Here $B_t=A_t$ is impossible since it would imply $y_f=x_f$. No terminal scalar replacement is made at 3 when no piece ends there.

If $v'>0$ replace $Y_{k,0,z}$ by $Y_{k,0,z}-U_{k,0,z}$ for each $z$ in each common layer, with weight $R_{k,0}+\alpha v'$. This uses the identity matching. The log absolute value at 3 of each form is at most the negative of its weight, using the original level for all unmodified coordinates.

At every original level the forms at 3 are an invertible change of the remaining coordinates. Indeed, within a piece the second-row replacements subtract distinct first-row coordinates, with the scalar case just described replacing a first-row coordinate on its own. If the rows are adjacent and $v'>0$ then $t<n$, so the identified $U_{k+1,n,z}$ is never the end of a compared piece. When $t=n$ and the rows are adjacent there is no initial replacement. Thus identification creates no conflict. For each layer use one group of forms (17) for each piece and one group for the initial replacements when present. In each group all values are a common nonzero number times powers of two with exponents from $\mathcal U$.

### 3.5. Product on a rational section

Take any rational subspace $E$ through the point preserving independence of each individual group above. At 2 choose a basis greedily from the leading forms in increasing order of original level. At infinity take the same indices. This again gives a basis, because the lower-level terms in a real form belong to the span already selected from lower levels. The leading forms span precisely the coordinate spaces at each original level by §3.3. The two logs at the same index together are bounded by the original level plus the current charge. As all charges are nonnegative we can use their full sum.

At 3 take a basis greedily in decreasing order of weight. Let $A_z$ be the span on $E$ of leading forms of level at most $z$ and $B_z$ the span of forms at 3 of weight greater than $z$. Then $A_z+B_z=E^*$ since the forms at 3 are invertible at each original level and no weight was lowered. Integrating the difference of the numbers of basis weights above $z$ shows that the sum at 3 minus the sum of original levels selected at 2 equals
$$
             \int_0^\infty
                  \big(\dim A_z+\dim B_z-\dim E\big)\,dz
                   =\int_0^\infty\dim(A_z\cap B_z)\,dz.
$$
On $[R_{kf},R_{ka})$ the intersection contains the independent group (17) of that piece and layer. On $[R_{k,0},R_{k,0}+\alpha v')$ it contains the group of initial replacements. The intervals have disjoint interiors, including between layers since $v'\le n-t$ in the adjacent case. Thus this gain at 3 is at least
$$
                 K'\alpha\left(\sum_I m(D_f)(f-a)+u v'\right).
$$
With the savings from (15) and §3.3 this subtracts at least $K'\sum_d m(d)w(d)$ from (14). The log of the three-place basis product is therefore bounded above by (14) minus $K'u(1-2/T)W$. By (11) the loss from partial matchings is at most $10K'uVn/T$. The extra chain costs at most $3K'uVn/T$ since $K=T$ in the adjacent case. Failure of (9) or (10) now gives a log product below $-u n/T$ on every such section.

For completeness, each row uses at most $2(s+j+1)+3$ times since the boundaries of common pieces already occur among the endpoints of marked steps and the extreme times. There are at most $2T+1$ rows over all layers. Hence the dimension is at most $Du$. All states have log at most $(B+1)n$ and all unshifted prefix sums are at most $(B+2)n$. Together with $p_k\le T(B+2)n$, $z<4T(B+2)n$ and $R_{ki}\le2(T+1)n$, this bounds every coordinate log by $V_* n/T$. The projective height after taking a primitive representative is no larger. Each form has at most four nonzero coefficients and a presentation with denominator and absolute numerators at most $2^{4G+2}$. This uses $|\xi|\le2G$, $L\le G$ and the combined substitution in (15) when an exact ratio occurs. The group separation exceeds $AG$. Apply [Large margins, Lemma 2](large-margin-rotations.md) with $b_0=n/T$, its parameter $W$ set to $L$, and the threshold in (7). This is a contradiction and proves Proposition 3. $\square$

## 4. Converting terminal estimates into initial heights

Write
$$
         \Delta_z(I)=\sum_{i\in I}\log(1+1/(3z_i)).
$$
For any interval $I=[a,f)$ of one row,
$$
 \log z_f-\log z_a=\beta(f-a)-B_z(I)+\Delta_z(I),\qquad
                       z_f+1\le(3/2)^{f-a}(z_a+1).               \tag{18}
$$
The second inequality follows step by step from the positive exponent condition. In particular $\Delta_z(I)\le B_z(I)+1$ and also $\Delta_z(I)\le\gamma(f-a)$.

**Lemma 4.** For a single interval $c_z(I)+\Delta_z(I)\le B_z(I)+\log 6$. For a common piece,
$$
                      c(I)+\Delta_x(I)+\Delta_y(I)\le B(I)+3.      \tag{19}
$$

**Proof.** In (5), multiply the term at $i=a+k$ by $2^{\Delta_z(I)-B_z(I)}$. Splitting the correction at $i$, this equals
$$
       \frac13\,2^{\Delta_z([a,i))-\beta k}
                   2^{\Delta_z([i,f))-B_z([i,f))}
                          \le\frac23(8/9)^k
$$
by (18) and $2^{\gamma-\beta}=8/9$. The sum is at most 6. If $d_z(I)<1$, the bound follows directly from (18). This proves the single-row assertion.

On a common piece the sign of the state difference stays fixed. At offset $k$ the nonzero difference is divisible by $3^k$ and is even. The larger state therefore exceeds $2\cdot3^k$. Its total correction is at most $\sum_{k\ge0}(6\ln2)^{-1}3^{-k}=1/(4\ln2)$. Apply the first assertion to the smaller row and use $\log 6+1/(4\ln2)<3$. $\square$

Let $M$ denote the marked positions before $t$ and put
$$
 \begin{aligned}
      E_M(t)&=\sum_I B(I)+\sum_{i\in M}(e_i+f_i-2),\\
      \mathcal E&=16Vn/T+8(s+j+2).
 \end{aligned}
$$
In particular $E_M(t)\ge E^\#([0,t))$ with the definition of §1 restricted to this prefix. Applying (18)–(19) to (9) gives
$$
                H_x+H_y\ge
                \gamma t+\alpha v+E_M(t)+G_t-\mathcal E.          \tag{20}
$$
In the adjacent case (10) gives
$$
                H_x\ge
             t-\beta n+\alpha v'+E_M(t)+G_t-\mathcal E.           \tag{21}
$$
Indeed $\min(\log y_t,L_t)=\log y_t-G_t$. Express $\log y_t$ using the concatenation of length $n+t$ in (18). On the tail $[t,n)$ of the first row the single-row assertion absorbs $C_{\rm tail}+\Delta_x([t,n))$ at cost at most $\log 6$ beyond its excess. On each common piece (19) absorbs $C$ and both corrections against one copy of its excess. At each marked step the total correction is at most $2\gamma<1$. The number of common pieces and the number of marked steps are both at most $s+j+1$. Together with $\alpha(t-\ell)$ this costs less than $8(s+j+2)$. These calculations also prove (20) by using both rows of length $t$ and omitting the tail.

For adjacent rows at $t=n$ we can instead express $\log y_t$ by the second row alone. Then
$$
                H_y\ge n+\sum_{i\in M}(f_i-1)+G_n-\mathcal E.    \tag{22}
$$
The correction estimate is now the single-row assertion on every common piece. This proves the advertised independence of the error from $B$. If $j>0$, (22) holds in particular when the extra marked positions are chosen to have the largest excesses among the remaining common positions. No factor depending on the alphabet is lost.

### 4.1. Every prefix on a single scale

First take separate rows of full length $n$, $L=j=0$, and use the same $s$ in (7) at every prefix. Cut after every mismatch, with $r=s+1$ blocks $[b_i,b_{i+1})$, $b_1=0$ and $b_{r+1}=n$. Only the last block may be empty. Let $\ell_i=b_{i+1}-b_i$ and $A_i^-$ be the smaller of the two exponent totals on that block. Set
$$
           J_i=A_i^--\ell_i+E^\#([0,b_i)).
$$
For $b_i<n$ the block agrees up to its possible last mismatch. Iterating the two recurrences and subtracting cancels the common affine term, which does not involve the last letter. It follows that
$$
                  2^{A_i^-}\mid y_{b_i}-x_{b_i}.
$$
If $b_i>0$ apply (20) at $t=b_i$, ordering the rows by their terminal states. The terminal saving is at least $A_i^-$ because $|y_{b_i}-x_{b_i}|\le\max(x_{b_i},y_{b_i})$. If $b_i=n$, the last block is empty and the saving is at least $0=A_i^-$ even at equal endpoints. Thus for $i>1$,
$$
            b_{i+1}\le H_x+H_y-\alpha v+\beta b_i-J_i+\mathcal E.
$$
At $b_1=0$ use the initial nonzero difference directly. Its absolute value is at least $2^{A_1^-}3^v$ and at most $\max(x_0,y_0)$. This gives the same recurrence with $J_1$ increased by $\min(H_x,H_y)$. Multiply by $\beta^{r-i}$ and sum, using $b_{r+1}=n$. We get
$$
    H_x+H_y\ge \alpha v+
       C_s\left(n+\beta^s\min(H_x,H_y)+
                  \sum_{i=1}^r\beta^{r-i}J_i\right)-\mathcal E.   \tag{23}
$$
Since $J_i\ge0$ and $J_r=E^\#$, this proves the finite version of (1). It also recovers the bound for zero mismatches from the initial difference alone.

For adjacent rows (21) at $t=n$ gives the $E^\#$ term in (2). For $0\le v<n$ use (21) at $t=n-v$, yielding $H_x\ge\gamma n+\beta v-\mathcal E$. When $v\ge n$, (18) gives $3^v\le|y_0-x_0|\le 2^{\beta n}(x_0+1)$. Hence $H_x\ge\alpha v-\beta n-1\ge\gamma n+\beta v-1$. This proves the first inequality of (2), and (22) gives the second. When $H_x/n\to\gamma$, we have $E^\#=o(n)$. The total excess over the concatenated trajectory is at most $2E^\#$, so both sides of (18) give the asserted uniform profile.

### 4.2. Quantifiers and the cycle statement

In (8) take $L=j=0$ and bounded $B,V$. If $s=o(\log\log n)$, then for each fixed $T$ we eventually have $n\ge Q$ since $\log Q=(\log n)^{o(1)}$. Letting $T$ grow gives (1)–(2). Equivalently one can take $T=\lfloor(\log n)^{1/(64(s+1))}\rfloor$ eventually: this tends to infinity and $(20+8s)/(64(s+1))\le5/16$. The remaining factors in (8) are $(\log n)^{o(1)}$. This also gives the error stated for fixed $s$. For small scales every assertion using (7) is conditional on $n\ge Q$. No asymptotic estimate is used at a shorter prefix in (23).

For Corollary 2 set $V=2$, $B=\max(2,\lceil H_x/n\rceil)$ and fix an integer $T>128/\epsilon$. If $s\le c\log\log n$ with $8c\log T<2\delta$, the right side of (8) is at most $(\log n)^{1-2\delta+o(1)}$ under the stated bound on $H_x$. Thus (22) contradicts $H_y\le(1-\epsilon)n$ for all large $n$. For fixed $s$ this same contradiction instead forces $\log n\ll_{s,\epsilon} B^4\log(2B)$, which gives (3) by considering $B\le\log n$ and $B>\log n$ separately.

For (4) use $x_i=X_{u-n+i}$ and $y_i=X_{u+i}$. Equal-offset states are different by primitivity for all $n<q$. Put $p=\sum_{i\bmod q}a_i$. Then $q\le p\le 2q$ by positivity and the product of the recurrences. Every phase satisfies
$$
         (2^p-3^q)X_i=\sum_{k=0}^{q-1}3^{q-1-k}
                         2^{a_i+\cdots+a_{i+k-1}}<2^p(3/2)^q .
$$
Indeed the last $q-k$ exponents sum to at least $q-k$. The positive integral denominator gives $\log X_i<3q$. Now apply Corollary 2.

To check inclusion of the minimum without a further arithmetic input, let $M_0=\min_i\log X_i$. Multiplying the recurrences gives
$$
           1-3^q/2^p\le \sum_i 1/(3X_i)\le q\,2^{-M_0}/3.
$$
If $M_0>(1-\epsilon)n$ then for all large $n$ this is at most $2^{-(1-\epsilon)n/2}$. At the primitive point $(2^p,3^q)$ take the difference and second coordinate at infinity, and the coordinates at 2 and 3. The product before division by norms is the displayed left side. In [Partial sums of degrees, Theorem 1](collective-flag-weights.md) take $\mu=(1-\epsilon)n/(4q)$, using $p\le2q$. All form heights are zero. By (3) there the binary log of the arithmetic threshold is
$$
        O_\epsilon\big((q/n)^4\log(2q/n)\big)=o(\log n)
$$
in the range of (4). Thus the height $p\ln 2$ exceeds the threshold. The primitive normal would have natural log height at most $4^2\cdot9$ whereas its actual height is $p\ln 2$. This is impossible. The proof uses no computations of excluded cycles. $\square$

