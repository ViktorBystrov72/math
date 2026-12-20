# Rotation order and period size for Collatz exponent words

Research note, 20 December 2026. This is a companion to [An effective lower bound for every rotation of a Collatz exponent word](effective-exponent-rotations.md). We give a separate argument with explicit thresholds. The appendix supplies the arithmetic and local estimates used here, with the rational effective Subspace Theorem of Alpöge, Anonymous and Claude as the only external arithmetic input. This application has not been formalized.

## 1. The bound and its range

Write a primitive positive cycle on its distinct odd inputs as
$$
     2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},\quad i\bmod q,\quad q>1 .
$$
Since the next input is odd, this represents full division by two. One letter comprises $e_i$ steps of the shortcut map with odd branch $(3x+1)/2$, or $e_i+1$ of the ordinary map with odd branch $3x+1$. In this note both the shift and the distance refer to the odd indices. For $0<h<q$ put
$$
       s=s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\quad
       g=\gcd(q,h),\qquad R=q/g .
$$
Thus $R$ is the order of the rotation, and any two unequal letters cost one. There is no upper bound on the alphabet in the hypotheses. All logarithms are binary except $\ln$. Write $\alpha=\log 3,\ \beta=\alpha-1$. We use $1.5849<\alpha<1.585$, by $3^{10000}>2^{15849}$ and $3^{200}<2^{317}$.

**Theorem.** Uniformly for every shift,
$$
       \min\{\log R,\log\log q\}
                   \ll\left(\frac{s}{\log(2s)}\right)^2           \tag{A}
$$
with an effective absolute constant. In particular, for $R\ge\log q$,
$$
                  s\gg\sqrt{\log\log q}\,\log\log\log q
$$
at every sufficiently large $q$. There are no exceptional scales.

Here $s\ge2$. Indeed distance zero gives two different fixed points of the same affine map of slope $3^q/2^{\sum e_i}\ne1$. One disagreement is impossible because the two letter sums are equal.

More precisely, take integers $S\ge s$ and $1\le k\le S$, put $\lambda=\lceil(S+1)/k\rceil$ and use the explicit bounds below. We will prove
$$
 \begin{aligned}
    &R\le B\quad\text{or}\quad q<Q',\\
    &\log B=O(\lambda^2+\lambda\log(2S)),\\
    &\log\log Q'=O\left((S+1)2^k(k+\log(2S))+
                     (k+1)^2 4^k+\lambda^2+\lambda\log(2S)\right).
 \end{aligned}                                                    \tag{B}
$$
Take $S=s$ and $k=\max(1,\lfloor(\log S)/2\rfloor)$. Then $\lambda=O(S/\log(2S))$. The first two terms in the last line are $O(S^{3/2}\log(2S))$ and $O(S\log^2(2S))$, both absorbed by the bound in (A). This yields (A). For the displayed consequence first use $s\gg\sqrt{\log\log q}$ and then substitute this in $\log(2s)$.

The earlier [polynomial rotation bound, (1)](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md) gives $\log R\ll s^9\log(2s)$ over the entire range. For $R\le\log q$ the new bound on $\log R$ has order $(s/\log(2s))^2$. For $R\ge\log q$ it gives a lower bound for $s$ in terms of $q$ alone. In that range the earlier bound is stronger when $R\ge q^\epsilon$ with fixed $\epsilon>0$, for example. At fixed order (A) gives no growing lower bound. The [companion theorem](effective-exponent-rotations.md) applies there too.

### 1.1. The parameters

For integers $N\ge2$ and $c,V,T\ge1$ define
$$
 \begin{aligned}
 {\cal A}(N,T)&=2^{(16(4N+1))^{3N+70}\,2^7(T+1)^6
                      (1+\lfloor\log(2(T+1))\rfloor)^7},\\
 A&=2^{16N^2},\qquad C=c\,c!\,13^c,\qquad G_*(N,c)=C(AC)^c,\\
 {\cal Q}(N,c,V)&=2^{40}N\,2^{10N^2}G_*(N,c)\,{\cal A}(N,2^{20}V).
 \end{aligned}
$$
In (B) use
$$
 \begin{aligned}
  L&=2^{20(\lambda+2)},\quad F_1=2^{20}(S+1)\lambda,\quad
               F_2=2^{16}\lambda,\quad m=2^{12}\lambda,\\
  B&=(2L)^8(F_1F_2 L^4)^{m+1},\\
  c_0&=k+1,\qquad Q_0={\cal Q}(8 c_0 4^{c_0},c_0,128(c_0+1)),\\
  N&=128(S+1)2^k,\qquad c=k,\qquad V=2^{70}(S+1)^3 B^2,\\
  Q'&=2^{160}(S+1)^8 B^4(Q_0+1)^4{\cal Q}(N,c,V).
 \end{aligned}                                                     \tag{C}
$$
These are integer formulas, with floors of logarithms given by bit lengths.

## 2. A bound for one Euclidean division

Suppose for a contradiction that $q\ge Q'$ and $R>B$. Start at the smallest odd input $X_0$, write $M_0=\log X_0$ and $H=M_0+2+2\log q$. The total exponent $p=\sum_i e_i$ satisfies
$$
       0<p\ln2-q\ln3=\sum_i\ln(1+1/(3X_i))\le q/(3X_0),
                     \qquad q\le p\le2q.
$$
Use $3x+1\le4x$ for the upper bound on $p$. By distinctness the sum of the logarithmic corrections in base two is at most $(1+\ln q)/(3\ln2)$ by the harmonic sum. The total excess $\sum_i(e_i-1)$ is thus at most $\beta q+H$.

We have
$$
             M_0\le q/(2^{56}B^2(S+1)^2).                        \tag{D}
$$
Otherwise apply the arithmetic input in Appendix A.1 to the primitive point $(2^p,3^q)$ of height $p$ with forms $z_1-z_2,z_2$ at infinity and the coordinates at 2 and 3. All form heights vanish. Before dividing by norms the product is
$$
    1-3^q/2^p\le q/(3X_0)\le 2^{-q/(2^{57}B^2(S+1)^2)}
$$
by $1-\exp(-v)\le v$ for $v\ge0$ and $\log q\le\sqrt q\le q/(2^{80}B^2(S+1)^4)$ from (C). Take $T=2^{60}B^2(S+1)^2\le2^{20}V$. Both conditions in Appendix A.1 follow by (C) and $p\le2q$. The only primitive normals are $\pm(3^q,-2^p)$ of height $p>288$, contradicting the conclusion in dimension two. In particular
$$
     H+Q_0+1<q/(2^{54} B^2(S+1)^2),\qquad H/q<2^{-50}/\lambda.    \tag{E}
$$

### 2.1. Lists and labels

Order $h,q-h$ as $n_0\le b_0$. At stage $j$ use $n=n_j\le b=b_j$ and the lists
$$
    A_j:\ (e_i,e_{i+n})\ (0\le i<b),\qquad
    B_j:\ (e_i,e_{i+b})\ (0\le i<n).
$$
Do this independently on the reversed word $e_{-1-i}$ as well. Initially the two lists in either orientation contain $s$ disagreements in total, since the second list is the wraparound part for shift $n_0$ with the entries exchanged. Give each original disagreement a separate label.

For $b=k_j n+a$ with $0<a<n$ pass to $(n_{j+1},b_{j+1})=(a,n)$, sending the labels by
$$
 \begin{array}{ll}
  (A_j,i)\mapsto(B_{j+1},i)&(i<a),\\
  (A_j,i)\mapsto(A_{j+1},(i-a)\bmod n)&(a\le i<b),\\
  (B_j,i)\mapsto(A_{j+1},i)&(i<n).
 \end{array}
$$
For the comparison from $i$ to $i+a$ with $0\le i<n$, follow the old comparison from $i$ to $i+b$, then take $k_j$ backward steps of length $n$ to $i+a$. This includes $i=0$, where the last step goes from $n+a$ to $a$. The first $a$ entries of the old long list give the new short list. Each old comparison occurs once, and all its labels are kept even if the resulting comparison is an equality. Every disagreement has a label. For any unlabelled target all letters at both ends of all original preimage comparisons are equal to one another, by induction along these connected paths. At a zero remainder we stop, with $n_j=g$, without using this transfer rule.

### 2.2. How much the length can shrink

The forward list $A_j$ has at most $S$ disagreements. Cut after every $k$-th disagreement, dropping empty parts. There are at most $\lambda+1$ parts. For a part of length $a$ starting at offset $u$ the initial log states sum to at most $2M_0+2u+n_j$ since each step increases the log state by at most one. The rows may overlap. Since $n_j+b_j\le q$ and $0<n_j<q$, their inputs satisfy the distinctness requirements of Appendix A.4. That local estimate yields
$$
          a\le Q_0+2^{12}(2M_0+2u+n_j).
$$
Thus $u+n_j+A'$ with $A'=M_0+Q_0+1$ increases by a factor at most $2^{14}$ on moving from $u$ to $u+a$. In particular
$$
           b_j+A'\le2^{14(\lambda+1)}(n_j+A').
$$
Whenever $b_j\ge Lq/B$ we obtain $n_j\ge b_j/L\ge q/B$ by (C) and (E). At the endpoint $n_j=g$ this would imply $R\le B$. Thus every such division has positive remainder, including when $b_j=Lq/B$.


## 3. Selecting a pair of stages

Start at $j=2$, so $q/n_2\le2L^3$ by §2.2. For the current $j$ take the first $d>j$ with $b_d\le n_j/F_1$, then the first $l>d$ with $b_l\le n_d/F_2$. Record $(j,l)$ and replace $j$ by $l$. Make $m$ such transitions. All these stages exist, and
$$
       n_d\ge n_j/(F_1 L^2),\qquad n_l\ge n_d/(F_2 L^2).
$$
Indeed until the first threshold is crossed, $b_i>n_j/F_1$ and $b_{i+1}=n_i\ge b_i/L$. Use §2.2 once more at the crossing. Do the same for the second threshold. To justify the use of §2.2 throughout, before transition $a+1$, $0\le a<m$, the induction gives
$$
             n_j\ge q/[2L^3(F_1 F_2 L^4)^a].
$$
The lower bound on the longer side up to and including $b_l$ in this transition is $q/[2L^3(F_1 F_2 L^4)^{a+1}]>Lq/B$ by (C). Strict decrease of lengths and absence of a stopping stage in this range ensure both crossings.

In the forward marking, identify position $i$ of $A_0$ with index $i$ of the word and position $i$ of $B_0$ with index $b_0+i$. Let $D_j$ denote the set of circle positions whose image at stage $j$ has at least one label. We have $D_j\subseteq D_l$ for $j<l$. The set $D_l\setminus D_j$ is a union of complete preimages of unlabelled positions of stage $j$, since the later image is determined by the current position. On each such preimage the letter is constant by §2.1.

The total excess is at most $q$ by (E). For the $m$ pairs just constructed the sets $D_l\setminus D_j$ are disjoint. Fix a pair with
$$
                     \sum_{i\in D_l\setminus D_j}(e_i-1)\le q/m . \tag{F}
$$

## 4. Three parts of the excess on the final arc

Set $b=b_j,\ n=n_j$ and $I_*=[q-b-n,q)$. We claim the following bounds.

1. At most $2S$ positions in $I_*$ belong to $D_j$.
2. On $I_*\cap(D_l\setminus D_j)$ the sum of excesses is at most $8b/m$.
3. Every subarc $I\subseteq I_*$ satisfies
   $$
      \sum_{i\in I\setminus D_l} (e_i-1)
           \le\beta|I|+\frac{|I|}{256\lambda}+12b_d .            \tag{G}
   $$

### 4.1. The last two tiles

The numbers of preimages per position of the two lists at stage $j$ are constant on each list. By §2.1 they satisfy
$$
    u_0=v_0=1,\quad u_{i+1}=k_i u_i+v_i,\quad v_{i+1}=u_i,\qquad
                      b_i u_i+n_i v_i=q.
$$
One transfer splits the old long list into a copy of the next short list followed by $k_i$ copies of the next long list. The old short list maps onto the next long list. Each piece maps by translation. Refine these partitions and call the intervals mapping onto a whole list at a specified stage tiles of that stage.

The last tile at every stage $i\ge1$ has type $A_i$. For $j\ge2$ it descends from the final tile of type $A_{j-1}$. If $k_{j-1}\ge2$ the final two tiles are both of type $A_j$. If $k_{j-1}=1$ they have types $B_j,A_j$ in that order. Thus the entire arc $I_*$ lies in the last two tiles. Each has at most $S$ positions with labelled image, proving the first claim.

Every preimage count occurring on this arc is at least $q/(4b)$. Indeed $u_j\ge q/(2b)$, and if $k_{j-1}=1$ then $u_j=u_{j-1}+v_{j-1}\le2v_j$. Thus the fraction of preimages of any stage $j$ position that lie on the arc is at most $8b/q$. The second claim follows from (F) by constancy on each of the relevant full preimages. Restriction to the last two tiles is important since $v_j$ could be small at large previous quotient.

### 4.2. The unlabelled part of a distant stage

The preimage counts from a whole tile of stage $d$ per position of each type at stage $l$ form the corresponding column of
$$
     P=\begin{pmatrix} A&B_1\\ C&D\end{pmatrix}
       =\prod_{i=l-1,\ldots,d}\begin{pmatrix}k_i&1\\1&0\end{pmatrix}.
$$
Here the entries are local to this calculation. Counts are multiplied as columns going forward. Lengths satisfy $(b_d,n_d)=(b_l,n_l)P$ in the other direction. Since $b_{d+1}=n_d>n_d/F_2$, there are at least two steps, all entries are positive, $B_1\ge D$ and $C\ge1$. Conservation of the short tile length gives $n_d=B_1 b_l+D n_l\le2B_1 b_l$. As the determinant is $\pm1$,
$$
        \left|\frac{AD}{B_1 C}-1\right|\le2 b_l/n_d,\qquad
        \max\left(\frac{AD}{B_1 C},\frac{B_1 C}{AD}\right)
                                      \le1+4 b_l/n_d .
$$
For the second inequality use $2b_l/n_d\le2/F_2<1/2$.

Normalize each column by its scalar product with $(b_l,n_l)$. The ratio of corresponding entries is bounded by the last factor and its reciprocal, since the ratio of the original masses lies between the two entry ratios. The same bounds hold when comparing a normalized column with the normalized column for all preimages, a convex combination of the two.

Fix any position $z$ at stage $l$. The fraction of its preimages on a complete tile of stage $d$ is thus at most the tile's length divided by $q$ times $1+4b_l/n_d$. After cutting an arc $I$ at the original list boundaries, at most six boundary tiles occur, each of length at most $b_d$. Include these whole. The preimage fraction on $I$ is at most
$$
                ((1+4b_l/n_d)|I|+12b_d)/q .
$$
Multiply by the total number of preimages of $z$ and the excess of their common letter, then sum over unlabelled $z$. The result is bounded above by $(\beta+H/q)((1+4b_l/n_d)|I|+12b_d)$, which gives (G) by (C) and (E).


## 5. Overlapping comparisons with a common endpoint

Use the reversed list $A_j$ to find agreements. It compares two rows of length $b$ at lag $n$, written forward as
$$
      x_t=X_{q-b-n+t},\qquad y_t=X_{q-b+t}\qquad (0\le t\le b).
$$
Extend just the first row to $t=b+n$. Both rows now finish at $X_q=X_0$. At common offsets $x_t\ne y_t$ because $0<n<q$. Reversed index $i<b$ compares forward offsets $t=b-1-i$, so in particular $i=0$ compares the last steps of the two original rows. There are at most $S$ disagreements in $[1,b)$. The sets $D_j,D_l$ still use the forward marking. No relation between labels in the two orientations is assumed.

Among the maximal runs of agreement in $[1,b)$ take the $k$ longest, or all if fewer. They cover at least $(b-S-1)/\lambda$ steps since the number of runs is at most $S+1$. This also works for $k=1$ with $\lambda=S+1$. Delete from these runs any steps where either of the two positions belongs to $D_j$. There are at most $4S$ such steps. Use maximal nonempty components after deletion, merging adjacent intervals with no gap. There are at most $k+4S$ retained pieces and their total length satisfies
$$
             \ell\ge (b-S-1)/\lambda-4S\ge0.99 b/\lambda           \tag{H}
$$
by $b\ge q/B$ and (C). At most $k$ original runs have pieces left. In each such run the difference of exponent sums $P^y_t-P^x_t$ is constant through the whole run, including deleted steps. Here both sums start at zero in their own rows.

In each row take time 1, its final time, every retained piece endpoint and all positive endpoints of steps belonging to $D_j$ in that row. In the first row include time $b$ as well. By §4.1 at most $32(S+1)$ times suffice per row. There are no extra times in the interior of a retained piece. Take each row in chronological order as a separate chain.

For either row, written $z$, the recurrence on a link $[a,f)$ gives
$$
       0< 2^{P_f-P_a}3^{a-f} z_f-z_a
          =\sum_{t=a}^{f-1}2^{P_t-P_a}3^{a-t-1}.
$$
A cost is any nonnegative upper bound for the log of this quantity. On a single step it is $1/3$ before taking logs, so we charge zero for the individual steps from $D_j$. For all other links use the cost
$$
     \log q+\frac{f-a}{256\lambda}+12 b_d
                +\sum_{\substack{a\le t<f\\ i(t)\in D_l\setminus D_j}}
                                 (e_{i(t)}-1),                   \tag{I}
$$
with $i(t)$ the word index in that row. Indeed the log of a summand is $E[a,t)-\beta(t-a)-\alpha$ where $E[a,t)$ is the excess on the row segment. No position from $D_j$ occurs on such a link. Use (G) on the part outside $D_l$ and the last term of (I) for the others. There are at most $q$ summands.

Charge $M_0$ at each final point. The total cost on both chains satisfies
$$
 \begin{aligned}
 C_{\rm real}
     &\le 2M_0+64(S+1)(\log q+12 b_d)
                        +4b/(256\lambda)+16 b/m\\
     &< b/(16\lambda).
 \end{aligned}                                                     \tag{J}
$$
The overlap is charged twice. The terms with $M_0,\log q$ total less than $2^{-30}b/\lambda$ by (C)–(E) and $b\ge q/B$. By $b_d\le n_j/F_1\le b/F_1$ and §4.1, the full coefficient of $b/\lambda$ is bounded by
$$
       2^{-30}+64\cdot12/2^{20}+4/256+16/2^{12}
                             =21757953/1073741824<1/16 .
$$

## 6. Applying the arithmetic estimate

Use the two-row criterion of Appendix A.3 with width two on every surviving run. Its time bound is $b+n$, and we take its scale parameter $a_*=\lfloor b/\lambda\rfloor$, which is at least ${\cal Q}(N,c,V)$ by (C). Equations (H) and (J) give
$$
                 \alpha\ell/2-C_{\rm real}>0.7 b/\lambda .
$$
There are at most $k$ directions, at most $2^k$ shifts and at most $64(S+1)2^k\le N$ coordinates. The exponent sums are bounded by $2q$ in each row since each uses at most a lap. The absolute directions are bounded by $2q$, the shifts in Appendix A.2 by $22kq$ and the log states by $M_0+q\le2q$. The log of each coordinate in Appendix A.3 is at most $(6+22k)q\le V a_*$ by $b\ge q/B$ and $\lambda\le S+1$. The criterion gives a contradiction.

This proves the first line of (B). For the remaining two, the estimate on $\log B$ follows from (C), and for $N\ge c$ we have
$$
  \log G_*(N,c)=O(cN^2+c^2\log(2c)),\qquad
   \log\log{\cal Q}(N,c,V)=O(N\log(2N)+\log(2V)).
$$
The second bound is $O((k+1)^2 4^k)$ for $Q_0$ and $O((S+1)2^k(k+\log(2S))+\log B)$ in the main application. This finishes (B) and hence (A).


## Appendix A. Arithmetic and local estimates

For completeness we give the versions of the [companion arguments](effective-exponent-rotations.md) needed here. There is no removal of a shared increment and no need for multiple layers.

### A.1. Descent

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
Here ${\rm e}$ is the base of the natural logarithm. For sources see Appendix A.5.

**Descent lemma.** Suppose $a_*\ge{\cal Q}(N,c,V)$ and $1\le G\le G_*(N,c)$. Let $Z$ be a nonzero integral point of dimension $d\le N$ with $h(Z)\le V a_*$. At each of the three places take a list of forms nonzero at $Z$. Each form has at most four nonzero rational coefficients and admits a common positive denominator, with this denominator and all numerators at most $2^{4G+2}$ in absolute value. Designate groups of forms whose values in each group are of the form $w2^u$ for a common nonzero $w$ and integer exponents separated by more than $AG$. Suppose that on every rational linear subspace $E$ containing $Z$ and preserving the independence of each individual group after restriction, one can select a basis of $E^*$ from each list with
$$
                  \log\prod_{v,i}|L_{iv}(Z)|_v\le -2^{-20}a_* .   \tag{K}
$$
Then no such data exist.

**Proof.** After $j$ reductions write $E$ as the image of $z\mapsto Pz/a_0$ from dimension $r=d-j\ge1$, with integral $P,a_0$, $a_0>0$ and $r$ designated rows forming $a_0 I_r$. Maintain $Z\in E$ and $a_0,|P_{ij}|\le2^b$ with
$$
         b=6G\,2^{8Nj}\le b_*=2^{10N^2}G_*(N,c).
$$
Start with the identity. The corresponding $z$ is an integral coordinate projection of $Z$, so $h(z)\le h(Z)$. Conversely $h(Z)\le h(z)+b+\log N$ by applying $P$ to a primitive representative.

The restricted rows $LP/a_0$ have a denominator and numerators at most $2^{4b}$ in absolute value because $4G+2\le b$. If any group were dependent, clear row denominators and use a maximal independent minor and one further row. Cramer's rule, restoring the row denominators, would give a nonzero integral relation with coefficients bounded by
$$
                    N!2^{4(N+1)b}<2^{AG},
$$
since $b\le6G 2^{8N^2}$ and $N\ge2$. Evaluation at $z$ and cancellation of $w$ are impossible because the remaining nonzero terms have distinct 2-adic orders. Thus (K) applies.

Write $z=g_0 z_0$ with $g_0$ a positive integer and $z_0$ primitive. Over the three places
$$
        \prod_v|g_0|_v=g_0\,2^{-v_2(g_0)}3^{-v_3(g_0)}\ge1,\qquad
        \prod_v\|z\|_v\ge2^{h(z)}.
$$
On $z_0$ each restricted form has real absolute value at least $2^{-4b}$ and absolute value at either finite place at least $2^{-h(z)-4b-\log N}$ by the size of its nonzero integer numerator. Passing to $z$ multiplies the product by $(\prod_v|g_0|_v)^r$. By (K) and the threshold in §1.1,
$$
      h(z)\ge\frac{a_*}{2^{21}N}-6b-\log N
                      >{\cal A}(N,2^{20}V)(5+4b).
$$
This already rules out $r=1$.

Use the external input with $T=2^{20}V$, since the restricted form heights are at most $4b$ with 1 adjoined, and the normalized product is at most $2^{-rh(z)-2^{-20}a_*}$ by (K). The resulting relation has $\log\|y\|_\infty\le2^{4N+3}b$. Eliminate a coordinate $z_i$ with $y_i\ne0$. The new columns are $y_iP_j-y_jP_i$ for $j\ne i$ with denominator $a_0y_i$, changing the common sign if needed. Drop the designated row for $i$. The remaining designated rows give the new scalar identity block, and the bit bound is at most $b+1+2^{4N+3}b\le2^{8N}b$. Descent reaches dimension one, a contradiction. $\square$

### A.2. Separated shifts

Given $m'\le c$ integer directions $D_i$, $m'\ge1$, nonnegative weights $p_i$ and an integer width $d_0\in\{2,4\}$, there are $1\le G\le G_*(N,c)$ and a set ${\cal U}$ of $1\le M\le d_0^{m'}$ integers $u$ between 0 and $11c\max_i|D_i|$, with mutual distances greater than $AG$. In each direction there is a partial matching of two copies of ${\cal U}$ with $M_i$ edges satisfying
$$
         |D_i+u'-u|\le2G,\qquad
         \sum_i M_i p_i\ge M(1-1/d_0)\sum_i p_i .                \tag{L}
$$

Indeed for $j=0,\ldots,m'+1$ take the rational span of the integer vectors $a\in[-12,12]^{m'}$ with $|a\cdot D|\le(AC)^j$. Two consecutive spans agree for some $j\le m'$. In a basis from the smaller set each vector of the larger set has coefficients of absolute value at most $m'!12^{m'}$ by Cramer's rule, with the zero span immediate. For $G=C(AC)^j$ this shows that all box values $|a\cdot D|$ are at most $G$ or greater than $AG$.

Give the box $0\le a_i<d_0$ uniform mass and group its values $a\cdot D$ into classes by distance at most $G$. This is transitive since $2G\le AG$. Decreasing $a_i$ by one when possible gives a partial matching of classes as translation preserves distances in both directions. The sum of the smaller endpoint masses on the edges in direction $i$ is at least $1-1/d_0$, since the transport on box points is injective. At each level $t>0$ retain classes of mass at least $t$ and edges with both ends retained. Integrating the class count gives 1. Integrating the edge count gives at least $1-1/d_0$ in each direction. Hence some nonempty level gives the weighted inequality (L). Take one representative per retained class and subtract the least representative from all. The shift error on an edge is at most $2G$ and the original range has length at most $11c\max|D_i|$, proving the claim even for signed directions.


### A.3. Two-row criterion

Take two positive odd trajectories $x_t,y_t$ of at most $T_*$ steps each, with exponent sums $P^x_t,P^y_t$ from time zero. Choose at most $c$ disjoint runs of equal exponents. In each retain nonempty pieces $[a,f)$ with $a\ge1$ and $f$ at most both row lengths. Require at least one skipped step between successive pieces and $x_f\ne y_f$. Write $\ell_i$ for the total retained length in run $i$, $\ell=\sum_i\ell_i>0$, and $D_i=P_f^y-P_f^x$, constant along that run. Drop empty runs. In each row take the endpoints of all pieces and any extra positive times outside their interiors. Take a separate chronological chain per row with link costs and final log states as in §5, using any valid nonnegative link costs. Let $C_{\rm real}$ be their total.

Use (L) with weights $\ell_i$ and width $d_0$. For every chosen time $t$ and shift $u\in{\cal U}$ take the coordinate in its row,
$$
        U_{tu}=3^{T_*-t}2^{P^x_t+u} x_t,\qquad
        Y_{tu}=3^{T_*-t}2^{P^y_t+u} y_t .
$$
Each row has its own coordinate labels, including in an overlap. Suppose there are at most $N$ coordinates, their logarithms are at most $V a_*$, and $a_*\ge{\cal Q}(N,c,V)$. Then
$$
        (1-1/d_0)\alpha\ell-C_{\rm real}\ge2^{-20}a_*             \tag{M}
$$
is impossible.

To prove this, label each coordinate by $R_t=\alpha(T_*-t)$ and $W=P_t+u$ in its row. At infinity take the coordinate minus its successor at the same shift, keeping the last coordinate unchanged. By the identity in §5 all values are nonzero, with log absolute value at most $R_t+W$ plus the assigned cost. At 2 take coordinates with bound $-W$. At 3 take coordinates with bound $-R_t$ except for one replacement per piece $[a,f)$ in run $i$ and edge $(u,u')$ of its matching. Put $\xi=D_i+u'-u$ and use in place of $Y_{fu'}$ the form
$$
      Y_{fu'}-2^\xi U_{fu},\qquad
      \text{of value }\ 3^{T_*-f}2^{P_f^y+u'}(y_f-x_f).
$$
The shared recurrence gives $3^{f-a}\mid y_f-x_f\ne0$. The new bound at 3 is $-R_f-\alpha(f-a)$. The replacements for a fixed piece form one group in Appendix A.1 by separation of the $u'$. All coefficient bounds there hold by $|\xi|\le2G$.

Take any rational section through the point on which each group separately stays independent. Choose a coordinate basis greedily in increasing order of $R_t$, and use it at 2. The same indices give a basis at infinity because successors have strictly smaller $R_t$. At 3 choose a basis greedily in decreasing order of weights $R_t$ increased by $\alpha(f-a)$ on the replacement forms. For $z\ge0$ let $A_z$ be the span of the coordinates with $R_t\le z$ on the section, and $B_z$ the span of the forms at 3 of weight $>z$. Together they span the dual of the section since every original weight $R_t>z$ still has all its forms after the triangular replacements. For a section of dimension $r$ the excess of the sum of weights selected at 3 over the sum of $R_t$ selected at 2 is
$$
          \int_0^\infty(\dim A_z+\dim B_z-r)\,dz
             =\int_0^\infty\dim(A_z\cap B_z)\,dz .
$$
The first equality with the weight difference integrates the two greedy counts above $z$. On $[R_f,R_a)$ the intersection contains the independent group for $[a,f)$. The intervals have disjoint interiors. Thus the integral is at least $\alpha\sum_i M_i\ell_i$. The $W$ terms cancel, so the log of the product in (K) is at most
$$
             M C_{\rm real}-\alpha\sum_i M_i\ell_i
                   \le -2^{-20} M a_*
$$
by (L) and (M). The descent lemma gives the contradiction.

### A.4. A local estimate with budget $k$

For two rows of length $a$ of positive odd steps, suppose the inputs in each row are distinct before its final endpoint, $x_t\ne y_t$ for $1\le t\le a$, and at most $k$ exponents disagree. Then
$$
                  a<Q_0\quad\text{or}\quad
                 \log x_0+\log y_0>2^{-12}a .
$$
If both conclusions fail, use all maximal runs of agreement in $[1,a)$ as whole pieces of width four. Their number is at most $c_0=k+1$ and their total length at least $a-c_0$. Take just their endpoints. On a link the excess $E$ itself is a valid cost, since in the sum in §5 one has $P_t-P_u\le E+t-u$ on a link starting at $u$, and $\sum_{r\ge0}2^r/3^{r+1}=1$. In each row the total cost including the final log state is at most the log state at time zero plus $\beta a+(1+\ln a)/(3\ln2)$ by telescoping the step logarithms, the harmonic bound and nonnegativity of any omitted initial excess. For $a\ge Q_0$ the ratios $c_0/a$ and $(1+\ln a)/(3a\ln2)$ are at most $2^{-12}$. Consequently the left side of (M) divided by $a$ is at least
$$
              \tfrac34(1.5849)(1-2^{-12})-2(0.585)-3\cdot2^{-12}>2^{-20}.
$$
Each exponent sum is at most $3a$ and all log states are at most $2a$ by $3x+1\le4x$, the assumed initial height and positivity of outputs. Thus $|D_i|\le3a$, and $u\le33c_0 a$. There are at most $4c_0 4^{c_0}$ coordinates with logs at most $128(c_0+1)a$ using $T_*=a$. Apply Appendix A.3 with scale $a_*=a$ and the parameters defining $Q_0$. This is impossible.

### A.5. Exact source of the arithmetic input

In the [statement of the effective Subspace Theorem of Alpöge, Anonymous and Claude](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L19-L75) take $\mathbb Q$ of degree 1 and discriminant 1, finite places 2 and 3, and the combined list of $3r$ forms with repetitions allowed. The function called affineHeight is the logarithm of the product of local maximum norms in this case, equal to $(\ln 2)h(z)$ by the product formula. Only formHeight adjoins 1. The two finite places contribute $\ln 6$. Replace $r,3r$ by $N,3N$ in singleBound and divide logarithmic inequalities by $\ln2$ to get Appendix A.1.

The statement file contains a proof placeholder. See the [proved target and definitional identification](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/EffectiveSubspaceProved.lean), the [Project 11 proof](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/EffectiveSubspaceTheorem/EffectiveSubspace.lean#L16-L35) and [Andrew Sutherland's external verification report](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/index.html#EffectiveSubspaceProved). The proof dependencies have not been rebuilt for this note.

The Euclidean comparison lists and use of several scales occur in [polynomial-rotations](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md). The partition into tiles and the transfer of excess from unlabelled positions build on [shared-rotation-scales, §§4–5](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/shared-rotation-scales.md). Here the choice of two stages by the intervening mass, the last two tiles and the cost in (I) allow a small number of selected directions even when the total number of disagreements is much larger. The result allows high-distance cycles and gives no exclusion of divergent trajectories.

