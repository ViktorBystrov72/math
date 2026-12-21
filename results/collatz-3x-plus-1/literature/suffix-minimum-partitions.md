# Partitioning the common columns at suffix minima

Research note, 21 December 2026.

## 1. Bounds for every period and for the number of scales

Let a positive Collatz cycle have distinct odd inputs $X_i$ in cyclic order, with
$$
      2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},
                          \qquad i\bmod q,\quad q>1.
$$
Endpoints are odd, so these divisions are complete. Each letter accounts for $e_i$ steps with odd branch $(3X+1)/2$, and for $e_i+1$ steps with odd branch $3X+1$, with even branch $X/2$ in either map. All indices here count odd inputs. Write
$$
       s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\quad
       s_{\min}=\min_{0<h<q}s(h),\qquad \log=\log_2.
$$
No upper bound on the letters or the order of the rotation is assumed.

**Theorem 1.** For all such cycles,
$$
   s_{\min}\ge F(q),\qquad
   F(q)=\frac{25}{72}\log\log q+O(\log\log\log q)
                           \quad(q\longrightarrow\infty).          \tag{1}
$$
We give the computable integer function below. An alternative using only the final effective Subspace Theorem of Alpöge, Anonymous and Claude (AAC) as arithmetic input gives the coefficient $25/9$ at $\log\log\log q$.

**Theorem 2.** For each integer $S\ge2$, the number of different indices $\lfloor\log q\rfloor$ across all cycles with $s_{\min}\le S$ is at most
$$
                           2^{27S/25+O(\log(2S))}.                 \tag{2}
$$
In particular, outside a set of indices of natural density zero one has $s_{\min}\ge(25/27-o(1))\log\log q$.

The new bound on the logarithm of the number of translates in the comparison is $9S/25+O(1)$, improving $2S/5+O(1)$ in [Common columns](common-column-cuts.md) (CC) and [its scale count](common-column-scales.md) (CS). A cut at a minimum of the common profile on its suffix allows the entire next interval to be skipped at a cost bounded by the excess on its noncommon columns. For the half-turn we alternate the two rows, allowing either row to continue through the other, with a single set of translates. This gives bounds for complementary unions of intervals. At higher orders we also use the order in which up to five specified rows occur under the rotation.

We use [Effective exponent rotations](effective-exponent-rotations.md) (ER), [Periodic pieces](periodic-covers-and-order.md) (PC), [Large margins](large-margin-rotations.md) (LM) and [Asymmetric elimination](asymmetric-jet-elimination.md) (AJ). The arithmetic estimate in (1) uses AJ Theorem 3 and its inputs, including intermediate results of [Sernau's edition of the AAC project](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src). Only the two elimination lemmas specified in AJ are covered by the additional Lean check there. Theorem 2 uses the arithmetic inputs of CS, namely the results of Evertse and Ferretti and a two-logarithm bound. The arguments here are written proofs. They give necessary conditions and leave the existence of nontrivial cycles open.

### 1.1. Thresholds

For each integer $S\ge2$ use $k=\lceil S/8\rceil$ and $B,Q'$ of LM (15), with the original $\mathcal Q_+$ there. Define
$$
 \begin{aligned}
  D_*&=2^{96}(S+1),& U_*&=2^{\lceil9S/25\rceil+2048},\\
  c&=2(S+512),& V_*&=2^{180}(S+1)B,\\
  Q(S)&=2^{130} B Q'\mathcal Q_0(D_*,U_*,c,V_*),\\
  \widehat Q(S)&=\max_{2\le j\le S} Q(j),&
  F(q)&=1+\max\big(\{1\}\cup\{S\ge2:\widehat Q(S)\le q\}\big).
 \end{aligned}                                                     \tag{3}
$$
Here $\mathcal Q_0$ is AJ (7). For the alternative use $B,Q'$ of PC (C) with the same $k$ and replace $\mathcal Q_0$ in (3) by $\mathcal Q(D_*U_*,c,V_*)$ of ER (2). Every maximum uses integers. Distance zero would give distinct fixed points of the same affine return of slope $3^q/2^{\sum e_i}\ne1$. Distance one is impossible by equality of sums. Thus the value 2 in the small range is justified directly.

Suppose $s(h)\le S$ and $q\ge Q(S)$. Put
$$
           n=\gcd(h,q),\quad R=q/n,\quad
        \alpha=\log 3,\quad\beta=\alpha-1,\quad
        \rho=\alpha/\beta,\quad a=1+\rho .
$$
Then $2\le R\le B$ by LM (15), or PC (B) in the alternative. Their proofs work with any budget above the actual distance. We have $1.5849<\alpha<1.585$ and $2.709<\rho<2.710$. Start at the least input. For $H_i=\log X_i$, $H=H_0+2+2\log q$, and any $i\le j\le i+q$ we have, as in CC (3)–(4),
$$
 \begin{aligned}
 H_j-H_i &=\beta(j-i)-\sum_{i\le l<j}(e_l-1)+\Delta_{i,j},
           &0\le\Delta_{i,j}&\le H-H_0,\\
                 (H+S+10)/n&<2^{-80}.
 \end{aligned}                                                     \tag{4}
$$
Indeed the correction is the sum of $\log(1+1/(3X_l))$ over distinct inputs, and $Q'$ already suffices for the minimum estimate in CC (4).

Row $j$ starts at $jn$ and has length $n$, with row indices read modulo $R$. A column is one orbit of addition by $h$. There are $m\le S/2$ nonconstant columns, since each has at least two changes around its orbit. Call the others common. The total excess $e_i-1$ on the common columns of any one row is $yn$ for some $0\le y\le\beta+H/n$ by (4) on row 0.

## 2. Comparing selected columns

### 2.1. Costs and translates

A comparison uses two distinct rows and a selection of columns given by a union of at most 301 intervals of offsets. Its count $b$ is the number of actual disagreements of these two rows on the selection. The weight is
$$
          \alpha\cdot\text{number of selected columns}
                      +\text{selected common excess}.              \tag{5}
$$
Here and below common excess is taken in just one row. One may omit offset zero. It has zero common excess since $X_0>1$ and $X_1\ge X_0$ imply $e_0=1$.

In the selection keep the maximal nonempty common pieces $[i,f)$ after this omission, merging adjacent parts. Assign the same direction to all pieces in the same uninterrupted pairwise agreement within a selected interval. There are at most $b+301$ directions. Write $P_t$ for a row's cumulative binary exponent, allowing a fixed initial shift. The direction is the difference of the two rows' $P_t$ on that agreement. Charge the full common excess on each kept piece in both rows. Split other links as specified below. A single step outside the kept pieces may be charged zero, and any unsplit link $i\to f$ of positive length at most $q$ may be charged
$$
       \max\{0,\log(2^{P_f-P_i}3^{i-f}X_f-X_i)\}
             \le H_i-\min_{i\le l\le f}H_l+2H .                  \tag{6}
$$
This follows from the sum in ER (10) using (4). The last time of a chain costs its log state. In (6) time and exponent sums follow the actual orbit across any joins.

Use the width nodes
$$
                  j=1,2,3,4,5,6,7,8,12,16,32,64 .
$$
Let $\kappa$ interpolate linearly between $\kappa(1-1/j)=\log j$ at these nodes. Set $g(r)=1/\kappa(r)$ for $0<r\le63/64$, $g(0)=+\infty$, and $g(r)=0$ above $63/64$. Write $\epsilon=10^{-5}$. For the main weight $W$ and an upper cost $C$ of a comparison, measured in the same units, put $r=C/W$. The small additive errors will be detailed in §3. A comparison with
$$
         g(r+\epsilon)>0,\qquad
                  b\le (9S/25)g(r+\epsilon)                     \tag{7}
$$
suffices. Indeed one can assign widths $d_i$ from the nodes to get average matched fraction $1-1/d_i$ at least $r+\epsilon$, weighted by the actual piece weights after omissions. Between adjacent nodes give the larger width to the corresponding proportion rounded up, using the heaviest directions first. Sorting ensures the weighted average is at least the unweighted one. Then
$$
            \sum_i\log d_i
            \le (b+301)\kappa(r+\epsilon)+6
            \le 9S/25+1812.
$$
The rounding and the extra directions are covered by (3).

For reference, a list of comparisons with $\sum b_i\le L S$ suffices whenever
$$
                        \sum_i g(r_i+\epsilon)>25L/9.            \tag{8}
$$
Indeed if (7) fails for each usable comparison, summation gives a contradiction. The comparisons need not be put in the same system of forms.

### 2.2. The chains

We use three constructions. Put $K=2^{60}$. In each main row use times in $[1,n]$, including 1 and $n$ unless the row is explicitly shortened as in (12), and all endpoints needed for pieces and intervening links. If the first step of an unsplit interval starting at zero is omitted, (6) may increase by at most $1+2H$ relative to the drop from zero, since the log height increases by at most 1 per step. Intervals of length zero require no link.

* Separate rows use just one layer as in ER §3.2.
* To join the first row to a row $j$ rows later, $1\le j\le3$, use the first row in layers $j+1,\ldots,K+j$ and the second row in layers $1,\ldots,K+j$. Continue the first row of layer $l$ into the second of layer $l-j$, including intervening rows as connecting links with continuous times and binary sums. The exponent of 3 in either main row is $ln-t$ at offset $t$ in layer $l$, with $l$ denoting that row's own layer. It decreases by elapsed time along the connectors. The extra $j$ second rows at the top are separate chains. The common layers number $K$. The upper costs below are per common layer. The extra rows cost at most $16n/K$ per common layer in total, since each can split all noncommon steps and all common runs, paying at most $yn$ plus the terminal height, which is at most $4n$ in these comparisons by (4). These separate copies have no matches. They may split the unselected parts independently.
* At $R=2$ we can also use both rows in every layer $l=1,\ldots,K$. Join each row at $l>1$ to the other at $l-1$. Write $p_0,p_1$ for the binary sums in the two rows, $p=p_0+p_1$, $d=\lfloor p/2\rfloor$. The initial offsets in the binary sums in the two rows of layer $l$ are
$$
                      (K-l)d+d,\qquad (K-l)d+p_0 .              \tag{9}
$$
  From row 0 to row 1 the sums are continuous. From row 1 to row 0 the successor must be multiplied by $2^{p-2d}$ in the real difference form. This accounts for at most one bit and gives exactly the value for a continuous link. The exponent of 3 is $ln-t$ in both rows. The binary offset difference within a layer is independent of $l$, so all comparisons use the same directions. Each join across the omitted first step is charged zero. Only two terminal states are paid in layer 1, at cost at most $16n/K$ per layer. In particular there is no charge at an intermediate high endpoint. This construction is used in §6.

Here is the verification with the arithmetic step removed. Put $N=D_*U_*$ and use $A=2^{16N^2}$, $C_*=c\,c!\,13^c$, $G_*=C_*(AC_*)^c$. ER (12) gives $u\le U_*$ translates separated by more than $AG$, with $1\le G\le G_*$, and a partial matching in every direction with errors $|\xi|\le2G$. The proof applies to the larger widths since for $b'\le S+301$ directions the coefficients in its Cramer step are bounded by $b'!\,64^{b'}$ and $b'\,b'!\,64^{b'}\le C_*$ by (3). The box differences are in $[-64,64]^{b'}$, and the same bound covers the number of levels used to find a repeated span. The weighted matching inequality there is unchanged. Each direction has modulus at most $4q$, including for (9), and the translates lie in $[0,256 c q]$ since the sum $p$ over one lap is at most $2q$ by $3X_i+1\le4X_i$.

Use the coordinate at each time and translate $z$ given by $3^{R_t'}2^{P_t+z}X_t$, where $R_t'$ denotes the exponent of 3 just specified and $X_t$ here is the state at the actual time. Use the real differences and the terminal coordinates. On every matched piece remove the second row's starting coordinate and its real form, replacing that coordinate in its predecessor by ER (14). This deletes one full charge of that piece. At 2 take the remaining coordinates. At 3 use ER (15) at the second endpoint of each match and the coordinates elsewhere. Thus each match on $[i,f)$ gains $\alpha(f-i)$ at 3 by divisibility of the nonzero endpoint difference by $3^{f-i}$. The factors in (9) affect only real forms from the second row to the first. Their successor in the first row is retained. Consequently all forms have at most four terms with common denominator $2^{2G}$ and absolute numerators at most $2^{4G+2}$. Each form is nonzero at the point.

Put $R_t=\alpha R_t'$ and $W_t=P_t+z$. The raw bounds are $R_t+W_t$ plus the remaining real charge, $-W_t$ at 2 and $-R_t$ at 3 with the additional subtraction just given. All extra terms in a real form have strictly smaller $R_t$. On each rational section containing the point and preserving independence of the differences for each **individual** piece and layer, ER §3.3 gives a selected raw sum at most the full raw sum. Indeed one picks restrictions of coordinates in increasing $R_t$ for 2, using their triangular real forms at infinity, and forms in decreasing raised weight at 3. The intervals of raised weights have disjoint interiors over the pieces and common layers. The connectors have no raised weights. Thus integration of the rank on each interval gains its length times the size of that difference group. For one group the values have a common nonzero factor times $2^z$ at separated translates, exactly as in ER (15).

We will have a positive margin at least $2^{-40}n$ before omission losses and extra layers. Omitting noncommon offsets from the length in (5) and dropping offset zero lose at most $\alpha(m+1)$ in the gain, so the full raw sum is at most
$$
                          -2^{-41}u n .                           \tag{10}
$$
Indeed the actual piece weights sum to at least (5) minus that loss, and $16n/K$ bounds the remaining overhead. A positive margin forces a nonempty match, so at least two first-row coordinates remain. The number of times in each main row or connector per layer is at most $2^{14}(S+1)$, by counting endpoints of noncommon steps, selection intervals and the further cuts of §3. The dimension is at most $D_*u$. The projective log height and the sum of the three ranges of raw bounds are at most $V_* n/2^{31}$. For example the unshifted binary sums are at most $4(K+4)q$, log states are at most $H_0+q$ by (4), and levels and individual charges are each at most $4(K+4)q$. This proves all the required data for the descent and the count.

## 3. Normalization and the partition

Compare the last two rows ending at the minimum, joined on all columns. Split noncommon steps individually at zero cost. The weight and cost, up to $H$ in the latter, are $(\alpha+y)n$ and $2yn$. If $y=0$, or if $y>0$ and
$$
                       D=(\beta-y)/y\ge .683,
$$
then $2y/(\alpha+y)+\epsilon<.36$. This suffices in (7) since $b\le S/2$ and $\kappa(r)=2r$ up to $1/2$. The margin before omissions exceeds $2^{-40}n$.

In the remaining cases $y>.34$. Use units $yn$ for log heights, excesses, weights and costs, and $yn/\beta$ for lengths. The length of a row is $T=1+D$ and the common excess is 1. Let $B_0(t)$ denote the common excess before $t$ in these units, $E_j(t)$ the excess on noncommon columns of row $j$ before $t$. Set
$$
         f(t)=t-B_0(t),\qquad f(T)=D,\qquad
         W=\rho T+1=a+\rho D .
$$
Writing $h_j$ for the initial log height of row $j$ in the new units, (4) gives the height at a mesh point $t$ as
$$
 h_j+f(t)-E_j(t)+\delta_j(t),\qquad
      0\le\delta_j(t)\le \eta,\quad \eta=2^{-70}.                \tag{11}
$$
Also $h_0\le\eta$, $f(t)\ge-\eta$, and one mesh spacing is below $\eta$.

Here and below the costs and ratios in these units are main bounds. We allow additive errors of $2^{-54}$ in a cost. Unless specified, weights use exact mesh lengths. Each weight used in (7) in these units will exceed $2\cdot10^{-6}$. Thus $\epsilon$ gives the margin claimed in §2, since $.34(2\cdot10^{-6}\epsilon-2^{-54})>2^{-40}$. In particular no estimate of continuity of an excess function is needed.

If $D\le10^{-6}$, take the cut $t=.001$ rounded to the mesh. On the prefix compare rows 0 and 1 separately. The sum of charges through the terminal states is at most $D+2t$ by (11) and $h_1\le D+2\eta$. On the suffix join the last two rows ending at the minimum. Start the earlier row at $t$ and use the whole later row, splitting the intervening prefix at noncommon columns. With $v=B_0(t)$ at the actual cut the ratios are at most
$$
       \frac{D+2t}{\rho t+v}\le .7387,\qquad
       \frac{2-v}{\rho(T-t)+1-v}\le .5397 .                      \tag{12}
$$
The second is largest at $v=0$, and $D\ge-\eta$. Rounding here fits the strict numerical slack. The sum of the two values of $g$ after adding $\epsilon$ exceeds $1.391$, enough in (8) with $L=1/2$ since the column sets are disjoint.

Suppose now $10^{-6}<D<.683$. Use the mesh points $t$ at which $f(t)=\min_{[t,T]} f$, including $T$, and insert 0 if necessary. On successive cuts $s,t$ we have
$$
             -\eta\le f(t)-f(s)\le\eta,\qquad
                  f(u)\ge f(s)-\eta\quad (s\le u\le T).           \tag{13}
$$
Indeed after a suffix minimum the next one has the minimum value over the mesh starting one step later. The upward step of $f$ is at most one spacing. For an inserted 0 use $f\ge-\eta$. Negative changes between cuts are possible only for that insertion.

Use weights (5) on these intervals. Keep each interval of weight at least $.01W$ separately. Between such intervals, and before the first and after the last, accumulate consecutive intervals until weight $.01W$ is reached, then start again, retaining any nonempty remainder. This gives at most 301 consecutive parts. Every part of weight at least $.02W$ is a single original interval. For a union $I$ of parts let $v_I$ be its common excess, $z_I$ the sum of increments of $f$, and $E_j(I)$ the increments of $E_j$ there. Its weight is
$$
              W_I=a v_I+\rho z_I,\qquad
                   z_I\ge-\eta,\qquad \sum z_I=D                \tag{14}
$$
where the sum is over any partition. The same weight convention counts noncommon steps in the length, as in (5).

**Skipping a part.** A part can be traversed as one unsplit link of cost at most $E_j(I)$ up to $5\eta$ for that part. In fact (13) bounds the fall from its beginning by its noncommon excess plus $2\eta$ by (11). Apply (6), allowing for a first omitted step as in §2. Alternatively it can be split at all noncommon steps, at cost $v_I$. Thus for any selection of parts, pay $v_I$ per row on the selected parts, with noncommon steps individually split, and no more than $E_j(I^c)$ per row on the others. At adjacent selected parts merge the common pieces at their joint boundary. The number of links estimated by (6) here is at most 301 per row, so these errors and those of (11) fit the allowance. Links passed through single steps or paid by common excess need no additive allowance.

We will use the following elementary grouping fact. If some part has weight more than $.6W$, take it as one group and all the rest as the other. This first group is one interval of (13), hence its $z$ is within $\eta$ of zero. Its complement has weight at least $\rho(D-\eta)>2\cdot10^{-6}$. In all other cases, either one can split into two groups of weights in $[.4W,.6W]$, or there are three groups each of weight in $(.2W,.4W)$. Indeed, with no subset in $[.4W,.6W]$ merge pairs of groups of sum below $.4W$ until no such pair remains. Any two remaining groups sum to more than $.6W$, so at most three remain, and two or fewer cannot have total $W$. In the three-group case, to get two groups of weights in $[W/3,2W/3]$ one may just take the largest group and the rest.

### 3.1. Numerical bounds for the widths

The following lower bounds for $g(r)$ will be used on the indicated domains.
$$
\begin{array}{c|c}
 \text{lower bound}&\text{domain}\\ \hline
 1.73-1.76r &r\ge0\\
 1.29-1.125r &0\le r\le .917\\
 2.085-2.25r,\quad 2.449-3r &r\ge0\\
 1.68-1.60r,\quad1.690-1.6r &0\le r\le .977\\
 2.16-2.4r,\quad 2.169-2.4r &r\ge0\\
 2.334-2.7r &.48\le r\le1\\
 1.620-1.5r &0\le r\le .739
\end{array}                                                       \tag{15}
$$
For reproducibility one may replace the logs of $3,5,7$ by the upper bounds $1.584963,2.321929,2.807355$ and use the implied upper bounds for $6,12$, the other logs being exact. On each resulting linear segment $br+c_0$ intersected with a row's domain, check $(u-vr)(br+c_0)\le1$ for the indicated line $u-vr$ at the two ends and at $(bu-vc_0)/(2bv)$ if internal. Beyond the last node any required line is nonpositive. These rational tests also suffice by direct interpolation for (12) and §4. The log bounds follow from the first 64 terms of $\ln j=2\sum_{l\ge0}((j-1)/(j+1))^{2l+1}/(2l+1)$ with the geometric upper tail, dividing by the lower bound on $\ln 2$.

## 4. Whole rows at orders at least three

In this section compare all columns. Use the names $A,B',C,D',E$ for the physical rows $-2,-1,0,1,2$ respectively, omitting primes in the table of pairs. The denominator is $W=a+\rho D$. The following numerators bound costs when the rows in the pair are distinct.
$$
 \begin{array}{c|rrrrrrr}
 \text{pair}&AB&BC&CD&AC&AD&BD&BE\\ \hline
 \text{cost}&2&2+D&2+2D&3+D&3+2D&2+2D&2+3D\\
 \end{array}
 \qquad\qquad C_{CE}=2+4D.                                       \tag{16}
$$
The first three use consecutive joined rows and $h_j\le jD+(j+1)\eta$ for $0\le j\le3$ by (11). For $AC$ include row $B'$ as a connector with its noncommon steps individually split, at cost 1. For $AD$ use the same connector and continue from the minimum through row $C$ and the first step of $D'$ by one unsplit link of cost at most $3\eta$ by (6). For $BD,BE,CE$ use separate rows. At the join to a selected row its omitted first step can always be traversed at zero cost.

For a cyclically ordered sublist of distinct rows under the rotation by $h$, the sum of counts of consecutive pairs including the closing pair is at most $S$. Each unequal pair in one column requires an actual change on the corresponding path, and these paths use disjoint steps. We can also reverse the rotation, at the same distance.

* For $R\ge4$ and $D\ge .45$ take the triangle $ABC$.
* For $R\ge4$ and $D<.45$, write $t$ for the inverse of $h/n$ modulo $R$, reversing the rotation so $0<t/R<1/2$. If $t/R<1/3$ take $ABCDA$. Otherwise $t/R>1/3$ and $R\ge5$. Take $ADBECA$. Indeed if $v=t/R$, the positions from $A$ in this last order are $0,3v-1,v,4v-1,2v$. Equality $t/R=1/3$ would force $R=3$.
* For $R=3$ and $D\ge .16$ take the three consecutive pairs $AB,BC,CD$ since $D'$ is now $A$.

For clarity the lower bounds on $\sum g(r_i+\epsilon)$ below use only the displayed endpoint tests. On an indicated interval $[l,u]$ replace each ratio with numerator $b+dD$ by the larger of $(b+dt)/(3.709+2.709t)$ at $t=l,u$. Each ratio is monotone. Apply §3.1.
$$
\begin{array}{c|c|c}
 \text{pairs or circuit}&[l,u]&\text{strict lower bound}\\\hline
 AB,BC,AC &[.45,.683]&2.808\\
 ABCDA &[0,.45]&2.939\\
 ADBECA &[0,.25],\ [.25,.35],\ [.35,.45]&2.929,\ 2.899,\ 2.815\\
 AB,BC,CD &[.16,.20],\ [.20,.28],\ [.28,.40],\ [.40,.683]&
                       2.780,\ 2.800,\ 2.853,\ 2.925
\end{array}                                                       \tag{17}
$$
All these suffice in (8) with $L=1$.

## 5. The remaining case of order three

Use two groups of §3. Unless a part has weight more than $.6W$, choose both group weights at least $W/3$. Compare all three consecutive pairs $j,j+1$ modulo 3, separately for each group $I$, with the joined chains. The six counts together are at most $S$. By (14) and the skipping rule the numerator for a pair on one group is bounded by
$$
            2v_I+E_j(I^c)+E_{j+1}(I^c)+h_{j+2}.
$$
We have $\sum_j h_j\le 3D+6\eta$ and $\sum_j E_j([0,T))\le 3D+3\eta$ by (11). Let $w\le w'$ denote the two weights, and $z,z'$ their $f$ increments. Put $\kappa_0=2\rho/a$. In main terms the sum of the six ratios is bounded by
$$
       \frac{12}a-3\kappa_0\left(\frac z w+\frac{z'}{w'}\right)
                  +\frac{9D}w+\frac{3D}{w'} .                    \tag{18}
$$
Indeed the term from $6v_I/W_I$ is $6/a-6\rho z_I/(aW_I)$ per group. Each noncommon excess is charged on exactly one complementary group for each of two pairs and can be upper bounded using $w$.

When $w\ge W/3$, use $z+z'=D$ and place all the negative contribution at $w'$ up to the mesh errors. This gives at most
$$
            12/a+\big(27+1.5(3-3\kappa_0)\big)D/W .
$$
This is below $4.20$ since $D<.16$.

If $w<W/3$, the larger group comes from one original interval. Write $V$ for the common excess of its complement. Then in main terms $w=aV+\rho D$, $w'=a(1-V)$ and $z=D$. With $V\ge .12$ the bound (18) is at most
$$
       12/a+\frac{(9-3\kappa_0)\cdot.16}{.12a+.16\rho}
                       +\frac{3\cdot.16}{.6a}<4.30.
$$
Thus in both cases (15) gives a total of $g$ after adding $\epsilon$ of at least $6\cdot1.73-1.76(4.30+6\epsilon)>2.81$. This proves (8) with $L=1$.

For $V<.12$ we give the direct tests, using at most five of the six comparisons. On the larger group the three ratios for $j=0,1,2$ are bounded by
$$
          \frac{2(1-V)+2D}{a(1-V)},\quad
          \frac{2}{a(1-V)},\quad\frac{2+D}{a(1-V)}.
$$
For $j=0$ use $E_0+E_1+h_2\le 2D+O(\eta)$ on the full row lengths by (11). For $j=1,2$ split the skipped intervals at noncommon steps. On the smaller group take $j=0,1$ with bounds
$$
       \frac{2V+2D}{aV+\rho D},\qquad
       \frac{2V+3D}{aV+\rho D}.                                   \tag{19}
$$
Use $E_1+E_2+h_0\le 3D+O(\eta)$ on the full lengths for the second. Replace $D$ by $.16$ in the five ratios, use $V$ at the right endpoint for the first three and the left endpoint in (19), and use $\rho=2.709$ in the denominators. For $V$ in $[0,.024]$, $[.024,.04]$, $[.04,.12]$ respectively this gives sums of $g$ after adding $\epsilon$ greater than $2.796,2.801,2.82$ by §3.1, including only the first four comparisons in the first two cases. This proves (8) again.

In these estimates $O(\eta)$ for a full sum uses at most six errors of size $\eta$ in (11). One may replace the increment of an original interval by zero and the complementary increment by $D$ at a cost of at most $3\eta$ in either weight by (13). The resulting weight error in a test with fraction at most one is absorbed in the cost allowance in §3. The same convention is used in §6.

## 6. The half-turn

Use the alternating chains (9). For each group $I$ of parts put $E(I)=E_0(I)+E_1(I)$. By (11), $E([0,T))=2D+\delta$ with $0\le\delta\le2\eta$. By the skipping rule of §3 we can use
$$
            C_I=2v_I+E(I^c),\qquad
            r_I=C_I/W_I,\qquad W_I=a v_I+\rho z_I .              \tag{20}
$$
The small errors in $E([0,T))$ may be dropped in what follows. Equivalently scale all the $E(I)$ by $2D/(2D+\delta)$ at an additional cost at most $2\eta$ per comparison. In an upper bound using $z_I\ge0$, one may instead use $z_I\ge-\eta$, allowing at most $3\eta$ in the weight. In identities for the sum of weights we keep the exact increments or adjust both complementary increments together. Put
$$
               c_D=\frac{2+2D}W,\qquad d_D=\frac{2+D}W.
$$

### 6.1. Two groups of comparable weights

For two complementary groups the weighted average of the two ratios in (20) is $c_D$ since each unselected excess is charged only once. The sum of the two counts is at most $S/2$. Write $p\ge s$ for the ratios. If both groups have weight at least $W/3$ and $D\le.28$, then
$$
     p+2s\le 3c_D,\qquad c_D<.574,\qquad
                    p\le2/a+6D/W<.916.
$$
Thus (15) gives
$$
     g(p+\epsilon)+g(s+\epsilon)
          \ge1.29+2.085-1.125(3\cdot.574+3\epsilon)>1.43.
$$
If both weights are at least $.4W$, for the entire range $D\le.683$ we have
$$
                        p+1.5s\le 2.5c_D,\qquad c_D<.6055.
$$
When $p\ge.976$ this gives $s<.359$ and $g(s+\epsilon)>1.392$. Otherwise (15) gives a sum at least $1.68+2.16-1.6\cdot2.5(.6055+\epsilon)>1.417$. All these bounds exceed $25/18$ as required.

### 6.2. Three groups

Suppose $D\ge.28$ and we have a partition into three groups of weights between $.2W$ and $.4W$. Select in turn the **complement** of each group. For the three resulting weights $w_i$ as fractions of $W$, and the ratios $r_i$, (20) gives
$$
          .6\le w_i\le.8,\qquad \sum_i w_i=2,\qquad
                   \sum_i w_i r_i=2d_D<2\cdot.511.               \tag{21}
$$
Indeed common excess is used twice in the selections and $E$ only once in their complements. Interpolate the two lines with slopes $-2.25,-3$ in (15) with fractions $(.8-w_i)/.2,(w_i-.6)/.2$. The resulting line has slope $-3.75w_i$. Summing gives
$$
       \sum_i g(r_i+\epsilon)
           \ge 2\cdot2.085+2.449-3.75(2\cdot.511+2\epsilon)
           >2.785 .
$$
Each nonconstant column is counted twice, so (8) holds with $L=1$.

### 6.3. One large interval

It remains that a part $I$ has $W_I>.6W$. Use $z_I=0,z_{I^c}=D$ in main terms by (13), and let $w=W_I$, $w'=W_{I^c}$ with these replacements. Then $J=w/w'\ge1.5$ in main terms. If the comparison with $.6W$ is within $3\eta$, use the two-group test in §6.1 when $w<.6W$ after replacement. With $e=E(I)$ and $0\le e\le2D$ the ratios on $I,I^c$ are
$$
          p=\frac2a+\frac{2D-e}{w},\qquad
          s=\frac2a+\frac{e-\kappa_0 D}{w'} .                    \tag{22}
$$
Here $.48<p<.95$ by $D\le.683$ and $w\ge.6W$, and $s\le2/\rho<.7384$ since $w'\ge\rho D$. For any positive $b_1,b_2$ with $b_1/b_2\le J$, the sum $b_1p+b_2s$ is largest at $e=2D$. There $p=2/a<.5393$.

* If $J\le1.8$, then $w'\ge W/2.8$ and
$$
               s\le 2/a+2.8(2-\kappa_0)D/W<.725 .
$$
  Take $b_1=2.4,b_2=1.6$. By (15) the sum of the two $g$ values after adding $\epsilon$ is at least $2.169+1.690-2.4(.5393+\epsilon)-1.6(.725+\epsilon)>1.40$.
* If $J\ge1.8$, take $b_1=2.7,b_2=1.5$. The same sum is at least $2.334+1.620-2.7(.5393+\epsilon)-1.5(.7384+\epsilon)>1.39$.

These tests give (8) with $L=1/2$. The grouping fact in §3 now exhausts all cases. The small errors above are covered by the single allowance of $2^{-54}$ per comparison. In detail there are at most $602$ uses of the skipping bound at $5\eta$ and at most 32 further terms from (11)–(14) with coefficients bounded by 8, plus the displayed adjustments by at most $3\eta$ per weight. Their sum is less than $2^{16}\eta$.

## 7. Descent and count

In Theorem 1 use the comparison giving (10). At scale $b_0=\lfloor n/2^{30}\rfloor\ge n/2^{31}$ the log height of the point is at most $V_* b_0$, the dimension at most $D_*u$, and the log product on each permitted section at most $-2^{-20}u b_0$. The coefficient, separation and group conditions were checked in §2.2. LM Lemma 2 with $W=0$ in that lemma and threshold AJ (7) applies by (3). In the alternative apply ER Lemma 1 with dimension bound $D_*U_*$, using $u\ge1$. Both give contradictions. This proves $s(h)\le S\Rightarrow q<Q(S)$.

As in CC §1.1, $\lambda=\lceil(S+1)/k\rceil\le12$, hence $\log B=O(\log(2S))$. LM (10), (15) give $\log\log Q'\le10S/8+O(\log(2S))$. By AJ (8) the final factor gives
$$
                  \log\log\widehat Q(S)=72S/25+O(\log(2S)).
$$
For the alternative the two triple logs from PC (C) and ER (2) have leading terms $S/8$ and $9S/25$, respectively. Thus the maxima defining the functions are computable by finite search. Inverting proves (1) and the alternative.

For Theorem 2 use CS §§2–4 with $k=\lceil S/8\rceil$. Its argument for $R>B$ is unchanged. For $R\le B$ its (3) supplies (4) here after the same initial range of indices. Use (3) of this note for $D_*,U_*,c,V_*$ and use §§2–6 only through (10), without the one-point descent. Then CS (5) holds with $w=n$ and these parameters. The coefficient bound and independence test on the distinguished subspace are those in CS §4 using [Rotation scale count, (18)](rotation-scale-count.md). The same raw-sum comparison on this subspace was verified in §2.2. Applying [Flag intervals, Theorem 1](flag-intervals.md) as in CS gives, for $N=D_*U_*$ and $\theta=2^{-41}/(\lambda D_*V_*)$,
$$
    O\left(\big(N^3\theta^{-2}\log(2N/\theta)+cN^2+c^2\log(2c)\big)
                                             (2+\log B)\right)
          =2^{27S/25+O(\log(2S))}
$$
as an upper bound on the number of indices in this case. The other case contributes at most $2^{3S/8+O(\log(2S))}$ indices. This proves (2). For the density claim use $\lfloor(25/27)\log J-\sqrt{\log J}\rfloor$ as budget through index $J$, as in CS. The count is $o(J)$ and the budget eventually increases. $\square$
