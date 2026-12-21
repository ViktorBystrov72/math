# Excursions and two different ways to skip the same columns

Research note, 21 December 2026.

## 1. Statements and parameters

Use binary logarithms. Consider a positive Collatz cycle
$$
       2^{e_i}X_{i+1}=3X_i+1,\qquad i\bmod q,\quad q>1,
$$
where the $X_i$ are distinct positive odd integers and the $e_i$ are arbitrary positive integers. One letter records an odd step and all the following divisions by two. Its length is $e_i$ for the map with odd branch $(3x+1)/2$ and $e_i+1$ for the map with odd branch $3x+1$, using even branch $x/2$ in either map. Here $q$ counts odd inputs. Put
$$
        s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\qquad
                         s_*=\min_{0<h<q}s(h).
$$

**Theorem 1.** There is a computable integer function $F$ such that for every such cycle
$$
           s_*\ge F(q),\qquad
           F(q)=\frac7{20}\log\log q+O(\log\log\log q).
                                                                    \tag{1}
$$
With only the final effective Subspace Theorem of Alpöge, Anonymous and Claude (AAC) as arithmetic input one obtains the coefficient $14/5$ at $\log\log\log q$.

**Theorem 2.** For every integer $S\ge2$, among all cycles with $s_*\le S$ the number of distinct $\lfloor\log q\rfloor$ is at most
$$
                         2^{15S/14+O(\log(2S))}.                  \tag{2}
$$
Outside a set of dyadic indices of natural density zero one has $s_*\ge(14/15-o(1))\log\log q$.

These are necessary conditions. They leave the existence of cycles and the question of escape open. We strengthen [Partitioning the common columns at suffix minima](suffix-minimum-partitions.md), abbreviated SP, by reducing the upper bound for the logarithm of the number of translates from $9S/25+O(1)$ to $5S/14+O(1)$. The main change is at order two. A common excursion of any shape can be cut into two sets of prescribed approximate weights. We cross one set in two different ways in the two rows. Another comparison starts at the global minimum and uses a single link to the beginning of the second row. The estimates use different widths on different parts of the same comparison.

In SP (3) keep $k=\lceil S/8\rceil$, $B,Q'$ and all the other parameters except for the replacements
$$
          U_*=2^{\lceil5S/14\rceil+8192},\qquad
          c=4(S+2048).
                                                                    \tag{3}
$$
Thus with $D_*=2^{96}(S+1)$ and $V_*=2^{180}(S+1)B$ use
$$
  Q(S)=2^{130} B Q'\mathcal Q_0(D_*,U_*,c,V_*),\qquad
  F(q)=1+\max\big(\{1\}\cup\{S\ge2:\max_{2\le j\le S}Q(j)\le q\}\big).
                                                                    \tag{4}
$$
Here $B,Q'$ are from [Large margins, (15)](large-margin-rotations.md) and $\mathcal Q_0$ is from [Asymmetric elimination, (7)](asymmetric-jet-elimination.md). For the alternative use $B,Q'$ from [Periodic pieces, (C)](periodic-covers-and-order.md) and replace $\mathcal Q_0$ by $\mathcal Q(D_*U_*,c,V_*)$ from [Effective exponent rotations, (2)](effective-exponent-rotations.md). We use the same written arithmetic inputs as SP. In particular (1) uses intermediate results in [Sernau's edition of the AAC project](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src), with only the two elimination lemmas specified in Asymmetric elimination covered by the additional Lean check there. The count (2) uses the results of Evertse and Ferretti and the two-logarithm bound specified in [Common column scales](common-column-scales.md).

At small $q$ the value 2 is valid. A nonidentity period of the word would give different fixed points of a single affine return with slope $3^q/2^{\sum e_i}\ne1$. Just one disagreement is impossible by equality of sums.

## 2. Comparisons

Suppose $s(h)\le S$, $0<h<q$, and $q\ge Q(S)$. We use SP §§1–3, including (4)–(6), (9)–(11) there. Recall
$$
  n=\gcd(q,h),\quad R=q/n,\quad
  \alpha=\log3,\quad\beta=\alpha-1,\quad
  \rho=\alpha/\beta,\quad a=1+\rho,\qquad 2.7095<\rho<2.7096 .
$$
Write the cycle in $R$ successive rows of length $n$, starting row 0 at the minimum. A column is one orbit of the shift. At most $S/2$ columns are nonconstant. A common column has a single letter on this orbit. The sum of $e_i-1$ on the common columns in one row is $yn$.

### 2.1. Widths

Keep $\epsilon=10^{-5}$, the width nodes $1,2,3,4,5,6,7,8,12,16,32,64$ and the functions $\kappa,g$ from SP §2.1. Thus $\kappa(1-1/j)=\log j$ with linear interpolation, $g=1/\kappa$ up to $63/64$, and $g=0$ above that point. At zero $g=+\infty$. Use
$$
                            L_0=5S/14 .
$$
In a comparison let $b_i$ count disagreements of its pair on disjoint parts, and let $W_i$ be their weights from SP (5). Here $i$ may denote a union of several intervals. If fractions $0\le r_i\le63/64$ have
$$
           \sum_i W_i r_i\ \ge C+\epsilon\sum_i W_i,\qquad
                        \sum_i b_i\kappa(r_i)\le L_0,             \tag{5}
$$
the comparison of cost at most $C$ suffices, with small errors as detailed below. We can also use the first inequality with an absolute positive margin in place of the displayed one. In particular, for a single part of cost ratio $r$, failure implies $b/L_0>g(r+\epsilon)$ if $r+\epsilon\le63/64$. In sums a term $g=0$ needs just $b\ge0$. When counts in a list add up to at most $S$ it suffices to exceed $2.8$ in the sum of the $g$ values. At order two the corresponding target is $1.4$ for a partition.

Here are details on (5). Use SP §2.1 separately in each part. Within a part sort the directions by weight to round up the number assigned the larger of the two adjacent widths. Each new interval can add one direction. We use at most 512 intervals in any one comparison, so the extra cost in the logarithm of the product of widths is at most $2\cdot512\cdot6$. This is covered by (3). If two parts meet at a cut, separate their retained common pieces by omitting the step at the cut or an adjacent step. More generally any step containing a cut in its interior is omitted. Traverse such a step separately in both rows at zero charge. If it is common, the calculation in (5) can still include its entire common excess, or the portion assigned to a selected part, both in the weight and in the cost of each row. Indeed the true cost goes down by twice that portion and the possible matching gain lost on the excess is at most once that portion. The loss on the length is bounded by $\alpha$ per omitted step in the original units. The same argument applies to an omitted single step at the beginning of a row. There are no fictitious intermediate odd states.

Use the chains and the three lists of SP §2.2, including the alternating chains (9) at order two. In every chain the level decreases strictly along every link. Matched pieces have their second starting coordinate removed using the common increment identity, and each individual matching group gives the gain at 3 integrated over its interval of levels. The separation proof works with (3) since the number of directions is at most $S+512$. The comparison selects at most $2^{14}(S+1)$ times in one row per layer, including all extra cuts and isolated steps. We use at most $2^{12}$ extra omissions per row. These bounds leave the dimension and height checks of SP §2.2 unchanged. The only further type of link, across a join in a shortened comparison, is specified in §5.2. The extra terminal rows or unmatched layers cost at most $16n/2^{60}$ per common layer as in SP.

### 2.2. Units and notation

The test of SP §3 with the last two rows works directly if $y=0$ or $D=(\beta-y)/y\ge.70$, since $2/(a+.70\rho)+\epsilon<5/14$. Otherwise $y>.34$. Work in the units of SP (11), namely $yn$ for costs, weights and log heights, $yn/\beta$ for lengths. Write
$$
 T=1+D,\qquad f(t)=t-B_0(t),\qquad
 H_j(t)=h_j+f(t)-E_j(t)+\delta_j(t),\qquad
 W=a+\rho D.                                                      \tag{6}
$$
Here $B_0$ is cumulative common excess, $B_0(T)=1$, $E_j$ cumulative noncommon excess on row $j$, $H_j(t)$ its log height and $h_j=H_j(0)$. We have $f(T)=D$, $f\ge-\eta$, $0\le\delta_j\le\eta$, $h_0\le\eta$, $\eta=2^{-70}$ and the mesh spacing is less than $\eta$. For a set with common excess $v$ and net $f$ increment $z$ the weight is $av+\rho z$. A step in a noncommon column is charged zero when traversed separately.

For $D>10^{-6}$ use the parts defined at the suffix minima in SP (13)–(14) and its grouping rule. Each part can be skipped in row $j$ at cost at most its noncommon excess $E_j$ up to the errors in SP §3. Splitting it at the noncommon columns instead costs at most its common excess. A part of weight greater than $.6W$ is a single interval $I$ of that construction, with $|f(\sup I)-f(\inf I)|\le\eta$. All heights along this interval in the common profile satisfy $f(t)\ge f(\inf I)-\eta$.

We use the same convention on errors as SP, treating a linear number of mesh errors bounded by $2^{16}\eta$ as a cost allowance of $2^{-54}$. In §§4–6 an extra allowance $2^{-49}$ in (6) units suffices, including division by a common excess greater than $.6$ when made. All uses of $\epsilon$ in a test multiply a total weight greater than $2\cdot 10^{-6}$ in (6) units. Thus the margin before the omissions and extra layers exceeds $2^{-40}n$ in the original units, as needed for SP (10).

## 3. Cases using whole rows or suffix minima alone

The accompanying [rational checks](checks/check_excursion_cuts.py) verify the numerical inequalities here and below by the method in SP §3.1. In particular all bounds on a sum of $g$ values in this section include the addition of $\epsilon$ to each ratio.

For $R\ge4$ the whole-row tests of SP (16)–(17) already have sums greater than $2.8$. Extend the last endpoint of the triangle test $AB,BC,AC$ from $.683$ to $.70$. The same lower bound $2.808$ holds. For $R=3$ use the three pairs $AB,BC,CD$ in the same notation, where $D$ in the pair name denotes row 1. The numerators are $2,2+D,2+2D$ and the denominator is $W$. For $D\ge.20$ replace each ratio by its larger endpoint value on each of
$$
              [.20,.25],\quad[.25,.30],\quad[.30,.40],\quad[.40,.70].
$$
The sums exceed $2.807$.

For $R=3$ and $D<.20$ keep the first two pairs on all columns and split only $CD$. For $D>10^{-6}$ take two groups by the grouping rule of SP §3, using weights at least $W/3$ if there is no large interval. The cost of $CD$ on a selection $J$ is at most $2v_J+2D$, where $v_J$ is its common excess. Indeed on the unselected parts use $E_0+E_1$, and pay $h_2$ at the terminal state. By (6) even the full $E_0+E_1$ plus $h_2$ is at most $2D+3\eta$. Thus with both weights at least $W/3$ the two new ratios are bounded by $2/a+6D/W$ and $2/a+4D/W$. With the first two pairs the sum exceeds $2.89$, using the three intervals with endpoints $0,.08,.16,.20$. If the smaller weight is less than $W/3$, the larger comes from a single interval with negligible $f$ increment. Use $2/a+3D/W$ for the large interval and $2/\rho$ for its complement since $(2v+2D)/(av+\rho D)\le2/\rho$. The sum exceeds $2.87$. For $D\le10^{-6}$ use the prefix and suffix of SP (12) for $CD$ alone, adding $2D$ to the cost numerator on the suffix for the terminal $h_2$. The ratios are at most $.7387,.5397$, and the sum with the first two whole-row tests exceeds 3. The total of disagreement counts never exceeds $S$ since the three pairs account for the three transitions of each column.

For $R=2$ use the alternating chains. Suppose first that $D>10^{-6}$ and there is no part heavier than $.6W$. The previous two-group and three-group tests of SP §§6.1–6.2 apply with the following changes.

* If $D\le.31$, take two weights at least $W/3$. With ratios $r\ge s$ they satisfy $r+2s\le3c_D$, $c_D=(2+2D)/W<.576$, and $r<.949$. Up to $r=.9169$ SP (15) gives a sum at least $1.29+2.085-1.125(3\cdot.576+3\epsilon)>1.43$. Above this point we have $s<.406$ and $g(r+\epsilon)\ge1/5$, also sufficient.
* With two weights at least $.4W$ the same ratios have $r+1.5s\le2.5c_D$, $c_D<.6065$. Up to $r=.976$ the lower bound $1.69+2.169-1.6\cdot2.5(.6065+\epsilon)$ exceeds $1.43$. For $.976<r\le.983$ use $s<.361$ and $g(r+\epsilon)\ge1/6$. For $r>.983$ use $s<.356$. Both give a sum greater than $1.4$ even if the last larger ratio is unusable.
* Otherwise $D>.31$ and the three-group test on complements has $d_D=(2+D)/W<.508$. In SP (21) and the following estimate the lower bound is now $6.619-7.5(.508+\epsilon)>2.808$. The total of counts is at most $S$.

It remains to consider the large interval at order two and the small values of $D$ at that order.

## 4. Cutting out excursions

In the common profile insert, in each mesh step, first its upward movement by one mesh spacing and then its downward movement by the common excess, if any. This is a continuous piecewise linear path parametrized by the total movement, with slopes $1,-1$. A closed subinterval of this path returning to its initial level and staying at or above that level will be called an excursion. Its mass is its upward movement, equal to its downward movement. Thus it consumes equal amounts of normalized length and common excess. Paths and their intervals below use this convention even when a cut falls inside a downward movement.

**Lemma 3.** Inside an excursion of mass $v$, for any $0<b<v$, one can select at most 32 excursions with disjoint interiors and total mass in $[b(1-2^{-32}),b]$.

**Proof.** First take an excursion of integral unit steps. For an integral target $L\le v$ take an excursion, minimal under inclusion, with at least $L/2$ up-steps. If it returns to its initial level at an interior time, the two parts then have less than $L/2$ up-steps each. Otherwise removing its first and last steps leaves an excursion with less than $L/2$ up-steps. In either case its mass is at most $L$. Erase this interval and glue the two remaining parts, obtaining another excursion. Iterate on the remaining target at most 32 times, stopping at zero. Every new interval that traverses an earlier cut can be lifted by including the erased intervening excursions. Those are at or above their attachment levels, so this gives an excursion again. Intervals merged in this way count only once in the union. The unfilled target is at most $L/2^{32}$.

For a finite continuous excursion round the levels at the endpoints and all turns down to a grid of mesh $1/N$, retaining their order, and join them again by monotone segments. The new path is an excursion and its mass tends to $v$. Apply the unit-step argument after rescaling by $N$, with $L=\lfloor Nb\rfloor$. Pass to a subsequence on which all endpoints of the at most 32 intervals converge in the movement parametrization, adding empty intervals at the end if needed. The finite list of turns and slopes ensures uniform convergence after extending the shorter paths by their final value. All excursion inequalities pass to the limit, and the mass of each selected interval is half its duration. $\square$

We will omit the union $J$ of these intervals and use it a second time with different widths. In the first row traverse each omitted interval by a single link. The maximum drop there is bounded by its noncommon excess since the common profile never falls below the initial level. In the other row split at all noncommon steps and pay the common excess. At a boundary inside a step discard that step as in §2.1. Trimming the start can increase its level by at most one spacing, and trimming the end does not lower the minimum on the remaining interval. We may trim at a mesh boundary too, if needed, by separating one adjacent step. These operations require at most four isolated steps per interval including the extra separations, and cost at most two additional spacings in a drop estimate. Whenever we briefly extend a path at its ends to make an excursion, the added parts are removed again, with their masses and any increase in the initial height accounted for below.

Here is the rule combining two tests. Write $m_I,m_J,m_O$ for disagreement counts divided by $L_0$, with $I=J\cup O$ a partition. Any cut columns can be assigned to one side if isolated as in §2.1. Suppose the test of $O$ alone requires $m_O\ge1/x$, and that on all of $I$ width two on $O$ and a fraction of log cost $y_1\ge1$ on $J$ suffice for the weight inequality in (5). Failure then implies
$$
  m_O+y_1 m_J>1,\qquad
  m_I\ge \frac1{y_1}+\left(1-\frac1{y_1}\right)\frac1x.         \tag{7}
$$
This uses two separate comparisons.

## 5. A large interval for the half-turn

Suppose $R=2$, $D>10^{-6}$ and a part $I$ has weight greater than $.6 W$. Denote its complement by $P_0$, a prefix and a suffix, either possibly empty. Divide the units in (6) once more by the common excess $v$ of $I$. Thus
$$
 \begin{aligned}
      v&>.6,\qquad z=(1-v)/v,\quad d=D/v,\quad p_0=az+\rho d,\\
      e&=(E_0(P_0)+E_1(P_0))/v,\qquad u=E_0(T)/v,\\
      h&=d-u .
 \end{aligned}                                                     \tag{8}
$$
The lower bound on $v$ follows from $av\ge .6(a+\rho D)-\rho\eta$. The weights of $I,P_0$ in these units are $a,p_0$, up to the negligible increment of the single interval. In particular $p_0>2.7\cdot10^{-6}$. In this section heights, lengths and excesses after division by $v$ are used in all estimates. We keep $E_j$ for the excess in these new units inside the proof. Thus $E_0(T)=u$ in the new units. The initial heights are $0,h$, up to the errors from (6), and the sum of the noncommon excesses is $2d$ up to the same errors. Write $m_I,m_P$ for the normalized counts of $I,P_0$, so that
$$
                              m_I+m_P\le1.4 .                    \tag{9}
$$

### 5.1. Two basic tests

Let $\Delta$ be the net increment of the common profile in the suffix following $I$ and write $p_X,p_Y$ for the noncommon excesses in the two prefixes, $q_X,q_Y$ for those in the two suffixes, $X$ denoting row 0. We have $\Delta\ge0$ up to a mesh error. Row 1 ends at the minimum. Its height at the start of the suffix is therefore $q_Y-\Delta$ up to the errors. In particular $\Delta\le q_Y$ up to these errors.

The test of $I$ alone has cost at most $2+c_0$, where in main terms one may use
$$
                         c_0=\min(2z,e-p_X-\Delta).
                                                                    \tag{10}
$$
Indeed splitting the whole complement at noncommon steps costs $2z$. Alternatively traverse the prefix and suffix separately by unsplit links. Row 0 starts at the minimum, and its suffix costs at most $q_X$. In row 1 the prefix costs at most $p_Y$ and the suffix at most its initial height $q_Y-\Delta$. This proves (10). We may clip $\Delta$ to $[0,q_Y]$ at negligible cost. Thus $0\le c_0\le e$ and $p_X+\Delta\le e-c_0$.

The test of $P_0$ alone has cost $2z+2d-e$ as an upper bound, by skipping $I$. Its ratio is
$$
              s_0-\frac{e+s_0z}{p_0},\qquad s_0=2/\rho .
$$
Here and below ratios can be computed in main terms, using the allowance of §2.2. By $g(s_0+\epsilon)>.5151$ we have $m_P>.5151$. We first bound $p_0$. If $a/p_0\le1.8$ use SP (22) with the two lower lines $2.169-2.4r$ and $1.690-1.6s$ of SP (15). Here $r,s$ refer to $I,P_0$ respectively. Since $a/p_0\ge1.5$ up to the mesh errors, the largest value of $2.4r+1.6s$ occurs when all the noncommon excess is in $I$. There $r=2/a$ and
$$
                 s\le 2/a+2.8(2-2\rho/a)\frac{.70}{a+.70\rho}
                    <.7277 .
$$
The sum of the lower lines, including both $\epsilon$ terms, exceeds $1.4005$. Thus $p_0<a/1.8<2.061$. Using $g$ on the two test ratios gives
$$
       m_I\ge .8790-.736c_0,\qquad
       m_P\ge .5151+\frac{1.31 e+.965 z}{p_0}.                  \tag{11}
$$
For the first inequality the line $.8790-.736t$ bounds $g((2+t)/a+\epsilon)$ from below for $t\ge0$. For the second use $g(s_0-t+\epsilon)\ge.5151+1.31t$ for $0\le t\le s_0$ and $1.31s_0>.965$. A ratio within the mesh error of zero may be clipped to zero.

Set $Z=z/p_0$, $C=c_0/p_0$, $E=(e-c_0)/p_0$. By (9)–(11),
$$
         .965 Z+1.31 E+(1.31-.736p_0)C\le.0059,\quad C\le2Z .
                                                                    \tag{12}
$$
This gives $Z<.0108$. Use a comparison on all columns, at full cost $2+2z$. The fractions $.5$ on $I$ and $.111$ on $P_0$ have total log cost divided by $L_0$ at most $1.4-.778\cdot.5151<1$. They supply $a/2+.111p_0$. If $p_0\ge1.70$ this exceeds $2+2z+\epsilon(a+p_0)$ by $Z<.0108$. Thus $p_0<1.70$, and (12) gives $Z<.0062$. Repeating the same comparison shows $p_0<1.48$. In particular
$$
 \begin{gathered}
                 p_0<1.48,\qquad Z+E<.0062,\qquad C<.0085,\\
               z<.0092,\qquad c_0<.0126 .                      \tag{13}
 \end{gathered}
$$
Use $Z\ge C/2$ in (12) for the last bound on $C$.

### 5.2. A prefix and a link across the join

Set
$$
     A=\min(u,.2d),\qquad t=d-A=\max(h,.8d),\qquad X=Z+E .
$$
Round $t$ down to the mesh. It lies in the prefix before $I$ if $u\ge e-c_0$, since the common profile at the start of $I$ is $d-\Delta$ and $\Delta\le e-c_0$, but this criterion also requires $.2d\ge e-c_0$. The latter follows from (13) and $d/p_0=(1-aZ)/\rho>.36$. If $u<e-c_0$ we do not need a prefix test. In this case (11) already implies (15) below, since $A\le e-c_0$.

Take the first $t$ units of length in rows 0 and 1. Join row 0 of a layer at its last selected time directly to time 0 of row 1 one layer lower, using continuous binary sums, as in the second construction of SP §2.2. The level drops by the elapsed time times $\alpha$. Time 0 of row 1 is retained, taking one step of zero charge before any selected piece. Its predecessor is never removed. The final charge is the height at time $t$ of row 1. The unmatched top layer of row 1 is covered by the same extra-layer allowance. Write $w_1$ for this prefix's weight. Then
$$
        \rho t\le w_1\le p_0-\rho(A+z),\qquad
                   w_1\ge .8(1-aZ)p_0>.78p_0 .
$$

Let $m$ be the least height in row 0 from $t$ through the join. Before $I$ the height is at least $t-z-p_X$. From the start of $I$ through the join it is at least $h-\Delta$, using the suffix minimum property of $I$. For each of the selected rows pay the prefix common excess, separating all noncommon steps. By SP (6) the bridge costs the height at $t$ in row 0 minus $m$, up to the small errors. Adding the terminal height cancels the two prefix excesses in the height formula (6). Thus the total cost is at most
$$
           h+2t-m\ \le\ 2t+z+p_X+\Delta
                     \ \le\ 2t+z+e-c_0 .
$$
Here $t\ge h$ up to the rounding error. If $m_1$ is the normalized prefix count, the ratio is at most $s_0+X/.78$, giving $m_1\ge .5151-1.72 X$ by $X<.0062$.

Return to the test of $P_0$ with the alternating chains. Give the rest of $P_0$ width 8 and the prefix a fraction $s_0-Y+\epsilon$, with
$$
        Y=\frac{(7/8-s_0)\rho(A+z)+e+s_0z}{p_0}.
$$
For the weight inequality of (5), the fraction required on the prefix before adding the margin is at most
$$
       \frac78-\frac{(7/8-s_0)p_0+e+s_0z}{w_1}\le s_0-Y.
$$
The margin $\epsilon w_1$ is sufficient by $w_1>.78p_0>2\cdot10^{-6}$. By (13), $0\le Y<.046$ and the new prefix log cost is at most $1.9411-4.98Y$ on the segment from $2/3$ to $3/4$. Therefore
$$
   3 m_P\ge 1+(1.0589+4.98Y)m_1
       \ge 1+(1.0589+4.98Y)(.5151-1.72X).
                                                                    \tag{14}
$$
In particular $m_P\ge .5150+.85Y-.75X$. Since $(7/8-s_0)\rho>.3708$, this gives
$$
                m_P\ge .5150+\frac{.31A+.85c_0+.18z}{p_0}.
                                                                    \tag{15}
$$
Using (9), (11), (13) now yields $.31 A/p_0\le .006+.24C$. Thus $A/p_0<.026<.2d/p_0$, so $A=u$ and $u<.039$.

### 5.3. Two tests on the large interval

Apply Lemma 3 on $I$ with target $.27$. To make a closed excursion if necessary, prepend the rise from its minimum to its starting level and append the fall to its minimum. Both changes are of order $\eta/v$ by SP (13). After removing them again, the union $J$ obtained has common excess and length within $10^{-8}$ of $.27$, and $O=I\setminus J$ within $10^{-8}$ of $.73$. These errors are covered by the explicit rounding in the next two tests.

On $O$ alone use §4 across $J$, with the alternating chains. For the unselected $P_0$ use unsplit prefix and suffix links in row 0, splitting at noncommon columns in row 1. Thus the two costs beyond the selected pieces are at most $u$ in row 0 and $.27+z+10^{-8}$ in row 1. In row 0 the omitted excursions and the complement $P_0$ charge disjoint portions of its noncommon excess. For the other test select the entire $I$, with cost $2+c_0$ as in (10), giving $O$ width 2. Accordingly upper bounds for $x,y_1$ in (7) are
$$
 \begin{aligned}
   x &=\kappa\left(\frac{1.73001+u+z}{.72999a}+\epsilon\right),\\
   y_1&=\kappa\left(\frac{2+c_0-.5\cdot.72999a}{.26999a}
                                 +.0001\right).
 \end{aligned}                                                     \tag{16}
$$
The margin $.0001$ here is applied only to $J$, and supplies more than $\epsilon$ times the weight of $I$. Both fractions in (16) are between $1/2$ and $2/3$ by (13) and $u<.039$. On this rectangle (7) implies
$$
                    m_I\ge .8892-.22(u+z)-.56c_0 .              \tag{17}
$$
One way to verify (17) is to use $a=3.7095$ and slope $3.5098$ in (16), which only increases $x,y_1$. At $u+z=c_0=0$ the right side of (7) exceeds $.8892$. Its partial derivatives in $u+z,c_0$ have absolute values bounded by $.22,.56$, respectively, using $0\le u+z\le.0482$, $0\le c_0\le.0126$ in the two linear expressions.

Adding (15) with $A=u$ and (17) gives a sum greater than $1.402$, using (13) and $u<.039$. This contradicts (9).

## 6. Small drift at order two

For $D\le10^{-6}$ return to the original units in (6). Use the prefix of length $t=.0005$ rounded to the mesh. The test of SP (12) on this prefix has ratio at most $2.0021/\rho$. Let $I$ be its complementary suffix.

Apply Lemma 3 to the entire path with target $.27$, prepending a rise from the minimum and appending a fall to it as in §5.3. These changes have sizes at most $\eta$ and $10^{-6}+\eta$, respectively. Intersect the selected excursions with $I$ to obtain $J$, and put $O=I\setminus J$. The prefix has common excess at most $t+\eta$ by (6). Thus the weight of $J$ is at least $.26949 a$ and that of $O$ is at least $.72949a$. Indeed the excursions before trimming use at most $.27$ of each of length and excess, and trimming them loses at most the prefix contribution and the two added portions. The common excess of $O$ is at most $.730002$, because only the part of the prefix outside the excursions and the outer extensions need to be considered when bounding it from above.

For $O$ alone pay its excess twice, the prefix's common excess twice, and at most $.27$ in row 1 across $J$. In row 0 the links across $J$ cost at most the total noncommon excess $2D+2\eta$ plus $t+2\eta$ for the possible initial truncation of one excursion at the end of the prefix. This is because the common profile can rise by at most $t+\eta$ from the start of that excursion to the cut. Thus the cost is at most $1.7316$. For all of $I$ split the prefix at noncommon steps too and pay at most 2. Use (7) with
$$
   x=\kappa\left(\frac{1.7316}{.72949a}+\epsilon\right),\qquad
   y_1=\kappa\left(\frac{2-.5\cdot.72949a}{.26949a}+.0001\right).
$$
The lower bound from (7) plus $g(2.0021/\rho+\epsilon)$ for the prefix is greater than $1.401$. This contradicts the count bound and completes the comparisons.

## 7. Rates

Every case gives SP (10) with (3). The argument of SP §7 now gives the contradiction for $q\ge Q(S)$ and
$$
               \log\log\max_{2\le j\le S}Q(j)
                        =\frac{20}{7}S+O(\log(2S)).
$$
Indeed the power of $U_*$ in the log threshold is 8 and the order test still contributes at most $10S/8+O(\log(2S))$ to the double logarithm. This proves (1). For the final AAC alternative the corresponding triple logarithm has leading term $5S/14$.

For the count, use the same comparisons through SP (10) without the single-point descent, replacing (6) by the same normalization supplied by Common column scales (3), as in SP §7. The matchings, group separation and basis changes on the distinguished space in that argument are unchanged. The range bound there still holds since $c$ in (3) is linear in $S$ with an absolute constant. The count of scales for $R\le B$ uses $U_*^3$ times a polynomial in $S$ and that for $R>B$ is at most $2^{3S/8+O(\log(2S))}$. This proves (2). Taking $\lfloor(14/15)\log J-\sqrt{\log J}\rfloor$ for the budget through index $J$ gives the density assertion. $\square$
