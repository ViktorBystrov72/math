# Cutting the common columns of a Collatz exponent word

Research note, 21 December 2026.

## 1. Uniform result

Let a positive Collatz cycle have $q>1$ distinct odd inputs, in cyclic order,
$$
       2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\ge1,\quad i\bmod q .
$$
Each exponent is an integer and each endpoint is odd, so the divisions are complete. One letter accounts for $e_i$ steps with odd branch $(3x+1)/2$ and for $e_i+1$ steps with odd branch $3x+1$, with even branch $x/2$ in either case. We use odd-step indices throughout. Put
$$
        s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\qquad 0<h<q .
$$
There is no restriction on the alphabet. All logs are binary unless indicated otherwise.

**Theorem 1.** For every shift,
$$
       s(h)\ge F(q),\qquad
       F(q)=\frac5{16}\log\log q+O(\log\log\log q)
                       \quad(q\longrightarrow\infty).            \tag{1}
$$
The integer function $F$ is specified below. An alternative using just the final effective Subspace Theorem of Alpöge, Anonymous and Claude (AAC) as arithmetic input gives a computable lower bound with leading term $(5/2)\log\log\log q$. Both bounds cover the half-turn and arbitrary orders, including all small periods. They leave open the existence of cycles with many disagreements.

We use [Effective exponent rotations](effective-exponent-rotations.md), [Periodic pieces](periodic-covers-and-order.md), [Large margins](large-margin-rotations.md) and [Asymmetric elimination](asymmetric-jet-elimination.md), abbreviated ER, PC, LM and AJ. For (1) we use the written rational height estimate AJ Theorem 3 and its inputs, including intermediate results of Sernau's project. The formal check described in AJ covers two elimination lemmas. The application here is a written argument.

The improvement over the coefficient $25/99$ in AJ comes from reducing the bound on the number of copies from $2^{99S/200+O(1)}$ to $2^{2S/5+O(1)}$ at disagreement budget $S$. Three rows suffice at orders at least three once the order is polynomially bounded. At order two one needs a choice of cuts. A link across an unselected interval can use an actual drop in log height. A final pair of comparisons may start at a different column from the minimum.

### 1.1. Integer parameters

For integer $S\ge2$ take $k=\lceil S/8\rceil$ in LM (15) and use its $B,Q'$, including the original $\mathcal Q_+$ there. Define
$$
 \begin{aligned}
   D_*&=2^{80}(S+1),& U_*&=2^{\lceil2S/5\rceil+12},\\
   c&=S+10,& V_*&=2^{140}(S+1)B,\\
   Q(S)&=2^{100} B\,Q'\mathcal Q_0(D_*,U_*,c,V_*),\\
   \widehat Q(S)&=\max_{2\le j\le S}Q(j),\\
   F(q)&=1+\max(\{1\}\cup\{S\ge2:\widehat Q(S)\le q\}).
 \end{aligned}                                                     \tag{2}
$$
Here $\mathcal Q_0$ is AJ (7). For the alternative use $B,Q'$ from PC (C) with the same $k$ and replace $\mathcal Q_0$ in (2) by $\mathcal Q(D_*U_*,c,V_*)$ of ER (2).

Distance zero would give two different fixed points of the same affine return map with slope $3^q/2^{\sum_i e_i}\ne1$. Distance one is impossible by equality of sums. This proves $s(h)\ge2$ directly. We will show $s(h)\le S\Rightarrow q<Q(S)$. The order bound in LM (15) works with any budget $S\ge s(h)$ by its proof using PC (B). Here $\lambda=\lceil (S+1)/k\rceil\le12$, so $B$ is at most polynomial in $S$ and $\log\log Q'\le 10S/8+O(\log(2S))$ by LM (10). Thus AJ (8) gives
$$
      \log\log\widehat Q(S)=16S/5+O(\log(2S)).
$$
In the alternative the two relevant triple logs for $Q'$ and the last factor of $Q(S)$ are respectively $S/8+O(\log(2S))$ and $2S/5+O(\log(2S))$ by PC (C) and ER (2). These estimates justify computation by a finite search and give both asymptotics by inversion.

## 2. Comparing rows and charging directions

Assume $s(h)\le S$ and $q\ge Q(S)$. Write $n=\gcd(h,q)$ and $R=q/n$. By LM (15), or PC (B) in the alternative, $2\le R\le B$. Put the least odd input at index zero. Write
$$
  H_i=\log X_i,\quad H=H_0+2+2\log q,\quad
  \alpha=\log 3,\quad \beta=\alpha-1,\quad
  \rho=\alpha/\beta,\quad a=1+\rho.
$$
We use $1.5849<\alpha<1.585$ and $2.709<\rho<2.710$. As in ER (16), for $0\le j-i\le q$,
$$
     H_j-H_i=\beta(j-i)-\sum_{i\le l<j}(e_l-1)+\Delta_{i,j},
        \qquad 0\le\Delta_{i,j}\le H-H_0 .                       \tag{3}
$$
The harmonic bound follows by summing $\log(1+1/(3X_l))$ over distinct positive integers. The proofs of PC (D)–(E), with the two-dimensional input of LM §5 for (1), use only $q\ge Q'$ for the bound on the minimum. In particular
$$
               (H+S+10)/n<2^{-80}                               \tag{4}
$$
since $H<q/(2^{54}B^2(S+1)^2)$, $B>2^{80}$ and $q\ge 2^{160}(S+1)^8 B^4$.

Divide the period into $R$ rows of $n$ steps from the minimum. A column is one orbit of translation by $h$. Let $m$ count the nonconstant columns. Each contributes at least two disagreements, hence $m\le S/2$. Call a constant column common. Write $yn$ for the total of $e_i-1$ on the common columns in one row. Since the first row ends at a height at least $H_0$, (3) gives $0\le y\le\beta+H/n$. If column zero is common then it has excess zero, since $X_0>1$ and $X_1\ge X_0$ imply $e_0=1$.

### 2.1. The comparison criterion

In two rows compare just the common columns in an interval of offsets. This may also be a circular interval, in which case start the rows at its left end. At a half-turn the two rows after such a rotation still have the same common columns in rotated order. Use separate rows or consecutive rows joined as in ER §3.2. The comparison weight is
$$
             W=\alpha\cdot\text{length}+\text{common excess}      \tag{5}
$$
on the chosen interval, before subtracting the at most $m$ noncommon steps from its length. The excess in (5) always counts a common letter just once. In the estimates below write $C$ for an upper bound on the real charges in the two rows per common layer, before any deletions and apart from the extra copy of the second row in a join.

Here are the precise conventions.

* Take the maximal nonempty common pieces, merging adjacent parts. If the interval has $b$ actual pairwise disagreements then there are at most $b+1$ directions. Indeed assign the same direction to all pieces within one uninterrupted agreement of the two rows. The difference of the two exponent prefix sums is constant on it, including both endpoints of a piece. Noncommon columns that agree for this pair may separate pieces in one direction.
* Charge each chosen piece its full excess in both rows, with noncommon steps between pieces taken separately for zero. Unselected parts may be split into common runs at their excess and noncommon single steps at zero. We also use unsplit links, with charge
  $$
     \max\{0,\log(2^{P_f-P_i}3^{i-f}X_f-X_i)\}
              \le H_i-\min_{i\le j\le f}H_j+2H,\qquad f>i,     \tag{6}
  $$
  where $P$ is the continuous exponent sum. Indeed each summand on the right of ER (10) has log $H_i-H_j+\Delta_{i,j}-\alpha$ by (3). There are at most $q$ summands. Each last state costs its log height.
* In joined rows use $K=2^{60}$ common layers. With continuous sums the first row ends at offset $n$, followed by offset 1 in the second row, charging the step across the join zero. In separate rows use one layer. We may omit offset zero from the pieces in both rows as in ER. If that step is common and chosen, let its excess be $J$. The upper bound on the weight then loses at most $\alpha+J$, and the real charge bound improves by $2J$, leaving a loss at most $\alpha$ in the gain for any fraction in $[0,1]$. This also works at a rotated origin with unbounded first letter. If offset zero is unselected, it can be charged zero when it was split into steps or common runs. For an unsplit initial link in the second row one can instead join the first row's endpoint directly to the link's end, with the identical charge by continuity. The separate top copy of the second row then starts at that end. In separate rows an initial unselected link may simply be omitted.
* In every join below the second row up to its endpoint has total common excess at most $yn$ and endpoint height at most $3n$. Its extra copy can use the same times as the joined copies, omitting the initial link across the join. The extra cost divided by $K$ is at most $8n/K$. This bound follows from (3) at the first two rows after the minimum, or from the endpoint at the minimum itself. In the rotated comparison the endpoint lies in the second row after the minimum, and there is no extra unsplit gap inside the second compared row.

Give each direction $i$ width $d_i\in\{1,\ldots,12\}$ and weight fraction $1-1/d_i$. If the weighted average fraction on the actual pieces is at least $r$, where $0\le r\le1$, it suffices for a contradiction that
$$
   rW-C\ge 2^{-40}n,\qquad \sum_i\log d_i\le 2S/5+12 .           \tag{7}
$$
Here the average is weighted by (5) restricted to the actual pieces after omissions. The charge bounds $C$ in (7) include the indicated common excess before the possible omission of the step at zero.

To see this apply ER (12) with $N=D_* U_*$, $c$ from (2), and use $u\le U_*$ for the number of retained translates. If the first omitted step had excess $J$, the charge improvement above compensates for its contribution to $rW$ even when the widths are assigned after omission. The net losses from lengths and the extra copy are at most $\alpha(m+1)+8n/K$. Thus the actual margin is at least $2^{-41}n$. A positive margin forces a nonempty piece list. ER (14) deletes the full charge of one copy of each matched piece. The only other changes to ER §§3.2–3.3 are the choice of charges on unsplit links and the value of $K$. In particular each new successor still has strictly smaller level, and the intervals of increased weights at 3 have disjoint interiors in all common layers.

On each rational section preserving independence of each individual difference group, the three bases of ER §3.3 therefore have log product at most $-2^{-41}u n$. There are at most $16(S+1)$ times per row, using the endpoints of noncommon steps, cuts and extreme times. Each direction has modulus at most $2q$, by the bound on the total exponent, and ER (12) puts translates in $[0,22cq]$. States have logs at most $H_0+q$, and the level from the power of three is at most $2(K+1)n$. Hence the dimension is at most $D_*u$ and the coordinate logs are at most $V_* n/2^{30}$. The coefficient and separation requirements are exactly those of ER §3. With scale $n/2^{30}$ apply LM Lemma 2 with AJ (7), or ER Lemma 1 in the alternative. The scale is sufficient by (2). This proves the criterion.

### 2.2. Width interpolation

Let $\kappa$ be the piecewise linear interpolation of
$$
              \kappa(1-1/j)=\log j,\qquad 1\le j\le12 ,
         \qquad g(r)=1/\kappa(r),\quad g(0)=+\infty .
$$
On $l$ directions one can realize average fraction at least $r$ for log cost at most $l\kappa(r)+1$. Between consecutive nodes give the larger width to the corresponding proportion of directions, rounding their number up and using the largest weights first. The weighted average is at least the unweighted one by pairwise comparison.

In the calculations below let $r_i$ be upper estimates of charge divided by weight, computed without the small additive errors specified in §4. Always use the fraction $r_i+\epsilon$ with $\epsilon=10^{-5}$. For two complementary intervals, directions in each can be counted by the number of noncommon columns there plus one. Thus if
$$
            g(r_1+\epsilon)+g(r_2+\epsilon)>5/4                 \tag{8}
$$
one of the comparisons costs at most $(4/5)m+5\le 2S/5+5$ in logs. Otherwise the two counts of noncommon columns would sum to more than $m$. Here and below the case of a zero budget is immediate. For three pairs of rows with total actual disagreement count at most $S$, the same argument uses the three counts and
$$
                    \sum_{i=1}^3 g(r_i+\epsilon)>5/2 .           \tag{9}
$$
The additive 5 covers the one additional direction and rounding. At a single comparison on all columns it suffices that $\kappa(r+\epsilon)\le4/5$.

We list the elementary estimates used in this test. For $0<r\le.835$,
$$
 \begin{aligned}
    g(r)&\ge1.732-1.66 r,\\
    g(r)&\ge1.428-1.25 r,\\
    g(r)&\ge2.334-2.7 r\qquad(r\ge.48).
 \end{aligned}                                                     \tag{10}
$$
For example replace $\log j$ in the interpolation by the respective upper bounds $0,1,1.584963,2,2.321929,2.584963,2.807355$ through $j=7$. On each resulting piece $br+c$ the desired inequality with intercept $t$ and slope $-s$ follows from $(t-sr)(br+c)\le1$. Check the two endpoints and the vertex $(bt-sc)/(2sb)$ if internal. These are rational tests. The log bounds follow from the series for $\ln j=2\sum_{l\ge0}((j-1)/(j+1))^{2l+1}/(2l+1)$ through $l=63$ with a geometric tail, divided by the corresponding lower bound on $\ln 2$. In particular (8) holds in each of the following cases, in either order:
$$
 \begin{array}{ll}
   r_1,r_2\le.834,\qquad r_1+r_2\le1.33,\\
   r_1\le.834,\qquad r_2\le.54,\\
   r_1\le2/3,\qquad r_2\le.668 .
 \end{array}                                                       \tag{11}
$$
Use the first line of (10) for the first test and the next two at the upper endpoints for the second. In the last test direct interpolation gives a sum greater than $1.259$.

## 3. Small common excess or three rows

Use the last two rows joined at their boundary and ending at the minimum. Split all noncommon steps individually. The charge apart from $H_0$ is at most $2yn$ and the weight is $(\alpha+y)n$. Thus $y\le.39$ is covered by the single comparison test. More generally the same holds for $y>0$ when $D=(\beta-y)/y\ge.48$, since
$$
                2y/(\alpha+y)=2/(\rho(1+D)+1)<.3994 .
$$
The margin in (7) follows from $\epsilon W-H>2^{-40}n$.

Assume now $y>.39$ and $R\ge3$. Use the last row, the first and the second, with their original offsets from the minimum. On each common column they all agree. On any column the number of pairwise disagreements in this triple is at most the number of transitions between unequal letters in the complete orbit under $h$. Two different letters in the triple require at least two transitions, and three require at least three. Thus (9) applies with actual pair counts. The first row ends at height at most $(\beta-y)n+H$, the second at height at most $2(\beta-y)n+2H$ by (3). Compare the last and first rows joined, the first and second joined, and the last and second separately. With an additive allowance of $3H$ per comparison, and the same weight $(\alpha+y)n$, the ratios are bounded by
$$
       r_1=\frac{\beta+y}{\alpha+y},\qquad
       r_2=r_3=\frac{2\beta}{\alpha+y}.                            \tag{12}
$$
In the first comparison the join crosses the minimum. In the third one the last row ends at the minimum, so its possibly large initial height does not enter the charge.

For $.39<y\le.414$, $r_1\le.5$ and $r_2\le.5926$. Direct interpolation gives $g(.50001)+2g(.59261)>2.508$. For $y\ge.414$ the first and third lines of (10) give a lower bound on (9) of
$$
   2\cdot1.732+2.334-
     \frac{3.32\cdot1.17+2.7(.585+y)}{1.5849+y}
                           -(3.32+2.7)\epsilon >2.505 .
$$
The fraction decreases with $y$ and $r_1>.48$. The margin follows as before. This leaves only the half-turn.

## 4. Choosing a cut at a half-turn

Here $q=2n$, $y>.39$ and $-H/(yn)\le D<.48$. Measure excesses, charges and log heights in units $yn$, and measure lengths in units $yn/\beta$. The total length of a row is now $T=1+D$ and its common excess is 1. At a mesh point $t$ let $B(t)$ be the common excess before $t$ in the new units. Define
$$
         F_0(t)=t-B(t),\qquad F_0(T)=D .
$$
For the first and second rows let $E_x(t),E_y(t)$ denote the cumulative excesses on noncommon columns and $H_x(t),H_y(t)$ the normalized log states. By (3)
$$
 \begin{aligned}
   H_x(t)&=F_0(t)-E_x(t)+\delta_x(t),\\
   H_y(t)&=D-E_x(T)+F_0(t)-E_y(t)+\delta_y(t),\\
   0&\le\delta_x(t),\delta_y(t)\le H/(yn).
 \end{aligned}                                                     \tag{13}
$$
In particular $F_0(t)\ge-H/(yn)$. All excess functions are nondecreasing.

### 4.1. Error convention and two basic charges

In this section we write the main bounds first, working at mesh points. Lengths $t$ prescribed by real numbers are rounded to a nearest mesh point. In particular $B(t)$ and $E_x(t),E_y(t)$ are always evaluated at the **actual** cut. A length in a linear expression may then be replaced by its prescribed value with error at most $\beta/(yn)$. No continuity estimate for an excess function is used. The following convention makes the errors explicit.

Let $\eta=2^{-70}$, so $H/(yn)$ and one mesh spacing are less than $\eta$ by (4). In a minimum $z$ on $[t,T]$ with $t$ prescribed as $D$, the value lies in $[-\eta,D]$ by (13) and the last point. Replace it by $\max(0,z)$ at error at most $\eta$, keeping its minimizing mesh point $u$. When $x=D-z$ and $v=B(u)$ we have $v\ge x-2\eta$. In the numerical inequalities one may replace $v$ by $\max(v,x)$ and $V=1-v$ accordingly, at error at most $2\eta$. No cut is moved by this numerical adjustment. In particular a charge $\min(D,v,E_y(u))$ can change by at most $2\eta$. We allow $2^{10}\eta$ additive error separately on each final upper charge and lower weight in these units. Indeed (6) contributes at most $2\eta$ beyond the height difference, (13) contributes at most $\eta$ per height, and each displayed linear expression below uses fewer than 32 terms with coefficients of modulus at most 4 and individual errors at most $4\eta$. Only one unsplit link per comparison is used. Inequalities between ratios below are on these main expressions. Their weight denominators are at least $10^{-4}$, as verified below. The extra fraction $\epsilon$ thus gives (7) since
$$
             y\big(10^{-4}\epsilon-2^{11}\eta\big)>2^{-40}.
$$

For a prefix $[0,t)$ compare the first and second rows separately. By (3) the charge is at most $D+2t$ up to the above errors, since the first state is minimal and $H_y(0)\le D+\eta$. On a suffix $[t,T)$ join the two rows, ending at the minimum. Start the first row at $t$, and include all of the second row. Splitting both at noncommon steps gives charge $2-B(t)$. This same charge works when selecting only a subinterval $[t,u)$ of the suffix, by leaving the rest in the chains without taking any gain from it.

If $D\le.001$, take $t=.02$. The ratios are at most
$$
              \frac{D+2t}{\rho t+B(t)}<.757,\qquad
              \frac{2-B(t)}{\rho(T-t)+1-B(t)}<.55 .
$$
The second ratio is largest at $B(t)=0$. Both weights exceed $.05$ and the first test of (11) applies.

### 4.2. First cut and a minimum on its suffix

Take $.001<D<.48$, $t=D$ and $u$ minimizing $F_0$ on $[t,T]$. Use the convention in §4.1 to write
$$
  z=F_0(u),\quad x=D-z,\quad v=B(u),\quad V=1-v,\quad v_0=B(t).
$$
In main terms $0\le x\le D$, $u=v+z$, $T-u=V+x$, $v\ge x$ and $v_0\le x$.

For the first prefix use joined rows. Continue the first row from $t$ to $T$ in a single link and stop the second at $t$. By (6) and (13) the link costs at most
$$
             F_0(t)-z+E_x(T)-E_x(t)
$$
in main terms. Add $2v_0$ for the two copies of the prefix and $D-E_x(T)+F_0(t)-E_y(t)$ for the terminal height. The sum is at most $2D+x$. Using the old suffix charge gives the pair of ratios
$$
          r_A=\frac{2D+x}{\rho D+v_0},\qquad
          r_{BC}=\frac{2-v_0}{a-v_0}\le2/a<.54 .                 \tag{14}
$$
These weights exceed $.002$. For $x\le D/4$ we have $r_A\le2.25/\rho<.831$. The same bound $.831$ holds if $x\le D/2$ and $v_0\ge1.2(x-D/4)$, since the resulting upper fraction increases on $D/4\le x\le D/2$ and $2.5/(\rho+.3)<.831$. Thus the second test of (11) applies. We may now assume $x>D/4$.

### 4.3. Cut at the minimum

Compare on $[0,u)$ and $[u,T)$. Both weights are at least $\rho D/4>.0006$. For the prefix, the link across the remaining part of the first row costs at most $E_x(T)-E_x(u)$ by minimality of $F_0(u)$ and (6). Including the terminal height $H_y(u)$ gives a total at most $2v+D+z-E_y(u)$ by (13).

For the suffix there are three options. Separate rows cost at most $2V+D$ from the heights at $T$. Joined rows cost $2V+v$ by splitting the intervening prefix of the second row at noncommon steps. Alternatively cross this prefix in one link. Its cost is at most $E_y(u)$ by (6), (13) and $F_0\ge-\eta$. Consequently, with $b=\min(D,v,E_y(u))$ use
$$
 \begin{aligned}
   W_P&=a v+\rho z,& r_P(b)&=(2v+D+z-b)/W_P,\\
   W_S&=a V+\rho x,& r_S(b)&=(2V+b)/W_S .                         \tag{15}
 \end{aligned}
$$
The two comparisons can independently choose their constructions. Always $r_P(b)\le3/a<.81$ since $D=x+z$ and $v\ge x$.

If $v\le1.45x$, then $b\le v$ gives $r_S(b)\le2/a<.54$. Suppose $v>1.45x$. When $W_P\le W_S$ the sum of the two ratios is largest at $b=0$. There $r_P(0)\le2/\rho$ by $(2+1/1.45)\rho<2a$, and $r_S(0)\le2/a$. Also $W_S\ge a/2$ implies $r_S(b)\le2/a+2D/a<.81$. The first two tests of (11) handle these cases.

For $W_P>W_S$ the sum is at most its value at $b=D$, even if this is beyond the available range. Put $c_*=1-2/a$. Then
$$
        r_P(D)=2/a-c_*z/W_P,\qquad
        r_S(D)=2/a+(z-c_* x)/W_S .                               \tag{16}
$$
If $x\ge D/2$, then $r_S(D)\le\max(2/a,2/\rho)$, so the sum is below $1.28$. Suppose $V\ge.4D$. Since $x>D/4$,
$$
         r_S(D)\le 1.8/(.4a+.25\rho)<.834.
$$
If $r_S(D)\le.788$ the sum is below $1.328$. Otherwise the inequality $2V+D>.788(aV+\rho x)$ gives $V<.51D$ and $x<.30D$ using $x>D/4$ and $V\ge.4D$, respectively. In particular
$$
  W_P/W_S\ge
    \frac{a(1-.51D)+.7\rho D}{(.51a+.30\rho)D}>2.2
$$
by $D\le.48$. Thus $2.7r_P(b)+1.25r_S(b)$ is increasing in $b$. At $D$ it is at most $2.7\cdot.54+1.25\cdot.834$. If $r_P(b)\le.54$ use (11), and otherwise the last two lines of (10) imply (8) with sum greater than $1.261$.

### 4.4. Circular cut

It remains that
$$
            D/4<x<D/2,\qquad V<.40D,\qquad
                         v_0<1.2(x-D/4).                         \tag{17}
$$
Take the circular interval $[u,T)\cup[0,z)$ and its complement $[z,u)$, rounding $z$ as a length. Here $0<z<t\le u<T$, with $z>D/2$ and $T-u\ge x$ in main terms, so the cuts are distinct where needed. Compare two consecutive rows beginning at offset $u$ of the row immediately before the minimum. The first compared piece of the circle runs across the minimum up to offset $z$ of the first row. Cross $[z,u)$ of the first row in one link. Then use the same circular interval a second time, ending at offset $z$ of the second row.

On $[z,u]$ the minimum of $F_0$ is at least $z-v_0$ in main terms. Up to $t$ this follows from $B\le v_0$, and from $t$ onwards it follows from the choice of $u$. Thus the link costs at most $F_0(z)-z+v_0+E_x(u)-E_x(z)$. Add $2(V+B(z))$ and the final height $D-E_x(T)+F_0(z)-E_y(z)$. The two terms $B(z)$ cancel with the corresponding terms of $F_0(z)$. The result is bounded by
$$
          2V+D+z+v_0=2V+2D-x+v_0\le 2V+1.8D
$$
by (17). The length $T-u+z=V+D$ gives weight at least $aV+\rho D$. On the complement compare from the original minimum using the suffix charge of §4.1, with selection restricted to $[z,u)$. Its weight is $a(1-V)-B(z)$ since $u-z=v$ in main terms. We obtain
$$
           \frac{2V+1.8D}{aV+\rho D}\le\frac{1.8}\rho<2/3,
       \qquad
           \frac{2-B(z)}{a(1-V)-B(z)}
                 \le\frac2{a(1-V)}<.668 .                       \tag{18}
$$
Indeed $1-V>1-.4\cdot.48=.808$ and $a(1-V)>2$. The weights exceed $.002$ and 1 respectively. The last test of (11) proves (8). This completes the half-turn and Theorem 1. $\square$
