# Variation between successive common minima in a Collatz cycle

Research note, 21 December 2026.

## 1. The comparison

Let
$$
        2^{e_i}X_{i+1}=3X_i+1,\qquad i\bmod q,\qquad q>1
$$
be a cycle of distinct positive odd integers with positive integral exponents, without an alphabet bound. Thus each letter records one odd step followed by all the divisions by two. It represents $e_i$ steps with odd branch $(3x+1)/2$, or $e_i+1$ steps with odd branch $3x+1$, in both cases with even branch $x/2$. Use odd-step indices, binary logarithms, $\alpha=\log 3$, $\beta=\alpha-1$. Fix $0<h<q$ and put
$$
       x_t=X_t,\qquad y_t=X_{t+h},\qquad
       S=\#\{t\bmod q:e_t\ne e_{t+h}\}.
$$
We have $S\ge2$. Equality of words gives two different fixed points of one affine return of slope $3^q/2^{\sum e_i}\ne1$. Equality of exponent sums excludes a single disagreement.

Mark the $S$ disagreements and any further $J$ or fewer steps. Put $M_0=S+J$. In cyclic order take the maximal nonempty intervals $I_j=[a_j,f_j)$ of unmarked steps. For either row $w=x,y$ write $P^w_{i,t}$ for the sum of the letters on $[i,t)$ in that row, using the periodic extension. On a common interval omit the superscript. Define
$$
 \begin{aligned}
 D_j &=\max_{a_j\le t\le f_j}\big(P_{a_j,t}-\alpha(t-a_j)\big),
       &t_j&=\text{a maximizing time},\\
 U_j &=D_j-P_{a_j,f_j}+\alpha |I_j|,
       &L_j&=\alpha |I_j|-U_j
             =\alpha(t_j-a_j)+P_{t_j,f_j}.
 \end{aligned}                                                     \tag{1}
$$
In particular $D_j,U_j\ge0$, $L_j\ge |I_j|$. The times $t_j$ depend only on the common letters. Over the marked gap preceding $I_j$ put
$$
 \begin{aligned}
 g_j&=a_j-f_{j-1},\qquad
       \delta_{w,j}=P^w_{f_{j-1},a_j}-\alpha g_j,\\
 C_{w,j}&=\min\{D_j,(D_j+\delta_{w,j}-U_{j-1})_+\},
                       \qquad C_w=\sum_j C_{w,j},\\
 W_j&=L_j+(C_{x,j}+C_{y,j}-D_j)_+,\qquad W=\sum_j W_j .
 \end{aligned}                                                     \tag{2}
$$
Here $b_+=\max(0,b)$, and indices preceding the first component use the previous lap. In particular the marked gap has length at least one even for a single component.

**Theorem 1.** There is an absolute effective $C$ for which the following assertions hold, simultaneously for every choice of further marks.

* For $1\le k\le S$,
$$
 \log q\ge C(M_0+1)^{12}(S/k)^4 2^{8k}
       \quad\Longrightarrow\quad
             \frac{2S}{k}(C_x+C_y)>W-.01q .                     \tag{3}
$$
* For $1\le k\le (S+1)/2$,
$$
 \log q\ge C(M_0+1)^{12}(S/k)^4 \binom{S+1}{k}^{8}
       \quad\Longrightarrow\quad
             \frac{S}{S-k+1} C_x+\frac{S}{k} C_y>W-.01q          \tag{4}
$$
and also the same inequality with $x,y$ interchanged.

**Corollary 2.** Under the hypothesis of (4) with $k=1$ we have, for each $w=x,y$,
$$
                        C_w>.40\,q/S .                           \tag{5}
$$
Under the hypothesis of (4) with $1\le k\le S/4$ we have $C_w>.20\,qk/S$. In particular, if $S\le C_0\log\log q$ with $C_0$ fixed, then for each $0<\epsilon<1/12$ and all sufficiently large $q$,
$$
       J\le(\log q)^{1/12-\epsilon}
             \quad\Longrightarrow\quad C_x,C_y\gg_{C_0,\epsilon} q .
                                                                    \tag{6}
$$
The conclusion of (6) also holds for the circular variation in each row of
$$
                    m_{w,j}=\min_{a_j\le t\le f_j}\log w_t .
$$
In particular already at $J=0$ the list of consecutive minima in each row must have total variation of order $q$ in this regime. In (5) the polynomial threshold $\log q\gg (S+J+1)^{12}S^{12}$ suffices. As an example, if after $J\le S$ additional marks the list in either row is constant up to errors at most $K q^\eta$ with fixed $K\ge1$ and $\eta<1$, then $S\gg_{K,\eta}(\log q)^{1/24}$.

[Common height excursions](common-height-excursions.md) (CE) bounds $\sum D_j$ from below, allowing arbitrarily many of its large summands to be followed by recoveries to the same level before the next fall. The cost in (2) discounts such recoveries and is also capped at $D_j$, so a drop on the marked steps alone does not pay it. The comparison uses both finite places at one interior time and, for (4), different numbers of translates for the two rows. Neither bound excludes the existence of all cycles.

Our inputs are [Effective exponent rotations, §3.1](effective-exponent-rotations.md) (ER), [Partial agreement arcs, §2.2](partial-agreement-arcs.md) (PA), and [Large margins, Lemma 2](large-margin-rotations.md) (LM) with the threshold $\mathcal Q_0$ of [Asymmetric elimination, (7)–(8)](asymmetric-jet-elimination.md) (AJ). The last input uses intermediate results of [Sernau's edition of the AAC project](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src). The proof here is written. The partial Lean check in AJ does not establish this application.

## 2. Preliminary bounds

For (3) take $U=2^{k+1}$ and for (4) take $U=\binom{S+1}{k}$. In both cases put
$$
 \begin{aligned}
 b&=qk/S,\qquad D=2^{16}(M_0+1),\qquad c=S,\qquad
                  V=2^{24}\lceil S/k\rceil,\\
 N&=DU,\qquad Q=2^{100}(M_0+1)^4\mathcal Q_0(D,U,c,V).
 \end{aligned}                                                     \tag{7}
$$
We prove the conclusions for $q\ge Q$. This suffices by AJ (8), since the two additional terms $cN^2+c^2\log(2c)$ are absorbed by $D^{12}U^8 V^4$. In particular $M_0<q$ and the component list is nonempty.

On an interval of at most one lap we have
$$
 \begin{aligned}
   H^w_t-H^w_i &=\alpha(t-i)-P^w_{i,t}+\Delta^w_{i,t},
       & H^w_i&=\log w_i,\\
   \Delta^w_{i,t}&=\sum_{i\le l<t}\log(1+1/(3w_l))\in [0,2\log q].
 \end{aligned}                                                     \tag{8}
$$
Use the recurrence and the sum of reciprocals of distinct positive integers. The total exponent $p$ satisfies $p\le2q$ and $0<p-\alpha q\le2\log q$. Also $H_i^w<3q$ by PA §2.1. We will use
$$
      (M_0+1)\log q\le2^{-40} b,\qquad
      H_{\min}=\min_i\log X_i\le2^{-10} b .                      \tag{9}
$$
For the first use (7) and $\log q\le\sqrt q$. For the second the proof of CE (7) works directly with (7) here. If $H_{\min}>2^{-10}b$, then $1-3^q/2^p\le q\,2^{-H_{\min}}/3\le2^{-b/2^{11}}$. At the primitive point $(2^p,3^q)$ take the difference and the second coordinate at infinity, and both coordinates at each finite place. Their product of absolute values is $1-3^q/2^p$. Since $p\le2q$, the margin $\mu=1/(2^{20}V)$ suffices in AJ Theorem 3. Its threshold is covered by (7) at dimension two and one copy. This would bound the binary height of the primitive normal by $4^2\cdot9\log{\rm e}<288$, although it is $p$.

We have
$$
 \begin{aligned}
  0\le C_w\le \sum_j D_j&\le p-q\le\beta q+2\log q,\\
                 q-M_0 &\le W\le \alpha q+\sum_j D_j<3q .
 \end{aligned}                                                     \tag{10}
$$
Indeed $D_j$ is at most the common excess above one on the interval. Also $C_{w,j}\le D_j$, and $|I_j|\le L_j\le\alpha |I_j|$.

By (1), (2), (8) we have
$$
 \begin{aligned}
 D_j+\delta_{w,j}-U_{j-1}
    &=H^w_{t_{j-1}}-H^w_{t_j}+\Delta^w_{t_{j-1},t_j},\\
            0\le H^w_{t_j}-m_{w,j}&\le2\log q .
 \end{aligned}                                                     \tag{11}
$$
For the second bound, the predicted height at the chosen time is lowest and all the corrections are between zero and $2\log q$. Thus $C_w\le\sum_j(m_{w,j-1}-m_{w,j})_++O((M_0+1)\log q)$. The first sum is half the circular variation. Both row minima may occur at different times. In each row some $t_j$ has height at most $H_{\min}+\beta M_0+4\log q$: from a minimum on a marked gap one may move to the next common interval in at most $M_0$ steps, and then use (11).

## 3. Two sets of translates

Choose a mismatch as offset zero, so $1\le a_j<f_j\le q$ on the first lap. Use the prefix sums $P_t^w=P^w_{-q,t}$, beginning one lap before zero. Then $P_t^y-P_t^x$ repeats every lap. It is constant through each of the at most $S$ original agreement runs before extra marks, including both endpoints. List these directions as $d_1,\ldots,d_S$, filling with zeros if necessary, and write $i(j)$ for the direction index of $I_j$. We have $|d_i|\le p$ by the periodicity and the common total $p$. Put $w_i=\sum_{i(j)=i} W_j$.

Suppose the appropriate conclusion (3) or (4) fails, with the displayed order of rows. We claim that there are two finite sets of translates $\mathcal X,\mathcal Y\subset [0,2^{14}q)\cap\mathbb Z$ with $1\le u=|\mathcal X|+|\mathcal Y|\le U$, and a partial matching from $\mathcal X$ to $\mathcal Y$ for each $i$, of size $m_i'$, such that
$$
 (1+1/L)(|\mathcal X|C_x+|\mathcal Y|C_y)
          -\sum_i m'_i w_i < -2^{-10}u b,\qquad L=2048 .        \tag{12}
$$
For $A=2^{16N^2}$ and $G_*$ of LM (9), some $1\le G\le G_*$ works simultaneously. Distinct translates in the same set are separated by more than $AG$, and every edge $(z,z')$ in direction $i$ satisfies
$$
                        |\xi|=|d_i+z'-z|\le 2G .                 \tag{13}
$$

### 3.1. Before projection

Use subsets of $\{1,\ldots,S\}$, valued at $-\sum_{i\in B}d_i$ for subset $B$. Edges of color $i$ go from $B$ to $B\cup\{i\}$ when $i\notin B$. Write $X_0,Y_0$ for the initial cardinalities and $n_i$ for the edge counts.

For (3), take in both roles all the subsets of the $k$ indices of largest weight. Here $X_0=Y_0=2^k$, and $n_i=2^{k-1}$ on these indices, zero otherwise. Set $a_0=2^{k-1}k/S$. For (4), take all subsets of sizes $k-1$ and $k$ respectively. Here
$$
        a_0=\binom{S-1}{k-1},\qquad n_i=a_0,\qquad
        X_0=\frac{S}{S-k+1}a_0,\quad Y_0=\frac{S}{k}a_0 .
$$
In either case,
$$
 \begin{aligned}
  X_0+Y_0&=U\le4a_0 S/k,\qquad \sum_i n_i w_i\ge a_0 W,\\
                  X_0 C_x+Y_0 C_y&\le a_0(W-.01q).
 \end{aligned}                                                     \tag{14}
$$
This uses the failure assumed above, and in (3) the average of the $k$ largest weights.

### 3.2. Projection and truncation

Apply the separation step of ER (12) to the list $d_i$ with $c=S$, both roles using the same classes. In detail, among integer vectors in $[-12,12]^S$ take the rational spans at successive bounds $(AC_*)^j$ on the absolute scalar product, where $C_*=c\,c!\,13^c$. Two consecutive spans agree for some $0\le j\le S$. Cramer's rule on a basis from the first span gives the dichotomy at $G=C_*(AC_*)^j$: the absolute scalar product is at most $G$ or greater than $AG$. The classes of subset values at distance at most $G$ are therefore disjoint and separated. Represent each by one of its values, retaining separate masses in the two roles, equal to the number of preimages. The induced edges in one color give a partial matching of classes, since translation preserves distances in both directions. Use of the representatives gives (13).

At level $t>0$ keep classes of mass at least $t$ in their respective roles and use edges with both ends present. Integrating over $t$ gives $X_0,Y_0$ for the two sizes, and at least $n_i$ edges for each color, since each matched pair of classes contributes the minimum of its masses. Now take a uniformly translated partition of the integers into cells of length $2^{14}q$. Each edge lies inside one cell with probability at least $1-3/2^{14}$ by (13), as $2G\le q$ by (7). Sum the expression on the left of (12) over individual cells using just internal edges, average over offsets and integrate over $t$. By (10), (14) it is at most
$$
    a_0\big((1+1/L)(W-.01q)-(1-3/2^{14})W\big)<-.007a_0 q .
$$
The integral of total vertex counts is $U\le4a_0 S/k$. Thus (12) holds somewhere with $u>0$, since $4\cdot2^{-10}<.007$. Subtract the smallest retained value in that cell from both sets. This proves the claim.

## 4. Real links and a saving for each edge

Use $L$ full repetitions of the components, with edges repeated from lap to lap. Begin each row at $t_0=t_m-q$ for $m$ components per lap. End after the $L$ full laps by extending the list as far as a time $t_j$ in the next lap with the height bound after (11), chosen separately in the two rows. One may use the last time already reached if it qualifies. The principal times in each row are these consecutive $t_j$'s in full cyclic order. Each incoming link $t_{j-1}\to t_j$ has two possible constructions in each translate. All times lie in $[-q,(L+1)q]$.

First recall that a real link $i\to t$, $i<t$, in row $w$ can be charged the logarithm, truncated below at zero, of the positive number
$$
    2^{P_t^w-P_i^w}3^{i-t} w_t-w_i
                 =\sum_{l=i}^{t-1}2^{P_l^w-P_i^w}3^{i-l-1}.
                                                                    \tag{15}
$$
For a single step charge zero. All links here have length at most $q$.

* For the split construction, go from $t_{j-1}$ to $f_{j-1}$, take the marked steps one at a time, and go from $a_j$ to $t_j$. Omit links of length zero. The first portion costs at most $\log q$ since its predicted height never goes below its initial level. The last costs at most $D_j+\log q$ by (1), (15).
* An unsplit link costs at most $(D_j+\delta_{w,j}-U_{j-1})_++\beta g_j+\log q$. Indeed the cumulative exponent minus $\alpha$ times elapsed length is at most zero on the first portion. On the gap it is at most its value at the end of the gap plus $\beta g_j$ since a step reduces it by at most $\beta$. On the last portion it is at most $D_j+\delta_{w,j}-U_{j-1}$, also an upper bound at the end of the gap.

Thus for each link we may pay $C_{w,j}$ up to overhead $2\log q+\beta g_j$. On an edge at $I_j$ in a full lap use these choices unless $C_{x,j}+C_{y,j}>D_j$. In that case split both incoming links. Then $D_j>0$ and $t_j>a_j$. Delete one of the two final portions $a_j\to t_j$ as described below. The remaining total charge apart from overheads is $D_j$. The saving relative to $C_{x,j}+C_{y,j}$ is exactly $(C_{x,j}+C_{y,j}-D_j)_+$. Since the edges are a matching, the choices are compatible. Use no edges on the terminal extensions.

Put $n=(L+1)q$. For every time of each chain and every translate in the corresponding set, use the integral coordinate
$$
         Z^w_{tz}=3^{n-t}2^{P_t^w+z}w_t,\qquad
         R_t=\alpha(n-t),\qquad B^w_{tz}=P_t^w+z.                 \tag{16}
$$
Only the times used by that particular chain are included. At infinity take each coordinate minus its successor and keep the last unchanged, charging the log of its state. By (15) the log value is bounded by $R_t+B^w_{tz}$ plus the charge. All these values are nonzero. For an edge $(z,z')$ with the specified saving,
$$
       Z^y_{t_j z'}-Z^y_{a_j z'}
                    =2^\xi(Z^x_{t_j z}-Z^x_{a_j z})
$$
by the common increments. Delete $Z^y_{a_j z'}$ and its real form, substituting this identity in its predecessor form. This keeps the other real values unchanged. No new substitution is needed since the gap is nonempty and all saved portions are inside different common intervals or disjoint pairs of chains. Every other term of a real form has level strictly smaller than that of its leading coordinate. There are at most four terms and the coefficients after this operation have a common denominator and numerators of modulus at most $2^{2G+1}$ including the denominator.

## 5. Prefix and suffix gains at a single time

On an edge of $I_j$ on any full lap, use the difference
$$
     r=Z^y_{t_j z'}-2^\xi Z^x_{t_j z}
              =3^{n-t_j}2^{P^y_{t_j}+z'}(y_{t_j}-x_{t_j}).       \tag{17}
$$
The notation includes translation of the times by that lap. This is nonzero by distinctness. The common recurrence backwards from $f_j$ supplies a factor $2^{P_{t_j,f_j}}$ in the state difference, and the common prefix supplies a factor $3^{t_j-a_j}$. Indeed
$$
       2^{P_{t_j,f_j}}(y_{f_j}-x_{f_j})
                   =3^{f_j-t_j}(y_{t_j}-x_{t_j}),
$$
and one uses the analogous identity starting from $a_j$. These cover both $t_j=a_j$ and $t_j=f_j$. The forms (17) for a fixed interval and lap constitute one group in LM. Their values differ by separated powers of two using the exponents $z'$.

On a rational section through the point preserving independence of each group separately, take the following bases.

* At 2 use the list of all remaining coordinates and (17). In order of increasing $R_t$, first take a maximal independent addition from (17) at that level, then complete at the level with coordinates. Call the number of selected differences there $d_j'$ and put $b_j'=m'_{i(j)}$ for the size of the group, using the direction counts from (12). When referring to a particular lap, $d_j'$ may depend on that lap.
* For each level replace the chosen differences by one supporting coordinate each so as to retain a basis modulo the earlier levels. Existence follows by expanding their nonzero exterior product with the other chosen rows in this quotient. At infinity take the real forms with these leading coordinates. They give a basis since all additional terms have strictly smaller level. The log product at the two places is bounded by the sum of original levels in this selection plus the total real charges, minus $d_j'P_{t_j,f_j}$ per group, with an additional error at most $2G$ per selected difference. In fact (17) costs at most $-B^y_{t_j z'}-P_{t_j,f_j}$ at 2, and the two possible $B$ values differ by $\xi$.
* At 3 start with the coordinates and on each edge replace the second coordinate at $t_j$ by (17). This is an invertible change inside its original level. Keep the original weights $R_t$ of the other coordinates and use $R_{a_j}$ for (17). Choose a basis greedily by decreasing weight.

For completeness, let $A_v$ be the span on the section of the coordinates of original level at most $v$, and $B_v$ the span of the forms at 3 of weight greater than $v$. Their sum is the entire dual because the changes preserve each original level before weights increase. The difference between the weight sum at 3 and the level sum used at infinity is therefore the integral of $\dim(A_v\cap B_v)$ over $v\ge0$. This follows by integrating the counts above $v$ in the two greedy selections. At the time of each group, we have two lower bounds.
$$
 \begin{array}{ll}
 [R_{t_j},R_{a_j}) & \dim(A_v\cap B_v)\ge b_j',\\
 [R_{f_j},R_{t_j}) & \dim(A_v\cap B_v)\ge b_j'-d_j' .
 \end{array}                                                       \tag{18}
$$
In the first interval the full group is in the intersection. For the second, the kernel of its projection modulo all strictly lower original levels has dimension $b_j'-d_j'$. There are **no times strictly between $t_j$ and $f_j$ in any chain**. Hence all those lower levels are at most $R_{f_j}$, so this kernel is in $A_v$ as well as in $B_v$. This is where both the precise position of the cut and the common time order are used. All the intervals in (18) have disjoint interiors over the groups and laps.

Since $P_{t_j,f_j}\le\alpha(f_j-t_j)$ by (1), the combined gain at the two finite places per group is at least
$$
 b_j'\alpha(t_j-a_j)+(b_j'-d_j')\alpha(f_j-t_j)
                    +d_j' P_{t_j,f_j}\ \ge\ b_j' L_j .           \tag{19}
$$
No independence across groups is needed.

## 6. Completing the proof

There are at most $D u$ coordinates since every chain has at most $1+(L+1)(3M_0+1)$ times. Their logarithms are at most $(4(L+2)+2^{14}+3)q\le V b$ by (16), $p\le2q$ and the state bound. All form values in the three lists are nonzero, and all coefficient, height and separation requirements of LM Lemma 2 are met by (7), (13), (16) and (17).

On every section as above the binary logarithm of the product is bounded by
$$
 \begin{aligned}
 &uL\left[
 (1+1/L)\frac{|\mathcal X| C_x+|\mathcal Y| C_y}{u}
                  -\frac1u \sum_i m_i' w_i \right] \\
 &\qquad+u(L+1)(2M_0\log q+\beta M_0)
       +u(H_{\min}+\beta M_0+4\log q)+2GN .
 \end{aligned}                                                     \tag{20}
$$
Indeed the saving of §4 added to (19) gives $W_j$ on every edge, and at most a further full lap covers the terminal extensions. The first line is less than $-2^{-10}u L b$ by (12). By (7), (9) and the prefactor of AJ (7), $2GN\le 2^{-32}b$ and the second line is less than $2^{-8}u b$. Thus the total is below $-2^{-20}u b$. This contradicts LM Lemma 2 with its tolerance parameter zero, the sets of translates counted together as $u$ and the threshold AJ (7). This proves Theorem 1.

For Corollary 2, (9)–(10) give $W-.01 q>.989 q$ and $C_w<.586q$. At $k=1$ subtract the cost of the other row in (4). At $k\le S/4$ its coefficient is at most $4/3$, and $.989-(4/3)\cdot.586>.20$. This proves the first two bounds. For (6), $S\to\infty$ by [Common columns, (1)](common-column-cuts.md). Choose a small fixed $\theta\in(0,1/4)$ with $8C_0\theta\log(4{\rm e}/\theta)<6\epsilon$. Put $k=\lfloor\theta S\rfloor$. By $\binom{S+1}{k}\le({\rm e}(S+1)/k)^k$ the right side in the hypothesis of (4) is at most $(\log q)^{1-12\epsilon+6\epsilon+o(1)}$. This proves (6), and (11) gives the variation assertion. Finally in the example following (6), either $\log q\ll S^{24}$ or by (5) and (11) we have $q/S\ll S(Kq^\eta+\log q)$. Both imply the claimed bound. $\square$
