# Simultaneous rises and falls on common parts of a Collatz exponent word

Research note, 21 December 2026.

## 1. A bound stable under further cuts

Consider a cycle on $q>1$ distinct positive odd integers with
$$
                 2^{e_i}X_{i+1}=3X_i+1,\qquad i\bmod q .
$$
The $e_i$ are arbitrary positive integers. A letter records an odd step with odd branch $3X+1$ followed by all $e_i$ divisions by two, or $e_i$ steps in total for the shortcut with odd branch $(3X+1)/2$. We use odd-step indices, binary logarithms, $\alpha=\log 3$, $\beta=\alpha-1$ and $H_i=\log X_i$. Fix $0<h<q$. Put
$$
       S=\#\{i:e_i\ne e_{i+h}\},\qquad A_q=\log\log q .
$$
We have $S\ge2$. Equality of words would give two different fixed points of the same affine return of slope $3^q/2^{\sum e_i}\ne1$, and one mismatch is impossible by equality of sums.

Mark all the mismatches and any further $J$ or fewer steps. Use the maximal nonempty components $I=[a,f)$ of unmarked steps in the circle. For $a\le t\le f$ write
$$
 P_{a,t}=\sum_{a\le i<t}e_i,\qquad
 D(I)=\max_{a\le t\le f}\{P_{a,t}-\alpha(t-a)\},\qquad
 \mathcal D=\sum_I D(I).
$$
Thus $\mathcal D$ counts the largest fall predicted by the multiplicative part of the map from the beginning of each component. In particular it can be much smaller than $\sum_I(P_{a,f}-|I|)$.

**Theorem 1.** There is an absolute effective $C$ such that for integers $1\le k\le S$ and $J\ge0$,
$$
 \log q\ge C (S+J+1)^{12}(S/k)^4 2^{8k}
 \quad\Longrightarrow\quad
            \mathcal D>\frac{.99\,\alpha\,k q}{4S-.99 k}
                         > .39\,q k/S .                          \tag{1}
$$
The estimate holds for every choice of the extra marks. For each component take a maximizing $t=t(I)$ and put
$$
 \begin{aligned}
  d(I)&=\min(H_a-H_t,H_{a+h}-H_{t+h}),\\
  r(I)&=\min(H_f-H_t,H_{f+h}-H_{t+h}).
 \end{aligned}
$$
Under the same hypothesis we have
$$
         \sum_I d(I)> q k/(3S),\qquad
         \sum_I r(I)> q k/(3S).                                  \tag{2}
$$
These are actual drops and rises, simultaneously in both rows, with the smaller change used at each component. The two sums use disjoint steps in the comparison.

**Corollary 2.** Increase $C$ by an absolute factor. If $J\ge S$ and the hypothesis in (1) holds, after **any** $J$ further deletions among agreements there are at least $J k/(20S)$ intervals of simultaneous fall and at least $J k/(20S)$ intervals of simultaneous rise. All the intervals can be taken pairwise disjoint in the comparison, entirely within the remaining agreement set. Each has length and total exponent at most $4q/J$, and the indicated log height change in each row is at least
$$
                              q k/(32 S J).                       \tag{3}
$$
Disjointness concerns offsets on one circle. A translated interval may overlap another original interval. Every rising interval has length at least $q k/(32 S J)$ since $X_{i+1}\le 2X_i$. A falling interval may be as short as a single large division.

In particular, if $S\le C_0 A_q$, for every fixed $0<\delta<1/12$ and all sufficiently large $q$ the conclusion holds at **every** integer scale
$$
             S\le J\le (\log q)^{1/12-\delta}
$$
with $\gg_{C_0,\delta} J$ intervals of each kind and changes $\gg_{C_0,\delta} q/J$. At each such scale one may first delete the $J$ largest common letters.

**Corollary 3.** Suppose that after at most $S$ extra deletions one has $D(I)\le K |I|^\eta$ on each remaining component for some $K\ge1$, $0\le\eta<1$. Then
$$
               S\gg\min\left\{(\log q)^{1/16},
                          (q^{1-\eta}/K)^{1/(2-\eta)}\right\}.      \tag{4}
$$
For fixed $K,\eta$ this gives $\gg(\log q)^{1/16}$. The hypothesis allows unbounded mismatch letters, unbounded deleted agreements and nearly critical mean exponents on each remaining component. It is enough that the exponent sum of **each prefix** of such a component be at most $\alpha$ times the prefix length plus $K|I|^\eta$.

### 1.1. Relation to the earlier bounds

[Partial agreement, Theorem 3 and §5](partial-agreement-arcs.md), abbreviated PA, and [Asymmetric jet elimination, (9)](asymmetric-jet-elimination.md), abbreviated AJ, give a lower bound on the sum of the common excess above one after further marks. Here a common interval may have excess close to $\beta$ times its length and contribute almost nothing to $\mathcal D$. We use the actual maximum on that interval, the saving from removing a real form on each matched piece, and a comparison with repeated laps ending independently at the same minimum. This gives (1) and the simultaneous conclusions (2)–(3). The statement concerns the letter word at any rotation order, including two. It does not exclude all cycles.

We use the arithmetic argument of AJ Theorem 3 and (7) in [Large margins, Lemma 2](large-margin-rotations.md), abbreviated LM. This requires intermediate results from [Sernau's edition of the AAC project](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src). The application is a written proof. Verification of the final AAC theorem alone does not give the refined numerical threshold used here.

## 2. A finite threshold and the actual variations

Take
$$
 \begin{aligned}
 b&=qk/S,\qquad L=2048,\qquad D=2^{16}(S+J+1),\qquad U=2^k,\\
 c&=k,\qquad V=2^{24}\lceil S/k\rceil,\qquad
 Q=2^{64}(S+J+1)^4\mathcal Q_0(D,U,c,V),
 \end{aligned}                                                      \tag{5}
$$
where $\mathcal Q_0$ is AJ (7). We prove (1) and (2) when $q\ge Q$. By AJ (8), $\log Q\ll (S+J+1)^{12}(S/k)^4 2^{8k}$. The two additional terms $c(DU)^2+c^2\log(2c)$ in that formula are absorbed since $k\le S$.

The sum $p$ of the letters on a circuit satisfies $q\le p\le2q$ by $3X+1\le4X$ and positivity. For a segment $[a,f)$ of length at most $q$, put $\Delta_{a,f}=\sum_{i=a}^{f-1}\log(1+1/(3X_i))$. Then
$$
 \begin{aligned}
     H_f-H_a&=\alpha(f-a)-P_{a,f}+\Delta_{a,f},\\
 0<p-\alpha q&=\Delta_{0,q}\le(1+\ln q)/(3\ln 2)\le2\log q .
 \end{aligned}                                                     \tag{6}
$$
The bound follows by distinctness. Also $H_i<3q$ by PA §2.1. Under (5),
$$
        (S+J+1)\log q\le 2^{-32}b,\qquad
            H_{\min}:=\min_i H_i\le 2^{-10}b .                   \tag{7}
$$
For the first use $\log q\le\sqrt q$ and $S\le S+J+1$. For the second, if it fails then
$$
          1-3^q/2^p\le q\,2^{-H_{\min}}/3\le2^{-b/2^{11}} .
$$
At the primitive point $(2^p,3^q)$ use the difference and the second coordinate at infinity and the coordinates at 2 and 3. The product before division by norms is the left side. As in PA §5.1 this supplies margin $\mu=1/(2^{20}V)$ since $p\le2q$. AJ Theorem 3 applies by (5), with zero affine form heights and with its threshold covered by AJ (7) at $u=1$, dimension two. A primitive integral normal would have binary log height at most $4^2\cdot9\log{\rm e}<288$, whereas its actual height is $p$.

For each $I$ let $t=t(I)$ as in Theorem 1. By (6) and the coincidence of the letters,
$$
 \begin{aligned}
  d(I)&=D(I)-\max(\Delta_{a,t},\Delta_{a+h,t+h}),\\
  r(I)&\ge D(I)-P_{a,f}+\alpha(f-a)\ge0 .
 \end{aligned}                                                     \tag{8}
$$
Thus $\sum_I d(I)\ge\mathcal D-4\log q$, and
$$
         \sum_I r(I)\ge
           \mathcal D-2\log q-\beta(S+J).
$$
Indeed the sum of $e_i-\alpha$ on the marked steps is at least $-\beta(S+J)$. By (7) these inequalities prove (2) from (1).

## 3. Repeating the comparison

Choose a mismatch as offset 0. Both rows now begin on a marked step. Take $x_i=X_i$ and $y_i=X_{i+h}$ with this origin and repeat the comparison for $Lq$ steps. After that time extend each row to its first minimum at or after $Lq$, using fewer than $q$ more steps in each. All marked steps are taken individually in the respective offsets. Within each copy of a circuit, take as further links the maximal intervals $I$ from §1. Use the same partition truncated in each terminal extension. Write $P_t^w$ for the sum of the first $t$ letters of row $w=x,y$.

At the indicated endpoints use the coordinates
$$
                Z^w_{tz}=3^{m-t}2^{P_t^w+z}w_t,\qquad
                       m=(L+1)q,                                \tag{9}
$$
for the translates $z$ chosen below. At infinity take each coordinate minus its successor in the same row and translate, retaining the last coordinate in each chain. The log absolute value at a link $[a,f)$ is
$$
       \alpha(m-a)+P_a^w+z+\log d_w([a,f)),\qquad
       d_w([a,f))=\sum_{j=a}^{f-1}
                     2^{P_j^w-P_a^w}3^{a-j-1}>0 .
$$
Charge zero on a marked step, where this sum is $1/3$. Charge $D(I)+\log q$ on each common interval $I$, including any terminal truncation of it. Every summand is at most $2^{D(I)}/3$ in either row and the number of summands is at most $q$. Each last coordinate costs $H_{\min}$. The total charge per translate is therefore at most
$$
                2(L+1)(\mathcal D+(S+J)\log q)+2H_{\min}.        \tag{10}
$$

### 3.1. Selecting only $k$ directions

Use the at most $S$ original cyclic agreement runs before the extra marks. The direction $P_t^y-P_t^x$ is constant throughout each such run, including the last endpoint, and repeats from lap to lap. It has modulus at most $p\le2q$. For one circuit give each original run the sum of the weights
$$
                           \alpha |I|+D(I)
$$
over all its remaining intervals. Select the $k$ largest run weights, or all positive ones if fewer. Their total is at least
$$
                  \frac{k}{S}(\alpha(q-S-J)+\mathcal D).          \tag{11}
$$
We use just these directions. Apply the box construction of PA §§2.2 and 5.2 with one width-two coordinate per selected run, zero tolerance, $N=DU$, $c=k$ and integer cells of length $2^{14}q$. In more detail, the relation box has radius 1 in at most $k$ variables. Its determinant estimate uses $a\,a!\le c\,c!\,13^c$ for $a\le k$. In PA §2.2 the same estimate with $a$ replaced by the dimension of the box serves to separate translates before the final cell truncation.

Writing $A=2^{16N^2}$ and $G_*=C_0(AC_0)^c$ with $C_0=c\,c!\,13^c$, the construction gives $1\le G\le G_*$ and $1\le u\le U$ integers $z$ in $[0,2^{14}q)$ at pairwise distances greater than $AG$. For each selected run there is a partial matching $(z,z')$ between the translates with
$$
              |\xi|=|P_f^y-P_f^x+z'-z|\le2G
$$
on every one of its intervals $I=[a,f)$. If $m_I$ is that matching's edge count, then over one lap
$$
       \sum_{I\ {\rm selected}} m_I(\alpha|I|+D(I))
          \ge (1-3/2^{14})\frac{uk}{2S}
                         (\alpha(q-S-J)+\mathcal D).             \tag{12}
$$
Indeed projection of the box preserves overlap at least $1/2$ in each direction in the mass calculation. Taking a level retains that weighted average, and the final cells lose a fraction at most $3/2^{14}$ since the edges have length at most $2q+2G\le3q$. The argument uses only the modulus of each direction, so negative and zero directions are allowed. No extra matching or weight is needed for either terminal extension.

### 3.2. The three bases

For a selected interval and matched edge in a full lap, the identity
$$
          Z^y_{f z'}-Z^y_{a z'}
                         =2^\xi (Z^x_{f z}-Z^x_{a z})             \tag{13}
$$
holds by the common increments. Delete $Z^y_{a z'}$ and its real form, substituting in the predecessor's real form. This saves the assigned upper charge $D(I)+\log q$ on the deleted index. Every interval has positive start and distinct intervals are separated by a step, including at a lap boundary. The deletions are simultaneous and preserve the remaining real form values. At 2 take the remaining coordinates as forms. Each real form equals its leading coordinate plus terms with strictly smaller level $\alpha(m-t)$.

At 3 take coordinate forms except that for each matched interval end use the replacement
$$
          Z^y_{f z'}-2^\xi Z^x_{f z}
            =3^{m-f}2^{P_f^y+z'}(y_f-x_f).                       \tag{14}
$$
This has weight $\alpha(m-a)$ in place of $\alpha(m-f)$ because $3^{f-a}\mid y_f-x_f$. Its value is nonzero by the distinct phases and primitivity. These changes are invertible at each original level.

For clarity, on any rational section preserving independence of each separate group of replacements for a fixed interval and lap, choose a basis at 2 in order of increasing level and the same indices at infinity. The lower-level property ensures a basis there as well. The two log sums together are bounded by the sum of the selected original levels plus the nonnegative charges. At 3 take a basis by decreasing weight. The difference between the selected weights and the original levels selected at 2 is the integral over real $r\ge0$ of the intersection dimension of two spans on the section. The first uses coordinates of level at most $r$ and the second uses forms at 3 of weight greater than $r$. They sum to the dual by invertibility at each level and nondecreasing changes of weight. Each group for $[a,f)$ lies in the intersection over $[\alpha(m-f),\alpha(m-a))$, and those intervals are pairwise disjoint. Thus (10), (12)–(14) bound the log of the product of the three bases by
$$
 u L\left[
  2(1+1/L)(\mathcal D+(S+J)\log q)+2H_{\min}/L
   -(1-3/2^{14})\frac{k}{2S}(\alpha(q-S-J)+\mathcal D)
                   \right].                                     \tag{15}
$$
If the first conclusion of (1) fails, then
$$
                   2\mathcal D\le
                          .495(k/S)(\alpha q+\mathcal D).
$$
Since $(1-3/2^{14})/2-.495(1+1/L)>.004$, (7) bounds the bracket in (15) by
$$
     b\left[-.004\alpha+5\cdot 2^{-32}+2^{-9}/L\right]
                              <-2^{-20}b .
$$
There are at most $2(L+1)(2(S+J)+2)$ times over the two rows, counting endpoint coordinates per translate before deletions, so the dimension is at most $Du$. The log of each coordinate is at most
$$
          (4(L+1)+2^{14}+3)q\le V b
$$
by $p\le2q$ and the state bound. The coefficient and separation requirements of LM Lemma 2 are met by (12)–(14) and the construction of the translates. Each group in (14) consists of one nonzero number multiplied by separated powers of two. Apply that lemma with the AJ (7) threshold, scale $b$ and zero tolerance, which is possible by (5). This contradicts (15) and proves Theorem 1. $\square$

## 4. Extracting short intervals and the critical-slope test

For Corollary 2 take an additional set of at most $J$ marks so that each surviving interval has exponent sum at most $4q/J$. Scan the original unmarked components in their own order. Whenever the next step would first take the total beyond $4q/J$, mark it and reset the total. Reset also at every original component boundary. Each added mark accounts for a disjoint sum larger than $4q/J$ including that step, so fewer than $J/2$ are needed by $p\le2q$. This choice handles arbitrarily large individual letters. Apply Theorem 1 with $2J$ in place of $J$, permitted by increasing $C$ by $2^{12}$. There are at most $S+2J\le3J$ final components, and both changes in (8) are at most $4q/J$. Keeping only changes at least $b/(32J)$ discards a total of at most $3b/32$ from each sum. The remaining sum in each case is larger than $b/5$, giving at least $Jk/(20S)$ such changes. The intervals $[a,t)$ and $[t,f)$ for the retained changes give (3).

For the range of $J$ in the statement, take $k=\lfloor\delta A_q/4\rfloor$. We have $k\le S$ for large $q$ by [Common columns, (1)](common-column-cuts.md). The right side of the hypothesis in (1), with the increased constant, is then at most $(\log q)^{1-12\delta+2\delta+o(1)}$. This proves the scale assertion.

Finally assume Corollary 3 and put $k=1$. If the threshold in (1) fails then $\log q\ll S^{16}$. If it holds then, by the component bound and concavity,
$$
              .39\,q/S <\mathcal D\le K(2S)^{1-\eta}q^\eta .
$$
These alternatives imply (4). $\square$
