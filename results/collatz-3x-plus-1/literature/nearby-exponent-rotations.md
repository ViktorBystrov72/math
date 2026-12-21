# Counting nearby rotations of an odd-step exponent word

Research note, 21 December 2026.

## 1. Statements

Use binary logarithms and write $\alpha=\log 3$ and $\beta=\alpha-1$. Let
$$
     2^{e_i}X_{i+1}=3X_i+1,\qquad i\bmod q,\qquad q>1
$$
be a positive cycle with distinct odd inputs. The $e_i$ are positive integers of unrestricted size. Since the output of each division is odd, a letter records one odd step and $e_i$ even steps with the ordinary odd branch $3X+1$, or $e_i$ steps in total with odd branch $(3X+1)/2$. All indices and shifts in this note refer to the odd inputs.

For $h\in\mathbb Z/q\mathbb Z$ put
$$
    s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\qquad
    N_q(s)=\#\{h:s(h)\le s\}.
$$
The count includes zero. For $h\ne0$ define
$$
 H_i=1+\log(X_i X_{i+h}),\qquad H_*=\min_i H_i,\qquad
 A(t)=\log\log(16t),\qquad w(t)=A(t)/t\quad(t\ge1).
$$

**Theorem 1.** For every $h\ne0$,
$$
  A(q)\log(2+q/H_*)\ \ll\ \sum_{i\bmod q}w(H_i)\ \ll\ s(h).
                                                                   \tag{1}
$$
More generally, if $r$ cyclic intervals with union $E$ cover all disagreements, then
$$
              \sum_{i\bmod q} w(H_i)\ll r+\sum_{i\in E}w(H_i).
                                                                   \tag{2}
$$
One can use the sharper local formulation in Lemma 3. In particular, when $s(h)\le C_0 A(q)$, at every pair of phases $i,i+h$ at least one state is at least $2^{c(C_0)q}$ for all sufficiently large $q$.

**Theorem 2.** There are absolute effective constants such that for every integer $s\ge1$,
$$
 \begin{aligned}
                \log(2N_q(s))&\ll 1+s/A(q),\\
    \log q\ge C s^{12}\quad&\Longrightarrow\quad N_q(s)\le4096s .
 \end{aligned}                                                       \tag{3}
$$
Thus $N_q(C_0 A(q))=O_{C_0}(1)$ at every period. For a combined lower bound, order the distances on the $q-1$ nonzero shifts with multiplicities. The $m$th smallest satisfies
$$
       s_{[m]}\gg
       \max\{A(q)\log(2m),\ \min(m,(\log q)^{1/12})\}
                         \qquad (1\le m<q).                       \tag{4}
$$
The linear bound in (3) uses an exact periodic word recovered from a sufficiently large set of nearby rotations. The periods in the resulting partial cover have a common denominator. We give a more general criterion using the least common multiple.

### Inputs and scope

We use the following companion arguments.

* [Effective exponent rotations, §3](effective-exponent-rotations.md) (ER) gives a comparison of two rows using three bases and separated powers of two.
* [Endpoint heights, (5), (18)–(19)](two-row-endpoint-heights.md) (EH) gives real costs on arbitrary links of a row. [Periodic pieces and the order of a rotation, §§1.2–1.4](periodic-covers-and-order.md) (PC) gives three bases for a partial periodic cover.
* [Large margins, Lemma 2](large-margin-rotations.md) with the threshold $\mathcal Q_0(D,U,c,V)$ from [Asymmetric jet elimination, (7)–(8)](asymmetric-jet-elimination.md) (AJ) gives the arithmetic descent. This uses intermediate results of [Sernau's edition](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src) of the work of Alpöge, Anonymous and Claude. Verification of the final AAC statement does not cover this quantitative refinement. The proofs here are written arguments.
* For the first line of (3) we also use the elementary two-logarithm estimate as applied in [Flag intervals, (25)](flag-intervals.md).

AJ Corollary 4 gives $O(s^2)$ for the count in the second line of (3) by circular spacing. Theorem 1 gives new information on the heights at a fixed shift. Its implicit constants do not improve the explicit leading constant for the minimum distance in [Partial sums of degrees, (18)](collective-flag-weights.md). Neither theorem excludes all nontrivial cycles or rules out escape.

## 2. A window starting from two small states

**Lemma 3.** Take two rows $x_i,y_i$ of $b$ steps, with the same odd-step rule as above, and $x_i\ne y_i$ for $0\le i<b$. Their endpoints may coincide. Inputs may repeat within either row. Suppose
$$
                b\ge32(1+\log(x_0y_0)).
$$
If $r$ intervals of total union length at most $b/8$ cover all disagreements in $[0,b)$, then $r\gg A(b)$.

**Proof.** Put $H=1+\log(x_0y_0)$. A row $z$ with letters $a_i$ has prefix sums $P^z_t=\sum_{i<t}a_i$. For a nonempty link $I=[a,f)$ put
$$
  d_z(I)=2^{P^z_f-P^z_a}3^{a-f}z_f-z_a
             =\sum_{i=a}^{f-1}2^{P^z_i-P^z_a}3^{a-i-1}>0,\qquad
  c_z(I)=\log\max(1,d_z(I)).
$$
Write $B(I)=\sum_{i\in I}(a_i-1)$ and $\Delta(I)=\sum_{i\in I}\log(1+1/(3z_i))$. From EH,
$$
 \log z_f-\log z_a=\beta(f-a)-B(I)+\Delta(I),\qquad
                 c_z(I)+\Delta(I)\le B(I)+\log6 .
$$
Thus on a partition of $[0,b)$ into $a_*$ links the sum of the link costs plus the terminal log state is at most
$$
                       \log z_0+\beta b+a_*\log6.                \tag{5}
$$

Merge adjacent covered intervals. Take the maximal remaining agreement pieces in $[1,b)$ outside the cover, of number $m\le r+1$ and total length at least $7b/8-1$. There is at least one intervening step between pieces. Use their endpoints and $0,b$ as times in each row, with no repetitions of a time in one row. There are at most $2m+1$ links per row, including any gaps. Put
$$
           D=4m+4,\qquad U=12^m,\qquad c=m,\qquad V=128(m+1).
$$
If $b\ge\mathcal Q_0(D,U,c,V)$ apply ER §3.1 with these $N=DU,c$, one direction $P^y_f-P^x_f$ per piece $[a,f)$, weight $f-a$ and width 12. Both prefix sums at every time are at most $2b+H\le3b$ by $3z+1\le4z$. This gives $u\le U$ separated shifts in $[0,33mb]$ and a matching in each direction with edge count $m_I$ satisfying
$$
                 \sum_I m_I |I|\ge (11/12)u(7b/8-1).             \tag{6}
$$
The weight here is only the length. We need no saving from deleting any real form.

For clarity use the two separate chains as in ER with coordinates at the indicated times $t$ and shifts $v$,
$$
        C^z_{tv}=3^{b-t}2^{P_t^z+v}z_t,\qquad
              R_t=\alpha(b-t),\qquad W^z_{tv}=P_t^z+v .
$$
At infinity take differences with successors in the same chain, keeping the terminal coordinate. Their logs are at most $R_t+W^z_{tv}$ plus the charges in (5). At 2 take coordinates with log bounds $-W^z_{tv}$. At 3 take coordinates of weight $R_t$, except on a matched pair at $f$ where we replace the second coordinate by
$$
         C^y_{fv'}-2^\xi C^x_{fv}
             =3^{b-f}2^{P^y_f+v'}(y_f-x_f),\qquad
            \xi=P_f^y-P_f^x+v'-v .
$$
Its weight is $R_a$, meaning its log at 3 is at most $-R_a$. Indeed $y_f-x_f$ is nonzero and divisible by $3^{f-a}$ by the common recurrences and $x_a\ne y_a$. This also holds for $f=b$ when a selected piece ends there. If the final states are equal, no piece can end there.

Each individual group of the replacements for one piece has values equal to a common nonzero number times separated powers of two. On each rational section through the point preserving independence of these groups separately, take a coordinate basis by increasing $R_t$ and the same indices at infinity. Every successor has a strictly smaller $R_t$. At 3 choose a basis by decreasing weight. As in ER §3.3, the excess of the selected weights at 3 over the levels selected at 2 is the integral over $z\ge0$ of the dimension of the intersection of the following two spans on the section. The first is generated by coordinates of level at most $z$ and the second by the forms at 3 of weight greater than $z$. They sum to the dual since the forms at 3 are invertible within each original level and no weight drops. The group for $I=[a,f)$ is in the intersection on $[R_f,R_a)$, and these intervals are disjoint. Hence the log product on the section is at most
$$
    u\left[H+2\beta b+(4m+2)\log6
                    -(11/12)\alpha(7b/8-1)\right].              \tag{7}
$$
The ambient dimension is at most $Du$ and the height in bits is at most $Vb$, since $\log z_t\le H+b$. In the notation of ER §3.1 we have $|\xi|\le2G$ and the required separation $>2^{16N^2}G$. All values are nonzero, including the real differences. The coefficient bounds and group hypotheses of the descent hold with scale $b$, parameter $W=0$ and these $D,U,c,V$.

If $b\ge2^{12}(m+1)$, the bracket in (7) is less than $-b/20$ by $1.5849<\alpha<1.585$. The descent now gives a contradiction. Thus
$$
         b<\max\{2^{12}(m+1),\mathcal Q_0(D,U,c,V)\},
          \qquad A(b)\ll m+1\le r+2                              \tag{8}
$$
by AJ (8). Finally $r\ge1$, since in the absence of disagreements $2^{P_b^x}\mid y_0-x_0\ne0$ although $P_b^x\ge b>H$. This absorbs the constant even for small $b$. $\square$

## 3. Summing windows with variable length

Extend the comparison at $h$ periodically to all integer times. For $t\ge1$, $w(t)$ is decreasing and $A(t)$ is increasing. At any time $j$,
$$
                    H_{j+1}\le H_j+2.                            \tag{9}
$$
This follows from $X_{j+1}\le2X_j$ in both rows. Let
$$
                   \Phi(t)=\int_1^t w(z)\,dz .
$$

Start at a phase attaining $H_*$ and construct consecutive windows until at least $q$ steps have been covered. From a start $i$ with $H_i=L$ propose a length $b=\lceil32L\rceil$. If some $H_{i+j}<L/2$ for $1\le j\le b$, stop this window at the first such $j$ and call it short. Otherwise keep the full window. The last endpoint is the first constructed endpoint at or past the required $q$ steps.

In either case every step of the window, with the end excluded, has
$$
            L/2\le H_t\le L+2b\le67L.
$$
Its sum of $w(H_t)$ is $O(A(L))$, using $H_t\ge1$ and $A(67L)\ll A(L)$. For a short window the potential decreases by at least
$$
               \int_{L/2}^{L}w(t)\,dt\ \ge\ A(L)/2.
$$
Here necessarily $L>2$. For a full window the potential increases by at most $66 A(L)$ by monotonicity of $w$. The potential at the last endpoint is at least the initial one. Consequently
$$
        \sum_{i\bmod q} w(H_i)\ll
                  \sum_{\text{full windows}} A(L).               \tag{10}
$$
This argument permits arbitrarily large one-step drops.

If $E$ is the whole circle, (2) is immediate. Otherwise repeat its maximal components on the integer line. The window construction uses $O(1)$ laps. Indeed $q\le p=\sum e_i\le2q$ by the product of the recurrences, and the positive integral denominator gives
$$
   (2^p-3^q)X_j=\sum_{k=0}^{q-1}3^{q-1-k}2^{P_{j,k}}
                          < 2^p(3/2)^q ,
$$
where $P_{j,k}=\sum_{a=0}^{k-1}e_{j+a}$. This follows by $P_{j,k}\le p-(q-k)$ and the geometric sum. Thus $\log X_j<3q$ and $b\le33(1+6q)$. Only the last window can extend beyond the required lap.

For a full window $I$ with $|I\cap E|>b/8$, its $A(L)$ is bounded by a constant times the sum of $w(H_t)$ over the covered positions in it, since $w(67L)\ge A(L)/(67L)$. For every other full window use Lemma 3 with the intervals of $E$ meeting it. Each repeated component can meet at most two of these latter windows. If it met three, it would contain the middle one in full. The number of repeated components meeting the construction is $O(r)$. Summing proves (2) by (10). Taking the disagreement set itself and using $w(t)\le2$ gives the upper bound in (1).

For the lower bound start again at $H_*$ and use (9) over one lap. The sum is at least
$$
              \frac12\int_{H_*}^{H_*+2q} w(t)\,dt .
$$
On the interval from $\max(H_*,\sqrt q)$ to $H_*+2q$ one has $A(t)\ge A(q)/2$. Its logarithmic length is $\gg\log(2+q/H_*)$ since $1\le H_*\le7q$. This proves (1).

## 4. Heights and the count by spacing

For $0<h<q$ let $d=\min(h,q-h)$. From the least state, travel $d$ steps forward to give a pair occurring in the comparison, exchanging its two states if necessary. The estimate $M_0=\min_i \log X_i\le18+16\log q$ from Flag intervals (25) gives
$$
                  H_*\le1+2M_0+d\ll d+\log q .
$$
Hence (1) implies, on every nonzero shift,
$$
                     s(h)\gg A(q)\log(2+q/d).                    \tag{11}
$$
Indeed for $d\ge\log q$ the denominators are comparable, and for $d<\log q$ the logarithm using $d+\log q$ is $\gg\log q$.

For any two different shifts counted by $N_q(s)$, their difference has distance at most $2s$ by the triangle inequality and translation invariance. If there are at least two shifts, some two have circular distance at most $q/N_q(s)$. Now (11) proves the first line of (3), and also the first bound in (4) by using the $m$ nonzero shifts and zero. This count and (11) keep the factor $A(q)$ when the lag is short by a subpower of $q$. The [bound from exceptional indices, (26)](flag-intervals.md) is stronger for lags with $q/d$ at least a fixed positive power of $q$.

## 5. A common denominator in a partial periodic cover

Use a segment of $b$ odd steps starting at $\log X_0\le b/64$. Let $m\ge1$ disjoint intervals $[a_i,f_i)$ of length at least $n_i$ cover at least $3b/4$ steps. Allow adjacent intervals. Each interval has letters periodic with period $n_i\ge1$ on its length, with $X_{a_i+n_i}\ne X_{a_i}$. Put $P_*=\sum_i n_i$. Retain those intervals on which the sum $p_i$ of the first $n_i$ letters is at most $16n_i$. Put
$$
        D_*=\operatorname{lcm}_{i\ {\rm retained}} |2^{p_i}-3^{n_i}|
$$
with value 1 on the empty set.

**Lemma 4.** At least one of the following holds.
$$
 \begin{aligned}
       b &<\mathcal Q_0(3m+2,1,1,16),\\
       34P_*+(3m+2)\log D_*&>b/8.
 \end{aligned}                                                       \tag{12}
$$

**Proof.** Suppose both fail. The number $U_*$ of steps outside retained intervals satisfies
$$
 U_*\le b/4+P_*+(2b+\log X_0)/16
                 \le (1/4+1/272+(2+1/64)/16)b < 0.38b .
$$
This is PC (3), counting complete periods on each discarded interval. In particular there is a retained interval.

Use PC §§1.3–1.4. On a retained interval the periodic rational fixed point $F_t$ at any phase has denominator dividing $|2^{p_i}-3^{n_i}|$ and $\log|F_t|<17n_i$. Write $U_t=3^{b-t}2^{P_t}$ with $P_t$ the prefix sum of the entire segment. The coordinates are $C_t=U_t X_t$ at the endpoints and the two extreme times, and $Z_{a_i}=U_{a_i}F_{a_i}$ at retained starts. Only nonzero fixed points occur, and the hypothesis at $a_i+n_i$ ensures
$$
            C_{a_i}-Z_{a_i}=C_{f_i}-U_{f_i}F_{f_i}\ne0.
$$
Use the unchanged three lists of PC §1.4. At infinity use $C_f-C_a+Z_a$ on a retained link, $C_f-C_a$ on a gap, and the initial and auxiliary coordinates. At 3 use the coordinates, and at 2 replace $C_a$ by $C_a-Z_a$ on the retained intervals. There is only one $C_t$ at a join. The increasing-prefix order of the coordinate basis at 3 and the decreasing-weight basis at 2 give on every section the same gain of at least $b-U_*$ as in PC.

Multiply every coordinate by $D_*$. This gives an integral vector and increases the log product by $d'\log D_*$ on a section of dimension $d'\le3m+2$ because $D_*$ is coprime to 6. The height is at most $16b$ by PC, since $\log D_*\le16P_*$. The log product is at most
$$
        b/64+34P_*+(3m+2)\log D_*+\beta U_*-(b-U_*)<-b/4 .
$$
Now apply the descent with no groups, $u=1$, $W=0$ and the threshold in (12). This proves Lemma 4. $\square$

For example suppose a cycle word agrees with a fixed periodic template of period $g<q$ dividing $q$ off at most $m_0\ge1$ erased arcs of total length at most $q/8$. Then
$$
              \log q\ll m_0^{12}\quad\hbox{or}\quad q/g\ll m_0.
                                                                   \tag{13}
$$
To see this, start at the minimum. It satisfies $\log X_0\le q/64$ for large $q$. This follows even without the two-logarithm bound, by the two-dimensional argument of PC §1.5 with the improved threshold of AJ. In detail, if $\log X_0>q/64$ then $1-3^q/2^p\le q\,2^{-q/64}/3\le2^{-q/128}$ for large $q$. At $(2^p,3^q)$ use the difference and second coordinate at infinity, and the coordinates at both primes. The product is the left side, and $p\le2q$. AJ Theorem 3 with fixed $\mu=2^{-9}$ would bound the height of the unique primitive normal by a constant, while its actual height in bits is $p$.

The unerased part is split into at most $m_0+1$ intervals in $[0,q)$. Discard those shorter than $g$. If $(m_0+1)g\le q/8$ we still cover at least $3q/4$. Every starting state differs from the one $g$ steps later by primitivity. All retained periods have the same sum $p_i$, since any $g$ consecutive letters of the template make a full period. Consequently $\log D_*\le16g$ even when there are many intervals. At $m\le m_0+1$, the second quantity on the left of (12) is at most $(82m+32)g$. If this exceeds $q/8$ we have $q/g\ll m_0$. Otherwise apply the first alternative of (12) and AJ (8). This gives (13), including the trivial case $(m_0+1)g>q/8$.

## 6. Recovering a periodic template

This step applies to an arbitrary word on a finite cyclic group with any alphabet. Set $B=\{h:s(h)\le s\}$, $b=|B|$. Assume $b>16s$. Consider the multiset of letters $e_{i+t}$ for $t\in B$ at a fixed $i$. For any $u\in B$, the list for $i+u$ differs from this list in at most $s$ entries when aligned by $t$. This follows from $s(u)\le s$ on the whole circle. Also
$$
                 \sum_i \#\{t\in B:e_{i+t}\ne e_i\}\le bs .      \tag{14}
$$
If at any $i$ every letter had multiplicity at most $b/2+s$, then at each of the $b$ different indices $i+u$, $u\in B$, every letter would have multiplicity at most $b/2+2s$. Their contribution to (14) would be at least $b(b/2-2s)>bs$. Hence each list has a unique majority letter of multiplicity greater than $b/2+s$. It remains a majority on translation by $u\in B$. Thus the majority word is invariant under the subgroup generated by $B$. By (14) it differs from the actual word at at most $2s$ indices.

Return to the cycle. The subgroup has order $R\ge b$ and the majority word is periodic with period $g=q/R$. Suppose $b>4096s$. Erase the at most $2s$ exceptional singletons and start at the minimum as in §5. We have $2s\le q/8$, $(2s+1)g\le q/8$, and the resulting cover has $m\le2s+1$ intervals. Moreover
$$
                    (82m+32)g\le(164s+114)g<q/8 .
$$
The first inequality of (12) is now necessary. Its right side has logarithm $O(s^{12})$ by AJ (8). Taking $C$ sufficiently large in (3) excludes this case and the bounded range for the minimum estimate. This proves the second line of (3). Applying it with $s=s_{[m]}$ or using $\log q<Cs_{[m]}^{12}$ proves the remaining term of (4). Here every nonzero shift has distance at least two. Equality of the whole words would give two distinct fixed points of the same affine return map with slope $3^q/2^p\ne1$, and a single disagreement contradicts equality of the sums. $\square$
