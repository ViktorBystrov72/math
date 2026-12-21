# Periodic pieces and the order of a rotation of a Collatz exponent word

Research note, 20 December 2026. This is a companion to [An effective lower bound for every rotation of a Collatz exponent word](effective-exponent-rotations.md). All arguments needed here are included. The only external arithmetic input is the rational effective Subspace Theorem of Alpöge, Anonymous and Claude, specified in the appendix. This application has not been formalized.

## 1. Results

Consider successive positive odd integers satisfying
$$
                  2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1}.
$$
The odd endpoint ensures full division by two. A letter takes $e_i$ steps with odd branch $(3x+1)/2$ and $e_i+1$ steps with odd branch $3x+1$, in both cases with even branch $x/2$. We measure lengths, periods and shifts in odd steps. Logarithms are binary except $\ln$. Write $\alpha=\log 3$, $\beta=\alpha-1$. We use $1.5849<\alpha<1.585$ by $3^{10000}>2^{15849}$ and $3^{200}<2^{317}$.

**Theorem 1 (partial cover by periodic pieces).** Consider a segment of $b$ steps with $\log X_0\le b/64$. Let $m\ge1$ disjoint intervals $[a_i,f_i)\subseteq[0,b)$ cover at least $3b/4$ of its steps. Allow adjacent intervals. On each interval assume the exponent word has period $n_i\ge1$, with $f_i-a_i\ge n_i$ and $X_{a_i+n_i}\ne X_{a_i}$. The last copy may be partial. Then
$$
          b<Q_{\rm per}(m)\qquad\text{or}\qquad
          b<2^{12}(m+1)\sum_i n_i,\qquad
          \log\log Q_{\rm per}(m)=O(m\log(2m)).                  \tag{1}
$$
The explicit threshold is in §1.1. The cost of each generating word in the second bound is its number of odd steps, even if its division total is much larger. The remaining quarter of the segment can be arbitrary.

Now assume a primitive cycle of $q>1$ distinct positive odd inputs, with indices taken modulo $q$. For $0<h<q$ put
$$
       s=s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\quad
       g=\gcd(q,h),\quad R=q/g,\quad n_0=\min(h,q-h).
$$
Here $R$ is the order of the rotation. We have $s\ge2$. Distance zero would give two distinct fixed points of the same affine map of slope $3^q/2^{\sum e_i}\ne1$. One disagreement is impossible by equality of the letter sums.

**Theorem 2 (order and lag).** Uniformly for every shift, with effective constants,
$$
 \begin{aligned}
    \min\{\log R,\log\log q\}&\ll s\log(2s),\\
    \min\{\log R,(\log\log q)^{1/(1+\epsilon)}\}&\ll_\epsilon s
                                       \qquad(\epsilon>0).
 \end{aligned}                                                     \tag{A}
$$
In particular, for $R\ge\log q$ we have $s\gg\log\log q/\log\log\log q$ for all sufficiently large $q$. For $\log R\le(\log\log q)^{1-\delta}$ with fixed $0<\delta<1$ we have $s\gg_\delta\log R$. There is also a bound in terms of the shorter lag, valid for all sufficiently large $q$,
$$
       s\gg\min\{\sqrt{q/n_0},\ \log\log q/\log\log\log q\}.       \tag{2}
$$
There is no upper bound on the alphabet and no exceptional set of scales.

More precisely, for integers $S\ge s$ and $1\le k\le S$ take $\lambda=\lceil(S+1)/k\rceil$. We will prove the following alternative with explicit parameters,
$$
 \begin{aligned}
      R&\le B\quad\text{or}\quad q<Q',\\
      \log B&=O(\lambda\log(2S)),\\
      \log\log Q'&=O\big((S+1)2^k(k+\log(2S))+\lambda\log(2S)\big).
 \end{aligned}                                                     \tag{B}
$$
For the first bound in (A) set $S=s$ and $k=1$. For the second take $S=s$ and $k=\max(1,\lfloor\min(\epsilon/2,1/2)\log S\rfloor)$. This gives $\log B=O_\epsilon(S)$ and $\log\log Q'=O_\epsilon(S^{1+\epsilon})$.

The earlier [polynomial rotation bound, (1)](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md) gives $\log R\ll s^9\log(2s)$ over the entire range. For $R\le\log q$ the new bound on $\log R$ has order at most $s\log(2s)$. At $R\ge q^\delta$ for fixed $\delta>0$ the earlier bound is stronger. The [short-lag estimate, §3.2](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-time-and-prefix.md) gives $s\gg(\log(q/n_0))^{9/8}/(\log\log(q/n_0))^{1/8}$ as $q/n_0\to\infty$. This is stronger than (2) for $n_0\le q^{1-\delta}$. For $q/n_0$ tending to infinity but at most $\log\log q$, (2) improves the rate. At fixed order (A) gives no growing lower bound. The [companion theorem](effective-exponent-rotations.md) applies there too.

### 1.1. Parameters

For integers $N\ge2$ and $c,V,T\ge1$ define
$$
 \begin{aligned}
 {\cal A}(N,T)&=2^{(16(4N+1))^{3N+70}\,2^7(T+1)^6
                      (1+\lfloor\log(2(T+1))\rfloor)^7},\\
 A&=2^{16N^2},\qquad C=c\,c!\,13^c,\qquad G_*(N,c)=C(AC)^c,\\
 {\cal Q}(N,c,V)&=2^{40}N\,2^{10N^2}G_*(N,c)\,{\cal A}(N,2^{20}V),\\
 Q_{\rm per}(m)&={\cal Q}(3m+2,1,16).
 \end{aligned}
$$
In (B) use
$$
 \begin{aligned}
  L&=2^{12}(S+2)^2,\quad F_1=2^{20}(S+1)\lambda,\quad
               F_2=2^{16}\lambda,\quad m=2^{12}\lambda,\\
  B&=(2L)^8(F_1F_2 L^4)^{m+1},\quad Q_0=Q_{\rm per}(S+1),\\
  N&=128(S+1)2^k,\qquad c=k,\qquad V=2^{70}(S+1)^3 B^2,\\
  Q'&=2^{160}(S+1)^8 B^4(Q_0+1)^4{\cal Q}(N,c,V).
 \end{aligned}                                                     \tag{C}
$$
These are integer formulas, with floors of logarithms given by bit lengths. In §§1.2–1.4 we use the local parameters of Theorem 1, including its own $m$.

### 1.2. Retaining periods with bounded division totals

Suppose both alternatives in (1) fail. Write $P_*=\sum_i n_i$, $P_t=\sum_{0\le j<t}e_j$ and $M_0=\log X_0$. Thus $b\ge2^{12}(m+1)P_*$. By $3x+1\le4x$ and positivity,
$$
              P_t\le2t+M_0,\qquad \log X_t\le M_0+t .
$$
Let $p_i=P_{a_i+n_i}-P_{a_i}$ and retain the intervals with $p_i\le16n_i$. When $p_i>16n_i$, counting complete copies gives
$$
                      f_i-a_i<n_i+(P_{f_i}-P_{a_i})/16 .
$$
Consequently the number $U$ of steps outside the retained intervals satisfies
$$
                U\le b/4+P_*+(2b+M_0)/16<0.38b .                \tag{3}
$$
At least one interval remains. We will charge at most $\beta$ per odd step on arbitrary gaps, independent of the letters there.

### 1.3. A rational auxiliary coordinate per interval

On a retained interval $[a,f)$ with $n=n_i,\ p=p_i$ extend its generating word periodically. For each phase $t$ write
$$
      A_t=\sum_{j=0}^{n-1}3^{n-1-j}2^{e_t+\cdots+e_{t+j-1}},\qquad
      d=2^p-3^n\ne0,\qquad F_t=A_t/d .                           \tag{4}
$$
The empty sum of exponents is zero. The periodic extension here applies only to the generating word. The map of one period from phase $t$ is $(3^n x+A_t)/2^p$, so $F_t$ is its unique rational fixed point. One step takes it to the fixed point of the cyclically permuted composition. Thus $2^{e_t}F_{t+1}=3F_t+1$ throughout the interval, even when the fixed points are negative.

Both $A_t,d$ are coprime to 6, by the first and last summands for $A_t$. We have
$$
       \log|d|\le16n,\qquad
       \log|F_t|\le\log A_t<p+\beta n<17n .
$$
Indeed the first $j$ letters have sum at most $p-(n-j)$, so $A_t/2^p$ is at most $(3/2)^n-1$.

Put $U_t=3^{b-t}2^{P_t}$ and $C_t=U_t X_t$. Subtracting the recurrences gives
$$
                        C_a-U_aF_a=C_f-U_fF_f\ne0 .               \tag{5}
$$
Nonvanishing follows from $X_{a+n}\ne X_a$. The only extra coordinate needed on this interval will be $Z_a=U_aF_a$. The value $F_f$ may be at a different phase of the same generating word.

### 1.4. The three bases

Take the coordinates $C_t$ at 0, $b$ and the endpoints of the retained intervals, counting each time once. For each retained interval add $Z_a$ with time label $a$. At a join between adjacent intervals use a single $C_t$ and take $Z_t$ from the next interval. There are at most $N=3m+2$ coordinates. Put $R_t=\alpha(b-t)$.

First work with these rational values. At infinity take the coordinates for $C_0$ and all $Z_a$. For $C_f$ with previous selected time $a<f$ use one of two forms.

* On a retained interval take $C_f-C_a+Z_a$. Its value is $U_f F_f\ne0$ by (5), of log absolute value at most $R_f+P_f+17n_i$.
* On any intervening gap take $C_f-C_a$. After division by $U_f$ we have
  $$
   0<X_f-3^{f-a}2^{P_a-P_f}X_a
       =\sum_{j=a}^{f-1}3^{f-1-j}2^{P_j-P_f}
       \le (3/2)^{f-a}-1 .
  $$
  The log absolute value of the original form is at most $R_f+P_f+\beta(f-a)$.

For $C_0$ and $Z_a$ the extra costs above $R_t+P_t$ are at most $M_0$ and $17n_i$, respectively. These nonnegative cost bounds sum over the whole list to at most $M_0+34P_*+\beta U$.

At 3 use coordinates with bound $-R_t$. At 2 use coordinates with bound $-P_t$, replacing $C_a$ by $C_a-Z_a$ on each retained interval. By (5) the form is nonzero and its log absolute value at 2 is at most $-P_f$ since $F_f$ is integral at 2. The changes are invertible at each original weight $P_a$.

To obtain an integral point multiply **all** coordinates by the product $D$ of the $|d|$ of retained intervals. Then $\log D\le16P_*$ and $\gcd(D,6)=1$. The log product of basis values on a section of dimension $d'$ increases by exactly $d'\log D\le16NP_*$. The projective height of the integral point is at most $16b$ since $R_t\le\alpha b$, $P_t\le2b+M_0$ and the remaining terms in a log coordinate are at most $M_0+b+17P_*+\log D$.

On any rational section through this point of dimension $d'$, take a basis at 3 greedily in order of increasing $P_t$. The same indices give a basis at infinity as all terms beyond the designated coordinate have strictly smaller $P_t$, including $Z_a$ when $a<f$. The $R_t$ terms cancel.

At 2 choose a basis greedily in decreasing order of the weights $w=P_t$ raised to $P_f$ on the forms $C_a-Z_a$. Let $A_z$ be the span of the restricted coordinates with $P_t\le z$ and $B_z$ the span of the restricted forms at 2 with $w>z$. Together they span the dual of the section, because at every original level $P_t>z$ all forms at 2 are still available. The excess of the sum of selected $w$ over the sum of selected $P_t$ equals
$$
     \int_0^\infty(\dim A_z+\dim B_z-d')\,dz
                =\int_0^\infty\dim(A_z\cap B_z)\,dz .
$$
The first integral counts the difference in the number of selected weights above each level in the two greedy bases. For $z\in[P_a,P_f)$ the intersection contains the restriction of $C_a-Z_a$, which is nonzero at the point. These intervals have disjoint interiors. Thus the excess is at least $\sum_{\rm retained}(P_f-P_a)\ge b-U$. Joint independence of the differences is unnecessary.

The log product of basis values on the integral point is at most
$$
   M_0+(34+16N)P_*+\beta U-(b-U)
       \le b/64+70(m+1)P_*+1.585\cdot0.38b-b<-b/4.              \tag{6}
$$
Apply the descent lemma of Appendix A.1 with $a_*=b,\ N=3m+2,\ c=1,\ V=16,\ G=1$ and no designated groups. The coefficients are all $0,\pm1$ and every form is nonzero at the point. The contradiction proves Theorem 1. The rate in (1) follows immediately from §1.1.

### 1.5. A local consequence for a short lag

In an initial segment of a primitive cycle suppose $0<n\le b$, $b+n\le q$, $\log X_0\le b/64$ and $e_i\ne e_{i+n}$ for at most $S$ indices in $[0,b)$. Then
$$
                  b<Q_{\rm per}(S+1)
            \qquad\text{or}\qquad b<2^{12}(S+2)^2 n .            \tag{7}
$$
Otherwise take all maximal agreement intervals of length at least $n$ in $[0,b)$. Their number $m$ is at most $S+1$. Each has period $n$ and $X_{a+n}\ne X_a$ since $0<n<q$. At most $S+(S+1)(n-1)<(S+1)n<b/4$ steps are left out. Thus $m\ge1$, and with $P_*=mn$ both alternatives in (1) fail, a contradiction.

For (2) start at the minimum and take $n=n_0$ and $b=q-n_0\ge q/2$. For all sufficiently large $q$ the minimum has log at most $b/64$ by the two-dimensional argument in §2 below with fixed $T=2^{12}$. Indeed if it exceeds $q/128$, the unnormalized product there is at most $2^{-q/256}$. With $S=s$ the first alternative in (7) gives $\log\log q\ll s\log(2s)$ by (1), and the second gives $\sqrt{q/n_0}\ll s$. This proves (2).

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

The forward list $A_j$ has at most $S$ disagreements and $b_j+n_j\le q$. Whenever $b_j\ge Lq/B$ we have $M_0\le b_j/64$ and $b_j\ge Q_0$ by (C)–(E). Hence (7) gives $n_j>b_j/L\ge q/B$. At the stopping stage $n_j=g$ this would imply $R\le B$. Thus every such division has positive remainder, including when $b_j=Lq/B$.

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
The second bound is $O(S\log(2S))$ for $Q_0$ by (1), and $O((S+1)2^k(k+\log(2S))+\log B)$ in the main application. Since $L,F_1,F_2$ are polynomial in $S$, we have $\log B=O(\lambda\log(2S))$. This finishes (B) and hence (A).

## Appendix A. Arithmetic and local estimates

For completeness we give the versions of the [companion arguments](effective-exponent-rotations.md) needed here. Theorem 1 uses just Appendix A.1. The comparison of two overlapping rows in §§5–6 uses A.2–A.3 as well.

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
Here ${\rm e}$ is the base of the natural logarithm. For sources see Appendix A.4.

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

### A.4. Exact source of the arithmetic input

In the [statement of the effective Subspace Theorem of Alpöge, Anonymous and Claude](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L19-L75) take $\mathbb Q$ of degree 1 and discriminant 1, finite places 2 and 3, and the combined list of $3r$ forms with repetitions allowed. The function called affineHeight is the logarithm of the product of local maximum norms in this case, equal to $(\ln 2)h(z)$ by the product formula. Only formHeight adjoins 1. The two finite places contribute $\ln 6$. Replace $r,3r$ by $N,3N$ in singleBound and divide logarithmic inequalities by $\ln2$ to get Appendix A.1.

The statement file contains a proof placeholder. See the [proved target and definitional identification](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/EffectiveSubspaceProved.lean), the [Project 11 proof](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/EffectiveSubspaceTheorem/EffectiveSubspace.lean#L16-L35) and [Andrew Sutherland's external verification report](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/index.html#EffectiveSubspaceProved). The proof dependencies have not been rebuilt for this note.

The Euclidean comparison lists and use of several scales occur in [polynomial-rotations](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md). The partition into tiles and the transfer of excess from unlabelled positions build on [shared-rotation-scales, §§4–5](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/shared-rotation-scales.md). Here the choice of two stages by the intervening mass, the last two tiles and the cost in (I) allow a small number of selected directions even when the total number of disagreements is much larger. The result allows high-distance cycles and gives no exclusion of divergent trajectories.
### A.5. Earlier bounds for periodic words

For related bounds see [rStation 15 v2, Theorem 9](https://rstation.ai/problems/collatz/papers/15/v2) for an adaptive dictionary with a factor $\exp(O((k+1)/\log(k+2)))$ in the piece count $k$, [259 v1, Theorem 1.9](https://rstation.ai/problems/collatz/papers/259/v1) for an exponential dependence on the number of pieces using fixed-point sizes and denominators, and [104 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/104/v1) for aligned words with additional conditions on the minimum and range of the division totals.

The [8 December 2026 note in the project directed by Santiago Armstrong](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/powered-parity-blocks-force-nearly-full-seed-height.md) uses fixed points of complete repeats as coefficients and charges generating words by their binary lengths. Theorem 1 here stores the fixed points as auxiliary coordinates. This keeps all coefficients in $\{0,\pm1\}$. It separates an absolute threshold in the piece count from a polynomial bound on $b/\sum_i n_i$ with partial coverage. For short generating words that absolute threshold may be much worse than the earlier estimates.

