# An effective lower bound for every rotation of a Collatz exponent word

Research manuscript, 20 December 2026. The only external arithmetic input is the rational specialization in §2 of the effective Subspace Theorem of Alpöge, Anonymous and Claude (AAC). The last section identifies the exact statement, proof and external checks. The argument below has not been formalized.

## 1. Result

Write a primitive positive Collatz cycle on its distinct odd inputs as
$$
     2^{e_i} X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},\quad i\bmod q.
$$
The $X_i$ are positive odd integers. Assume $q>1$. Put
$$
 s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\qquad
              s_{\min}=\min_{0<h<q}s(h).
$$
All logarithms are binary except $\ln$. Set $\alpha=\log 3$, $\beta=\alpha-1$.
We use $1.5849<\alpha<1.585$, from $3^{10000}>2^{15849}$ and $3^{200}<2^{317}$.

**Theorem.** With the explicit integer function $Q$ in §1.1, for every integer $S\ge0$,
$$
 s(h)\le S\quad\Longrightarrow\quad q<Q(S).
$$
In particular, at every period,
$$
 \begin{aligned}
 s_{\min}&\ge F(q)=
  \max\big(2,\ 1+\max(\{-1\}\cup\{S\ge0:Q(S)\le q\})\big),\\
 F(q)&=\left(\frac{200}{99}+o(1)\right)\log\log\log q
                              \qquad(q\longrightarrow\infty).
 \end{aligned}                                                     \tag{1}
$$
The order $q/\gcd(h,q)$ may be two, any other fixed integer or unbounded. There is no upper bound on the alphabet in the hypotheses. A disagreement costs one regardless of the difference between the two letters.

The odd endpoint in each step ensures full division by two. Under the shortcut map $T(2z)=z$, $T(2z+1)=3z+2$, one letter takes $e_i$ steps with input parities $10^{e_i-1}$. Under the ordinary map with odd branch $3x+1$, it takes $e_i+1$ steps. The least periods are therefore $p=\sum_i e_i$ and $p+q$, respectively. A repeated even state would give a repeated next odd state. After two different exponents, boundaries of the binary words need no longer line up. The distance in (1) always uses odd-step indices.

For $q=1$, $(2^e-3)X=1$ gives $X=1$, $e=2$. For $q>1$, a shift of distance zero would give two distinct fixed points of the same affine map of slope $3^q/2^p\ne1$. One disagreement is impossible by equality of the two letter sums. This proves the bound 2 in (1) throughout the small range.

The proof first turns a product estimate on every suitable section through one point into a bound on the size of the point. A comparison of two rows supplies the estimate. A short initial part of the Euclidean algorithm for the rotation then gives a choice of rows with few different powers of two to synchronize. The argument controls the greatest possible period with a given budget, including the last exceptional scale in earlier counting results. The threshold is very large. The theorem does not rule out cycles with many disagreements.

### 1.1. Explicit parameters

For integers $N\ge2$, $c,V,T\ge1$ set
$$
 \begin{aligned}
 {\cal A}(N,T)&=2^{(16(4N+1))^{3N+70}\,2^7(T+1)^6
                       (1+\lfloor\log(2(T+1))\rfloor)^7},\\
 A&=2^{16N^2},\qquad C=c\,c!\,13^c,\qquad G_*(N,c)=C(AC)^c,\\
 {\cal Q}(N,c,V)&=2^{40}N\,2^{10N^2}G_*(N,c)\,{\cal A}(N,2^{20}V).
 \end{aligned}                                                      \tag{2}
$$
In each application, $A,C$ refer to the current $N,c$. Use the absolute constants
$$
 \begin{aligned}
 K&=2^{22},\quad D=2^{16},\quad T_0=2^{64},\quad L_0=128T_0,\quad h_0=512,\\
 J_b&=4(h_0+3)L_0,\quad J_1=2J_b+3,\quad C_1=(4D+8)^{J_1+5},\\
 \eta&=1/(2^{30}(C_1+10)),\quad
 W=32(64+\lceil\log(C_1+10)\rceil),\quad J_0=J_1+2W .
 \end{aligned}
$$
For the given $S$ put
$$
 \begin{aligned}
 r_0&=\lceil\sqrt{S+1}\rceil,\qquad c_0=r_0+1,\\
 Q_0&={\cal Q}(8c_0 4^{c_0},c_0,128(c_0+1)),\\
 B&=2^{20(J_0+2)(r_0+2)},\qquad c=S+C_1+10,\\
 U&=2^{\lceil99S/200\rceil+8(C_1+10)},\qquad L_*=128(c+1)(B+1),\\
 N&=16K L_* U,\qquad V=2^{16}KcB,\\
 Q(S)&=2^{100} B^2(c+1)^2(Q_0+1)^2\,{\cal Q}(N,c,V).
 \end{aligned}                                                      \tag{3}
$$
All these quantities are computable by integer operations, including integer square roots and bit lengths. They are nondecreasing in $S$, and $Q$ is strictly increasing.

## 2. Descent through a single point

For $0\ne z\in\mathbb Q^r$, let $h(z)$ be the logarithm of the sup norm of a primitive integral representative of its line. The height of a linear form with coefficients $a_i$ is $h(1,a_1,\ldots,a_r)$. Thus we adjoin 1 for forms. Set $\|z\|_v=\max_i |z_i|_v$ with the usual absolute value at infinity and $|p|_p=p^{-1}$.

**Input AAC.** Let $2\le r\le N$. Take three bases of rational linear forms $L_{iv}$ on $\mathbb Q^r$, one at each of $v=\infty,2,3$, of individual heights at most $a$. If $z\ne0$ and
$$
 \prod_{v=\infty,2,3}\prod_{i=1}^r
       \frac{|L_{iv}(z)|_v}{\|z\|_v}
 \le 2^{-(r+1/(T+1))h(z)},\qquad
 h(z)>{\cal A}(N,T)(\log_2{\rm e}+a+\log_2 6),                   \tag{4}
$$
then some nonzero primitive integral $y$ satisfies
$$
       y\cdot z=0,\qquad
       \log\|y\|_\infty\le4^r(r+1)^2(\log_2{\rm e}+a).            \tag{5}
$$
Here $\rm e$ is the base of natural logarithms. In the [formal statement of AAC](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L19-L75), take the field $\mathbb Q$, of degree 1 and discriminant 1, the two finite places above 2 and 3, and a concatenated list of $3r$ forms, allowing repetitions. The function called affineHeight is the natural logarithm of the product of local maximum norms in this case. The product formula gives $(\ln 2)h(z)$, since all finite maximum norms of a primitive vector are 1. Only formHeight adjoins 1. The two finite places contribute $\ln 6$. Replacing $r,3r$ by $N,3N$ in singleBound gives (2). Division of the logarithmic inequalities by $\ln 2$ gives (4) and (5).

**Lemma 1.** Suppose $n\ge{\cal Q}(N,c,V)$ and $1\le G\le G_*(N,c)$. Let $Z$ be a nonzero integral vector of dimension $d\le N$ with $h(Z)\le Vn$. At each of the three places take a list of rational forms. Each form has at most four nonzero coefficients with a common positive denominator and numerators all bounded in absolute value by $2^{4G+2}$, including the denominator. Every form is nonzero at $Z$.

Designate some groups of forms. In each individual group their values at $Z$ have the form $w\,2^u$, for a common $w\ne0$ and integer exponents with pairwise distances greater than $AG$. Suppose that on any rational linear subspace $E$ containing $Z$ on which the forms in each individual group are independent after restriction, one can choose from each list a basis of $E^*$ with
$$
               \log\prod_{v,i}|L_{iv}(Z)|_v\le -2^{-20}n.       \tag{6}
$$
Then no such data exist.

**Proof.** After $j$ reductions, starting from the whole space, maintain $Z\in E$, $r=d-j\ge1$, and
$$
 E=\{Pz/a_0:z\in\mathbb Q^r\},\qquad
 1\le a_0\le 2^b,\qquad |P_{ij}|\le2^b,\qquad
 b=2^{8Nj}\,6G\le b_*=2^{10N^2}G_*(N,c),                         \tag{7}
$$
where $P,a_0$ are integral and $r$ designated rows of $P$ form $a_0 I_r$. Initially $P=I_d$ and $a_0=1$. The vector $z$ of the corresponding coordinates of $Z$ is nonzero and integral, with $Z=Pz/a_0$. We have
$$
                 h(Z)-b-\log N\le h(z)\le h(Z)\le Vn.            \tag{8}
$$
For the upper bound project a primitive representative. For the lower one multiply a primitive representative of $z$ by $P$ and bound the sum in each row. The scalar $1/a_0$ has no effect on projective height.

Each row $LP/a_0$ has a denominator and numerators bounded by $2^{4b}$ since $4G+2\le6G\le b$. If a group becomes dependent, clear the denominators of its rows, take a maximal independent subset and one more row, and apply Cramer's rule on an invertible minor. Restoring the row denominators gives a nonzero integral relation on the restricted forms with coefficients of absolute value at most
$$
                      N!\,2^{4(N+1)b}<2^{AG}.
$$
Indeed $b\le6\cdot2^{8N^2}G$ and $N\ge2$. A zero row is already impossible by evaluation. Evaluating the relation at $z$ and cancelling $w$ gives $\sum a_u2^u=0$ with pairwise distinct 2-adic orders of the nonzero summands. This is impossible. Hence (6) applies at every stage.

For a direct lower bound on $h=h(z)$, write $z=g z_0$ with $g$ a positive integer and $z_0$ primitive. Then
$$
 \prod_v |g|_v=g\,2^{-v_2(g)}3^{-v_3(g)}\ge1,\qquad
 \prod_v\|z\|_v=2^h\prod_v|g|_v\ge2^h,                            \tag{9}
$$
where the products run over our three places. On $z_0$ any of the restricted forms has real absolute value at least $2^{-4b}$. Its absolute value at either finite place is at least $2^{-h-4b-\log N}$, since its nonzero integral numerator before reduction has size at most $N2^{h+4b}$. The bases in (6) can be different at the three places. Passing from $z_0$ to $z$ multiplies their product by $(\prod_v|g|_v)^r$. Consequently
$$
      h\ge \frac{n}{2^{21}N}-6b-\log N
                   >{\cal A}(N,2^{20}V)(5+4b)
$$
by (2) and $\log N\le b_*$. This excludes $r=1$, when $h=0$.

For $r\ge2$ take $T=2^{20}V$. The restricted forms have height at most $4b$ with 1 adjoined. Their values on $z$ equal the original values on $Z$ exactly, without any rescaling of individual forms. By (6), (8) and (9) the product in (4) is at most $2^{-rh-2^{-20}n}\le2^{-(r+1/(T+1))h}$. The height threshold holds since $\log_2{\rm e}+\log_2 6<5$.

By (5) there is a relation with $\log\|y\|_\infty\le2^{4N+3}b$. Pick $k$ with $y_k\ne0$. Eliminate $z_k$ by $y\cdot z=0$. The new columns are $y_kP_i-y_iP_k$ for $i\ne k$, and the denominator is $a_0y_k$, with a simultaneous sign change if necessary. Omitting designated row $k$ gives the required new scalar identity block. The new bound in bits is at most $b+1+2^{4N+3}b\le2^{8N}b$. This proves (7) at the next step. Descent reaches the excluded dimension one. $\square$

## 3. Comparing two rows

Take two rows of $n$ odd steps on positive odd integers $x_t,y_t$. Require $x_t\ne y_t$ for $1\le t\le n$. Let $P^x_t,P^y_t$ be the respective exponent sums up to time $t$, each with a possible fixed nonnegative integer added. We either use both initial sums zero, or, for consecutive rows, include the first row's total in the second row's sums. Write
$$
 B_z(a,f)=P^z_f-P^z_a-(f-a)
$$
for the excess on $[a,f)$ in a row $z$. Within a row, or across a join of consecutive rows with continuous sums and times, we have
$$
  0< 2^{P_f-P_a}3^{a-f} z_f-z_a
    =\sum_{i=a}^{f-1} 2^{P_i-P_a}3^{a-i-1}<2^{B_z(a,f)}.        \tag{10}
$$
Indeed $P_i-P_a\le B_z(a,f)+i-a$, and the corresponding infinite geometric series sums to 1 after taking out $2^{B_z(a,f)}$. On a single step the exact value is $1/3$, so we may charge zero in place of the excess in the logarithmic upper bound.

Choose at most $c$ disjoint runs on which the two rows agree. Within each run keep one or more nonempty pieces $[a,f)$ with integer endpoints $1\le a<f\le n$. Require at least one omitted step between successive pieces. Discard empty runs. In run $i$ let $\ell_i$ be the total length kept, $B_i$ the sum of the common excesses on the kept pieces, and
$$
                   D_i=P^y_f-P^x_f=P^y_a-P^x_a .
$$
This integer is the same for all pieces in the run. Subtracting the recurrences on a piece gives
$$
                       3^{f-a}\mid y_f-x_f\ne0.                 \tag{11}
$$
Give run $i$ an integer width $1\le d_i\le12$ and put $w_i=1-1/d_i$.

### 3.1. Separated powers of two

For the nonempty list of runs take weights $p_i=\alpha\ell_i+B_i$. There exist $1\le G\le G_*(N,c)$, a set $\mathcal U$ of $M$ distinct integers, and a partial matching between two copies of this set in each direction $i$, such that
$$
 \begin{gathered}
 1\le M\le\prod_i d_i,\qquad 0\le u\le11c\max_i|D_i|,
 \qquad |u-v|>AG\quad(u\ne v),\\
 |D_i+u'-u|\le2G\quad\text{on each edge }(u,u')\text{ in direction }i,\\
 \sum_i M_i p_i\ge M\sum_i w_i p_i,\qquad
 M_i=\#\{\text{edges in direction }i\}.                          \tag{12}
 \end{gathered}
$$

To prove this, let $m\le c$ be the number of directions. For $j=0,\ldots,m+1$ take the rational span of all integral $a\in[-12,12]^m$ with $|a\cdot D|\le(AC)^j$. For some $j\le m$ two consecutive spans agree. On a nonsingular minor of a basis from the smaller set, Cramer's rule bounds each coefficient expressing any vector of the larger set by $m!12^m$ in absolute value. The zero span is immediate. Consequently with $G=C(AC)^j$ all $|a\cdot D|$ in the box are at most $G$ or greater than $AG$.

Give the integer box $0\le a_i<d_i$ uniform mass. Group its values $a\cdot D$ into classes by distance at most $G$. This is transitive because $2G\le AG$. Decreasing $a_i$ by one when possible defines a partial matching of classes, since translation preserves distances in both directions. The sum of the smaller of the two masses at each edge in direction $i$ is at least $w_i$, the fraction of box points with $a_i\ge1$. Indeed the transport on box points is injective.

At level $t>0$ retain classes of mass at least $t$ and the edges with both ends retained. The integral of the class count over $t$ equals 1. The integral of the edge count in direction $i$ is at least $w_i$. Weighting by $p_i$ gives a nonempty level with the required inequality. Choose a representative of each class on this level. The change on an edge is at most $2G$. Finally subtract the least representative from all of them. The original range has length at most $11c\max |D_i|$, also for signed $D_i$. This proves (12).

### 3.2. Two choices of real chains

In each row take as times the endpoints of all kept pieces and any additional times in $[1,n]$ outside their interiors. Count a time only once in a given row. Use chronological order within a row. There are two constructions.

1. Use separate chains for the two rows in a single layer $k=1$. There is $K'=1$ common layer.
2. For consecutive rows with continuous sums use the first row in layers $2,\ldots,K+1$ and the second in layers $1,\ldots,K+1$. Continue the first row of layer $k$ into the second of layer $k-1$. The second row at $K+1$ is a chain on its own. There are $K'=K$ common layers.

Charge each link its excess as in (10), with the option of zero for a single step. On a kept piece always charge its full excess, including for length one. Charge the last point of each chain the log of its state. These costs are nonnegative. Write $C_{\rm real}$ for their total over the chains divided by $K'$, before removing any coordinate.

**Lemma 2.** Suppose $n\ge{\cal Q}(N,c,V)$ and
$$
           \sum_i w_i(\alpha\ell_i+B_i)-C_{\rm real}\ge 2^{-20}n . \tag{13}
$$
If the construction below has at most $N$ coordinates of logarithms at most $Vn$, the two rows cannot occur.

**Proof.** For each available time $t$, layer $k$ and $u\in\mathcal U$ take the positive integral coordinate of the corresponding row,
$$
 U_{ktu}=3^{kn-t}2^{P^x_t+u}x_t,\qquad
 Y_{ktu}=3^{kn-t}2^{P^y_t+u}y_t.
$$
Use the same symbols for the coordinate forms. Attach to each coordinate the numbers $R=\alpha(kn-t)$ and $W_t=P^z_t+u$, with $z$ its row. At infinity take the coordinate minus its successor in its chain at the same $u$, keeping the last coordinate unchanged. The log of the absolute value on our point is at most $R+W_t+c_t$, with $c_t$ the assigned cost. The successor has strictly smaller $R$, also across a join, where the exponent of 3 drops by the elapsed time. All real form values are nonzero by (10).

For each common layer, each kept piece $[a,f)$ in run $i$, and each edge $(u,u')$ put $\xi=D_i+u'-u$. The exact identity
$$
 Y_{kfu'}-Y_{kau'}=2^\xi(U_{kfu}-U_{kau})                         \tag{14}
$$
holds since each difference equals $3^{kn-f}$ times the corresponding initial power of two times the same integer $2^{P_f-P_a}z_f-3^{f-a}z_a$ from (10). Remove $Y_{kau'}$ and its real form. In the form of its predecessor, if any, substitute $Y_{kfu'}-2^\xi U_{kfu}+2^\xi U_{kau}$ for this coordinate. These replacements require no further substitutions. Piece ends are distinct from piece starts, and edges form a matching. All new terms have strictly smaller $R$ than the predecessor. The values of the remaining real forms are unchanged. For each edge the operation has removed precisely the cost of the corresponding piece in the second row.

At 2 use all remaining coordinates with bound $-W_t$. At 3 use the coordinates with bound $-R$ except for replacing $Y_{kfu'}$ by the form
$$
 Y_{kfu'}-2^\xi U_{kfu},\qquad
 \text{of value }\ 3^{kn-f}2^{P^y_f}(y_f-x_f)\,2^{u'}.             \tag{15}
$$
Its log absolute value at 3 is at most $-R-\alpha(f-a)$ by (11). These forms still give a basis, as the only additions come from the first row. By $|\xi|\le2G$ each of the three lists meets the coefficient conditions of Lemma 1. For fixed $k$ and $[a,f)$ the forms (15) are one group as in that lemma. Their nonzero values share the first factor and the exponents $u'$ are separated by (12).

### 3.3. The product on a section

Take any rational subspace $E$ containing the point and preserving the independence of each individual group (15). Select a basis $I$ of the coordinate restrictions greedily in order of increasing $R$, breaking ties arbitrarily. Use it at 2. At infinity use the real forms with the same indices. These too give a basis on $E$, since every extra term lies in the span of earlier selected coordinates. The $W_t$ contributions cancel. At 3 take a basis $J$ greedily in order of decreasing weight $b$, with $b=R+\alpha(f-a)$ for (15) and $b=R$ elsewhere.

Let $A_z$ be the span on $E$ of the coordinates with $R\le z$ and $B_z$ the span on $E$ of the forms at 3 with $b>z$. Together these spaces span $E^*$. For any $R>z$, all coordinates at this $R$ are recovered from the forms at 3 with the same original $R$. The rest are already in $A_z$. Thus, with $d'=\dim E$,
$$
 \sum_{j\in J} b_j-\sum_{i\in I} R_i
  =\int_0^\infty(\dim B_z-d'+\dim A_z)\,dz
  =\int_0^\infty\dim(A_z\cap B_z)\,dz .
$$
The first equality integrates the counts of selected weights above $z$ in the two orders. On $[\alpha(kn-f),\alpha(kn-a))$ the intersection contains all $M_i$ independent differences of the group (15). The intervals for distinct pieces and layers have disjoint interiors. Hence the integral is at least $K'\alpha\sum_i M_i\ell_i$. Bound the sum of the other nonnegative costs by the full sum after (14). The left side of (6) is at most
$$
 K'\left[M C_{\rm real}-\sum_i M_i(\alpha\ell_i+B_i)\right]
 \le -2^{-20}K'Mn.
$$
Lemma 1 now applies. In particular, no joint independence of different groups on the section is required. $\square$

## 4. Choosing the length of comparison

Assume for a contradiction that $s(h)\le S$ and $q\ge Q(S)$. Start the cycle at its least odd input $X_0$. Write $H_j=\log X_j$, $M_0=H_0$ and $H=M_0+2+2\log q$. Multiplying the step identities gives
$$
       0<p\ln 2-q\ln 3
         =\sum_i\ln(1+1/(3X_i))\le q/(3X_0),\qquad q\le p\le2q,
$$
where the last bound also follows from $3x+1\le4x$. For an arc of at most $q$ steps put $E[a,b)=\sum_{a\le i<b}(e_i-1)$. Then
$$
 \begin{aligned}
 H_b-H_a&=\beta(b-a)-E[a,b)+\Delta_{a,b},\\
 0\le\Delta_{a,b}&\le (1+\ln q)/(3\ln 2),\qquad M_0+\Delta_{a,b}\le H,\\
 M_0&\le q/(2^{45}B).
 \end{aligned}                                                    \tag{16}
$$
For the first two lines sum the logarithmic step identities, using distinct inputs before the last endpoint and the harmonic sum bound. In particular $E[0,q)\le\beta q+H$ and $H_{j+1}\le H_j+1$.

For the last line, if it fails, take the primitive point $(2^p,3^q)$ of height $p$ in (4), with forms $z_1-z_2,z_2$ at infinity and the coordinates at 2 and 3. The heights of the forms are zero. Before dividing by norms the product is
$$
      1-3^q/2^p\le q/(3X_0)\le2^{-q/(2^{46}B)} .
$$
Here $1-\exp(-s)\le s$ for $s\ge0$ and $\log q\le\sqrt q\le q/(2^{50}B)$ by (3). Taking $T=2^{48}B$ meets the product condition since $p\le2q$. The height threshold follows from (3) and ${\cal A}(2,T)\le{\cal A}(N,2^{20}V)$. But the primitive normal is $\pm(3^q,-2^p)$ and has height $p>288$, contradicting (5).

### 4.1. A local estimate

For any two rows of $l$ positive odd steps with distinct inputs within each row before its last endpoint, $x_t\ne y_t$ for $1\le t\le l$ and at most $r_0$ disagreements, we claim
$$
             l<Q_0\quad\text{or}\quad
                  \log x_0+\log y_0>2^{-12}l.                  \tag{17}
$$
If both alternatives fail, take all maximal runs of agreement in $[1,l)$, at most $c_0$ of them, as whole pieces of width four. Their total length is at least $l-c_0>0$. Use the separate chains of §3 with initial sums zero. On each row, the total cost is at most its initial log state at time zero plus $\beta l+(1+\ln l)/(3\ln 2)$. This follows by telescoping the excesses as in the first two lines of (16) for this row of length $l$, since the omitted initial excess is nonnegative. For $l\ge Q_0$ both $c_0/l$ and $(1+\ln l)/(3l\ln 2)$ are at most $2^{-12}$ by (2) and $\log l\le\sqrt l$ for $l\ge16$. Thus the left side of (13) divided by $l$ is at least
$$
        \tfrac34(1.5849)(1-2^{-12})-2(0.585)-3\cdot2^{-12}>2^{-20}.
$$
Each exponent sum is at most $3l$ by $3x+1\le4x$ and positivity of the output. The log states are bounded by $2l$. Hence $|D_i|\le3l$ and $u\le33c_0l$. There are at most $4c_0 4^{c_0}$ coordinates with logarithms at most $128(c_0+1)l$. Apply Lemma 2 with the parameters defining $Q_0$. This proves (17).

### 4.2. Euclidean algorithm and labels

Put $g=\gcd(h,q)$. Order $h,q-h$ as $n_0\le b_0$. At stage $j$ with $n=n_j\le b=b_j$ use the two lists of comparisons
$$
    A_j:\ (e_i,e_{i+n})\ (0\le i<b),\qquad
    B_j:\ (e_i,e_{i+b})\ (0\le i<n).
$$
Independently do the same on the reversed word $e_{-1-i}$. Each orientation initially has $s(h)$ disagreements in total. The first list compares with shift $n_0$ up to the end of the word, and the second compares the wraparound part with the two entries exchanged. Give each initial disagreement its own label.

For $b=k_jn+a$ with $0<a<n$ move to $(a,n)$ by sending the labels on positions according to
$$
 \begin{array}{ll}
 (A_j,i)\mapsto(B_{j+1},i)&(i<a),\\
 (A_j,i)\mapsto(A_{j+1},(i-a)\bmod n)&(a\le i<b),\\
 (B_j,i)\mapsto(A_{j+1},i)&(i<n).
 \end{array}                                                    \tag{18}
$$
Indeed the comparison from $i$ to $i+a$ for $i<n$ goes from $i$ to $i+b$, then backwards in steps of $n$ to $i+a$. The other list simply keeps the first $a$ old long-list positions. Every old comparison occurs once. Labels are kept even on a resulting equality, and several labels can be present at one position. Every inequality still has a label. If a position has none, the letters at both ends of all its original preimage comparisons are equal to one another, by induction along the connected path just described. At a zero remainder the algorithm stops, with $n_j=g$.

### 4.3. Controlling the first lengths

For each existing $0\le j\le J_0$ up to and including the stopping stage we have
$$
         q/n_j\le B,\qquad (H+SB+1)/n_j<2^{-35}.                \tag{19}
$$
Cut the forward list $A_j$ after every $r_0$-th disagreement, dropping empty parts. This gives at most $r_0+1$ parts with at most $r_0$ disagreements each, as $S<r_0^2$. For a part of length $l$ starting at position $u$ the two initial log states sum to at most $2M_0+2u+n_j$. The rows may overlap. Since $n_j+b_j\le q$ and $0<n_j<q$, the distinctness requirements of (17) hold, so
$$
            l\le Q_0+2^{12}(2M_0+2u+n_j).
$$
Set $A_0'=M_0+Q_0+1$. Advancing from $u$ to $u+l$ multiplies $u+n_j+A_0'$ by at most $2^{14}$. Thus
$$
        b_j+A_0'\le2^{14(r_0+1)}(n_j+A_0').
$$
Since $b_{j+1}=n_j$ and $b_0\ge q/2$, iteration and (3) give $q\le(B/2)(n_j+A_0')$. By (3), (16) and $\log q\le\sqrt q$,
$$
           B(H+Q_0+1)<q/2,\qquad B(H+SB+1)/q<2^{-35}.
$$
This gives both assertions of (19). It matters here that $\log B=O(\sqrt{S+1})$ even though $J_0$ is a very large absolute constant.

**Interval convention for §§5–7.** Replace every union of discrete half-open intervals by its maximal components, merging any adjacent intervals with no gap. Repeat this after intersection, deletion or reflection. In either row there is therefore at least one omitted step between successive retained pieces. In particular a piece end cannot be the start of another piece.


## 5. A zero remainder at or before stage $J_0$

Put $n=g$. Starting at the minimum, divide the circle into $q/g\ge2$ rows of length $n$. Every column is an orbit under addition of $h$ modulo $q$. Each nonconstant column contributes at least two disagreements, so their number $m$ satisfies $m\le S/2$. Let $yn$ be the total excess in one row on the constant columns. By (16),
$$
       0\le y\le\beta+H/n,\qquad H_n\le(\beta-y)n+H.              \tag{20}
$$

Use runs of constant columns in the range under consideration, always removing offset zero from the retained pieces. For the first two rows on a prefix $[0,u)$ use separate chains. By (16) their total cost is bounded by
$$
               C_{\rm real}\le(\beta-y)n+2\beta u+3H.             \tag{21}
$$
Indeed in each row the excess between the chosen times plus the last log state is at most the initial log state plus $\beta u$ and the correction in (16). A single $H$ covers $M_0$ together with one such correction.

For the last two rows ending at the minimum, use joined chains and compare on a suffix $[u,n)$. Start at $\max(1,u)$ in the first row and at 1 in the second. End at $n$ in both. Include the endpoints of each nonconstant step in these ranges, as well as all retained piece endpoints. A join passes from time $n$ of the first row to time 1 of the second. Charge zero on nonconstant steps by (10). If column zero is constant it has excess zero, because $e_0=1$ at the minimum by $X_0>1$, $3X_0+1<4X_0$ and $X_1\ge X_0$. Write $B_{\rm pre}$ for the excess of the constant columns in $[0,u)$. Then
$$
 \begin{aligned}
 C_{\rm real}&\le 2yn-B_{\rm pre}+H+(yn+H)/K,\\
 \sum_i\ell_i&\ge n-u-m-1,\qquad
 \sum_i B_i=yn-B_{\rm pre}.
 \end{aligned}                                                    \tag{22}
$$
Every joined chain ends at the minimum. The separate copy of the second row gives the term with factor $1/K$.

Whenever we use more than one width on $m'$ runs, assign the larger widths to the larger values of $\alpha\ell_i+B_i$. The average of $w_i$ weighted by these values is then at least its unweighted average, by summing pairwise comparisons.

### 5.1. The range $y\le0.52$

Use (22) with $u=0$. Give $\lceil0.99m'\rceil$ of the $m'$ runs width two and the others width one. The average of $w_i$ is at least $0.495$ and $\log\prod d_i\le0.99(m+1)+1$. Even allowing a loss of $0.001n$ in length, the margin per unit $n$ in (13) before terms involving $H$ and $1/K$ is at least
$$
      0.495(1.5849\cdot0.999+0.52)-2\cdot0.52=0.0011409745 ,
$$
since the expression decreases with $y$. This gives (13) by (19).

### 5.2. The range $y>0.52$

Take
$$
       a=1-\frac{7y}{3\alpha}-10^{-3},\qquad u=\lfloor an\rfloor .
$$
By (19)–(20), $0.13<a<0.24$. Both of the following choices give (13).

* On the prefix in (21) give all runs width 12. Even ignoring the common excess, the margin per unit $n$ before the $H$ term is at least
  $$
           (2-13\alpha/12)a-(\beta-y)-2(m+2)/n .
  $$
  The last term pays for omitted steps and rounding. The first two terms together increase with $y$, since $0<(2-13\alpha/12)7/(3\alpha)<1$. At $y=0.52$ their sum is greater than $0.001$, using $1.585$ in the subtracted terms and $1.5849$ in the denominator defining $a$.
* On the suffix in (22) give $\lceil3m'/5\rceil$ runs width three and the rest width two. The average of $w_i$ is at least $0.6$. The contribution from $B_{\rm pre}$ to the margin is nonnegative. The main margin per unit $n$ is at least
  $$
          0.6(\alpha(1-a)+y)-2y=0.6\alpha\cdot10^{-3}.
  $$

All losses from (19), omitted steps, rounding and the extra chain in these two estimates are below $10^{-5}$ per unit $n$. For example $100\cdot2^{-35}+6/K+4\cdot2^{-30}<10^{-5}$.

Let $m_1,m_2$ count nonconstant columns before and after the cut. If $m_1\le11m/40$ choose the prefix. Otherwise choose the suffix, with $m_2<29m/40$. Since
$$
    \frac{11}{40}\log 12<0.985875,\qquad
    \frac{29}{40}\left(1+\tfrac35(\log 3-1)\right)<0.979475 ,
$$
allowing for one extra run and for rounding, both §§5.1 and 5.2 give
$$
                 \log\prod_i d_i\le0.99m+5\le99S/200+5.          \tag{23}
$$
The size estimates in (19) guarantee nonempty runs in the ranges used. We check the common dimension and height bounds in §8.


## 6. Positive remainders through stage $J_0$

We use two properties of the finite partitions of positions defined by (18). Probability in this section refers to a uniformly chosen original position among the $q$ positions of the two lists together. The actual labels can have any distribution.

### 6.1. Distant stages

Each position of type $A_j$ has $u_j$ preimages at stage zero, each of type $B_j$ has $v_j$. By (18),
$$
 u_0=v_0=1,\quad u_{j+1}=k_ju_j+v_j,\quad v_{j+1}=u_j,\qquad
                        b_ju_j+n_jv_j=q.                        \tag{24}
$$
Write $t_j=b_j/n_j$ and $x_j=v_j/u_j\le1$.

Each of the two lists at stage $j$ splits into intervals mapped by translation onto a whole list $A_d$ or $B_d$ at a later stage $d$. Call these intervals tiles. In one step the first list splits into a prefix of remainder length and $k_j$ intervals of length $n_j$, while the second list is a single tile. For several steps refine the partitions.

Write $Z_j$ for the position visited at stage $j$ by the random initial position. Let $I$ be an interval in a single list at stage $j$ and take $m_j=u_j$ or $v_j$ accordingly. If $j<d<l$, $l-d\ge4$ and $z$ is any position at stage $l$, then
$$
 \left|\Pr(Z_j\in I\mid Z_l=z)-\frac{m_j|I|}{q}\right|
 \le\frac{m_j}{q}
        \left(16\cdot 2^{-(l-d)}|I|+4b_d\right).                \tag{25}
$$

To see this, consider one whole tile. Its preimage counts per position of the two types at stage $d$ are $(m_j,0)$ or $(0,m_j)$. To reach $l$ multiply this column by the product of matrices $\left(\begin{smallmatrix} k_i&1\\1&0\end{smallmatrix}\right)$ for $d\le i<l$, with later stages on the left. For $t=l-d$ the components of the first column of the product are bounded below by $F_{t+1},F_t$ and those of the second by $F_t,F_{t-1}$, respectively, with $F_1=F_2=1$ and the Fibonacci recurrence. The determinant is $\pm1$. The ratios between corresponding entries of the two columns thus differ by a factor of at most
$$
                  1+1/(F_tF_{t-1})\le 1+16\cdot2^{-t},
$$
using $F_{a+2}\ge2F_a$. Normalize each column to have scalar product 1 with $(b_l,n_l)$. The ratio of corresponding entries is now between the reciprocal of this factor and the factor itself. This remains true in comparison with the normalized counts of the full set of original positions, a convex combination of the two normalized columns.

For a whole tile the conditional probability therefore differs from its original probability by a relative error of at most $16\cdot2^{-t}$. Sum over the whole tiles in $I$. The at most two boundary tiles have combined original probability at most $2b_dm_j/q$ and conditional probability at most twice this. Including or dropping their partial contributions gives (25). Also $b_d/b_j\le2^{-\lfloor(d-j)/2\rfloor}$, since two divisions at least halve the longer side.

### 6.2. A large part of a comparison with few labels

In either orientation there is a stage $j<J_1$ and a union of at most $C_1$ intervals in the prefix $I_j=[0,n_j)$ of $A_j$ of total length at least $0.999n_j$, containing at most $S/2$ labels counted with multiplicity.

First suppose there are at least two stages with $k_i\ge D$ among the first $J_1$. Take two consecutive such stages $j<l$. Remove from $I_j$ the preimage of $I_l$. At most $n_j/b_l+2$ tiles of type $A_l$ meet $I_j$, so the loss of length is at most $3n_j/D$ since $b_l\le n_j$ and $n_l/b_l\le1/D$. The first transition on $I_j$ has at most two branches regardless of $k_j$. All intermediate quotients are less than $D$. Refining the intervals at each transition and then cutting at the boundary of $I_l$ leaves at most $C_1$ intervals. The remaining set and $I_l$ see disjoint sets of original labels. Take the choice with fewer labels.

Otherwise there are $J_b$ consecutive stages with $k_i<D$. Among any three successive stages one has $t_j+x_j\ge\sqrt5$. Indeed at the middle stage set $k=k_j$, $x=x_j$ and $y=t_j-k$. The two neighboring sums are
$$
                   1/x+1/(k+y),\qquad 1/y+1/(k+x).
$$
If $k\ge2$ and the middle sum is less than $\sqrt5$, then $x<\sqrt5-2$ and the preceding sum suffices. If $k=1$ and the middle sum is less than $\sqrt5$, then $z=(x+y)/2<(\sqrt5-1)/2$. By convexity the average of the neighboring sums is at least $1/z+1/(1+z)>\sqrt5$. Thus we can select $L_0$ stages with the stated property and gaps at least $h_0$, for example by looking in the next three and then skipping $h_0$ stages each time.

Temporarily number the selected stages in order from 1 to $L_0$. The indicator $Y_i$ of visiting the corresponding prefix has expectation at most $1/\sqrt5<0.45$ by (24). Any two indicators have absolute covariance at most $2^{-100}$. Indeed use (25) with the earlier prefix and each position of the later stage, taking $d$ midway between the original stage indices, rounded down. Both gaps are at least 256 and $m_jb_j/q\le1$. The conditional probability differs from the unconditional one by less than $2^{-100}$. Multiply by the later indicator and average.

For each $i\le L_0-T_0$ remove from its prefix those positions visiting more than $0.455t$ of the selected prefixes from this one to the last, where $t=L_0-i+1$. The condition depends only on the current position by (18). By Chebyshev's inequality the fraction of all original positions with such an excess is at most
$$
       (1/t+2^{-100})/0.005^2\le (2^{-64}+2^{-100})\,40000 .
$$
Within the prefix the fraction removed is at most this number times $t_j+x_j\le D+1$ by (24), hence less than $0.001$. Refining by (18) and by the next prefix boundaries gives at most $(4D+8)^{J_b+2}\le C_1$ intervals. On each current tile the map is a translation into a single list. Each step needs only a cut at a prefix boundary and cuts for at most $D+1$ branches of either list.

Any original label visits at most $0.455L_0$ of the retained sets. If there is any visit, the condition at the first one already implies this. Sum over labels and divide by $L_0-T_0$. Some stage has at most $0.455\cdot128S/127\le S/2$ labels, as claimed.


### 6.3. Excess after removing few positions

Fix the forward orientation. Match original list positions bijectively to word positions on the circle by taking $i$ for $A_0$ and $b_0+i$ for $B_0$. Put $d=J_1+W$ and $l=J_1+2W$. Call a position at stage $l$ clean if it has no label, and a circle position clean if its image there is clean. At most $SB$ circle positions are not clean, by (19) and (24). For each clean $z$ at stage $l$ all its preimages have the same letter by (18). Let $c(z)\ge0$ be that letter minus one. Put
$$
 y=\frac1q\sum_{z\ {\rm clean}} h_l(z)c(z),\qquad
               h_l(z)=u_l\ \text{or}\ v_l
$$
according to the type of $z$. We have $y\le\beta+H/q<1$ by (16). For every $n=n_j$ with $j<J_1$ and every arc $I$ on the original circle of length at most $2n$,
$$
     \left|\sum_{i\in I,\ i\ {\rm clean}}(e_i-1)-y|I|\right|
                                     \le\eta n.                  \tag{26}
$$
Indeed cut the arc at the two original list boundaries into at most three intervals. Use (25) from stage zero and sum over clean $z$ with multipliers $h_l(z)c(z)$. The total error is bounded by
$$
  y(16\cdot2^{-W}|I|+12b_d)
   \le(32\cdot2^{-W}+12\cdot2^{-\lfloor W/2\rfloor})n<\eta n,
$$
since $b_{j+1}=n_j$ and $d-(j+1)\ge W$. In particular (16) and nonnegativity of omitted excesses give
$$
            H_T\le(\beta-y)T+\eta n+H,\qquad 0\le T\le2n.        \tag{27}
$$

## 7. Applying the selected comparison

### 7.1. The range $y\le0.52$

Apply §6.2 to the reversed word and take the last two rows of $n=n_j$ steps ending at the minimum. Reversed index $i<n$ compares their forward offsets $n-1-i$. Reflect the chosen intervals. In them take the maximal runs of equal letters, at most $S/2+C_1$ in number, initially without cutting for cleanliness. In each run retain only the steps of positive offset where the position in the last row is clean in the forward marking of §6.3. Use the maximal nonempty pieces. This splitting adds no directions $D_i$ because the exponent difference is constant within a run.

For the joined chains, call a step available if it has positive offset, the letters agree and the last row's position is clean, including outside the selected intervals. In each row take times $1,n$ and all positive endpoints of unavailable steps in addition to the retained piece endpoints. All unavailable steps between chosen times, including the join, can thus be charged zero. Let $B'$ be the excess on all available steps in one row and $B''$ its part outside the chosen intervals. On available steps the two excesses agree. Apply (26), also on the complement consisting of at most $C_1+1$ intervals, to get
$$
 \begin{gathered}
 B'\le(y+\eta)n,\qquad B''\le(0.001y+(C_1+1)\eta)n,\\
 C_{\rm real}\le(2+1/K)(B'+H),\qquad
 \sum_i B_i=B'-B'',\qquad \sum_i\ell_i\ge0.999n-S-SB-1.
 \end{gathered}
$$
Here the full comparison of length $n$ has at most $S$ actual disagreements, even outside the chosen intervals. Of the $m'$ runs with retained pieces, give width two to the $\lceil0.99m'\rceil$ with largest weights and width one to the rest. Then
$$
                    \log\prod_i d_i\le99 S/200+C_1+1 .
$$
The margin per unit $n$ in (13) is at least
$$
        0.495(1.5849\cdot0.999+0.999y)-2y-10^{-5}>2^{-20}.
$$
Indeed $B'$ occurs with negative coefficient after subtracting the cost, so its upper bound applies. The minimum is at $y=0.52$. The other errors from (19), (26) and the extra chain are bounded by $100\cdot2^{-35}+6/K+4\cdot2^{-30}<10^{-5}$.

### 7.2. The range $y>0.52$

Apply §6.2 to the forward word. Split $[0,n)$ at
$$
                    0,\qquad\lfloor n/5\rfloor,\qquad
                              \lfloor n/2\rfloor,\qquad n .
$$
Choose a part $[u,v)$ whose intersection with the retained intervals contains at most $S/6$ labels. Within this intersection take the maximal runs of agreement at positive offsets, keeping each whole. There are at most $S/6+C_1+1$ runs. All widths are four, so
$$
                      \log\prod_i d_i\le S/3+2C_1+2.
$$

Use separate chains on the first two rows. In each row start at $\max(1,u)$ and finish at $v$. Include all positive endpoints of each disagreement in the selected intersection and the endpoints of the kept pieces. Charge such individual disagreements zero. On gaps outside the selected set take just the boundaries and allow the full excess from (10). Let $A_1'$ be the total excess in the first row on disagreements in the selected intersection and on the omitted step at offset zero if $u=0$, counting it at most once. Write $a=u/n$ and $t=(v-u)/n$. We have
$$
 \begin{aligned}
 C_{\rm real}&\le\left[(\beta-y)(1+2a)+2\beta t+2\eta\right]n
                                          -A_1'+4H,\\
 \sum_i B_i&\ge ytn-(0.001y+(C_1+2)\eta)n-A_1',\\
 \sum_i\ell_i&\ge(t-0.001)n-S-1 .
 \end{aligned}                                                   \tag{28}
$$
For the first inequality telescope the excesses from $u$ to $v$ with the final log states and apply (27) at $u,n+u$. If $u=0$ the excess from 0 to 1 is also unpaid and can be subtracted. The corresponding saving in the second row can be ignored. For the second inequality count only the clean excess on the full arc of the first row. It is at least $ytn-\eta n$ by (26), and the clean excess in gaps outside the selected set is at most $(0.001y+(C_1+1)\eta)n$. The remaining omitted steps of the first row are covered by $A_1'$.

The coefficient of $A_1'$ in the margin is $1-3/4>0$. Before rounding and losses, the main difference per unit $n$ is at least
$$
                     0.408t-0.065(1+2a)
$$
since $3(1.5849+0.52)/4-1.17>0.408$. For $(a,t)$ equal to $(0,0.2),(0.2,0.3),(0.5,0.5)$ this is greater than $0.016$. Rounding, omitted steps and terms in $H,\eta$ in (28) cost less than $0.002$ in total by (19), as $y\le\beta+H/q<0.586$ and
$$
       0.001\cdot(3/4)(1.585+0.586)+64\cdot2^{-35}+6\cdot2^{-30}<0.002 .
$$
This proves (13).


## 8. Dimension, height and rate

In §§5 and 7 there are at most $c$ directions and $\prod d_i\le U$ by (3), (23) and the bounds in §7. Each row requires at most $L_*$ times. In detail, before splitting for cleanliness in §7 there are at most $S+C_1+1$ runs. In §7.1 there are at most $SB+1$ further cuts due to unclean positions and offset zero, at most $2(S+SB+1)$ additional endpoints of unavailable steps and two extreme times. In §7.2 there are at most $S+C_1+2$ gaps. Long gaps require only their endpoints, and there are at most $S$ disagreements in the selected intersection. In §5 only the run endpoints, the nonconstant column boundaries and the extreme times are needed. All counts fit within $128(c+1)(B+1)$.

Before removing any coordinates there are at most $(2K+2)L_*U\le N$. Each exponent sum is at most $2q$, since it uses at most two rows in one circuit. We have $|D_i|\le2q$, $u\le22cq$ and log states at most $M_0+q\le2q$. Thus each coordinate has logarithm at most
$$
                    \alpha(K+1)n+(4+22c)q\le Vn
$$
by (19). Equations (3) and (19) give $n\ge{\cal Q}(N,c,V)$. Lemma 2 now gives a contradiction in every case, proving $q<Q(S)$.

Finally (2) and (3) give
$$
 \begin{aligned}
  \log B&=O(\sqrt{S+1}),\qquad
    \log V=O(\sqrt{S+1}+\log(S+2)),\\
  \log N&=99S/200+O(\sqrt{S+1}+\log(S+2)),\\
  \log\log Q_0&=2^{O(\sqrt{S+1})}.
 \end{aligned}
$$
The implied constants are absolute. In $\log Q(S)$ the dominant term is $\log{\cal A}(N,2^{20}V)$. Indeed $\log G_*=O(cN^2+c^2\log(2c))$ and $\log\log{\cal A}(N,2^{20}V)$ has order $N\log N$. Consequently
$$
              \log\log\log Q(S)=99S/200+O(\sqrt{S+1}+\log(S+2)).
$$
Bounding $q$ between consecutive thresholds gives (1).

## 9. Sources and scope

The [rotation distance question in the project directed by Santiago Armstrong](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/cycles/questions/rotation-distance-growth.md) concerns the full exponent alphabet. Earlier arguments include [qualitative finiteness](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/rotation-finiteness.md), [Euclidean reduction and rotation orders](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md), [counting exceptional scales](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/rotation-scales.md) and [use of the shared affine increment and both ends of a comparison](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/shared-rotation-scales.md). The separation of powers, choice of coordinates and comparison by ranks follow the scale-counting work. The shared increment, initial and terminal comparisons and Euclidean partitions follow its refinement. Counting exceptional scales leaves their largest index uncontrolled. The present proof controls that index by retaining the product estimate on every section in a single-point descent.

The [8 December 2026 note on repeated parity blocks](https://github.com/stgoa/collatz/blob/07a0b5f833b023ce847e7eae05e54e1b0eabada7/areas/convergence/results/powered-parity-blocks-force-nearly-full-seed-height.md), also from the project directed by Armstrong, already uses a descent with coefficient control based on the then announced AAC statement. It handles a concatenation of powers of binary blocks at a cost depending on the sum of their generating lengths. A shared part of two exponent rows can itself have arbitrary content. For these rows §§2 and 3 retain a three-basis product estimate and the independence of the individual groups (15) on the successive sections.

The arithmetic input in §2 is the effective Subspace Theorem of Alpöge, Anonymous and Claude. Here are the exact references for its status.

* The [statement at the fixed revision](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/statements/EffectiveSubspace.lean#L19-L75) contains a proof placeholder. The [proved target and its definitional identification](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/EffectiveSubspaceProved.lean) and the [proof in Project 11](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/EffectiveSubspaceTheorem/EffectiveSubspace.lean#L16-L35) are separate files.
* [Andrew Sutherland's report for this target](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/index.html#EffectiveSubspaceProved) records eight successful checks, including comparisons by con-leche and con-ron and kernel checks. The [archive description](https://math.mit.edu/~drew/alpoge-anon-claude/) dates the statements to 7 December and receipt of proofs to 12 December 2026. The page on the renamed edition was updated on 16 December 2026. These are external verification reports, consulted on 20 December 2026. The dependency tree has not been rebuilt for this note.

The bound is computable in the mathematical sense. Its constants make it unsuitable for numerical exclusion at accessible periods. It allows cycles whose exponent words have many disagreements at every shift. It gives no conclusion about an unbounded positive trajectory.

