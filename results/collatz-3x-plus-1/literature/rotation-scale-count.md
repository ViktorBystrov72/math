# Rotation orders, integer combinations of jumps and exceptional period indices

Research note, 21 December 2026.

## 1. Results

Take a primitive positive Collatz cycle on $q>1$ distinct odd inputs with
$$
            2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},
                           \qquad i\bmod q.
$$
One letter includes full division by two. Its length in steps with odd branch $(3x+1)/2$ is $e_i$, or $e_i+1$ with odd branch $3x+1$, both with even branch $x/2$. All lengths and shifts below use the odd clock. Write $\log=\log_2$ and $\alpha=\log 3$, $\beta=\alpha-1$. For $0<h<q$ put
$$
      s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\qquad
         g=\gcd(q,h),\qquad R=q/g,\qquad s_{\min}=\min_h s(h).
$$
Here $s(h)\ge2$. A distance of zero would give two distinct fixed points of the same affine map with slope $3^q/2^{\sum e_i}\ne1$. A single discrepancy is impossible by equality of the letter sums.

Use $P(n,\lambda)$ from [Flag intervals, (1)](flag-intervals.md), with
$$
       P_*=P(S+1,1/(4096(S+1)))\ll S^5\log(2S)
$$
for integers $S\ge2$.

**Theorem 1.** For every individual shift with $s(h)\le S$,
$$
                         \log R\ll S^6\log(2S).                  \tag{1}
$$
More precisely, let $W\ge0$ and assume that each nonzero jump $e_{i+h}-e_i$ is within $W$ of an integer combination of the same $r\le S$ real numbers, with the coefficients bounded by $2^{P_* /(4S)}$ in absolute value. Allow $r=0$ for the empty sum. Then
$$
              \log\left(2+\frac q{g+W}\right)
                                    \le128(1+r)P_* .             \tag{2}
$$
For example one can take $r$ to be the largest size of a list of jump magnitudes with all subset sums pairwise more than $W$ apart. Indeed, if a further entry cannot be adjoined, the offending difference of two subset sums must involve it, with coefficient $\pm1$. This expresses it to accuracy $W$ using coefficients $0,\pm1$ on the original list. One may also take any cover by intervals of radius $W$ around zero and $r$ other centers. In particular (1) follows by $W=0$ and $r\le S$.

**Theorem 2.** Across all cycles with $s_{\min}\le S$, including shifts of order two, the number of distinct integers $\lfloor\log q\rfloor$ is at most
$$
                         2^{297S/200+O(\log(2S))}.               \tag{3}
$$
In particular outside a set of such indices of natural density zero,
$$
               s_{\min}\ge (200/297-o(1))\log\log q .            \tag{4}
$$
For any fixed $0<c<200/297$, failure of $s_{\min}>c\log\log q$ costs at most $J^{297c/200+o(1)}$ indices through $J$.

All implied constants are effective. Neither theorem bounds the alphabet. The order estimate (1) holds at every period but gives no growth at fixed order. The simultaneous count (3) does not bound the greatest exceptional index. The earlier [order estimate, (1)](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md) has $S^9\log(2S)$ and the [period count, (1)](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/shared-rotation-scales.md) has $2^{3S+O(S/\log(2S))}$. For bounds on every shift even at fixed order, see [Effective exponent rotations](effective-exponent-rotations.md) and [Collective flag weights](collective-flag-weights.md). Those bounds use additional arithmetic inputs.

The proofs below use the published Evertse–Ferretti results through [Flag intervals](flag-intervals.md), including its (25) with the project's [uniform two-logarithm bound](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/approximations.md). We only need the combinatorial and linear algebra constructions in [Effective exponent rotations](effective-exponent-rotations.md), abbreviated ER. We do not use the one-point effective Subspace Theorem or any Witt-vector estimate here.

## 2. At every order

Start at the least input $X_0$ and put $H_j=\log X_j$, $M=H_0\le18+16\log q$ by Flag intervals (25). For the ordered pair $n\le b$ of $h,q-h$ consider the comparisons
$$
          (e_i,e_{n+i})\quad(0\le i<b),\qquad
          (e_i,e_{b+i})\quad(0\le i<n).
$$
Mark each initial disagreement separately by its original jump, with suitable sign. The two lists are a partition of all comparisons for the smaller lag, with wraparound comparisons reversed. Taking $q-h$ instead of $h$ only changes signs and permutes the jumps.

When $b=kn+a$ with $0<a<n$, pass to $(a,n)$. Use the first $a$ positions of the old long list as the next short list. To compare $e_i,e_{i+a}$ for $0\le i<n$, go first to $e_{i+b}$ and then backwards by $k$ steps of length $n$. These paths use the old short list and the remaining old long list exactly once in total. Transfer the marks along these paths, changing the sign for a reversed edge. All current discrepancies, including zero values, are thus sums of distinct marked terms with signs. Their number of nonzero positions is at most $S$, and each of their values is within $SW$ of a combination of the $r$ real numbers with integer coefficients of modulus at most $S2^{P_* /(4S)}$. Stop at the first zero remainder, with $n=g$.

For every power of two $L$ in the range
$$
                 2^{4P_*}(g+M+1+W)\le L\le q/2                  \tag{5}
$$
one can truncate a long comparison to a length $b'$ with
$$
                  2L/3\le b'\le2L,\qquad n\le2b'/3,
                          \qquad b'+n\le q .                    \tag{6}
$$
To check this, take the last pair with $b\ge L$. Its smaller side $n<L$, including at the last stage. If $n\le2L/3$ use $b'=L$. Otherwise use $b'=\lceil3n/2\rceil$ if this fits. If it does not, then $n<b<3n/2$ as equality $n=b$ could only occur at $g$. Use the next pair $(b-n,n)$ with its full long comparison. This is the truncation in the earlier order estimate.

Write $b$ for the resulting length, $j=\lfloor\log b\rfloor$. Every such $b$ satisfies
$$
  b\ge 2^{20}(M+1),\qquad b\ge2^{3P_*},\qquad
                        SW\le b\,2^{-3P_*-1}.                  \tag{7}
$$
Call the comparison small if
$$
                     |e_i-e_{n+i}|<b\,2^{-3P_*}
                         \qquad(0\le i<b).
$$

### 2.1. Small differences

There are at most $2P_*$ indices $j$ of small comparisons, uniformly over the cycles and shifts. Here are the details of the raw estimate from the [earlier order proof, §2](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md). In that proof individual letters at disagreements are small. Only their differences need be small.

Let $Y_i=X_{n+i}$, $q_i=\sum_{0\le l<i}e_l$, $p_i=q_{n+i}-q_n$ and $\delta_i=p_i-q_i$. For $i\le b+n$ the cycle identities give
$$
        M+\beta i\le H_i+q_i-i\le M+\beta i+2\sqrt b .            \tag{8}
$$
The correction is at most $(1+\ln(2b))/(3\ln2)$ by distinctness up to the last input and the harmonic sum. In particular $q_{b+n}\le5b$, and the smallness assumption gives $A=\max_{i\le b}|\delta_i|\le S b\,2^{-3P_*}$. Direct subtraction of the recurrences gives
$$
     3^{b-u}2^{p_u}(Y_u-X_u)
       =3^b(Y_0-X_0)+
         \sum_{i=1}^u(2^{\delta_{i-1}}-2^{\delta_i})
                                  2^{q_i}3^{b-i}X_i              \tag{9}
$$
for $0\le u\le b$. The left sides never vanish since the two inputs are separated by $0<n<q$.

Use an integer point with initial coordinate $3^b(Y_0-X_0)$ and one coordinate $2^{q_i}3^{b-i}X_i$ at every $i$ with $\delta_{i-1}\ne\delta_i$. Call the latter ordinary. Use the right side of (9) for $u=b$ as a linear form $\mathcal S$. Put $R_i=\alpha(b-i)$.

* At 3 use coordinates with raw bounds $-R_i$.
* At 2 use ordinary coordinates of bound $-q_i$ and the form $\mathcal S$ of bound $-p_b$.
* At infinity use the initial coordinate and the ordinary coordinates minus their next ordinary successor if any, keeping the last one unchanged. Use $R_i+q_i+c_i$ with $c_0=H_n+2\sqrt b$ and $c_i=H_i$ at the last ordinary coordinate. For an edge $i<i'$ between consecutive ordinary coordinates put $c_i=(q_{i'}-i')-(q_i-i)$. This works since
  $$
   0<2^{q_{i'}-q_i}3^{i-i'}X_{i'}-X_i
    =\sum_{l=i}^{i'-1}2^{q_l-q_i}3^{i-l-1}<2^{c_i}
  $$
  by monotonicity of $q_l-l$ and summing the geometric majorant.

All costs are nonnegative and the ordinary ones sum to at most $M+\beta b+2\sqrt b$ by telescoping and (8). Thus the full raw bound is
$$
      P_{\rm raw}=\sum_i c_i-p_b
           \le2M+\beta(n+b)-b+6\sqrt b\le -b/64               \tag{10}
$$
by (6)–(7), $p_b\ge b$ and $\beta<0.585$. The dimension $d$ is at most $S+1$ and at least two. Without ordinary coordinates (9) would give $p_b\le H_n$, contrary to (10). The ranges sum to less than $64b$. The only nontrivial coefficient height is at 2, so the parameter $H$ of Flag intervals is at most $1+(2A+1)\ln2$ by clearing $2^A$.

For a rational subspace through the point select coordinate indices $I$ greedily in decreasing order of time. They give a basis at infinity as the successor has been processed earlier. Express the restriction of $\mathcal S$ in the coordinate basis $I$ and let $i_*$ be its earliest nonzero index. If the initial coordinate was selected, it is independent of all ordinary ones and its coefficient is one, giving $i_*=0$. Thus replacing $i_*$ by $\mathcal S$ gives an allowed basis at 2. The cost adjustment is $q_{i_*}-p_b$.

At 3 choose a coordinate basis maximizing the sum of $R_i$. Relative to the minimizing basis $I$ the gain is at least $\alpha i_*$. Indeed at a cut $z$ write $A_z,B_z$ for the spans of the coordinate restrictions with time at most $z$ and greater than $z$, respectively. The difference of the two greedy counts up to time $z$ is $\dim(A_z\cap B_z)$. For $0\le z<i_*$, the restriction of $\mathcal S$ lies in $B_z$, so its prefix through $z$ lies in both spans and is nonzero by (9). Integrating the counts proves the gain. When $i_*>0$ the missing $c_0$ covers $q_{i_*}-\alpha i_*$ by (8) and $H_n\ge M$. At $i_*=0$ there is no extra term. Thus the selected raw sum is at most (10).

Use Flag intervals §5.1 with $Q=2^{64b}$. The point lies outside the distinguished space and $H_Q\le Q^{-1/(4096(S+1))}$. By (7) and the bound on $A$ one has $\ln Q\ge2^{P_*}H$. Its Theorem 1 therefore gives at most $P_*$ indices of $\ln Q$ and at most $2P_*$ indices $j$, as claimed.

### 2.2. Large differences and independent combinations

At every other index $j$ choose one large difference and one approximation to it by a combination of the $r$ numbers. Write the approximation as $a_j\cdot v$, where $v$ is their column, $a_j$ is integral and $\|a_j\|_\infty\le S2^{P_* /(4S)}$. By (7), (8) and the error bound $SW$,
$$
            2^{j-3P_*-1}\le |a_j\cdot v|\le 12\cdot 2^j .       \tag{11}
$$
For $r=0$ this is impossible. Within any residue class modulo $6P_*+3$, the vectors $a_j$ are linearly independent. In increasing order, at a first dependence Cramer's rule on an invertible minor would express that vector using at most $r$ previous vectors with coefficients bounded in absolute value by
$$
                    r!\left(S2^{P_* /(4S)}\right)^r .
$$
Indeed the denominator is a nonzero integer. Even after multiplication by $r$ the bound is less than $2^{P_*}$ since $r\le S$ and $2S\log S+\log S<P_*/2$ by (1) of Flag intervals. But (11) gives a ratio exceeding $2^{P_*}$ to every preceding absolute value in that class. Thus at most $(6P_*+3)r$ further indices occur.

By (6) each index of $b$ covers at most three powers $L$. Counting (5) gives
$$
          \log\frac q{g+M+1+W}
                  \le 4P_*+2+3(2P_*+(6P_*+3)r).
$$
For $z=\log(q/(g+W))\ge1$ we have $(g+M+1+W)/(g+W)\le36+16z\le52z$, by (25) of Flag intervals. Use $\log z\le z/2+1$ and $\log(2+2^z)\le z+1$. For $z<1$ the left side of (2) is less than two. This proves (2) in all cases. $\square$

## 3. Counting period indices for every order

For Theorem 2 it matters that the very first Euclidean lengths are within a *polynomial* factor of $q$, apart from polynomially many indices of $q$. We first establish this using the uniformity in Flag intervals, Theorem 2. Then we use the comparison constructed in ER and replace its arithmetic descent by the count of Flag intervals, Theorem 1.

### 3.1. Initial lengths

Use the constants $K,D,T_0,L_0,h_0,J_b,J_1,C_1,\eta,W,J_0$ of ER §1.1. Here $W$ has its meaning in ER only. These are absolute constants. Use new bounds
$$
  L=2^{12}(S+2)^2,\qquad B=2L^{J_0+2},\qquad H_0'=M+2+2\log q .
$$
We may first count $O(\log(2S))$ initial indices directly so that
$$
                    B(H_0'+SB+1)<2^{-45}q .                     \tag{12}
$$
For example, $q\ge 2^{120}(S+2)^4 B^4$ suffices by $M\le18+16\log q$ and $\log q\le\sqrt q$ there.

At each pair $n_j\le b_j$ up to and including stage $J_0$ or the last stage if earlier, the long list has at most $S$ disagreements, as in §2. The initial pair has $b_0\ge q/2$. Until the first stage with $b_j\ge L n_j$ we have
$$
                   b_j\ge q/(2L^j)
$$
also at that first stage, because $b_{j+1}=n_j$ at positive remainders. If there is such a first stage by $J_0$, then $M\le b_j/64$ by (12). All maximal agreement intervals in the long list of length at least $n_j$ have period $n_j$ and no return at that lag. At most $S+1$ intervals leave out at most $S+(S+1)(n_j-1)<b_j/4$ positions and have period sum at most $(S+1)n_j$. The last condition of Flag intervals, Theorem 2, with $m=S+1$ follows by the definition of $L$. Thus there are at most $C_{S+1}\ll S^5\log(2S)$ indices of these $b_j$ across *all* cycles and stages. Since $b_j\le q\le B b_j$ this case costs $O(S^5\log^2(2S))$ indices of $q$.

On the remaining indices, including a possible zero remainder, for all existing $0\le j\le J_0$,
$$
              q/n_j\le B,\qquad (H_0'+SB+1)/n_j<2^{-35}.        \tag{13}
$$
These are precisely ER (19). ER (16) holds as well, by (12) and summing the log corrections on at most one lap as in (8). The forward and reversed transfers of ER §4.2 apply independently, with all labels kept under cancellation. No bound on the greatest exceptional index has been used.

### 3.2. Data from the two rows

Keep the definitions of ER (2)–(3) for the following parameters with our modified $B$. To avoid a clash with the constant $D$ in ER, put
$$
 \begin{aligned}
      c&=S+C_1+10,\quad U=2^{\lceil99S/200\rceil+8(C_1+10)},\\
      L_*&=128(c+1)(B+1),\qquad D_0=16K L_*,\qquad N=D_0 U,\\
      V&=2^{16} KcB,\quad A=2^{16N^2},\quad C=c\,c!\,13^c,
                    \qquad G_*=C(AC)^c .
 \end{aligned}                                                     \tag{14}
$$
By ER §§5–7, under (13), there is a pair of rows of length $n=n_j$ for some existing $j\le J_0$, with the runs and pieces of ER §3 satisfying its numerical margin (13). This statement uses only the inequalities before the appeal to ER Lemma 2. To specify exactly the part being used, for each run let $\ell_i$ be the total length of its kept pieces, $B_i$ their common excess over one per step, $d_i\in[1,12]\cap\mathbb Z$ its width. Let $K'=1$ or $K$ be the number of common layers and $C_{\rm real}$ the sum of the real chain costs divided by $K'$ before sharing increments. Then
$$
 \begin{aligned}
      \sum_i(1-1/d_i)(\alpha\ell_i+B_i)-C_{\rm real}
                &\ge2^{-20}n,\\
      \#\{\text{runs}\}&\le c,\qquad \prod_i d_i\le U .
 \end{aligned}                                                     \tag{15}
$$
For a zero remainder this is the constant-column comparison of ER §5, including its (23). For positive remainders through stage $J_0$ it uses the marked intervals and excess distribution of ER §6, with the two choices of ER §7. These parts require the upper bounds in (13) and ER (16), with no further dependence on its former $B$ or on an arithmetic size cutoff. In particular it is important to keep the gaps between the pieces, by taking maximal components after each operation.

Apply ER (12) to these runs, with its separation factor $A$. Denote by $u\le U$ the actual number of separated shifts and by $M_i$ the number of edges in direction $i$. For some $1\le G\le G_*$ this gives distances greater than $AG$ between distinct shifts, exponents $|\xi|\le2G$ on the matching edges, and
$$
              \sum_i M_i(\alpha\ell_i+B_i)
                 \ge u\sum_i(1-1/d_i)(\alpha\ell_i+B_i).
$$
The argument of ER §3.2 down to (15) then gives an integral point $Z$ and three rational bases, in dimension $2\le d\le D_0u$. Indeed the counts of ER §8 are at most $L_*$ times per row, giving at most $(2K+2)L_*u$ coordinates before omission. A matched piece exists by (15) and the weighted inequality, leaving at least its two first-row coordinates.

Use the raw bounds of ER §3.2, namely $R_t+W_t+c_t$ at infinity, $-W_t$ at 2 and $-R_t$ at 3 with an extra subtraction $\alpha(f-a)$ on a matched difference at the end of $[a,f)$. Here $R_t=\alpha(kn-t)$ in layer $k$, $W_t$ is the cumulative binary exponent in the given row plus the corresponding separated shift, and $c_t$ is its assigned chain cost. Their sum is exactly
$$
       P_{\rm raw}
          = K'\left[u C_{\rm real}-\sum_i M_i(\alpha\ell_i+B_i)\right]
          \le -2^{-20}K'u n.                                     \tag{16}
$$
Indeed ER (14) removes one real cost per edge and piece, and ER (15) supplies the extra saving at 3. The ranges sum to less than $64 V n$. For instance $0\le R_t\le\alpha(K+1)n$, the binary totals and log states are at most $2q$, each shift is at most $22cq$ and every cost at most $2q$ by ER §§3, 8 and $q/n\le B$. The constants of (14) cover all these bounds.

### 3.3. Independence on the distinguished space

Take $Q=2^{64Vn}$ and center the bounds as in Flag intervals §5.1. By (16) the twisted height is at most $Q^{-\lambda}$ with
$$
                          \lambda=2^{-26}/(D_0 V).               \tag{17}
$$
The number $u$ cancels since $d\le D_0u$. The form matrices have a common denominator $2^{2G}$ and numerators bounded by $2^{4G+2}$, with at most four terms per row by ER (14)–(15). Thus their logarithmic parameter $H$ is at most $32G_*$ and every row has Euclidean height at most $2^{4G+3}$.

For the distinguished proper space $T$, EF Proposition 17.5 gives $H_2(T)\le2^{(4G+3)4^N}$. Suppose it contains $Z$. Consider the forms of ER (15) at one fixed layer and one fixed kept piece. Their values at $Z$ are of the form $w2^z$ with a common $w\ne0$ and pairwise distances of the exponents greater than $AG$, because the edges in that direction are a matching. A dependence of the restrictions on $T$ would give an integral relation with coefficients bounded by
$$
                  N!\left(2^{4G+2+(4G+3)4^N}\right)^N
                         <2^{AG}.                                \tag{18}
$$
Indeed use a basis with entries bounded by the Plücker height as in Flag intervals §2.1, clear the common denominator in the forms and take a maximal independent minor followed by one further row. Each evaluated entry is a sum of at most four products, and the sum of the absolute numerators in each of these particular rows is at most $2^{4G+2}$. Cramer's rule gives (18), with the strict inequality by $G\ge1$, $N\ge2$ and (14). No row vanishes at $Z$. Evaluating the relation at $Z$ and cancelling $w$ gives a sum of terms with distinct 2-adic orders, which cannot vanish.

Hence **each group separately** is independent on $T$. ER §3.3 now gives a selected raw sum at most the full value (16). In detail the coordinates in increasing $R_t$ give a basis at 2 and their real forms give a basis at infinity, as every extra term comes from a smaller $R_t$. Their $W_t$ cancel. At 3 use a greedy basis in order of decreasing $R_t$ raised on each matched difference from $\alpha(kn-f)$ to $\alpha(kn-a)$. The integral of the dimension of the intersection in ER §3.3 gains at least $M_i$ throughout this last interval, because the group of differences of the piece is independent. Those intervals have disjoint interiors across pieces and layers. The remaining real costs are nonnegative. This proves the required comparison with (16). Flag intervals §5.1 excludes $Z\in T$.

### 3.4. The count

Theorem 1 of Flag intervals, with (14) and (17) and including the initial range, bounds the number of indices of $\ln Q$ by
$$
  2P(N,\lambda)+1+\log(32G_*)
       \ll N^3\lambda^{-2}\log(2N/\lambda)
                              + c N^2+c^2\log(2c).
$$
Here $\ln Q=64Vn\ln2$ with fixed $V$ for each $S$. Thus an index of $\ln Q$ costs at most two indices of $n$. Each costs at most $2+\log B$ indices of $q$ by (13). We have
$$
       \log N=\tfrac{99}{200}S+O(\log(2S)),\qquad
          \log B+\log(1/\lambda)=O(\log(2S)).
$$
Adding the initial cases of §3.1 proves (3).

To obtain (4), at a large index $j$ take $S(j)=\lfloor(200/297)\log j-\sqrt{\log j}\rfloor$. This is eventually increasing. The failures with $s_{\min}\le S(j)$ up to $J$ are covered by (3) with $S(J)$ and a fixed initial range. Their number is $o(J)$ since $\sqrt{\log J}$ dominates $\log\log J$. For the last assertion of Theorem 2 instead take $S=\lceil c\log(J+1)\rceil$. $\square$

The proof of (2) counts many lengths inside a single cycle. The proof of (3) counts possible scales across cycles. Neither argument gives an exclusion of all nontrivial cycles.

