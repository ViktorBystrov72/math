# Distribution of period indices after cutting the common columns

Research note, 21 December 2026. We use [Common columns](common-column-cuts.md) (CC), [Periodic pieces](periodic-covers-and-order.md) (PC), [Rotation scale count](rotation-scale-count.md) (RS) and [Flag intervals](flag-intervals.md) (FI). Only the combinatorics, linear algebra and raw estimates of CC and PC will be used. The arithmetic inputs are those of RS, namely the published results of Evertse and Ferretti (EF) through FI and the estimate for two logarithms used in FI (25). No one-point effective Subspace Theorem is needed here.

## 1. Two counts

Use positive cycles of $q>1$ distinct odd inputs,
$$
       2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},
                            \quad i\bmod q.
$$
In the map with odd branch $3x+1$ each letter has length $e_i+1$, and with odd branch $(3x+1)/2$ its length is $e_i$. The even branch is $x/2$. We count disagreements only on the odd clock. Put
$$
 s(h)=\#\{i:e_i\ne e_{i+h}\},\quad R(h)=q/\gcd(q,h),\quad
 s_{\min}=\min_{0<h<q}s(h),\qquad \log=\log_2 .
$$

**Theorem.** Fix an integer $S\ge2$. Across all cycles with $s_{\min}\le S$, the number of distinct indices $\lfloor\log q\rfloor$ is at most
$$
                         2^{6S/5+O(\log(2S))}.                  \tag{1}
$$
In particular, outside a set of indices of natural density zero, $s_{\min}\ge(5/6-o(1))\log\log q$. Failure of $s_{\min}>a\log\log q$ with fixed $0<a<5/6$ costs at most $J^{6a/5+o(1)}$ indices through $J$.

For any integer $1\le k\le S$ take $\lambda=\lceil(S+1)/k\rceil$ and $B$ of PC (C), with $\log B\ll\lambda\log(2S)$. Across cycles with at least one shift satisfying $s(h)\le S$ and $R(h)>B$, the index count is at most
$$
                  2^{3k+O(\lambda\log(2S))}.                    \tag{2}
$$
Both counts are simultaneous in the period and the shift, with absolute effective constants and unbounded letters. Statement (1) improves the exponent $297/200$ in RS Theorem 2. Neither count locates the last exceptional index.

## 2. Removing very unbalanced early stages

With $k$ given, let $L,F_1,F_2,m,B$ be precisely as in PC (C). Start at the least input and write $M=\log X_0$, $H=M+2+2\log q$. By FI (25), $M\le18+16\log q$. Count directly the $O(\log B+\log(2S))$ indices with
$$
                      q<2^{240}(S+2)^8 B^4 .
$$
On all remaining indices,
$$
                 H+S+10<q/(2^{90}B^2(S+1)^2).                  \tag{3}
$$
This follows from $\log q\le\sqrt q$ there. The harmonic correction over one lap is bounded by $H-M$ as in CC (3).

Form the Euclidean pairs $n_j\le b_j$ as in PC §2.1. If any $b_j\ge Lq/B$ satisfies $b_j\ge L n_j$, its forward long list has at most $S$ disagreements. Take the maximal intervals of agreement of length at least $n_j$. As in RS §3.1 they cover at least $3b_j/4$ steps, have period $n_j$, and no return at that period is possible. There are at most $S+1$ intervals and the sum of periods is at most $(S+1)n_j$. Also $M\le b_j/64$ by (3) and $b_j\ge2^{12}(S+2)(S+1)n_j$. Thus FI Theorem 2 gives $O(S^5\log(2S))$ possible indices of $b_j$ across all witnesses. Since $q/B\le b_j\le q$ their total cost in indices of $q$ is
$$
                       O\big(S^5\log(2S)(2+\log B)\big).         \tag{4}
$$
For every remaining witness with $R(h)>B$, whenever $b_j\ge Lq/B$, we have $n_j>b_j/L\ge q/B$ and the remainder is positive. Indeed a zero remainder would give $n_j=\gcd(h,q)$ and $R(h)\le B$. This is the conclusion of PC §2.2 without invoking a last-scale bound.

## 3. Two comparison constructions

Put $D_*=2^{80}(S+1)$, $c=S+10$, $V_*=2^{140}(S+1)B$. Use the following cases.

* For $R(h)>B$ take $U=2^k$. Apply PC §§3–5. Those arguments require the conclusion of §2, the parameters in PC (C) excluding its arithmetic thresholds, and PC (E) only for $H$ and the small errors. Condition (3) supplies those inequalities, including $b\ge q/B$ in PC (H) and $64(S+1)\log q+2M<2^{-30}b/\lambda$ in PC (J). Thus we have two rows with lengths $b+n,b$ ending at the minimum, at most $32(S+1)$ times per row, and at most $k$ directions selected by length. The pieces give $\alpha\ell/2-C_{\rm real}>.7 b/\lambda$, where $\alpha=\log 3$. Use PC A.2–A.3 before the arithmetic step, with width two. If $u\le U$ shifts survive, the raw sum over all forms is at most $-.7ub/\lambda$. Here no shared real increments are deleted.
* For $R(h)\le B$ take $U=2^{\lceil2S/5\rceil+12}$. With $n=q/R(h)$ we have CC (4) by (3). Use CC §§2–4 up to the application of descent. These arguments use only $q/n\le B$, the harmonic estimate and CC (4). In particular they supply a pair satisfying CC (7). The raw sum using the nonnegative charges, after the matched deletions, is at most $-2^{-41}u n$ with $u\le U$.

Here and in both constructions use $N=D_*U$, $A=2^{16N^2}$, $C=c\,c!\,13^c$ and $G_*=C(AC)^c$ for the matching. There is $1\le G\le G_*$ with exponent errors at most $2G$ on the edges and mutual distances greater than $AG$ for the separated shifts. In the first case write $w=b$ and in the second $w=n$. The rational bases in dimension $d$ and integral point $Z$ satisfy
$$
 \begin{gathered}
    q/B\le w\le q,\qquad 2\le d\le D_*u,\qquad
    P_{\rm raw}\le-2^{-41}uw/\lambda,\\
    \text{sum of the three ranges of raw log bounds}\le V_* w .
 \end{gathered}                                                    \tag{5}
$$
Indeed at least one piece is matched, with two distinct first-row coordinates remaining. Use the levels, binary exponents and real charges as in RS §3.2. All unshifted binary sums and state logs are at most $2q$, translates at most $22cq$, levels at most $2(2^{60}+1)q$, and individual charges at most $4q$ from PC (I), CC (6) or an excess or terminal log. These bounds imply (5) also for the increased weights at 3.

## 4. Flag count

The form matrices have common denominator $2^{2G}$ and absolute numerators at most $2^{4G+2}$ as in RS §§3.2–3.3. Thus the FI logarithmic parameter is at most $32G_*$. Center with $Q=2^{V_* w}$. By FI (19) and (5),
$$
       H_Q(Z)\le Q^{-\theta},\qquad
                       \theta=\frac{2^{-41}}{\lambda D_* V_*}.
$$
If the distinguished proper space $T$ of FI contains $Z$, EF Proposition 17.5 and RS (18) show that the group of matched differences for any one piece and layer is independent on $T$. Indeed the coefficient bound, the separation $AG$ and the common factor times powers of two for each group's values are unchanged in both cases. Apply the greedy argument of PC A.3 in the first case and CC §2.1 in the second. Their selected **raw** sums are at most the corresponding full raw sums, by cancellation of the binary exponents, nonnegativity of remaining real charges and integration of the rank of each group over disjoint intervals. FI §5.1 therefore excludes $Z\in T$.

FI Theorem 1 now gives at most
$$
   2P(N,\theta)+1+\log(32G_*)
     \ll N^3\theta^{-2}\log(2N/\theta)+c N^2+c^2\log(2c)
$$
indices of $\ln Q$. Since $V_*$ is fixed for the given $S,k$, each costs at most two indices of $w$ and then at most $2(2+\log B)$ indices of $q$. In the first case this gives (2) after adding (4) and the initial range. For (1) use $k=\lceil S/8\rceil$ so $\lambda\le12$ and $\log B+\log(1/\theta)=O(\log(2S))$. The first case then costs $2^{3S/8+O(\log(2S))}$, while the second costs $2^{6S/5+O(\log(2S))}$. The density assertions follow as in RS §3.4 using respectively $\lfloor(5/6)\log J-\sqrt{\log J}\rfloor$ and $\lceil a\log(J+1)\rceil$ as budgets. $\square$
