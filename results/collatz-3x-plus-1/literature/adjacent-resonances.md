# Adding the full initial 3-adic order at a Collatz join

Research note, 21 December 2026.

## 1. A height inequality without a resonance exception

Let $z_0,\ldots,z_{2n}$ be positive odd integers with $2^{a_i}z_{i+1}=3z_i+1$, where the letters $a_i$ are positive integers of unrestricted size. This records one odd step and all the following divisions by two in the classical map with odd branch $3z+1$. The version with odd branch $(3z+1)/2$ takes $a_i$ steps between the same odd inputs. Set
$$
 x_i=z_i,\quad y_i=z_{n+i},\quad e_i=a_i,\quad f_i=a_{n+i},
 \qquad x_i\ne y_i\quad(0\le i<n).
$$
We write $\log=\log_2$, $\alpha=\log 3$, $\beta=\alpha-1$, $\gamma=1-\beta$, $H_x=\log x_0$, $H_y=\log y_0$. Let $M$ be the set of steps with $e_i\ne f_i$ and $s=|M|$. Use the totals
$$
 \begin{aligned}
 P_i^x&=\sum_{h<i}e_h,\quad P_i^y=\sum_{h<i}f_h,\quad
 D_i=P_i^y-P_i^x,\quad R=3^n2^{-P_n^x},\\
 E_x&=P_n^x-n,\quad E_y=P_n^y-n,\quad
 P=\sum_{i\in M}(f_i-1),\qquad E^\#=E_x+P .
 \end{aligned}                                                     \tag{1}
$$
Thus $E^\#$ counts the common excess above one once and counts the excesses of both letters at each disagreement. Write $v=\nu_3(y_0-x_0)$.

**Theorem 1.** For $H_x,H_y=O(n)$ and $s=o(\log\log n)$,
$$
 \begin{aligned}
         H_x&\ge \gamma n+E^\#+\alpha v-o(n),\\
         H_y&\ge n+P+\alpha v-o(n).
 \end{aligned}                                                     \tag{2}
$$
There are effective finite inequalities below. For fixed $s$ the errors in (2) are $O_s(n/(\log n)^{1/(64(s+1))})$, with the constants also depending on the given height bound. In particular, no conditions on the locations of the mismatches or on $v$ modulo $n$ are imposed. Coincidence $x_n=y_n$ at the very end is impossible in this range for all sufficiently large $n$.

[Affine adjacent segments, (3)](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/affine-adjacent.md) gives the first line with the smaller excess $\sum_i(\max(e_i,f_i)-1)$ for a fixed number of separated mismatches, subject to nonresonance. [Endpoint heights, (2)](two-row-endpoint-heights.md), abbreviated EH, obtains $\gamma n+\max(E^\#,\beta v)-o(n)$ without these restrictions. Here we first apply the $E^\#$ bound of EH. It makes the real affine remainders small enough to rule out relations **between** the groups of 3-adic differences that must be counted on the same interval of levels.

The quantitative arithmetic input is [Asymmetric jet elimination, Theorem 3 and (7)](asymmetric-jet-elimination.md), abbreviated AJ, in the descent of [Large margins, Lemma 2](large-margin-rotations.md), abbreviated LM. It uses intermediate results in [Sernau's edition of the AAC project](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src). This is a written proof. The checking of the final AAC theorem and the separate checking of the jet lemma do not certify these applications. The inequalities are necessary conditions on positive trajectories. They do not exclude all cycles or prove boundedness.

### 1.1. Stronger versions

Let $L\ge0$ be an integer. For $0\le i\le n$ define
$$
 v_i(L)=\max_{1\le a,b\le 2^L}\nu_3(a y_i-b x_i),\qquad
 G=\max\left(0,\log y_n-\min_{1\le a,b\le2^L}\lambda(a y_n-b x_n)\right),
 \quad
 \lambda(m)=\log(|m|/2^{\nu_2(m)}).
                                                                    \tag{3}
$$
The coefficients here are integers. The nonvanishing of all the differences will follow at the stated threshold. The simpler initial contribution is $v_0(L)\ge v$.

For a further contribution at an interior or final index $i$, call an endpoint $f\in\{0,\ldots,n\}$ bad for $i$ if
$$
               D_f-\max(D_i,\log R)>P+n/4 .                     \tag{4}
$$
Each such $f$ satisfies $f<i$. Indeed $D_f-D_i\le P$ for $f\ge i$. Put $b_i=+\infty$ if there are no such endpoints, and $b_i=n-\max\{f:f\text{ is bad for }i\}$ otherwise. Set
$$
          \Theta=\max_{0\le i\le n}\min\{v_i(L)-i,b_i\}.
                                                                    \tag{5}
$$
Then $\Theta\ge v_0(L)$ and $\Theta\ge\max_i(\min(v_i(L),n)-i)$. When $R\ge 2^{-n/4}$ all $b_i=+\infty$ since $D_f\le P$ for every $f$. The same absence of a cutoff holds individually at each $i$ with $D_i\ge-n/4$.

**Proposition 2.** Let $B\ge2$, $T\ge1024B$ be integers and $H_x,H_y\le Bn$. For an integer $J\ge0$ include in a marked set $M_0$ the mismatches, step zero and at most $J$ other steps. Use the parameters
$$
 \begin{aligned}
 D&=32(T+2)(s+J+5),\quad U=T^s,\quad N=DU,\quad c=8T(s+2),\\
 V&=64(B+2)T^2,\qquad V_0=8(B+2)T,\\
 A&=2^{16N^2},\quad C_0=c\,c!\,13^c,\qquad G_*=C_0(AC_0)^c,\\
 \mathcal S(d,V_0)&=2^{2^{185}d^{12}V_0^4},\\
 Q&=T(1+L)\left(\mathcal Q_0(D,U,c,V)
                      +16AG_*\mathcal S(N,V_0)\right),
 \end{aligned}                                                     \tag{6}
$$
where $\mathcal Q_0$ is given by AJ (7). If $n\ge Q$, all differences in (3) are nonzero. Put $\mathcal E=16Bn/T+8(s+J+4)$. Then
$$
 \begin{aligned}
 H_x&\ge \gamma n+E^\#+\sum_{i\in M_0\setminus M}(e_i-1)
                         +\alpha\Theta+G-\mathcal E,\\
 H_y&\ge n+\sum_{i\in M_0}(f_i-1)+\alpha\Theta+G-\mathcal E .
 \end{aligned}                                                     \tag{7}
$$
The same $Q$ works simultaneously for every choice of $M_0$. In particular one can mark the $J$ heaviest further agreements. By AJ (8),
$$
              \log(Q/(1+L))\ll
                  (B+2)^4(s+J+5)^{12} T^{16+12s}
                  +(B+2)^4(s+J+5)^{12}T^{20+8s}.                \tag{8}
$$
Thus one can take $L$ as large as $\lfloor n^{1-\epsilon}\rfloor$ for any fixed $\epsilon>0$ in the asymptotic regime of Theorem 1. Indeed take $J=0$ and $T=\lfloor(\log n)^{1/(64(s+1))}\rfloor$. Then $T\to\infty$ and (8) is at most $(\log n)^{5/16+o(1)}$. Taking $L=0$ already proves Theorem 1 from Proposition 2.

## 2. Sparse real sums with distinct powers of $3^n$

All heights in the proof are binary logarithmic heights. The projective height $h(u)$ is the log of the maximum norm of a primitive integral representative. For forms we take the affine height by adjoining 1. The absolute values satisfy $|p|_p=1/p$.

**Lemma 3.** Let $d,V_0\ge2$ be integers and $h\ge0$. Suppose $n\ge(1+h)\mathcal S(d,V_0)$. Consider a sum of at most $d$ terms
$$
 F=\sum_\ell c_\ell 2^{a_\ell}3^{k_\ell n}
       =\sum_k F_k 3^{kn},\qquad
 F_k=\sum_{k_\ell=k} c_\ell 2^{a_\ell},
$$
where $c_\ell,a_\ell,k_\ell$ are integers, $|c_\ell|\le2^h$, $|a_\ell|\le V_0 n$ and $0\le k_\ell\le V_0$. If at least one $F_k$ is nonzero then
$$
                |F|> 2^{-n/16}\max_k |F_k|3^{kn}.              \tag{9}
$$

**Proof.** We detail the height and coefficient bookkeeping to allow very close or repeated binary exponents. Put $\mu=1/(2^{10}V_0)$. In dimensions $2\le m\le d$ the height multiplier in AJ (3) satisfies
$$
                    \mathcal A_0(m,\mu)\le
                         2^{2^{171}d^{12}V_0^4}.
$$
Indeed the two parameters there are at most $2^{26}d^2V_0$ and $2^{60}d^5V_0^2$. For a list $u$ of terms $2^{a_\ell}3^{k_\ell n}$ we have $h(u)\le4V_0 n$. After clearing the binary denominators every entry is at most $2^{2V_0n}3^{V_0n}$. The product of the three maximum norms is $2^{h(u)}$ and the product of the three absolute values of any single entry is 1.

For an integral row of coefficients of log size at most $b$, the applicable conclusion of AJ Theorem 3 is a nonzero integral relation of log size at most $4^d(d+1)^2(b+\log{\rm e})$. Here and below the hypothesis used is a basis product at most $2^{-n/32}$ before division by norms and $h(u)\ge n/2$. Normalization then gives the required exponent $m+\mu$. The height cutoff holds throughout for
$$
                 b+1\le 2^{20d^2}(h+1)                           \tag{10}
$$
by the choice of $\mathcal S$. If the relation has coefficients $w_\ell$ with $w_i\ne0$, eliminating entry $i$ from a linear sum gives coefficients $w_i c_\ell-c_i w_\ell$ for $\ell\ne i$. One such step increases the bound on $b+1$ by a factor at most $2^{6d}$. The same estimate covers passing from the old row to the relation itself. Thus (10) suffices for two nested descents of at most $d$ steps each and a transition to the relation row. Zero coefficients may be dropped.

First, no nonzero sum $\sum_\ell c_\ell 2^{a_\ell}$ occurring as a group of such a relation can have 3-adic order at least $n$. If it did, take the entries $u_\ell=2^{a_\ell}$ and replace one coordinate with nonzero coefficient at 3 by this sum, keeping the coordinate bases elsewhere. The product is at most $3^{-n}$. Clearing to primitive integral entries multiplies the sum by a power of two. Its absolute value is then at least $3^n$ and at most $d\,2^{b+h(u)}$, so $h(u)\ge n/2$. This excludes dimension one. In larger dimension apply AJ and eliminate one entry as above. The new sum is multiplied by a nonzero integer, so is still nonzero and has order at least $n$. Descent proves the assertion.

Suppose now (9) fails. Delete zero coefficients. At infinity replace a largest entry of $u$ by the row defining $F$. The product is at most $d\,2^{b-n/16}\le 2^{-n/32}$. There must be at least two different $k$ since otherwise (9) holds. The ratio of the corresponding entries has 3-adic order of absolute value at least $n$, so $h(u)\ge n\log 3$. Apply AJ. In the resulting relation **each** group at fixed $k$ sums to zero. Otherwise the least $k$ with a nonzero group gives a binary sum of order at least $n$ at 3, impossible by the preceding paragraph. Thus eliminating an entry multiplies *every* $F_k$ by the same nonzero integer $w_i$. Failure of (9) persists and at least one group is still nonzero. The list strictly shortens, a contradiction. $\square$

## 3. Real approximation and simultaneous independence

Assume the hypotheses of Proposition 2. Apply EH (21) with $t=n$, $j=J+2$ and with the AJ (7) threshold as in AJ §4. Only the consequence
$$
                      H_x\ge E_x+P+3n/8                          \tag{11}
$$
is needed at this stage. Indeed $16B/T\le1/64$, $8(s+J+4)/n<1/64$ and $\gamma-1/32>3/8$. The parameters in (6) cover that application with $V$ of EH equal to $B$, including the spare marks. We keep the notation $V$ in (6) for its larger arithmetic parameter.

Write $p=P_n^x$ and $\sigma_i=2^{D_i}$. For $w=x,y$ set
$$
       d_w(i)=3^{-i}2^{P_i^w}w_i-w_0
              =\sum_{h<i}2^{P_h^w}3^{-1-h}.
$$
By monotonicity of the partial excesses, $0\le d_x(i)\le2^{E_x}$ and $0\le d_y(i)\le \sigma_i 2^{E_x}$, the latter since $P_i^y-i=P_i^x-i+D_i$. We have $y_0=R(x_0+d_x(n))$. Consequently, for $1\le a,b\le2^L$,
$$
 \begin{aligned}
 \delta_i(a,b)&=3^{-i}2^{P_i^y}(a y_i-bx_i)
                     =x_0(aR-b\sigma_i)+\eta_i(a,b),\\
 |\eta_i(a,b)| &\le 2^{E_x}(aR+(a+b)\sigma_i)
                    \le 2^{E_x+L+2}\max(aR,b\sigma_i).
 \end{aligned}                                                     \tag{12}
$$
All prefix sums are at most $(B+2)n$ by positivity and $3w+1\le4w$. Apply Lemma 3 to $aR-b\sigma_i$ with $h=L$. By (6) and (11) the main term in (12) has larger absolute value than the error. This proves the asserted nonvanishing even at $i=n$.

### 3.1. A lemma for overlapping intervals of levels

Fix an index $i$ and $a,b$ as in (12). Let $1\le g\le(1+L)G_*$. Suppose $\mathcal U$ consists of at most $U$ nonnegative integers below $4T(B+2)n$ with pairwise distances greater than $Ag$. For at most $T$ distinct indices $2\le k\le T+1$ take groups of numbers
$$
                   2^{z'} R^k\delta_i(a,b),
                    \qquad z'\in\mathcal U_k\subseteq\mathcal U .
                                                                    \tag{13}
$$
Optionally take **one** more group with
$$
                 2^{z'}R^j\delta_f(1,1),
                     \quad z'\in\mathcal U'_j\subseteq\mathcal U ,
                    \quad 2\le j\le T+1,\quad j>k
                                                                    \tag{14}
$$
for every present $k$. If both kinds occur, require $f$ not to be bad for $i$.

**Lemma 4.** No nonzero integral relation on this entire list has coefficients of absolute value at most $2^{Ag}$.

**Proof.** Collect the coefficients times $2^{z'}$ of each group, writing $A_k$ for (13) and $C$ for (14). A nonzero coefficient in a group gives a nonzero sum there, since the nonzero terms have distinct 2-adic orders. Put $A_k=0$ at missing positions. If (14) is absent, take $j=T+2$, $C=0$, $f=0$.

The polynomial
$$
             F(Z)=(aZ-b\sigma_i)\sum_{k=0}^{j-1}A_k Z^k
                             +C Z^j(Z-\sigma_f)
                  =\sum_l p_l Z^l                                \tag{15}
$$
is nonzero by its top degree when $C\ne0$, and by the first product otherwise. Define $M_*=\max_l |p_l|R^l>0$. Lemma 3 gives
$$
                           |F(R)|>2^{-n/16}M_* .                 \tag{16}
$$
Indeed, expanding the binary sums gives at most $2(T+1)U\le N$ terms. Their exponents of 2 after substituting $R$ have the form $z'+d-lp$ with $d=0,D_i$ or $D_f$, hence are bounded in absolute value by $(5T+4)(B+2)n\le V_0 n$. We have $0\le l\le T+3$ and may take $h=Ag+L$ in (6). The group sums of Lemma 3, including the powers of $3^n$, are exactly $p_lR^l$.

To compare the errors with (16), put
$$
        U_*=\max(aR,b\sigma_i)\sum_{k<j}|A_k|R^k
                         +|C|R^j\max(R,\sigma_f).
$$
If $aR\le b\sigma_i$, the equations $p_k=aA_{k-1}-b\sigma_i A_k$ for $k<j$, starting with $A_{-1}=0$, give $b\sigma_i |A_k|R^k\le(k+1)M_*$. The last two coefficients are $p_j=a A_{j-1}-C\sigma_f$, $p_{j+1}=C$, so $U_*\le(j+2)^2 M_*$.

If $aR>b\sigma_i$, start from the other end. We have
$$
    a|A_{j-1}|R^j\le M_*+|C|\sigma_f R^j,\qquad
    a|A_{k-1}|R^k\le M_*+a|A_k|R^{k+1}\quad(1\le k<j).
$$
Hence $U_*\le(j+2)^2(1+\sigma_f/R)M_*$. With just one kind of group we can drop $\sigma_f/R$ here, by $C=0$ or directly by (15) when all $A_k=0$. Otherwise $\log R>D_i-L$ and the exclusion of (4) gives $\sigma_f/R\le 2^{P+n/4+L}$. In both directions of the recurrence this proves
$$
             U_*\le (T+4)^2\,2^{1+P+n/4+L} M_* .                 \tag{17}
$$
A relation on (13)–(14) would now imply by (12)
$$
 |x_0F(R)|\le 2^{E_x+L+2}U_*
         \le x_0M_*\,2^{-n/8+2L+3+2\log(T+4)}
         \le x_0M_*\,2^{-n/16}.
$$
We used (11) and $2L+3+2\log(T+4)\le n/16$ from (6). This contradicts (16). $\square$

## 4. Counting all the gains at the join

Take $i,a,b$ attaining (5) and (3), so $\nu_3(a y_i-bx_i)\ge i+\Theta$. Add $i-1,i$ to the marked set whenever they are steps in $[0,n)$. Denote the resulting set by $M_1$. It has size at most $s+J+3$ and isolates $i$ from either end of any unmarked piece. Use the maximal nonempty components $I=[a_I,f)$ of unmarked steps, separated by at least one marked step. Their total length is $\ell=n-|M_1|$. Write $c(I)$ as in EH (5), the log of the maximum of 1 and the common normalized affine increment, and let $C=\sum_I c(I)$.

Use EH §§3.1–3.3 at $t=n$ with $K=T$, including the raised terminal saving $G$ of (3). We give the precise choices and changes. Put weight $\alpha |I|+c(I)$ on $D_f$ for each $I$, weight $G$ on $D_n$ and weight $\alpha\Theta$ on $D_i$. Their sum satisfies
$$
                    W=\alpha\ell+C+G+\alpha\Theta\le5Bn .
$$
Indeed $C\le E_y\le(B+1)n$, $G\le(B+1)n$ and $\alpha\Theta\le Bn+L+1$ by the nonzero difference, the height bounds and subtraction of $\alpha i$ in (5). Here $\log\max(x_i,y_i)\le Bn+i$. Thus the stated estimate holds even at $B=2$ by $L+1<n/4$ and $\alpha<7/4$.

There are at most $s$ nonzero directions, since $D_0=0$ and the sequence $D_i$ changes only at mismatches. EH §3.1 gives a number $g$ and set $\mathcal U$ as in Lemma 4, with $u=|\mathcal U|\ge1$. In each direction $d$ it gives a matching with $m(d)$ edges $(z,z')$ satisfying $|d+z'-z|\le 2g$. The sum of the weights times the corresponding edge counts is at least $u(1-2/T)W$.

Use the integer coordinates at the marked step endpoints, 0 and $n$ with layer scales
$$
 \begin{aligned}
 U_{khz}&=3^{kn-h}2^{(K+1-k)p+P_h^x+z}x_h
                                        &&(2\le k\le K+1),\\
 Y_{khz}&=3^{kn-h}2^{(K+1-k)p+P_h^y+z}y_h
                                        &&(1\le k\le K+1).
 \end{aligned}                                                     \tag{18}
$$
The original level is $r_{kh}=\alpha(kn-h)$. Identify $U_{k,n,z}=Y_{k-1,0,z}$, giving $K$ joined chains and one further second row per $z$. At infinity take successive differences, keeping the terminal entry. For each piece and matched edge delete the second-row start using EH (15), saving $c(I)$. At 2 take leading forms. In both lists use EH (16) at each matched terminal when $G>0$, saving $G$ there. By (12) the zero-terminal case of EH never occurs. This leaves the leading forms invertible at each level and each real form equal to its leading form plus terms of lower level.

### 4.1. The changes at 3

Use the remaining coordinate forms at 3 subject to the following two replacements in layers $2\le k\le K+1$.

* At the end $f$ of each common piece, replace $Y_{kf z'}$ by $Y_{kf z'}-2^\xi U_{kf z}$ on an edge for $D_f$, with $\xi=D_f+z'-z$. Use weight $r_{k,a_I}$. Subtraction of the recurrences gives the extra factor $3^{|I|}$.
* If $\Theta>0$, at time $i$ replace $Y_{ki z'}$ by $aY_{ki z'}-b2^\xi U_{ki z}$ on an edge for $D_i$, with $\xi=D_i+z'-z$. Use weight $\alpha(kn+\Theta)$, justified by the choice of $i,a,b$.

Each log absolute value at 3 is at most the negative of its weight. The second replacement uses a coordinate that survived the deletions and is never a piece end. For $i=0$ an identified coordinate $Y_{k,0,z}=U_{k+1,n,z}$ can occur in both kinds of replacements. In that case the ordered coordinates are $U_{k,0}$, $Y_{k,0}=U_{k+1,n}$ and $Y_{k+1,n}$, with missing outer coordinates simply dropped at the extreme layers. Each changed form subtracts a multiple of an earlier coordinate and has nonzero diagonal. At $i=n$ the second replacement changes only $Y_{k,n}$ and leaves $U_{k,n}=Y_{k-1,0}$ intact. At interior $i$ there is no identification in the second replacement. Thus the forms at 3 are invertible at every original level.

For each piece and layer count its group over the interval $[r_{k,f},r_{k,a_I})$ of levels. For the group at $i$ count only the interval
$$
                    [\alpha kn,\alpha(kn+\Theta)).               \tag{19}
$$
We discard any gain between its original level and $\alpha kn$. The piece intervals are pairwise disjoint, including between layers. An interval (19) can meet a piece interval from layer $j$ only when $j>k$ and
$$
                     \Theta>(j-k)n-f\ge n-f.
$$
Thus $f$ cannot be bad for $i$ by (5). At any real level, after dividing by $2^{(K+1)p}$, the values of all the groups being counted are exactly of types (13) and (14). There is at most one group of type (14).

### 4.2. Descent and the product estimate

Use the descent of LM Lemma 2 with AJ (7), $b_0=n/T$, its shift parameter $W$ set to $L$, and $g$ in place of its separation parameter $G$. The dimension is at most $Du$, the binary projective height is at most $Vn/T$, and the denominators and absolute numerators of the forms in a common presentation per row are at most $2^{4g+2}$. These bounds follow from EH §3.5 with $j=J+2$. The new forms have just two coefficients using $L\le g$, $|\xi|\le2g$. The extra marks were included in $D$.

The only modification of LM concerns the independence test. At each section reached by its proof, loss of independence of the **union** of the groups being counted at any one level would, by the same minor and denominator bound there, give a nontrivial integral relation among their values with coefficients of absolute value at most $2^{Ag}$. More explicitly the bound is $N!2^{4(N+1)b'}<2^{Ag}$ with $b'\le 6g\,2^{8N^2}$ for the current section. Lemma 4 excludes such a relation. Hence the joint independence needed here holds at every section reached in the descent, including the original space.

Choose bases greedily by increasing original level at 2 and with the same indices at infinity, and by decreasing weight at 3. As in EH §3.5, the gain between weights at 3 and original levels selected at 2 is the integral of the dimension of the intersection of two spans on the section. At level $r$ these are the leading forms of level at most $r$ and the forms at 3 of weight greater than $r$. Their sum is the dual because the changes at each original level are invertible and no weight was lowered. The intersection contains the jointly independent groups just counted. Its integrated dimension is at least
$$
            K\alpha\left(\sum_I |I|m(D_f)+\Theta m(D_i)\right).
$$
The real charges remaining after the savings are nonnegative. Using the full sum as an upper bound, the log of the product on the section is at most
$$
 \begin{aligned}
       &uK(2C+\log y_n)+u(C+\log y_n)-Ku(1-2/T)W\\
       &\hspace{8mm}\le
       uK\left(\log y_n-G+C-\alpha(\ell+\Theta)+13Bn/T\right).
 \end{aligned}                                                     \tag{20}
$$
Here $C+\log y_n\le 3Bn$, $K=T$ and $W\le5Bn$. If
$$
                    \log y_n-G+C\ge
                           \alpha(\ell+\Theta)-16Bn/T            \tag{21}
$$
fails, (20) is below $-u n/T$ at every section. This is more than the required saving in LM (11). The remainder of that descent, including the primitive representative and the use of AJ at the projected point, gives a contradiction by (6).

Finally express $\log y_n$ in (21) by the whole trajectory or by its second half alone. On each common piece EH (19) absorbs $c(I)$ and both logarithmic corrections against one copy of the excess plus 3. Its single-row version with $\log 6$ works for the second calculation. The marked steps have total correction at most $2\gamma$ each. Thus the conversions of EH (21)–(22) at $t=n$ give (7), with the new $\alpha\Theta$ and $M_1$ in place of $M_0$. In the first calculation each marked agreement is counted twice and each unmarked agreement once. Dropping the contributions of the additional marks proves Proposition 2. $\square$
