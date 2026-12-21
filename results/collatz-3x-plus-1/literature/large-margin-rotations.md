# Large margins in the separation of rotations of a Collatz exponent word

Research note, 21 December 2026.

## 1. Results and dependence on earlier work

Let a primitive positive cycle be written on its $q>1$ distinct odd inputs as
$$
            2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\in\mathbb Z_{\ge1},
                         \qquad i\bmod q .
$$
Thus the division is complete. One letter corresponds to $e_i$ steps with odd branch $(3x+1)/2$, or $e_i+1$ steps with odd branch $3x+1$, in both cases with even branch $x/2$. We count odd steps. At $q=1$ the equation $(2^{e_0}-3)X_0=1$ gives precisely the trivial cycle. For $0<h<q$ put
$$
 S=s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\},\qquad
 R=q/\gcd(q,h),\qquad n_0=\min(h,q-h).
$$
Logarithms are binary except for $\ln$. Let $A_q=\log\log q$. There is no bound on the letters.

**Theorem 1.** The explicit integer function $F_+$ of §4 satisfies
$$
       s(h)\ge F_+(q)=\left(\frac{20}{99}+o(1)\right)\log\log q.     \tag{1}
$$
The inequality holds for every $q>1$ and every shift. The asymptotic is for the function $F_+$. It gives no upper bound on the true minimum distance.

**Theorem 2.** Uniformly for all sufficiently large $q$,
$$
 \begin{aligned}
       A_q\min(\log R,A_q)&\ll S\log(2S),\\
       S&\gg\min\left\{\sqrt{q/n_0},
                    \left(\frac{\log q}{A_q^3}\right)^{1/14}\right\}.
 \end{aligned}                                                     \tag{2}
$$
In particular $R\ge\log q$ implies $S\gg A_q^2/\log(2A_q)$. If $S\le C_0 A_q$, then $R\le (2S)^{O_{C_0}(1)}$. For $s_0\ge2$ with $\log q\ge C s_0^{14}\log^3(2s_0)$, at most $O(s_0^2)$ shifts have distance at most $s_0$, with $C$ a sufficiently large absolute constant.

For another restriction consider the list $J$ of the $S$ positive magnitudes $|e_i-e_{i+h}|$, including multiplicities. Given an integer $W\ge0$, let $r$ be the fewest additional integer centers needed to cover $J$ by intervals of radius $W$ around zero and the chosen centers. Let $\rho$ be the greatest size of a sublist whose subset sums, including the empty sum, are pairwise separated by more than $W$. Set
$$
 \begin{aligned}
 M_1&=16\left\lceil(1024 S/r)^r\right\rceil,\qquad
 M_2=16\left\lceil(1024 S/\sqrt\rho)^\rho\right\rceil,\\
 L&=\lceil S/\rho\rceil,\qquad
 M_3=16^{1+\lfloor S/L\rfloor}
         \sum_{j=0}^{\rho}2^j\binom Sj\binom{16(S+1)L}j,\qquad
 M=\min(M_1,M_2,M_3).
 \end{aligned}                                                     \tag{3}
$$
A power with exponent zero in $M_1,M_2$ has value 1. Use $L=S+1$ when $\rho=0$.

**Theorem 3.** With absolute effective constants,
$$
        \log\left(4+\frac q{1+W}\right)
                  \ll S^{14} M^{10}\log^3(2SM).                    \tag{4}
$$
Consequently, when $W=0$ and either $r$ or $\rho$ is at most a fixed integer $a$, for all sufficiently large $q$,
$$
                 S\gg_a\left(\frac{\log q}{A_q^3}\right)^{1/(14+10a)} .
                                                                      \tag{5}
$$
If $S\le C_0 A_q$, then for every fixed $0<\epsilon<1$ and all sufficiently large $q$ at least $c(C_0,\epsilon)S$ of the jump magnitudes can be chosen with **all subset sums** pairwise separated by more than
$$
                 W=\left\lfloor q/2^{(\log q)^\epsilon}\right\rfloor .
                                                                      \tag{6}
$$

All constants and thresholds in these statements are effective. The results give necessary conditions on cycles. They leave open both the existence of a nontrivial cycle and the possibility of escape.

We use the following research manuscripts.

* [The rational flag bound](rational-flag-bound.md), §§1–7 and (25), proves a refinement using intermediate results on Witt vectors in [Luke Sernau's edition](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src). Section 2 below modifies that proof to allow a large margin. We use this additional arithmetic argument throughout. The final statement of the effective Subspace Theorem of Alpöge, Anonymous and Claude (AAC) alone has a different dimension dependence. Verification reports on AAC do not cover the new results here.
* [The rotation argument](effective-exponent-rotations.md), §§2–8, gives the descent and the label and chain constructions for (1).
* [Periodic pieces and the order of a rotation](periodic-covers-and-order.md) supplies the covering and tile estimates for (2).
* [Subset sums of the jumps](rotation-jump-structure.md), §§3–6, gives the translation constructions in (3) and the comparison for (4).

The arguments below specify the changes to those proofs. No formal verification of the new steps is claimed.

## 2. A large margin at a rational point

This section uses **natural logarithms** for heights as in the rational flag bound. Write $h(x)$ for the logarithm of the sup norm of a primitive integral representative of the line of a nonzero rational vector. Use $h(1,L)$ for a rational row, adjoining 1. At infinity and at 2 and 3 use maximum norms, with $|p|_p=p^{-1}$. For $d\ge2$ and real $\mu>0$ put
$$
 \begin{aligned}
 X&=\lceil 2^{12}d^3/\mu\rceil,\qquad z=1+\lfloor\log X\rfloor,\\
 \mathfrak A(d,\mu)
   &=2^{2^{55}d^2 X^4 z^3+2^{10}d(1+\lceil 1/\mu\rceil)} .
 \end{aligned}                                                     \tag{7}
$$
Here the logarithm in the bit length is binary.

**Lemma 1.** Let $x\in\mathbb Q^d$ be nonzero. At each $v=\infty,2,3$ take a basis of $d$ rational forms $L_{iv}$, with $h(1,L_{iv})\le a$. If
$$
 \prod_{v,i}\frac{|L_{iv}(x)|_v}{\|x\|_v}
       \le \exp(-(d+\mu)h(x)),\qquad
        h(x)>\mathfrak A(d,\mu)(1+a),
$$
then there is a nonzero primitive integral row $b$ with
$$
                  bx=0,\qquad h(b)\le 4^d(d+1)^2(1+a).
$$

**Proof.** We give the parameter changes to §§2–6 and §8.3 of the [rational flag proof](rational-flag-bound.md), retaining its notation locally, with dimension $d$. In particular $H=h(x)$, $D=d(a+\ln d)$, $\Lambda=16(1+a+\ln d)$. From (7),
$$
         H>2^{10d}d^{10}(1+1/\mu)^2\Lambda .                     \tag{8}
$$
Indeed $\Lambda/(1+a)\le16(1+d)$, and taking binary logarithms the second summand in the exponent of (7) alone suffices. Clear each row separately at a cost at most $a$ in log proximity at infinity and none at the two finite places. A zero evaluation immediately gives the claim. Otherwise the sum $V$ of positive parts of the log proximities to the cleared rows satisfies
$$
        (d+\mu)H-da\le V\le3dH+2D.
$$
Thus $\mu\ge3d$ is impossible by (8), since it would imply $dH\le da+2D\le3D$. For the rest take $0<\mu<3d$. In particular $X\ge9d$ and $X\ge 8$. Set
$$
                   \gamma=\frac{\mu H}{64d^2},\qquad J=8H .
$$
The same lattice and log minima give $V-3D\le\sum\lambda_i\le V+D$. The admissible level for $x$ is $H_*=H+D/d$. We have
$$
 d\lambda_d\ge dH_*+\mu H-da-4D
           \ge dH_*+\mu H/2>dH_*+d^2\gamma.
$$
Here $10D\le\mu H$ and, more strongly, $2^d(D+d\ln2)<\gamma/64$ by (8) and $\mu(1+1/\mu)^2\ge4$. There is a gap at least $\gamma$ with the next log minimum above $H_*$. The plane below it contains $x$.

The sum $M$ of the three maximum proximities satisfies $M\le3H+2D/d\le4H$. The independent columns $M_* e_i$ in the notation of (25) there are admissible at $M+a$. Thus $\lambda_d\le M+a$, $|t_i|\le4H$, $|t'_i|\le5H$ and $0\le W=dM-V\le dJ/2$. We have $W+\sum t_i\le D$, so the comparison of exponents follows from
$$
             X\gamma/2\ge32dH>(2d+1/8)J .
$$
With the two counts equal to 8, width $45d^2$, the required exponent in the lower bound on $J/\Lambda$ is $2^{48}\cdot45 d^2 X^4 z^3<2^{55}d^2 X^4 z^3$. Thus the same auxiliary parameters exist. There is no requirement that $X$ be a multiple of a particular integer in [the parameter lemma](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/BoxInequality.lean#L82-L87).

The atlas, the balancing and both triangular changes in the flag proof are unchanged. For clarity, each ordinary matrix entry has height at most $\max(D+\lambda_d,M_2+M_3)\le8J$. The row weights obey $B\theta_i\le M+B\ln 6\le2J$. In the bound for light coefficients one uses
$$
   -\delta BJ/8+mW+\gamma
        \le(-72(d+1)(m+1)+md/2+1)J\le-4J
$$
directly from $\delta B=64\cdot9(d+1)(m+1)$. This avoids any requirement $W\le2J$. The graph height bound is still $8J/K$. Its contribution to the wedge in (16) of that proof is small since
$$
                   8dJ/\gamma=4096d^3/\mu\le X,\qquad K\ge X^2.
$$
Together with (8) this yields both wedge heights below $\gamma/16$. The final product formula contradiction and the row of bounded height now follow as in §6 there. Dividing the row by its content gives the specified representative. $\square$

Returning to binary heights, the input threshold is $\mathfrak A(d,\mu)(a_2+\log{\rm e})$ and the row bound is $4^d(d+1)^2(a_2+\log{\rm e})$, where $a_2$ bounds individual binary affine heights. The product condition becomes $2^{-(d+\mu)h_2(x)}$.


## 3. Descent with a gain per copy

All logarithmic heights below are binary. Let $D\ge2,\ U,c,V\ge1$ be integers. Here $D$ is a dimension bound **per copy** and $U$ is an upper bound for the number of copies. Set
$$
 \begin{aligned}
 N&=D U,\qquad A=2^{16N^2},\qquad C=c\,c!\,13^c,\qquad
                  G_*=C(AC)^c,\\
 X_*&=2^{32}D^3 U^2 V,\qquad z_*=1+\lfloor\log X_*\rfloor,\\
 \mathfrak A_*&=2^{\,2^{55}N^2 X_*^4 z_*^3+2^{10}N(1+2^{20}V)},\\
 {\cal Q}_+(D,U,c,V)&=2^{40}N\,2^{10N^2}G_*\mathfrak A_* .
 \end{aligned}                                                     \tag{9}
$$
The dependence of $A,C,G_*,\mathfrak A_*$ on their current arguments is understood. For any $1\le u\le U$, $2\le d\le Du$ and $\mu=u/(2^{20}V)$ we have
$$
           \mathfrak A(d,\mu)\le\mathfrak A_*.
$$
Indeed $\lceil2^{12}d^3/\mu\rceil\le2^{32}D^3 u^2 V\le X_*$ because the right sides are integral. Also $\lceil1/\mu\rceil\le 2^{20}V$. This applies every time the actual dimension drops. In particular it covers dimension two with $u=1$. The key exponents are
$$
 \begin{aligned}
    \log \mathfrak A_*&\asymp D^{14}U^{10}V^4\log^3(2D U V),\\
    \log{\cal Q}_+&=\log\mathfrak A_*+
                        O(cN^2+c^2\log(2c)).
 \end{aligned}                                                     \tag{10}
$$

**Lemma 2.** Take an integer $W\ge0$, a real scale $b_0\ge(1+W){\cal Q}_+(D,U,c,V)$, an integer $1\le u\le U$ and $1\le G\le(1+W)G_*$. Let $Z$ be a nonzero integral vector of dimension at most $D u$ with $h_2(Z)\le V b_0$. At each of the three places take a list of rational linear forms nonzero at $Z$. Each form has at most four nonzero coefficients with a common positive denominator and numerators bounded in absolute value by $2^{4G+2}$, including the denominator.

Designate groups of forms such that within each group the values at $Z$ are $w2^j$ with a common nonzero $w$ and integer exponents separated by more than $AG$. One may use no groups. Suppose that on every rational linear section through $Z$ preserving independence of the restrictions of each individual group one can choose a basis of the dual from each list with
$$
               \log\prod_{v,i}|L_{iv}(Z)|_v\le-2^{-20}u b_0 .     \tag{11}
$$
Then these data are impossible.

**Proof.** We include the descent to track the margin. At step $j$ in dimension $d\ge1$ describe the section by $Pz/a_0$, with integral $P,a_0$, $a_0>0$, and $d$ designated rows forming $a_0 I_d$. Start with the identity. Maintain
$$
       a_0,\ |P_{ij}|\le 2^b,\qquad b=6G\,2^{8Nj}
                \le b_*:=2^{10N^2}(1+W)G_* .
$$
The selected coordinates of $Z$ form an integral $z$ with $Pz/a_0=Z$ and $h_2(z)\le h_2(Z)$ by projection. Each restricted form has a presentation with denominator and numerators bounded by $2^{4b}$ since $4G+2\le b$. If a group loses independence, use a maximal independent minor and one additional row, clearing and restoring row denominators. Cramer's rule gives an integral relation with coefficients bounded by
$$
              N!\,2^{4(N+1)b}<2^{AG}
$$
since $b\le 6G\,2^{8N^2}$. After evaluation and cancellation of $w$, the nonzero terms have pairwise distinct orders at 2, impossible. Thus (11) applies.

Write $z=gz_0$ with $g$ a positive integer and $z_0$ primitive. At the three places $\prod_v|g|_v\ge1$ and $\prod_v\|z\|_v\ge2^{h_2(z)}$. On $z_0$ each restricted form is at least $2^{-4b}$ in real absolute value and at least $2^{-h_2(z)-4b-\log N}$ at each of 2 and 3, by the size of its nonzero integral numerator. The basis product on $z$ is the corresponding product on $z_0$ times $(\prod_v|g|_v)^d$. Consequently
$$
     h_2(z)\ge\frac{u b_0}{2^{21}N}-6b-\log N
                              >\mathfrak A_*(5+4b)
$$
by (9) and $\log N\le b_*$. This excludes $d=1$.

In higher dimension the normalized product is at most
$$
     2^{-d h_2(z)-2^{-20}u b_0}
                   \le2^{-(d+\mu)h_2(z)},\qquad \mu=u/(2^{20}V).
$$
The restricted affine heights are at most $4b$. Lemma 1 and (9) give an integral relation $y\cdot z=0$ with $\log\|y\|_\infty\le 2^{4N+3}b$. Eliminate $z_i$ with $y_i\ne0$ using columns $y_iP_j-y_jP_i$ for $j\ne i$ and denominator $a_0y_i$, changing the common sign if needed. Remove designated row $i$. The remaining designated rows form the required scalar identity block, and the bit bound is at most $b+1+2^{4N+3}b\le2^{8N}b$. Descent reaches dimension one, a contradiction. $\square$

## 4. Every nonidentity rotation

Use the constants and expressions $K,D_{\rm old},T_0,L_0,h_0,J_b,J_1,C_1,\eta,W_{\rm old},J_0$ of (3) and the preceding display in [the rotation argument](effective-exponent-rotations.md). In that reference $D_{\rm old},W_{\rm old}$ are named $D,W$. They are fixed absolute constants. For ease of evaluation these constants are
$$
 \begin{aligned}
 K&=2^{22},\quad D_{\rm old}=2^{16},\quad T_0=2^{64},\quad L_0=128T_0,\quad h_0=512,\\
 J_b&=4(h_0+3)L_0,\quad J_1=2J_b+3,\quad C_1=(4D_{\rm old}+8)^{J_1+5},\\
 \eta&=1/(2^{30}(C_1+10)),\quad
 W_{\rm old}=32(64+\lceil\log(C_1+10)\rceil),\quad J_0=J_1+2W_{\rm old}.
 \end{aligned}
$$
The letter $W$ in Lemma 2 here is zero throughout this section.

For an integer $s\ge0$ use the following explicit threshold, with the names of the rotation argument where applicable,
$$
 \begin{aligned}
 r_0&=\lceil\sqrt{s+1}\rceil,\qquad c_0=r_0+1,\\
 Q_0&={\cal Q}_+(8c_0,4^{c_0},c_0,128(c_0+1)),\\
 B&=2^{20(J_0+2)(r_0+2)},\quad c=s+C_1+10,\quad
 U=2^{\lceil99s/200\rceil+8(C_1+10)},\\
 L_*&=128(c+1)(B+1),\qquad D=16K L_*,\qquad V=2^{16}KcB,\\
 Q_+(s)&=2^{100}B^2(c+1)^2(Q_0+1)^2{\cal Q}_+(D,U,c,V),\\
 F_+(q)&=\max\{2,\ 1+\max(\{-1\}\cup\{s\ge0:Q_+(s)\le q\})\}.
 \end{aligned}                                                     \tag{12}
$$
The inner maximum uses integers. The threshold is increasing and unbounded. The constants can be used without evaluating the huge powers numerically.

Here is the verification that these substitutions suffice. Assume $S\le s$ and $q\ge Q_+(s)$.

1. In §4 of the rotation argument the bound for the least odd input uses a primitive point $(2^p,3^q)$ with $q\le p\le2q$. The product there meets the bound for every margin up to $1/(2^{48}B)$, and the forms have zero affine height. Lemma 1 at $\mu=1/(2^{20}V)$ suffices since $2^{20}V\ge2^{48}B$. Its height threshold is covered by (9) and (12). The normal would have height $p>288$. This proves the same bound on the minimum.
2. In §3 of that argument let $u$ denote the **actual** number of shifts left by (12) there, before any coordinates are removed. For row times numbering at most $L_*$ per row the dimension is at most $(2K+2)L_*u\le Du$. The exponent separation uses the original $A,C,G_*$ with $N=DU$. At every allowed section the final log product in §3.3 is at most $-2^{-20}K' u n$, where $n$ is the comparison length and $K'\ge1$ the number of common layers. Lemma 2 applies with $b_0=n$. No simultaneous independence across different groups is needed.
3. In the preliminary short comparison of §4.1 there, at most $4c_0 u$ coordinates are needed with $u\le4^{c_0}$. Apply the preceding observation with $D=8c_0$, the other parameters from $Q_0$, and the shorter comparison length as the scale. All estimates used to obtain (17) there hold with this $Q_0$, including the bounds using $\log l\le\sqrt l$ for $l\ge Q_0$.
4. The Euclidean comparisons, choice of runs and real costs in §§4.2–7 there use only the bound on the minimum, the short comparison and the elementary size inequalities from the prefactor in (12) here. In particular (19) there gives $n\ge q/B$ at all stages used. Section 8 there bounds the number of times per row by $L_*$, the number of shifts by $U$ and the log of each coordinate by $Vn$. Now $n\ge{\cal Q}_+(D,U,c,V)$. Thus Step 2 excludes every case.

It follows that $S\le s\Rightarrow q<Q_+(s)$. Distance zero would give two distinct fixed points of the same affine return map of slope $3^q/2^{\sum e_i}\ne1$. One disagreement is excluded by equality of sums. This proves the lower bound even when the set in (12) is empty.

Finally $\log D,\log V=O(\sqrt{s+1}+\log(s+2))$, $\log U=99s/200+O(1)$ and $\log\log Q_0=O(\sqrt{s+1}+\log(s+2))$. By (10),
$$
           \log\log Q_+(s)=\frac{99}{20}s+
                               O(\sqrt{s+1}+\log(s+2)).
$$
Indeed the leading term comes from $10\log U$, and the logarithm of the prefactors in (9) is negligible compared with $\log\mathfrak A_*$. Inverting the increasing thresholds proves (1).


## 5. Order, lag and sparsity

First, Theorem 1 of [the periodic cover argument](periodic-covers-and-order.md) now holds with
$$
              Q_{\rm per}^+(m)={\cal Q}_+(3m+2,1,1,16),\qquad
        \log Q_{\rm per}^+(m)\ll m^{14}\log^3(2m)\quad(m\ge1).       \tag{13}
$$
Indeed that proof uses the descent just once in §1.4 with dimension at most $3m+2$, scale $b$, height at most $16b$ and log product below $-b/4$, without groups. Lemma 2 applies with $u=1,W=0$. The rate follows from (10).

Thus for the shorter lag $n_0$ the alternative (7) of the periodic cover argument at the least odd input gives
$$
             q/2\le q-n_0<Q_{\rm per}^+(S+1)
              \quad\text{or}\quad q/2<2^{12}(S+2)^2 n_0,          \tag{14}
$$
once $q$ is sufficiently large. The minimum has log at most $q/128$ by Lemma 1 at the fixed margin $2^{-12}$ on the two-dimensional point in §4, as in §1.5 there. From (13)–(14) we get the second inequality of (2), using the immediate case $S\ge\log q$ first. If $\log q\ge C s_0^{14}\log^3(2s_0)$ with $C$ sufficiently large, the first alternative in (14) is excluded for every distance up to $2s_0$. Any two distinct shifts with distances at most $s_0$ have difference of distance at most $2s_0$ by the triangle inequality and translation invariance. The second alternative supplies circular spacing $\gg q/s_0^2$. Summing the gaps proves the count in Theorem 2.

To bound the order let $1\le k\le S$ be integral. Following (C) of the periodic cover argument, put
$$
 \begin{aligned}
 \lambda&=\lceil (S+1)/k\rceil,\quad L=2^{12}(S+2)^2,\quad
 F_1=2^{20}(S+1)\lambda,\quad F_2=2^{16}\lambda,\quad m=2^{12}\lambda,\\
 B&=(2L)^8(F_1F_2 L^4)^{m+1},\qquad Q_0=Q_{\rm per}^+(S+1),\\
 D&=128(S+1),\qquad U=2^k,\qquad c=k,\qquad V=2^{70}(S+1)^3 B^2,\\
 Q'&=2^{160}(S+1)^8 B^4(Q_0+1)^4{\cal Q}_+(D,U,c,V).
 \end{aligned}                                                     \tag{15}
$$
Then
$$
             R\le B\quad\text{or}\quad q<Q' .
$$
For the minimum in §2 of that argument the needed inverse margin is at most $2^{60}B^2(S+1)^2\le2^{20}V$, so use Lemma 1 and (9) in dimension two. Use (13) at each early Euclidean stage. The selection by excess and the estimates on the last two tiles in §§3–5 there are unchanged. At the last comparison in §6, Appendix A.3 there gives the log product $\le-2^{-20}u\lfloor b/\lambda\rfloor$ on every allowed section, where $u\le 2^k$ is the number of shifts. Its dimension is at most $64(S+1)u$ and its scale $\lfloor b/\lambda\rfloor\ge{\cal Q}_+(D,U,c,V)$. Lemma 2 therefore gives the required contradiction if both alternatives fail.

Write $L_S=\log(2S)$. Since $S\ge2$, $\lambda\le 3S/k$ even at $k=1$ or $k=S$. By (10), (13) and (15) there is an absolute effective $C_1\ge1$ such that
$$
       \log B\le C_1 S L_S/k,\qquad
       \log\log Q'\le C_1(k+S L_S/k).
$$
Take $C_2\ge 4C_1$ large enough that $A_q\le C_2 S$ for all sufficiently large $q$ by (1). When $A_q^2\le 8C_1 C_2 S L_S$ the first inequality of (2) is immediate. Otherwise set $k=\lfloor A_q/C_2\rfloor$. For large $q$ this is in $[1,S]$ and at least $A_q/(2C_2)$. Thus $\log\log Q'<A_q$ and
$$
              \log R\le\log B\le2C_1 C_2 S L_S/A_q .
$$
This completes (2). For $R\ge\log q$ invert $A_q^2\ll S\log(2S)$ by first considering $S\ge A_q^2$. For $S\le C_0 A_q$ the right hand side of $\min(\log R,A_q)\ll C_0\log(2S)$ is smaller than $A_q$ for sufficiently large $q$. This proves the remaining assertions.

For comparison the earlier [polynomial rotation estimate](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-rotations.md) gives $\log R\ll S^9\log(2S)$ over the whole range. It remains stronger for orders at least a fixed positive power of $q$. For the lag alone the [earlier short-lag estimate](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-time-and-prefix.md) still gives a better rate at $n_0\le q^{1-\delta}$ for fixed $\delta>0$. The second inequality in (2) is useful, for instance, for $q/n_0$ tending to infinity at most as fast as $(\log q)^{1/8}$.

## 6. Jump magnitudes and a bounded range of shifts

With $M$ given by (3), set
$$
 \begin{aligned}
       D&=2^{12}(S+1),\qquad U=M,\qquad
             c=256(S+1)^3,\qquad V=2^{14},\\
       Q_J^+&=2^{120}(S+1)^4{\cal Q}_+(D,U,c,V).
 \end{aligned}                                                     \tag{16}
$$
We prove $q<(1+W)Q_J^+$. Two changes keep $V$ absolute. First take the longer orientation of the shift. Then localize the matched powers of two by a common partition.

### 6.1. The longer comparison

Suppose $q\ge(1+W)Q_J^+$. Start at the least odd input and let
$$
        n=\max(h,q-h),\qquad P_t=\sum_{0\le i<t}e_i,\qquad
        H_t=\log X_t,\qquad H=H_0+4+4\log q .
$$
Extend the trajectory periodically in the indices, with $P_t$ accumulating across the join. The two consecutive rows $x_t=X_t$ and $y_t=X_{n+t}$ for $0\le t\le n$ use at most two laps. At the same offset their inputs are distinct, since $0<n<q$. Reversing the shift merely permutes the magnitudes on the whole circle. Thus the list of nonzero directed differences $e_{n+i}-e_i$ over the first row has at most $S$ terms, with magnitudes forming a sublist of $J$.

With $\alpha=\log3,\ \beta=\alpha-1$, for any $0\le a\le f\le 2n$ we have
$$
 H_f-H_a=\beta(f-a)-\sum_{a\le i<f}(e_i-1)+\Delta_{a,f},\qquad
      0\le\Delta_{a,f}\le \frac{2(1+\ln q)}{3\ln2}.
$$
Indeed each odd input occurs at most twice among the starting points of the steps, and the correction to a single log increment is $\log(1+1/(3X_i))$. Also $P_q=p\le2q$ and $H_t\le H_0+t$ by $3x+1\le4x$.

Here $H_0\le q/2^{30}$. Otherwise the primitive point $(2^p,3^q)$ has unnormalized product
$$
         1-3^q/2^p\le q/(3X_0)\le2^{-q/2^{31}}
$$
for the difference and second coordinate at infinity and the coordinates at 2 and 3. We used $\log q\le\sqrt q\le q/(2^{60}(S+1)^2)$. As $q\le p\le2q$, Lemma 1 at margin $1/(2^{20}V)=2^{-34}$ applies by (9) and (16), contradicting the height of the primitive normal. Consequently
$$
     (H+S+1)/n<2^{-27},\qquad
         n\ge(1+W){\cal Q}_+(D,U,c,V),\qquad
           (1+W)G_*\le n/3 .                                      \tag{17}
$$

Use the maximal runs of agreement $[a_i,f_i)$ in $[0,n)$ with lengths $\ell_i$. Their number is at most $S+1$, their sum $\ell\ge n-S$. Right endpoints are positive, and
$$
      3^{\ell_i}\mid y_{f_i}-x_{f_i}\ne0,\qquad
      D_i=P_{n+f_i}-P_{f_i}
         =P_n+\sum_{0\le j<f_i}(e_{n+j}-e_j).
$$
The divisibility follows by subtracting the two recurrences on the run. Since $D_i$ is the sum on a subarc of length $n\le q$, we have $0<D_i\le p\le2q\le4n$, even across a join.

### 6.2. Truncating the shifts

Apply §§3–5 of [the jump argument](rotation-jump-structure.md) with $N=DU$ and $c$ as in (16). All ingredients are available. The initial sum $P_n$ and each jump magnitude are at most $2q$. The directed list used for the partial sums in its §5 starts at zero and continues over the full lap, so every initial part up to $f_i$ occurs. The centers, the maximal separated sublist and the sign changes are allowed for this orientation. This gives
$$
 \begin{gathered}
  1\le G\le(1+W)G_*,\qquad 1\le u_0\le M,\\
  \sum_i \ell_i m_i\ge(7/8)u_0\ell,\qquad
  |D_i+v'-v|\le3G
 \end{gathered}
$$
for a set of $u_0$ integer shifts, with pairwise distances greater than $AG$ and a partial matching of its two copies in direction $i$ consisting of $m_i$ edges $(v,v')$. These are exactly the conclusions (G)–(I) and the subsequent support counts in that argument.

Partition the integers into half-open cells of length $2^{12}n$, with the start chosen uniformly modulo that length. An edge in direction $i$ has length at most $D_i+3G\le5n$ by (17). Hence its two ends belong to the same cell with probability at least $1-5/2^{12}$, also for a loop. By linearity of expectation some partition leaves total weighted internal edge count at least
$$
             (1-5/2^{12})(7/8)u_0\ell>(27/32)u_0\ell .
$$
The sum of the numbers of shifts over the occupied cells is exactly $u_0$. Some cell with $u\ge1$ shifts and $m'_i$ internal edges in each direction satisfies
$$
                        \sum_i\ell_i m'_i\ge (27/32)u\ell .        \tag{18}
$$
Keep just this cell and subtract its least retained shift from all retained shifts. The new set lies in $[0,2^{12}n)$. Pairwise distances, edge errors and the matching property are preserved, even if the cell contains only one shift. There is no claim of a simultaneous fraction of edges in each direction.

### 6.3. Height and product on every section

For $K=32$ take the coordinates of §6 of the jump argument for these shifts and positive endpoints,
$$
 \begin{aligned}
    3^{kn-f_i}2^{P_{f_i}+v}x_{f_i},
                       &\qquad 2\le k\le K+1,\\
    3^{kn-f_i}2^{P_{n+f_i}+v}y_{f_i},
                       &\qquad 1\le k\le K+1 .
 \end{aligned}
$$
There are at most $65(S+1)u\le Du$ coordinates. We have $P_{2n}\le2p\le4q\le8n$ and $H_t\le H_0+2n<3n$ for all times used. Thus every coordinate has logarithm at most
$$
                (\alpha\cdot33+8+2^{12}+3)n<Vn .
$$
Each retained group still has exponents separated by more than $AG$. The coefficient of an edge has the form $2^\xi$ with $|\xi|\le3G$.

For clarity, the joined chains at infinity start in the first row of layer $k$ and continue in the second row of layer $k-1$. The second row in layer $K+1$ is separate. The time sums in each join are continuous, even across the cycle boundary. Adding the nonnegative initial excesses omitted by a chain bounds its cost by the excess up to its last time plus the final log state, at most $2\beta n+H$ by §6.1. At 2 use coordinates. At 3 each paired difference gains $\alpha\ell_i$ at the right endpoint. The rank integral in §6 of the jump argument applies because the intervals
$[\,\alpha(kn-f_i),\alpha(kn-a_i)\,)$ have disjoint interiors for different pairs $k,i$, including runs beginning at zero. It gives a gain of at least $K\alpha\sum_i\ell_i m_i'$ on every section preserving the individual groups. Using (17)–(18), the log product is at most
$$
   Ku\left[(1+1/K)(2\beta n+H)
                       -(27/32)\alpha(n-S)\right]
                         \le-2^{-20}u n .
$$
Indeed $1.5849<\alpha<1.585$ by the integer comparisons $3^{10000}>2^{15849}$ and $3^{200}<2^{317}$. The displayed bracket is below $-n/10$. Lemma 2 with $b_0=n$ gives a contradiction, proving the explicit threshold.

### 6.4. Inverting the bounds

From (9)–(10) and (16),
$$
     \log Q_J^+\ll S^{14}M^{10}\log^3(2SM).
$$
The additional terms $cN^2+c^2\log(2c)$ are $O(S^5 M^2+S^6\log(2S))$ and fit in this bound. This proves (4), with the additive 4 harmless even when $W\ge q$. For $W=0$ and $r\le a$ or $\rho\le a$ we have $M\ll_a S^a$ by (3). If $S\ge\log q$, (5) follows at once. In the other case use $\log(2SM)\ll_a A_q$ in (4) to obtain (5).

The count in §5 of the jump argument gives
$$
        \log M\ll 1+\rho\log(2S/\rho),
$$
with the second term zero for $\rho=0$. For $W$ in (6),
$$
        \log\log(4+q/(1+W))=\epsilon A_q+o(1).
$$
If $S\le C_0 A_q$, taking a logarithm of (4) yields $\rho\log(2S/\rho)\gg_{C_0,\epsilon} S$, since $\log(2S)=o(A_q)$. The ratio $\rho/S$ is bounded away from zero because $t\log(2/t)\to0$ as $t\downarrow0$. This proves the last assertion of Theorem 3.

