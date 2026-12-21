# Partial sums of degrees in a rational flag argument

Research note, 21 December 2026.

## 1. Statements

Use natural logarithms for heights in §§1–6. For a nonzero rational vector let $h$ denote the logarithm of the maximum norm of a primitive integral representative of its line. For a rational linear form $L$ use the affine height $h(1,L)$ of its row. At each of $\infty,2,3$ take maximum norms and use $|p|_p=p^{-1}$. Write $\operatorname{bits}(b)=1+\lfloor\log_2 b\rfloor$ for positive integers $b$.

For $d\ge2$ and real $\mu>0$ put
$$
 \begin{aligned}
    R&=\lceil 2^{16} d^2/\mu\rceil,\qquad M=2^8d R^2,\qquad B=2^{10}dRM,\\
    \mathcal A_\Sigma(d,\mu)&=
      2^{\,2^{50}d^2 M^2\operatorname{bits}(B)+2^{10}d(1+\lceil 1/\mu\rceil)} .
 \end{aligned}                                                     \tag{1}
$$

**Theorem 1.** Let $x\in\mathbb Q^d$ be nonzero. At each $v=\infty,2,3$ take a basis of rational forms $L_{vi}$ with $h(1,L_{vi})\le a$. Suppose
$$
      \prod_{v,i}\frac{|L_{vi}(x)|_v}{\|x\|_v}
          \le\exp(-(d+\mu)h(x)),\qquad
               h(x)>\mathcal A_\Sigma(d,\mu)(1+a).
$$
Then there is a nonzero primitive integral row $b$ with
$$
                   bx=0,\qquad h(b)\le4^d(d+1)^2(1+a).
                                                                    \tag{2}
$$
For $0<\mu<3d$ the new threshold has
$$
       \log\mathcal A_\Sigma(d,\mu)\asymp
                  d^{12}\mu^{-4}\log(2d^3/\mu).
                                                                    \tag{3}
$$

The proof refines [the rational flag argument](rational-flag-bound.md) and [the large-margin version](large-margin-rotations.md). It uses intermediate results from [Luke Sernau's edition](https://github.com/lsernau/abc-lean/tree/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src) of the AAC project. Verification of the final AAC Subspace Theorem does not verify this refinement. The argument given here is a written proof. The last section applies (1) to all nonidentity shifts of the odd-step exponent word of a primitive positive Collatz cycle.

The change from exponent 14 to 12 in the dimension at fixed margin uses the following observations.

* In each of four bases we control the partial sums of block degrees in one prescribed order. The maximum of the centered partial sums has size controlled by the square root of the number of blocks. Summation by parts handles all the monotone weights needed in that basis.
* At a finite prime one common power $u_p$ serves all rows. A large power of a Witt vector has a large factor coming from the first coordinate. We use a chart with an inverse power of $u_p$ as multiplier. This allows the degrees of individual blocks to fluctuate while controlling one weighted sum.
* To use elimination on one block it suffices to control the sum of degrees in the other transverse blocks. That set is a union of at most two intervals in the order from the flag.

## 2. The lattice and the parameters

Scale $x$ to a primitive integral vector. Use
$$
 H=h(x),\quad D=d(a+\ln d),\quad \Lambda=16(1+a+\ln d),
       \quad \gamma=\frac{\mu H}{64d^2}.
$$
We recall the precise part of the earlier lattice argument used here. Clear each row separately to an integral row with entries bounded by $e^a$, obtaining matrices $A_v$. A zero evaluation gives (2) immediately. Otherwise put
$$
 \ell_{vi}=\max(0,\ln(\|x\|_v/|(A_vx)_i|_v)),\qquad
 \Phi_v=\sum_i\ell_{vi},\qquad V=\Phi_\infty+\Phi_2+\Phi_3 .
$$
By §2 of the rational flag argument and (8) of the large-margin argument,
$$
 \begin{gathered}
 H>2^{10d}d^{10}(1+1/\mu)^2\Lambda,\qquad
 (d+\mu)H-da\le V\le 3dH+2D,\\
  0\le\ell_{\infty i}\le H,\qquad 0\le\ell_{pi}\le H+D/d
                       \quad(p=2,3).
 \end{gathered}
$$
The first estimate follows from the second summand in the exponent in (1). In particular $\mu\ge3d$ would give $dH\le3D$ and is impossible. Thus $0<\mu<3d$ below. We have
$$
 R>2^{14}d,\quad \gamma\ge1024 H/R,\quad
      2^d(D+d\ln 2)<\gamma/64,\qquad \Phi_2+\Phi_3\ge\mu H/2 .
                                                                    \tag{4}
$$
The lattice requires $p^{\ell_{pi}/\ln p}\mid(A_p y)_i$ for $p=2,3$ and $y\in\mathbb Z^d$. Its real body is $|(A_\infty y)_i|\le e^{-\ell_{\infty i}}$. For independent integral columns $Y_j$ attaining the nondecreasing log successive minima $\lambda_j$, set $Y=(Y_1,\ldots,Y_d)$. As in those arguments,
$$
 \begin{gathered}
 V-3D\le\sum_j\lambda_j\le V+D,\qquad
 0\le\lambda_j\le5H,\qquad |Y_{ij}|\le e^{D+\lambda_d},\\
 \lambda_{k+1}>H+D/d,\qquad
          \lambda_{k+1}-\lambda_k\ge\gamma
                    \quad\text{for some }1\le k<d .
 \end{gathered}                                                     \tag{5}
$$
Indeed the columns $\exp(\max_i\ell_{2i}+\max_i\ell_{3i})e_j$ give the upper bound for $\lambda_d$. The point $x$ qualifies at level $H+D/d$, and the lower bound on the sum yields $d\lambda_d\ge d(H+D/d)+\mu H/2$. Summing gaps above the last minimum at most $H+D/d$ proves (5). In particular $x$ is in the span of the first $k$ columns. Permute the ambient coordinates so all leading minors of $Y$ are nonzero, adjusting the column orders in the $A_v$. Write $D_0$ for the matrix of this plane as a graph over the first $k$ coordinates.

For the Witt vanishing theorem take
$$
    m=M-1,\qquad C=B^{M+5},\qquad K=C^2,\qquad
         \mathcal H=16dBH,\qquad A=45d^2 .
                                                                    \tag{6}
$$
Here $M$ is the depth, $C$ the degree and size bound, $K$ the degree bound for the vanishing chain and $A$ the width bound including the space for the test functions. Use two rounds. The specialization of [inVanishingRange_top](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/Range.lean#L289-L313) to $\mathbb Q$ requires
$$
 \begin{aligned}
 &256M\le C,\qquad 2<A\le C,\qquad \Lambda\ge0,\\
 &C^{2^{35}\cdot25 AM}\le\mathcal H,\qquad
            C^{2^{13}\cdot25 AM}(\Lambda+8)\le\mathcal H .
 \end{aligned}
$$
Indeed the degree and absolute discriminant of $\mathbb Q$ are 1. The first line follows from (1), (4), (6). For the second use
$$
  2^{35}\cdot25 AM\log_2 C
   \le 2^{35}\cdot25\cdot45\cdot2\,d^2M^2\operatorname{bits}(B)
     <2^{47}d^2M^2\operatorname{bits}(B).
$$
Also $(\Lambda+8)/(1+a)\le24(1+d)$. In particular $H>C\Lambda$, $D<H/R$ and $H/B>2$. We will prove
$$
                       h(1,D_0)<\mathcal H/K .                    \tag{7}
$$

## 3. A polynomial with controlled partial sums

Fix a sufficiently large auxiliary prime $l$, write $F=\overline{\mathbb F}_l$, $P=l^m$, and count coordinate $j$ of any of the $d$ Witt vectors with degree $l^j$ for $0\le j\le m$. A monomial has block degrees $d_i$, the total weighted degrees in the individual Witt vectors. Its total degree is $\sum_i d_i$.

**Lemma 2.** Given four fixed $d\times d$ matrices over $W(F)$, and for each a prescribed order of the $d$ blocks, there is a nonzero polynomial $Q$ over $F$ in the $dM$ Witt coordinates such that every monomial appearing after each corresponding matrix substitution satisfies
$$
        \left|\sum_{i\text{ in the first }j\text{ blocks}}(d_i-BP)\right|
                         \le BP/R\qquad(1\le j\le d) .            \tag{8}
$$

**Proof.** The count is an adaptation of [the balanced polynomial construction](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/Corollaries/Subspace/AuxiliaryPolynomial.lean#L118-L165). Give monomials probability proportional to $\exp(-M\sum_i d_i/(BP))$. In each block, independently for all coordinates, the exponent of coordinate $j$ has the distribution
$$
                 \left\lfloor\frac{BP}{M l^j}\,E\right\rfloor ,
$$
where the $E$ are independent exponential random variables of mean 1. This follows by subtracting two successive exponential tails. Thus the continuous degree in each block before rounding has mean $BP$ and variance $(BP)^2/M$. Rounding lowers any prefix sum by at most $d\sum_{j=0}^m l^j\le2dP\le BP/(2R)$.

In any fixed order the probability of failure of (8) is at most $4dR^2/M=1/64$ by the maximal inequality for independent centered partial sums. Indeed, on the event that the first crossing of absolute level $BP/(2R)$ occurs at a given step, the remaining centered sum is independent and of mean zero. The contribution to the final second moment is at least the squared level times the probability of the event. Summing the disjoint events proves the bound.

For each matrix the coefficient at a forbidden monomial is one homogeneous linear condition. The matrix substitution cannot raise total degree by the weighted homogeneity of Witt addition and multiplication. Thus on the space of input polynomials of total degree at most $s$ one need only count the forbidden monomials of degree at most $s$ in the four orders. There exists an integer $s\ge0$ at which this count, with multiplicities, is smaller than the number of input monomials. Otherwise multiply the opposite inequalities by $(1-t)t^s$ with $t=\exp(-M/(BP))$ and sum over $s$. A monomial of degree $D'$ then contributes $t^{D'}$. This contradicts the total probability bound $4/64<1$. The kernel is therefore nonzero. $\square$

We use (8) for the identity in the order of (5), and for $A_v^{-1}$ in nonincreasing order of $\ell_{vi}$. Choose $l$ prime to all the determinants, so the inverses exist over $W(F)$. For a monomial in any of the four frames and nonnegative weights $w_i$ monotone in the corresponding order, summation by parts gives
$$
 \left|\sum_i w_i(d_i-BP)\right|
   \le\begin{cases}
      (\max_i w_i) BP/R &\text{for nonincreasing weights},\\
      2(\max_i w_i) BP/R &\text{for nondecreasing weights}.
   \end{cases}                                                     \tag{9}
$$
In each frame the total degree is at most $2dBP$ and any block degree is at most $2BP$. For a union of two disjoint intervals the deviation from $BP$ times the number of blocks is at most $4BP/R$.

## 4. The three charts

We use the two-round instance of [Atlas.affineAbsLogHeight_lt](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/Main.lean#L211-L263) described in §3.1 of the rational flag argument. Here the height bound is $\mathcal H$, and the single family has common weight bound
$$
                    \Gamma=B(\Phi_2+\Phi_3-\gamma/8).
$$
In particular $0\le\Gamma\le\mathcal H$ by (4) and the bounds for $\ell_{pi}$. In the chain the required bound for the product of a multiplier's first coordinate to the power $P$ and a function $G$ is $\exp((\alpha\Gamma+K s)P)$ whenever the chart entries have log sizes at most $\alpha w_i+s$ for their weights $w_i$, with $\alpha,s\ge0$. This must hold for each chart. If $G$ has degree at most $KP$ and passes this test on $\mathcal T_0$, its value on $\mathcal T_1$ is at most $\exp(-K bP)$, where $b\ge0$ bounds the log sizes of the variables including their specified inverses at that valuation. A Witt vector has log size at most $c$ when coordinate $j$ has value at most $e^{c l^j}$. The valuations are non-Archimedean and trivial on $F$.

For each $p=2,3$ set
$$
 \begin{aligned}
 u_p&=p^{\lceil H/(B\ln p)\rceil},\qquad h_p=\ln u_p\in[H/B,2H/B],\\
 e_{pi}&=\lfloor\ell_{pi}/h_p\rfloor,\qquad
     r_{pi}=\max(0,e_{pi}-m),\qquad
 E_p=B\max\left(0,\sum_i r_{pi}-2B/R\right).
 \end{aligned}                                                     \tag{10}
$$
These exponents are integers since $R\mid B$. We have $e_{pi}\le 2B$ and $E_p\le2dB^2$. For either prime,
$$
 \Phi_p-dM h_p\le h_p\sum_i r_{pi}\le\Phi_p,\qquad
                  E_p h_p\ge B(\Phi_p-5H/R).                     \tag{11}
$$
Indeed $\ell_{pi}<(e_{pi}+1)h_p$, $dM h_p\le H/(512R)$ and $2B h_p/R\le4H/R$.

The ordinary variables are a matrix $\mathcal Y$ and two scalars $u_2,u_3$, with rational point given by $Y$ itself and (10). Invert the $d$ leading minors of $\mathcal Y$ and the two scalars. The test functions are the entries of the graph of the first $k$ columns, expressed by ratios of minors as in §§4–5 of the rational flag argument.

Use one family with three charts and a common list of $2d^2+1$ weights. Positions not used in a chart are zero.

* In the first $d^2$ slots the infinity chart has $(A_\infty\mathcal Y)_{ij}$ of weight $\lambda_j-\ell_{\infty i}$. Its multiplier is 1.
* In the remaining $d^2+1$ slots the chart for $p$ has $u_p^{-e_{pi}}(A_p\mathcal Y)_{ij}$ and $u_p$, all of weight zero. Its multiplier is $u_p^{-E_p}$.

At infinity use the first chart, with the size inequalities in the definition of the minima. At $p=2,3$ the chart for $p$ has integral entries by the lattice conditions. At all other primes the first chart has integral entries. The chosen multipliers are nonzero and their log sum over the places is
$$
          \sum_p E_p h_p\ge\Gamma+B(\gamma/8-10H/R)
                    \ge\Gamma+B\gamma/16
                    \ge\Gamma+\mathcal H/K .                    \tag{12}
$$
Here and below $\sum_p$ is over $2,3$. The last step follows from $K\ge dR$ and (4), (6).

The ordinary variable heights and all absolute weights are at most $\mathcal H$. The width with room for the test functions is at most
$$
         (d^2+2)+(d+2)+3+3(2d^2+3)+2d^2+3\le A.
$$
Degrees are at most $\max(d+1,2B+2,2dB^2)$ and coefficient sums at most $\max(d!,d)$ before substituting entries of the matrices as constants, allowed up to $e^\Lambda$. This gives the required size bound $C$ in (6).

### 4.1. A bound for powers in the finite charts

Let $u$ be invertible in Witt vectors over a commutative $F$-algebra. Suppose $u$ has log size at most $s\ge0$ in depth $M=m+1$ and write $L=\ln v(u_0)\le s$ for a valuation $v$. This is finite by invertibility. For each integer $e\ge0$ the log size of $u^e$ is at most
$$
                        e s+(e-m)_+(L-s).                        \tag{13}
$$
For a direct check against Sernau's Lean statements, when $e\ge m$ apply [Valuation.WittSizeLE.pow_of_pow](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/WittJet/Ball.lean#L145-L166) with input exponent 1, $c=s$ and output exponent $k=e$. Its bound $eL+m(s-L)$ is exactly (13). For a unit the same bound follows from [Valuation.WittSizeLE.zpow](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/WittJet/Ball.lean#L185-L190). For $0\le e<m$ use [WittVector.IsIsobaricBelow.pow](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/WittJet/Isobaric.lean#L119-L126) to get $es$.

For an elementary proof, let $[u_0]$ be the Teichmüller vector and put $w=u-[u_0]$. The two vectors have log sizes at most $L$ and $s$, respectively. The vector $w$ starts with zero, so $w^{m+1}$ is zero in depth $m+1$. Indeed the product of vectors starting with $i,j$ zero coordinates starts with at least $i+j$ zeros over a ring of characteristic $l$. One proof is the universal calculation over a polynomial algebra over $\mathbb F_l$, embedded in its perfect closure. There the condition of $i$ initial zeros is divisibility by $l^i$ since multiplication by $l$ is Verschiebung composed with Frobenius. The resulting zero coordinate polynomials specialize to every such ring. In the binomial expansion of $u^e$ at least $(e-m)_+$ copies of $[u_0]$ occur in each surviving term. The triangle and product inequalities for Witt sizes prove (13). This step is valid even when the coefficient ring is not a field.

### 4.2. Small coefficients

In any chain with sufficiently large auxiliary prime $l$, write $Y^*$ for the value of $\mathcal Y$. Take $Q$ from Lemma 2 as specified after its proof. In $Q(Y^*Z)$ consider a coefficient $c$ at block degrees $d_j$ satisfying
$$
                  \sum_j\lambda_j d_j
               \le BP\left(\sum_j\lambda_j-\gamma/2\right).
                                                                    \tag{14}
$$
We claim
$$
                    v(c)\le \exp(-K bP)\quad
                           \text{on }\mathcal T_1.               \tag{15}
$$
Its degree in the variables at the point is at most $2dBP\le KP$ by weighted homogeneity. In the chart labeled by $w\in\{\infty,2,3\}$ use
$$
              Q(Y^*Z)=\widetilde Q_w(A_wY^*Z),\qquad
              \widetilde Q_w(Z)=Q(A_w^{-1}Z).
$$
The test on $\mathcal T_0$ is made in **every** chart, independently of which valuation is being tested. In particular the chart label does not attach a number-field place to a valuation of the chain.

In the infinity chart the log sizes of the entries are bounded by $\alpha(\lambda_j-\ell_{\infty i})+s$. By (9), every monomial of $\widetilde Q_\infty$ has weight for the row weights $-\ell_{\infty i}$ at most $BP(-\Phi_\infty+H/R)$. By the [coefficient bound for a change of frame](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/Lib/WittJet/Expansion.lean#L115-L132), or directly by homogeneity in the matrix and variables, (14) gives
$$
 \ln v(c)\le \alpha BP\left(\sum_j\lambda_j-\gamma/2-\Phi_\infty+H/R\right)
             +2dBP s
        \le (\alpha\Gamma+K s)P
$$
by (4), (5) and $D<H/R$. Here logarithms of zero values can be read as $-\infty$.

For the finite chart $p$, abbreviate its entries at the chain point by $G_{ij}=u_p^{-e_{pi}}(A_pY^*)_{ij}$ and $u_p$. They have log sizes at most $s$ under the test. By (13), with $L=\ln v((u_p)_0)$, the entries of $A_pY^*$ have log sizes at most
$$
                    (2B+1)s + r_{pi}(L-s).
$$
The $r_{pi}$ are nonincreasing in the chosen order. For the block degrees $d'_i$ of **each** monomial of $\widetilde Q_p$, (9)–(10) imply
$$
         \sum_i r_{pi}d'_i
              \ge BP\left(\sum_i r_{pi}-2B/R\right),\qquad
         \sum_i r_{pi}d'_i\ge E_pP .
$$
Since $L-s\le0$, the log bound for $c$ is at most
$$
                2dBP(2B+1)s+E_p P(L-s).
$$
Multiplying by $(u_p)_0^{-E_pP}$ leaves at most $K sP\le(\alpha\Gamma+K s)P$. This completes the tests and proves (15).

## 5. The order needed for one-variable elimination

Fix a valuation on $\mathcal T_1$ with bound $b$. Use the same factorization as in §5 of the rational flag argument,
$$
                Y^*=L U,\qquad
      L=\begin{pmatrix} L_{11}&0\\ L_{21}&L_{22}\end{pmatrix},
                      \qquad D^*=L_{21}L_{11}^{-1}.
$$
Here $L$ is unit lower triangular, $U$ is upper triangular with invertible diagonal entries, and the split is after $k$. The inverted leading minors give the factorization over the commutative ring of Witt vectors. Entries of $L,U^{-1},D^*$ have log sizes at most $(d+1)b$ by the minor formulas there. Entries of $L^{-1}$ and $L_{11}^{-1}$ have log sizes at most $d(d+1)b$.

Substitute $U^{-1}Z$ in $Q(Y^*Z)$. The $\lambda$-weight cannot decrease. Thus (15) carries over to monomials of $Q(L Z)$ satisfying (14), with an extra log cost of at most $2dBP(d+1)b$. Give the blocks the adjusted weights
$$
             \lambda'_i=\lambda_i-\gamma{\bf1}_{i>k}.
$$
They are nonnegative, nondecreasing and at most $5H$ by (5). The lower triangular substitution cannot increase this weight. By (9) in the identity frame, every monomial of $Q(L Z)$ has adjusted weight at most
$$
            BP\left(\sum_j\lambda_j-(d-k)\gamma+10H/R\right).
$$
Restoring the original weights adds $\gamma$ times the degree in the last $d-k$ blocks. By (4), (14) holds whenever that degree is less than
$$
                    D_*=(d-k-3/4)BP .                           \tag{16}
$$

Take a point $y\in W(F)^d$, write $a'$ for its first $k$ entries and use
$$
        x'=(a',D^*a'),\qquad \xi=(L_{11}^{-1}a',0).
$$
As in §5 of the rational flag argument, in $Q(LZ)$ substitute $\xi+L^{-1}Z$. The old degree in the last $d-k$ blocks is a lower bound on the new total degree since the translation vanishes in those blocks. Each coefficient of $Q(x'+Z)$ of total degree below $D_*$ therefore has log value at most
$$
             (-K+2dB(d+1)+2d^2 B(d+1)) bP.                      \tag{17}
$$
These two weight comparisons use only triangularity, weighted homogeneity and the degree bound $2dBP$. They do not require individual upper bounds of $BP$ on the blocks.

Suppose $Q(y)\ne0$. Fix $i>k$. Let $f$ be the nonzero polynomial in the $i$th Witt vector obtained from $Q$ by fixing every other vector at its value in $y$. Its degree is at most $2BP$. In $Q(x'+Z)$ move the blocks in
$$
                    T=\{k+1,\ldots,d\}\setminus\{i\}
$$
to their values in $y$ and put the first $k$ increments equal to zero. We obtain the Taylor expansion of $f$ at $x'_i$ using Witt addition. Before the move the total degree in $T$ is at most
$$
                        (d-k-1+4/R)BP.
$$
Indeed this holds in $Q$ by (8) since $T$ is the union of at most two intervals. Translation in separate blocks cannot raise the degree there. Thus all terms of the expansion of $f$ of degree below $\theta=BP/8$ use only coefficients covered by (17), since
$$
                   d-k-1+4/R+1/8 < d-k-3/4 .
$$
The move costs at most $2dBP(d+1)b$ because all entries of $x'$ have log size at most $\sigma=(d+1)b$.

Use [WittJet.jet_elimination](https://github.com/lsernau/abc-lean/blob/6b1a33c1a32933e35fb9584b09ac00f74f4eea16/src/New/WittVanishing/JetElimination/Main.lean#L400-L434) directly with one block, depth $M$, $N=16$ and
$$
                 \kappa=(16M+2)^{M+2},\qquad
                  \rho=(\kappa+1)\sigma,\qquad l>\kappa .
$$
Its degree allowance $N\theta$ is $2BP$. The log values below order $\theta$ are at most
$$
        (-K+2dB(d+1)(d+2))bP
                    \le \theta(N\sigma-\rho).
$$
For example $\kappa\le B^{M+2}$ and $K=B^{2M+10}$, which dominate the required factors even at $d=2$. The theorem gives a nonzero polynomial over $F$ at the first coordinate of $x'_i$ with log value at most $\kappa\sigma-\rho=-\sigma\le0$. Since the valuation is trivial on $F$, this implies $v((x'_i)_0)\le1$. Otherwise the term of greatest degree would dominate, with value greater than 1 for a nonconstant polynomial. When $\sigma=0$ the assertion follows directly from the size bound on $x'$, and when $\sigma>0$ a nonzero constant polynomial would not meet the strict bound.

Choose $k$ points $y$ with $Q(y)\ne0$ at which their first Witt coordinates in the first $k$ blocks give an invertible matrix over $F$. This is possible because the determinant times the product of the corresponding copies of $Q$ is a nonzero polynomial and $F$ is infinite. The first-coordinate map is a ring homomorphism. Solving over $F$ gives $v((D^*_{ij})_0)\le1$ for all entries. This works for every valuation on $\mathcal T_1$ in every chain at sufficiently large $l$. The atlas result now gives (7).

## 6. Finishing the height estimate

Take the primitive integral wedge $w$ of the plane of the first $k$ columns of $Y$. By (4), (6), (7),
$$
             h(w)\le D+d\mathcal H/K
                        =D+16d^2BH/K<\gamma/16 .
$$
For the last inequality $K\ge d^2 B R$ suffices. All the assumptions of §6 of [the rational flag argument](rational-flag-bound.md) are now available. For clarity, each row $r$ of each $\bigwedge^k A_v$ has integer entries bounded by $e^D$. Impose on $w'$ all equations $r w'=0$ for which $rw=0$. A nonzero primitive integral solution exists by Cramer's rule with
$$
              h(w')\le2^d(D+d\ln2)<\gamma/16 .
$$
Write $Y_1\wedge\cdots\wedge Y_k=cw$. If $w'$ were not proportional to $w$, some $k$-set $I\ne I_0=\{1,\ldots,k\}$ would give $E=c w'\wedge\bigwedge_{j\notin I}Y_j\ne0$. In expanding $(\det A_v)E$, the coordinates from $cw'$ can be compared with those from $cw$. At infinity the ratio on a nonzero denominator is at most $\exp(h(w')+2D)$ by integrality of the denominator. At either finite prime it is at most $\exp(h(w)+2D)$ by the ordinary size bound on the denominator, and zeros remain zero. The minors from the first $k$ columns and from columns outside $I$ use all rows once. Their log bounds sum at infinity to at most $\sum_{j\in I_0}\lambda_j+\sum_{j\notin I}\lambda_j-\Phi_\infty$ before the factorials, and at either prime to at most $-\Phi_p$. The factorial and term counts cost at most $\ln(d!)\le D$ at infinity, and division by $\det A_v$ costs at most $D$ at each finite prime. The product formula for the nonzero integer $E$ and (5) would then give
$$
           0\le -\gamma+h(w')+2h(w)+10D<0 .
$$
Thus $w'=\pm w$. A nonzero coordinate form of $w\wedge z$ vanishes at $z=x$. Dividing its integral coefficients by their content proves (2). Finally (3) follows by substituting $R\asymp d^2/\mu$ into (1). The second summand in the exponent of (1) is absorbed throughout $0<\mu<3d$.

## 7. Consequences for rotations

Use binary logarithms from here on. Let $q>1$ be the number of distinct odd inputs of a primitive positive cycle,
$$
       2^{e_i}X_{i+1}=3X_i+1,\qquad i\bmod q,\quad e_i\ge1 .
$$
All $X_i$ are positive odd integers and all exponents are integral, with no imposed upper bound. A step above comprises one odd and $e_i$ even steps for the ordinary map with odd branch $3x+1$. For the map with odd branch $(3x+1)/2$ it takes $e_i$ steps. Let $0<h<q$, $S=\#\{i:e_i\ne e_{i+h}\}$, $n_0=\min(h,q-h)$, and $A_q=\log\log q$.

**Theorem 3.** A computable integer function $F_\Sigma$ defined below satisfies, for all such cycles and shifts,
$$
               S\ge F_\Sigma(q)
                    =\left(\frac{25}{99}+o(1)\right)\log\log q .
                                                                    \tag{18}
$$
Further, for all sufficiently large $q$,
$$
     S\gg\min\left\{\sqrt{q/n_0},
                        \left(\frac{\log q}{A_q}\right)^{1/12}\right\}.
                                                                    \tag{19}
$$
If $s_0\ge2$ and $\log q\ge C_0 s_0^{12}\log(2s_0)$ with a sufficiently large absolute constant, there are at most $O(s_0^2)$ shifts with $S\le s_0$.

For the jump magnitudes $|e_i-e_{i+h}|>0$, let $W\ge0$ be an integer and $M_J$ the minimum in (3) of [the large-margin argument](large-margin-rotations.md). Thus its two parameters are the number of extra centers beyond zero required to cover the magnitudes by intervals of radius $W$, and the largest sublist whose subset sums have all mutual distances greater than $W$. We obtain
$$
              \log\left(4+\frac{q}{1+W}\right)
                   \ll S^{12}M_J^8\log(2SM_J).                    \tag{20}
$$
In particular at $W=0$, if either parameter is bounded by a fixed integer $a$, then
$$
             S\gg_a \left(\frac{\log q}{A_q}\right)^{1/(12+8a)} .
                                                                    \tag{21}
$$

**Proof and explicit thresholds.** Theorem 1 now requires binary projective height greater than $\mathcal A_\Sigma(d,\mu)(a_2+\log_2{\rm e})$ for forms of binary affine heights at most $a_2$. Its product and row bounds in these units are identical to those of Lemma 1 of the large-margin argument. For its §3 we change the following parameters in (9) there, with $N=DU$ and the letters $D,U,c,V$ of that section.
$$
 \begin{aligned}
   R_*&=2^{36}D^2 U V,\qquad
        M_*=2^8NR_*^2,\qquad B_*=2^{10}N R_* M_*,\\
   \mathfrak A_*&=
      2^{\,2^{50}N^2 M_*^2\operatorname{bits}(B_*)+
                               2^{10}N(1+2^{20}V)},\\
   A&=2^{16N^2},\qquad C=c\,c!\,13^c,\qquad G_*=C(AC)^c,\\
   \mathcal Q_\Sigma(D,U,c,V)&=2^{40}N\,2^{10N^2}G_*\mathfrak A_* .
 \end{aligned}                                                     \tag{22}
$$
Indeed at $1\le u\le U$, $2\le d\le Du$ and $\mu=u/(2^{20}V)$, (1) has
$$
              R=\lceil2^{16}d^2/\mu\rceil
                        \le 2^{36}D^2uV\le R_*,\qquad
                         \lceil1/\mu\rceil\le2^{20}V .
$$
So (22) covers every dimension and margin of that descent. Also
$$
 \begin{aligned}
  \log\mathfrak A_*&\asymp D^{12}U^8 V^4\log(2DUV),\\
  \log\mathcal Q_\Sigma&=\log\mathfrak A_*+
                         O(cN^2+c^2\log(2c)).
 \end{aligned}                                                     \tag{23}
$$
The change from $U^{10}$ to $U^8$ follows from $N^2 M_*^2=2^{160}D^{12}U^8 V^4$.

Define $Q_\Sigma(s)$ and $F_\Sigma(q)$ exactly as $Q_+(s)$ and $F_+(q)$ in (12) of the large-margin argument, replacing **both** uses of $\mathcal Q_+$ in that display by (22). This includes the minimum value 2 in the definition of the distance bound, also when the set of admissible nonnegative $s$ is empty. Lemma 2 and §4 of that argument go through unchanged with (22). The elementary lower bounds on the thresholds used there follow already from the prefactors and $\mathfrak A_*\ge2^{2^{10}N(1+2^{20}V)}$. In particular the normal at the two-dimensional point remains too high, the dimension and coefficient bounds throughout the descent are the same, and the intervals and edge counts are unchanged. From (23) and $\log U=99s/200+O(1)$ in the main threshold, we have
$$
           \log\log Q_\Sigma(s)
             =\frac{99}{25}s+O(\sqrt{s+1}+\log(s+2)).
$$
The thresholds are increasing and unbounded. Inversion proves (18), including the shift of order two when $q$ is even.

Similarly (13) of that argument becomes $\mathcal Q_\Sigma(3m+2,1,1,16)$ with logarithm $O(m^{12}\log(2m))$. Its inequality (14) and the circular spacing argument then give (19) and the count of shifts. In (16) there take $\mathcal Q_\Sigma$ with the indicated parameters $D=2^{12}(S+1)$, $U=M_J$, $c=256(S+1)^3$, $V=2^{14}$. In (23) the extra terms are $O(S^5M_J^2+S^6\log(2S))$. The same localization and weighted counts in §§6.1–6.3 there give (20). If $W=0$ and either parameter is at most $a$, then $M_J\ll_a S^a$. Separate the immediate case $S\ge\log q$ and use $\log(2SM_J)\ll_a A_q$ otherwise. This proves (21). $\square$

These are necessary conditions on cycles. They do not exclude every nontrivial cycle or settle the existence of an escaping positive orbit.

