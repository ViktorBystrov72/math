# Counting exceptional scales by a coordinate of a rational flag

Research note, 21 December 2026.

## 1. Varying systems

This note refines [Polynomially many scales](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-intervals.md). We use a polynomial on one vector per instance. A gap between consecutive minima gives an order of vanishing transverse to the subspace below the gap. A second degree constraint turns that order into vanishing on a single hyperplane of large height. We give the argument from the published hyperplane lemma of Evertse and Ferretti (EF), without a one-point effective Subspace Theorem.

Use natural logarithms $\ln$ and write $\log=\log_2$. For a rational matrix $A$ let $h^*(A)$ be the natural logarithm of the largest absolute entry of $(b,bA)$, where $b>0$ is the least common denominator. Write $H_2$ for multiplicative Euclidean projective height, the Euclidean norm of primitive integral coordinates. Use Plücker coordinates for a rational subspace, including $H_2(0)=1$, and the coefficient vector for a polynomial.

Take an integer $n\ge2$, a real $0<\lambda\le1$ and $S=\{\infty,2,3\}$ with $|p|_p=p^{-1}$. An instance has dimension $2\le n_0\le n$. At each $v\in S$ use the rows $L_{iv}$ of a nonsingular rational matrix $A_v$ with real weights $c_{iv}$ satisfying
$$
        \sum_i c_{iv}=0,\qquad
                \sum_{v\in S}(\max_i c_{iv}-\min_i c_{iv})\le1 .
$$
At other places take the coordinates and weights zero. Set
$$
       H=1+\sum_{v\in S} h^*(A_v),\qquad
     H_Q(x)=\prod_v\max_i |L_{iv}(x)|_v Q^{-c_{iv}}\qquad(Q>1).
$$
For a subspace $W$ write $w(W)=\sum_v\min_I\sum_{i\in I}c_{iv}$, minimizing over row sets restricting to a basis of the dual of $W$, with $w(0)=0$. Use the proper subspace $T$ of [EF (2.21), p. 522](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=10), maximizing $w(T)/(n_0-\dim T)$ and of smallest dimension among maximizers. It is unique and rational for these data.

**Theorem 1.** Define
$$
 \begin{aligned}
        g&=\lambda/(8n),\qquad E=\lceil2^{12}/g\rceil,
                    \qquad m=2^{12} n E^2,\\
        U&=\lceil\log(2mnE)\rceil,\qquad P=2^{12}mU .
 \end{aligned}                                                       \tag{1}
$$
Among all instances, parameters $Q$ and rational vectors $x$ such that
$$
              t=\ln Q\ge 2^P H,\qquad
                   x\notin T,\qquad H_Q(x)\le Q^{-\lambda},       \tag{2}
$$
at most $P$ different integers $\lfloor\log t\rfloor$ occur. Thus
$$
                         P\ll n^3\lambda^{-2}\log(2n/\lambda).   \tag{3}
$$
For a common bound $H\le H_*$, dropping the first condition of (2) and counting only $t\ge1$ costs at most $P+1+\log H_*$ additional indices. The forms, weights, dimensions and exceptional spaces can all vary with the parameter. No last exceptional $Q$ is located by the theorem.

The corresponding bound in the cited manuscript is $O(n^6\lambda^{-2}\log(2n/\lambda))$. For the systems consisting of coordinates and their sum, $H=1$ and a vector with no nonempty vanishing subsum lies outside $T$ by [EF Lemma 15.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=55). Applications below include the number of local minima in a Collatz cycle and distances of the odd-step exponent word from short rotations.

## 2. One instance and a large hyperplane

### 2.1. Projection

We give details of the reduction in §§2.1–2.2 of the earlier manuscript to keep track of how small the coefficient height needs to be. [EF Proposition 17.5](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=67), also stated just below (2.21), gives
$$
           \ln H_2(T)\le 4^n(H+\tfrac12\ln n).
$$
Our weights satisfy EF (2.9) since each row-weight list is centered. In dimension two the height estimate also follows directly. If a line has strictly positive weight, at least one of the given forms must vanish on it since otherwise all the local minimum weights are nonpositive. A distinguished line has strictly positive weight by comparison with zero and the tie rule.

In reading the proof of EF Proposition 17.5 for $T_i$, the gap in (16.2) at $k=\dim T_i$ is the difference $\mu(T_i,T_{i-1})-\mu(T_{i+1},T_i)$. This is the adjacent-slope indexing to use before (17.11).

Choose $k_0=\dim T$ pivot rows $J$ and a basis matrix $B$ of $T$ with entries among signed primitive Plücker coordinates or zero and $B_J=\Delta_0 I_{k_0}$, $\Delta_0\ne0$. This is obtained by writing the plane as a graph and multiplying by the signed pivot minor. Use the quotient map
$$
            \pi(x)=x_{J^c}-\Delta_0^{-1}B_{J^c}x_J.
$$
For $T=0$ use the identity. In dimension $d=n_0-k_0$ take the following rows on the coordinate complement. For each $v\in S$ choose a minimizing basis $I_v$ on $T$. For $j\notin I_v$, write $L_{jv}|_T=\sum_{i\in I_v}a_{ji}L_{iv}|_T$ and take
$$
       L'_{jv}=L_{jv}-\sum_{i\in I_v}a_{ji}L_{iv},\qquad
       c'_{jv}=c_{jv}-\mu_v,\qquad
       \mu_v=\frac1d\sum_{j\notin I_v}c_{jv}.
$$
These rows vanish on $T$ and give bases, denoted by matrices $A'_v$. Elsewhere use quotient coordinates with weights zero.

The new weights have zero sums and satisfy the same range bound. If $a_{ji}\ne0$ then $c_{iv}\le c_{jv}$ by minimality under exchange. Thus before centering, retaining the pivot rows, these row operations preserve all spans up to each weight threshold. For $W\supseteq T$, after the operations the pivot rows are independent on $T$ and the other rows vanish there. The minimizing weight splits into the pivot sum and the quotient minimum. As $\sum_v\mu_v=-w(T)/d\le0$, maximality in (2.21) gives
$$
                w'(W/T)=w(W)-w(T)+(\dim W-k_0)w(T)/d\le0.        \tag{4}
$$
This includes the full space.

For $y=\pi(x)\ne0$ one has
$$
  H'=1+\sum_{v\in S}h^*(A'_v)\le 2^{20n}H,\qquad
             H'_Q(y)\le\exp(2^{20n}H) H_Q(x).                   \tag{5}
$$
Indeed after clearing each $A_v$ by its common denominator, its product with $B$ has entries of log size at most $L=H+\ln H_2(T)+2\ln(n+1)$. The ratios from Cramer's rule for all the $a_{ji}$ at that place have a common denominator, with it and all numerators bounded by $n!e^{nL}$. For $A'_v$ an additional $H+2\ln(n+1)$ in log size suffices. In the weighted norm the row changes cost at most $nQ^{\mu_v}\max(1,\max_{ji}|a_{ji}|_v)$ by the exchange inequality. For the primes outside $S$ the projection costs at most $|\Delta_0|$ in product. These bounds give (5).

From now on use these quotient forms and weights, dropping primes on the rows, matrices, weights and $w$. Thus
$$
           H'\le 2^{-P/2}t,\qquad w(W)\le0\text{ for all }W,
                     \qquad H'_Q(y)\le e^{-\lambda t/2}.         \tag{6}
$$
Dimension one is impossible by the product formula and $H'_Q(y)\ge e^{-H'}$ in that dimension.

### 2.2. Minima

At all finite places impose $|L_{iv}(z)|_v\le e^{c_{iv}t}$ on $z\in\mathbb Q^d$, giving a lattice $\Lambda$. Its completions are the specified local lattices, by clearing denominators and using the Chinese remainder theorem between $a\mathbb Z^d$ and $a^{-1}\mathbb Z^d$ for a suitable integer $a\ge1$. At infinity use the norm $\max_i e^{-c_{i\infty}t}|L_{i\infty}(z)|$. Let $e^{t\ell_i}$ be the successive minima in nondecreasing order. Put $C_0=20n^3 H'$. Then
$$
        \ell_1\le-\lambda/4,\qquad
           \left|t\sum_i\ell_i\right|\le C_0,\qquad |\ell_i|\le2. \tag{7}
$$
To see the first inequality, scale $y$ by a rational number making each finite weighted maximum at most one and greater than $1/p$ for $p=2,3$, exactly one elsewhere. This prescribes finitely many valuations. The real norm is at most $6 e^{-\lambda t/2}$. In the weighted real coordinates the covolume is
$$
       |\det A_\infty|\prod_{p=2,3}|\det A_p|_p\,
                         p^{-\sum_i\lfloor c_{ip}t/\ln p\rfloor},
$$
with the power of $p$ included inside the product. Each such power is between 1 and $p^d$. The absolute log of each determinant norm is at most $d h^*(A_v)+\ln(d!)$ by clearing denominators. Minkowski's second theorem for the cube gives the middle bound of (7). For the lower bound on $\ell_1$ use $\prod_v\|z\|_v\ge1$ for a shortest vector together with $h^*(A_v^{-1})\le d h^*(A_v)+\ln(d!)$ and the sum of the ranges. This gives $t\ell_1\ge-t-C_0$. For the upper bound on $\ell_d$ use the independent coordinate vectors multiplied by
$$
            \prod_{p=2,3}
                  p^{\lceil (h^*(A_p)-t\min_i c_{ip})/\ln p\rceil}.
$$
Their norms are at most $e^{t+C_0}$, since $\sum_v(-\min_i c_{iv})\le1$.

By (7) and $C_0/t\le20n^3 2^{-P/2}<g/100$ we have $\ell_d\ge0$. Choose a gap
$$
           \ell_{k+1}-\ell_k\ge 2g,\qquad 1\le k<d .
$$
Comparison of the means on the two sides gives $\sum_{i\le k}\ell_i\le -g/2$, using $k(d-k)/d\ge1/2$. Let $Y$ be a rational matrix of independent columns in $\Lambda$ attaining the respective minima and let $W$ be the span of the first $k$. We claim
$$
                           \ln H_2(W)\ge gt/10 .                 \tag{8}
$$
Write their wedge as $a\omega$ with $\omega$ primitive integral and $a\ne0$ rational. Outside $S$ the columns are integral, hence $\prod_{v\in S}|a|_v\ge1$. For each $v\in S$ take a row of $\bigwedge^k A_v$ attaining the minimum in $w(W)$. Its value on $\omega$ has norm at least $e^{-4n^2H'}/H_2(W)$ there, by clearing denominators and using that a nonzero rational has local absolute value at least the reciprocal of its multiplicative height. On $a\omega$ the product of these three norms is at most $k!\exp(t w(W)+t\sum_{i\le k}\ell_i)$. Thus
$$
                 3\ln H_2(W)\ge gt/2-12n^2H'-\ln(k!)\ge 3gt/10.
$$

### 2.3. A single coordinate

Permute the ambient coordinates so all leading minors of $Y$ are nonzero. This just permutes the columns of each system of forms. Write
$$
           Y=L U_0,\qquad
       L=\begin{pmatrix}L_{11}&0\\ L_{21}&L_{22}\end{pmatrix},
               \qquad D_0=L_{21}L_{11}^{-1},
$$
with $L$ unit lower triangular, $U_0$ upper triangular, and the split after $k$. The plane $W$ is the graph of $D_0$. The rows
$$
                  F_i(X)=X_i-(D_0 X_{\le k})_{i-k},\qquad i>k
$$
span $W^\perp$. The product of their Euclidean heights is at least $H_2(W^\perp)=H_2(W)$ by wedging the primitive integral rows and taking complementary Plücker coordinates. Choose one index $i_*$ with
$$
                \ln H_2(\ker F_{i_*})\ge gt/(10n) .              \tag{9}
$$
Write $J=\{i>k:i\ne i_*\}$, $p=d-k$ and
$$
                \ell'_i=\ell_i-g{\bf1}_{i>k}.
$$
The list $\ell'_i$ is still nondecreasing.

## 3. One polynomial for many instances

Suppose we have $m$ instances as in (2), indexed by $h=1,\ldots,m$ with
$$
             t_{h+1}\ge \Omega t_h,\qquad \Omega=8m^2E .
$$
Use subscripts $h$ on the data in §2. Take a real $A$ large enough that
$$
          r_h=\lceil A/t_h\rceil\ge n,\qquad
          1\le \tau_h=r_h t_h/A\le2 .
$$
In particular $r_h/r_{h+1}\ge4m^2 E$. Define
$$
       \nu=\sum_h\tau_h/d_h\ge m/n,\qquad
       R=\sum_h r_h,\qquad D=\sum_h r_h H'_h\le2mA\,2^{-P/2}.
$$
For an array $a=(a_{hi})$ of monomial exponents of total $r_h$ in block $h$, and any real weight array $b=(b_{hi})$, write
$$
         [b,a]=\sum_h\frac{t_h}{A}\sum_i b_{hi}a_{hi},\qquad
                 \overline b=\sum_h\frac{\tau_h}{d_h}\sum_i b_{hi}.
$$
We use the following small-error bound throughout:
$$
              2^{12} n^4 m E (3m^2E)^m 2^{-P/2}<1.              \tag{10}
$$
Indeed the binary log of $3m^2 E$ is at most $2U$ and that of $2^{12}n^4mE$ is at most $18U$, by (1).

### 3.1. A dimension estimate

For a uniformly random monomial in $d$ variables of degree $r$ write its exponents as $a_i$. If $\bar b=d^{-1}\sum_i b_i$ then
$$
    \mathbb E\sum_i b_i a_i/r=\bar b,\qquad
    \operatorname{Var}\left(\sum_i b_i a_i/r\right)
           =\frac{r+d}{rd(d+1)}\sum_i(b_i-\bar b)^2.              \tag{11}
$$
For instance the generating series of the number of monomials is $(1-z)^{-d}$. The series for the sums of $a_i(a_i-1)$ and of $a_i a_j$ for $i\ne j$ are respectively $2z^2(1-z)^{-d-2}$ and $z^2(1-z)^{-d-2}$. Taking coefficients and using symmetry for the means gives (11).

Now choose such monomials independently in our $m$ blocks. For $|b_{hi}|\le3$ the mean of $[b,a]$ is $\overline b$ and the variance is at most $36\nu$, by $r_h\ge d_h$ and $\tau_h^2\le 2\tau_h$. The proportion violating
$$
                          [b,a]\le\overline b+\nu/E               \tag{12}
$$
is at most $36 E^2/\nu\le36/2^{12}$ by the second moment bound. The factor $1/d_h$ in (11) after summing the squared deviations is important when the dimensions vary.

### 3.2. Choosing the polynomial

There is a nonzero integral multihomogeneous polynomial $\Phi(X_1,\ldots,X_m)$ of degrees $r_h$ in the blocks of $d_h$ variables satisfying all five conditions below.

* In the ordinary coordinates, (12) holds for every monomial of $\Phi$ both for $b=\ell'$ and for $b_{hi}={\bf1}_{i\in J_h}$.
* At each $v\in S$, (12) holds for every monomial of $\Phi((A_{hv}^{-1}X_h)_h)$ with $b_{hi}=c_{hiv}$.

Also the integer coefficients can be chosen with
$$
      \ln\max|\operatorname{coeff}\Phi|\le 16 n^2D,\qquad
                        \ln H_2(\Phi)\le16 n^2D .                \tag{13}
$$
To prove these assertions, let $V$ be the number of monomials, so $V\le n^R$. Each forbidden monomial contributes one homogeneous rational linear equation on the $V$ original coefficients. All weights have modulus at most 3. The five counts together are at most $180V/2^{12}<V/16$. Clear denominators in each changed frame using the common denominators of the inverses, each to power $r_h$. The entries in every equation are bounded by $C=\exp(4n^2D)$, since
$$
                  h^*(A_{hv}^{-1})\le d_h H'_h+\ln(d_h!)
$$
and each linear factor has at most $n$ entries. For $L_*=\lceil(8VC)^2\rceil$ the integral coefficient vectors in $[0,L_*]^V$ have at most $(1+2VCL_*)^{V/16}<(L_*+1)^V$ images. The difference of two with the same image proves existence. Inequalities (13) follow from $\ln L_*+\ln V\le16 n^2D$ using $R\le D$.

## 4. Two changes of variables

### 4.1. A lower bound on the weight after substitution

If a monomial of exponents $a$ has a nonzero coefficient $b_a$ in
$$
                             \Phi((Y_h Z_h)_h),
$$
then
$$
                              [\ell,a]\ge -4\nu/E .              \tag{14}
$$
Indeed the coefficient is rational and integral outside $S$ since the columns are in the specified lattices. At $v\in S$ use the representation with $A_{hv}^{-1}$ from §3.2 and the matrices $A_{hv}Y_h$. For entries in row $i$ and column $j$ of the latter the log norms are bounded by
$$
             t_h c_{hiv}+{\bf1}_{v=\infty}\,t_h\ell_{hj}.
$$
Each term giving $b_a$ uses the row multiplicities of a monomial in this changed frame and the column multiplicities $a$. Its log contribution from these bounds is at most
$$
                    A\nu/E+{\bf1}_{v=\infty}\,A[\ell,a]
$$
by the zero row-weight sums and (12). Clearing the inverse matrices as in §3.2 costs at most $4n^2D$ in log denominator at a finite place. At infinity the sum of absolute values of the coefficients of the changed polynomial is at most $V L_* C$. Expansion of the row products costs at most $n^R$ in number of terms. Consequently
$$
          0\le\sum_{v\in S}\ln|b_a|_v
                          \le A(3\nu/E+[\ell,a])+64n^2D .
$$
Here the left inequality is the product formula. The last error is below $A\nu/E$ by (10), proving (14).

Write each $Y_h=L_h U_{0h}$ as in §2.3. Substitute $U_{0h}^{-1} Z_h$ for $Z_h$ in the last polynomial. Upper triangularity can only move variables to indices of equal or larger $\ell$. It follows that (14) holds for every monomial of
$$
                              \Phi((L_h Z_h)_h).                  \tag{15}
$$
On the other hand (15) is obtained directly from $\Phi$ by lower triangular substitutions. Thus its $\ell'$-weight cannot exceed the corresponding upper bound in ordinary coordinates. By (7), (10) and (12) each monomial of (15) satisfies
$$
            [\ell',a]\le -g\sum_h\tau_h p_h/d_h+2\nu/E ,
$$
since $\sum_h(\tau_h/d_h)\sum_i\ell_{hi}\le20n^3 2^{-P/2}\nu$. Subtracting from (14) gives a lower bound on the degree transverse to the planes,
$$
         \sum_h\frac{t_h}{A}\sum_{i>k_h}a_{hi}
                          \ge\sum_h\tau_h p_h/d_h-\frac{6\nu}{Eg}.
                                                                     \tag{16}
$$

### 4.2. Keeping one transverse variable

In (15) change each block of variables by the block-diagonal matrix with diagonal blocks $L_{11}^{-1},L_{22}^{-1}$ of that instance. This preserves the total transverse degree in each block. The resulting polynomial has the form
$$
   \Psi((X_{h,\le k_h},Z_{h,>k_h})_h)
       =\Phi\left(\left(X_{h,\le k_h},
                       D_{0h}X_{h,\le k_h}+Z_{h,>k_h}\right)_h\right).
$$
It satisfies (16). In this last representation each variable $Z_{hi}$ with $i\in J_h$ occurs only through the original variable at the same index. Hence the second constraint in ordinary coordinates from §3.2 gives, on every monomial of $\Psi$,
$$
             \sum_h\frac{t_h}{A}\sum_{i\in J_h}a_{hi}
                         \le\sum_h\tau_h(p_h-1)/d_h+\nu/E .
$$
Subtracting it from (16) leaves
$$
          \sum_h\frac{t_h}{A} a_{h,i_*(h)}
                  \ge \left(1-\frac{6}{Eg}-\frac1E\right)\nu
                  > 3\nu/4 .                                     \tag{17}
$$
This argument uses two different representations of the **same** polynomial. It makes no assertion that a general triangular substitution preserves the degrees of the unselected transverse coordinates.

Returning to $\Phi$, each selected $Z_{h,i_*(h)}$ is exactly $F_{i_*(h)}(X_h)$ from the corresponding instance. Therefore on the product of the hyperplanes $\ker F_{i_*(h)}$, every divided derivative $\Phi_{\mathbf i}$ vanishes if
$$
                    \sum_h |\mathbf i_h|/r_h\le 2m/E .            \tag{18}
$$
Here $|\mathbf i_h|$ is the total degree of the increments in block $h$ in the Taylor expansion. Each term in (17) needs at least $a_{h,i_*(h)}$ increments in this block to remove those linear factors. But $\sum_h t_h|\mathbf i_h|/A\le4m/E<3\nu/4$ in (18).

### 4.3. Nonvanishing and the count

Apply [EF Proposition 12.1, p. 552](https://annals.math.princeton.edu/wp-content/uploads/annals-v177-n2-p04-p.pdf#page=40) with $N=n+1$ and $\epsilon=1/E$. Pad all blocks with unused coordinates and their linear forms with zero coefficients. Their Euclidean heights are unchanged. Choose any basis of each padded hyperplane and its grid of size $NE$ as defined immediately before the proposition. The degree ratios exceed $2m^2 E$. By (9),
$$
          r_h\ln H_2(\ker F_{i_*(h)})\ge gA/(10n)
                      > n(3m^2E)^m\big(R+\ln H_2(\Phi)\big).
$$
The strict inequality follows by (10), (13) and $R\le D\le2m A 2^{-P/2}$. Indeed the right side divided by $A$ is at most $34 n^3 m (3m^2E)^m 2^{-P/2}$, while $1/E\le g/2^{12}$. These are the hypotheses (12.3)–(12.4) of EF. Their conclusion supplies a nonzero divided derivative satisfying (18) at a point of the product of the hyperplanes, contradicting §4.2.

Finally choose one witness per occupied index and split the indices into residue classes modulo $2+\lceil\log\Omega\rceil$. Within any class the successive $t$-ratios exceed $\Omega$. Thus at most $(m-1)(2+\lceil\log\Omega\rceil)\le P$ indices are occupied. This proves Theorem 1. $\square$

## 5. Periodic pieces on a positive trajectory

Here and below lengths on the odd clock refer to consecutive positive odd integers such that
$$
                     2^{e_i}X_{i+1}=3X_i+1,\qquad e_i\ge1 .
$$
The odd output makes this a full division by two. In the shortcut dynamics $T(2z)=z$, $T(2z+1)=3z+2$, the input parities of one letter are $10^{e_i-1}$. Thus one letter takes $e_i$ shortcut steps or $e_i+1$ steps under the usual map with odd branch $3z+1$. Set $\alpha=\log 3$, $\beta=\alpha-1$, so $0<\beta<0.585$ by $3^{200}<2^{317}$. In these applications logarithms of local absolute values are binary. The input $t$ of Theorem 1 is still $\ln Q$.

### 5.1. Sums before centering

Suppose the three rational bases in dimension $d$ have raw bounds $l_{iv}$ on $\log|L_{iv}(Z)|_v$ for an integral point $Z\ne0$. Write $P_{\rm raw}=\sum_{i,v}l_{iv}$. Let $B>0$ be an upper bound on the sum of the three ranges. Subtract each local mean $\bar l_v$ and divide by $B$, using $Q=2^B$. This gives
$$
             H_Q(Z)\le 2^{P_{\rm raw}/d}.                         \tag{19}
$$
Indeed each weighted maximum is at most $2^{\bar l_v}$ and the factors outside the three places are at most one. Suppose $P_{\rm raw}<0$. To exclude $Z\in T$ it suffices that on $T$, if it contains $Z$, one can select from each basis a basis by restriction with total raw bound at most $P_{\rm raw}$. This would give
$$
               w(T)\le(1-\dim T/d)P_{\rm raw}/B<0,
$$
whereas $w(T)\ge0$ by comparison with the zero subspace.

### 5.2. A uniform set of exceptional lengths

**Theorem 2.** Fix an integer $m\ge1$ and put
$$
    D=3m+2,\qquad
    C_m=4P(D,1/(256D))+4\ll m^5\log(2m),                         \tag{20}
$$
using (1). There is a set of at most $C_m$ indices $\lfloor\log b\rfloor$ that contains the indices of **all** lengths $b\ge1$ satisfying the following conditions.

* A positive segment of $b$ odd steps starts with $\log X_0\le b/64$.
* At most $m$ disjoint intervals $[a_i,f_i)\subseteq[0,b)$ cover at least $3b/4$ steps. On each the exponent word has period $n_i\ge1$, $f_i-a_i\ge n_i$ and $X_{a_i+n_i}\ne X_{a_i}$. Adjacency and a final partial copy are allowed.
* $b\ge 2^{12}(m+1)\sum_i n_i$.

**Proof.** We include the construction from [Periodic pieces, §§1.2–1.4](periodic-covers-and-order.md) to make explicit that its *raw* estimate works on every section. Only Theorem 1 is needed for the arithmetic step. Put $M_0=\log X_0$, $P_*=\sum n_i$ and $P_t=\sum_{j<t}e_j$, starting with $P_0=0$. Positivity and $3X+1\le4X$ give $P_t\le2t+M_0$ and $\log X_t\le M_0+t$. Retain the intervals for which $p_i=P_{a_i+n_i}-P_{a_i}\le16n_i$. Each discarded interval has length less than $n_i+(P_{f_i}-P_{a_i})/16$ by counting complete copies. Thus $U$, the number of steps outside retained intervals, satisfies
$$
                 U\le b/4+P_*+(2b+M_0)/16<0.38 b .
$$
At least one interval remains.

On a retained interval $[a,f)$ of period $n=n_i$ extend the word periodically and use
$$
  d_i=2^{p_i}-3^n,\qquad
  F_t=\frac{\sum_{j=0}^{n-1}3^{n-1-j}2^{e_t+\cdots+e_{t+j-1}}}{d_i}.
$$
These are the rational fixed points of the period maps at the different phases, so $2^{e_t}F_{t+1}=3F_t+1$. This follows by composing one step with the period map in the two cyclic orders. The numerator and denominator are coprime to 6 by reduction at the first and last summands and $p_i\ge1$. We have $\log|d_i|\le16n$ and $\log|F_t|\le17n$ since the first $j$ exponents sum to at most $p_i-(n-j)$ and the numerator is bounded by $2^{p_i}((3/2)^n-1)$.

Write $R_t=\alpha(b-t)$, $V_t=3^{b-t}2^{P_t}$ and $C_t=V_t X_t$. Use $C_t$ at times $0,b$ and the endpoints of all retained intervals, counting each time once. For each retained interval add a coordinate $Z_a=V_aF_a$ at its start. There are $2\le d\le D$ coordinates. On this interval
$$
            C_a-Z_a=C_f-V_f F_f\ne0                              \tag{21}
$$
by the affine recurrence and $X_{a+n}\ne X_a$. At a join always use the separate period data of the relevant interval. The following bounds are given before multiplying the entire point by $D_0=\prod_{\rm retained}|d_i|$.

* At infinity use $C_0$ and the $Z_a$. For $C_f$ with preceding chosen time $a$ use $C_f-C_a+Z_a$ on a retained interval and $C_f-C_a$ on a gap. The raw bound at time $t$ is $R_t+P_t+c_t$. Take cost $M_0$ at the initial $C_0$, $17n_i$ at both $Z_a$ and the end of the retained interval by (21), and $\beta(f-a)$ at the end of a gap. For the gap use
  $$
     0<(C_f-C_a)/V_f
       =\sum_{j=a}^{f-1}3^{f-1-j}2^{P_j-P_f}\le (3/2)^{f-a}-1.
  $$
* At 3 use coordinates with bounds $-R_t$.
* At 2 use coordinates with bounds $-P_t$, replacing $C_a$ at each retained start by $C_a-Z_a$ of bound $-P_f$ by (21).

These lists are bases. Multiplication by $D_0$ gives an integral point, with $\log D_0\le16P_*$ added to each real bound and no change at 2 or 3. The sum of the three ranges is less than $64b$. In the full space the raw total is
$$
 \begin{aligned}
 P_{\rm raw}
    &=\sum c_t+d\log D_0-\sum_{\rm retained}(P_f-P_a)\\
    &\le M_0+(34+16D)P_*+\beta U-(b-U)\\
    &\le b/64+70(m+1)P_*+1.585\cdot0.38b-b<-b/4 .
 \end{aligned}                                                     \tag{22}
$$
In the first sum each coordinate contributes its own cost.

On any rational subspace of dimension $d'$ through the point, select a coordinate basis at 3 greedily in order of increasing $P_t$. The same indices give a basis at infinity since extra terms have strictly smaller $P_t$. Their $R_t$ cancel. At 2 take a greedy basis in decreasing order of $w$, where $w=P_t$ raised to $P_f$ on each $C_a-Z_a$. Let $A_z$ be the span on this subspace of the coordinates with $P_t\le z$, and $B_z$ the span of the forms at 2 with $w>z$. They span the dual together, since at each unchanged time label $P_t>z$ all the original coordinates are recovered using the forms at 2 from that time. The sum of chosen $w$ minus the sum of chosen $P_t$ is
$$
      \int_0^\infty(\dim A_z+\dim B_z-d')\,dz
                  =\int_0^\infty\dim(A_z\cap B_z)\,dz.
$$
Indeed the greedy counts above $z$ are $\dim B_z$ and $d'-\dim A_z$. For $P_a\le z<P_f$ the intersection contains the nonzero restriction of $C_a-Z_a$ by (21). These intervals are disjoint, so the integral is at least $\sum_{\rm retained}(P_f-P_a)$. The other costs are nonnegative and the denominator adds $d'\log D_0\le d\log D_0$. Thus the selected sum is at most the first line of (22).

Apply §5.1 with $B=64b$. The forms have entries $0,\pm1$ and hence $H=1$. By (19)–(22) the point lies outside $T$ and has twisted height at most $Q^{-1/(256D)}$. Theorem 1, including the initial range, gives at most $2P(D,1/(256D))+1$ indices of $\ln Q=64b\ln 2$. Each covers at most two indices of $b$. This proves (20). $\square$

## 6. Prefixes, local minima and short lags at every length

For $R\ge4$ put
$$
             \mathcal L(R)=
        \frac{(\log R)^{6/5}}{(\log\log R)^{1/5}} .
$$

**Corollary 3.** Consider any positive trajectory of $N$ odd steps, with $H_0=\log X_0$. Use either of the following counts.

1. Let $s=\#\{0\le i<N:e_i>1\}$ and put $d=1$. Repetitions of states are allowed.
2. Take $1\le d<N$ and $s=\#\{0\le i<N-d:e_i\ne e_{i+d}\}$. Require $X_i\ne X_{i+d}$ for $0\le i<N-d$.

In both cases, with $R=N/(1+H_0+d)$, we have for every integer $m\ge1$
$$
    \log R\le 15+2\log(m+2)+C_{m+1}+\frac{11s}{m+1},
       \qquad s\gg\mathcal L(R)\quad (R\to\infty).                \tag{23}
$$
In the first case, given any second word of length $N$ with letters $f_i\ge1$, let $s_0$ count disagreements with it. After deleting those positions and any further set $J$ of indices,
$$
    \sum_{\substack{0\le i<N,\ e_i=f_i\\ i\notin J}}(e_i-1)
       \ \ge\ \#\{i<N:e_i=f_i>1,\ i\notin J\}
       \ \ge\ s-s_0-|J| .                                       \tag{24}
$$
Thus if $s_0+|J|=o(\mathcal L(N/(H_0+2)))$ the lower bound of order $\mathcal L(N/(H_0+2))$ persists. This includes two consecutive blocks with the first starting low. No hypothesis on the height at the join or on the largest deleted letters is needed.

**Proof.** Take powers $b=2^j$ in
$$
       2^{12}(m+2)^2(1+H_0+d)\le b\le N/4 .
$$
There are at least $\log R-15-2\log(m+2)$ such indices. The segment from $a=\lfloor b/1024\rfloor$ of length $b$ starts with $\log X_a\le H_0+a\le b/64$ and $a+b+d\le N$. Suppose it has at most $m$ counted positions. In case 1 take all maximal nonempty runs of ones within the segment. Each has period one and $X_{i+1}>X_i$ at its start. In case 2 take all maximal runs of agreements with the translate by $d$ of length at least $d$. They have period $d$ and satisfy the required nonreturn at their starts. In either case at most $m+1$ intervals leave out at most $m+(m+1)(d-1)<b/4$ positions. Their period sum is at most $(m+1)d$. Thus $j$ is one of the indices of Theorem 2 for $m+1$, uniformly even if the lag is chosen separately at each scale subject to these bounds.

At the remaining indices there are at least $m+1$ counted positions in each segment. The segments within each residue class of $j$ modulo 11 are disjoint since the next start is at least $2b$. For either fixed count $s$ this proves the first inequality in (23). Put $K=s+1$ and take $m=\max(1,\lceil (K/\log(2K))^{1/6}\rceil)$. Then
$$
                  \log R\ll K^{5/6}(\log(2K))^{1/6}.
$$
If $K\ge(\log R)^2$ the second claim in (23) follows directly. Otherwise use $\log(2K)\ll\log\log R$ and raise the inequality to power $6/5$. Finally (24) counts the support after at most $s_0+|J|$ removals. $\square$

### 6.1. Cycles

Let $q>1$ be the least odd period, so the $q$ odd inputs are distinct. For the cycle applications we use the [two-logarithm estimate](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/approximations.md) of the project. With $p=\sum_{i=0}^{q-1}e_i\le2q$ and $X_0$ the least odd input it gives
$$
    (16p^{15})^{-1}\le p\ln2-q\ln3
          =\sum_{i=0}^{q-1}\ln(1+1/(3X_i))\le q/(3X_0),
            \qquad H_0\le18+16\log q.                            \tag{25}
$$
The upper bound on $p$ follows by multiplying $3X_i+1\le4X_i$ around the cycle. No nontrivial cycle contains 1. A letter 1 strictly increases the odd state and a larger letter strictly decreases it. In the shortcut word each run of ones ends at a letter $e_i>1$ and gives one local minimum. Thus the number of local minima on the shortcut clock and the number of exponents greater than one coincide. The number of local minima **on the odd clock alone** counts runs of descending odd steps instead and need not be the same.

Write $s(h)=\#\{i\bmod q:e_i\ne e_{i+h}\}$ and $d=\min(h,q-h)$ for $0<h<q$. Applying (23) to $N=q$ yields
$$
 \begin{aligned}
   \#\{i\bmod q:e_i>1\}&\gg\mathcal L(q) &&(q\to\infty),\\
                 s(h)&\gg\mathcal L(q/d) &&(q/d\to\infty).
 \end{aligned}                                                     \tag{26}
$$
Indeed the noncyclic count in case 2 is at most $s(d)=s(h)$. For $d\ge1+H_0$ use $R\ge q/(2d)$, and otherwise use $R\ge q/(2+2H_0)$ and (25). The bound on the lag is silent at a half-turn. These estimates improve the powers $9/8,1/8$ in [First-visit prefixes, §§2–3](https://github.com/ViktorBystrov72/math/blob/4171036ceed9baf9cfbd769f0eb32090562acf6e/results/collatz-3x-plus-1/polynomial-time-and-prefix.md) to $6/5,1/5$. No period index is omitted in (26).

### 6.2. Other consequences of the interval count

For clarity, the identical substitution of (1) into the cited *First-visit prefixes* gives additional statements with its hypotheses unchanged. At $Q=2^{cT}$ with fixed $c\ge2$, integer $T\ge1$ and $H=1$, the scale count including the initial range is at most $4P(n,\lambda)+4$ for $\lfloor\log T\rfloor$. In §2.1 of that proof the survivor dimension lies between 2 and $m$ and the centered exponent is $\varepsilon/(64m)$. The forms are coordinates and their sum, and all nonempty vanishing subsums have already been removed. Hence in its (6) one may take
$$
          D_m=4P(m,\varepsilon/(64m))+4\ll_A m^5\log(2m).
$$
For $K$ translated blocks with tails as defined there, the right side of its (6) now has order at most $O_A(\log(2m)+K/m+m^5\log(2m))$. As in (23) this gives $\log(1+t/(H(x)+W))\ll_A K^{5/6}(\log(2K))^{1/6}$, with its shortcut length $t$ and initial parameters $H(x),W$. This does not require the odd clock.

In its Proposition 1, the same reasoning at $\lambda=1/(64s)$ gives $O(s^5\log(2s))$ exceptional budget indices. Therefore the exponent $1/8$ in its first-visit precision bound (2) can be replaced by $1/5$. In detail, take $s(j)$ to be the integer part of $(j/(\log(j+2)\log\log(j+4)))^{1/5}$ at large index $j$. Through index $J$ a single application with $s(J)$ covers failures at all earlier values by monotonicity of the threshold, apart from $O(1+\log s(J))$ small indices. This costs $O(J/\log\log J)$ indices. The cited conversion to input precision is unchanged and still has an exceptional set.

## References and scope

The published inputs on rational subspaces and nonvanishing are J.-H. Evertse and R. G. Ferretti, [*A further improvement of the Quantitative Subspace Theorem*](https://doi.org/10.4007/annals.2013.177.2.4), Annals of Mathematics **177** (2013), 513–590, (2.21), Proposition 12.1, Lemma 15.3 and Proposition 17.5. The proof here and the related project applications are research arguments. Theorem 1 gives a count of indices, without an upper bound on the greatest one. The simultaneous use of many disjoint windows is what gives (23) and (26) at every length. These results do not exclude cycles with many changes.

