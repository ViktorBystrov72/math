# Fractional moments at the first entrance of a positive Syracuse orbit

21 December 2026 · Research manuscript

We calculate the critical fractional power of the tilted reciprocal moment of [Weaver, paper 176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1). At the quadratic tilt the critical power is about $0.48269222$. The sum at that power has a finite limit determined by the escaping positive integers grouped by equality at a common odd depth. At every smaller positive power the sum grows exponentially, even if every positive orbit reaches $1$.

The argument uses an exact formula for the mass entering the first interval of representatives. It gives the order-$p$ Rényi dimensions of the tilted ternary laws for $0<p<1$. A moving boundary for the maximum of a centered walk gives summability at the critical power for the quadratic tilt. A different choice of weights and two observation depths isolates the periodic classes without assuming that all positive orbits repeat.

The paper leaves both existence questions open. In particular, no estimate below proves that the quadratic moment tends to zero or excludes a nontrivial cycle.

## 1. Statements and notation

Use the ordinary positive map $C(x)=x/2$ on even inputs and $C(x)=3x+1$ on odd inputs. Write
$$
 T(2x)=x,\qquad T(2x+1)=3x+2,\qquad
 Sx=\operatorname{oddpart}(3x+1)\quad (x\in\mathcal O),
$$
where $\mathcal O$ consists of the positive odd integers. Put
$$
 J_i(x)=\sum_{j=0}^{i-1}(T^jx\bmod 2),\qquad
 D_n(x)=\sum_{j=0}^{n-1}v_2(3S^jx+1).
$$
For odd $x$, $S^n x=T^{D_n(x)}x=C^{n+D_n(x)}x$. An initial even input reaches an odd one by finitely many halvings. Between successive odd states all intermediate values are at least the next odd value. A repeated state forces eventual periodicity, and an infinite path without repetitions eventually leaves every finite set. Thus escape to infinity agrees for the three maps. Every cycle contains an odd state and the intervening steps are forced. The fixed point $1$ of $S$ gives $1,4,2$ for $C$.

All logarithms are binary unless written $\ln$. Define
$$
 \gamma=\log 3,\quad H(r)=-r\log r-(1-r)\log(1-r),\quad
 H(\theta)=\gamma\theta,\qquad 0<\theta<1.
$$
Use $0\log 0=0$. The derivative of $H(r)/r$ is $\log(1-r)/r^2$, so the root is unique. Write
$$
 \sigma=\gamma\theta,\quad d=\log\frac{\theta}{1-\theta},\quad
 s_*=-\log(1-\theta)=\theta(\gamma+d),\qquad
 \lambda_*=\frac{\sigma}{s_*}=\frac{\gamma}{\gamma+d}.
$$
We have $\tfrac12<\theta<11/18$ by $18^{18}<11^{11}7^7 3^{11}$. Thus $\sigma=H(\theta)<1$ and $\lambda_*>7/10$ by $3^3 7^7>11^7$. Approximate values are $\theta=0.60909\ldots$, $s_*=1.35509\ldots$ and $\lambda_*=0.71241\ldots$. The threshold in the **letter law** is the entropy threshold of [Leen, Theorem C](https://doi.org/10.5281/zenodo.23268832) and [Weaver, 135 v1, Theorem 1](https://rstation.ai/problems/collatz/papers/135/v1).

For $s>1$ set
$$
 g(s)=\log(2^s-1),\qquad q_s=2^{-s},\qquad r_s=1-q_s,\qquad
 c_s=\frac{3^s}{2^s-1}.
$$
Take independent positive letters $a_i$ with probabilities
$$
 p_s(a)=r_s q_s^{a-1}=(2^s-1)2^{-sa},\qquad
 L_j=a_1+\cdots+a_j.
$$
Define a ternary residue and its law by
$$
 Y_n=\sum_{j=1}^n3^{j-1}2^{-L_j}\pmod{3^n},\qquad
 \mu_{s,n}=\operatorname{Law}(Y_n).
$$
We evaluate functions of a residue at any integer lift. Let $U_n$ be its least positive odd representative, in
$\mathcal O_n=\{1,3,\ldots,2\cdot3^n-1\}$. At depth zero take the single residue with probability one and $U_0=1$. Define
$$
 a_{s,n}(z)=c_s^n\frac{\mu_{s,n}(z)}{z^s}
 \quad(z\in\mathcal O_n),\qquad
 A_{s,n}(p)=\sum_z a_{s,n}(z)^p,\qquad R_{s,n}=A_{s,n}(1).       \tag{1}
$$
Extend $a_{s,n}$ by zero elsewhere. At $s=2$ the letter probabilities are $3\cdot4^{-a}$, $r_2=3/4$ and $c_2=3$, giving $R_{2,n}=3^n\mathbb E_2 U_n^{-2}$. The normalization $(1-q_s)^{-n}$ in [354 v1](https://rstation.ai/problems/collatz/papers/354/v1) gives $2^n$ at $q_s=1/2$ and $(4/3)^n$ at $q_s=1/4$. The latter differs exponentially from $3^n$.

For $x\in\mathcal O$ put
$$
 c(x)=\frac{3x}{3x+1},\qquad
 w_n(x)=\frac{3^n2^{-D_n(x)}}{S^n x}
       =x^{-1}\prod_{i<n}c(S^i x),\qquad
 e(x)=\min\{n\ge0:S^n x<2\cdot3^n\}.
$$
We call $e(x)$ the entrance time. Put
$$
 b_{s,n}(z)=\sum_{\substack{e(x)=n\\S^nx=z}} w_n(x)^s,\qquad
 B_{s,n}(p)=\sum_z b_{s,n}(z)^p.                                  \tag{2}
$$
For an escaping odd $x$, write $\Phi(x)=1/\lim_n w_n(x)$, finite by §2. Two starts are equivalent, $x\sim y$, if $S^j x=S^j y$ at **the same** depth $j$ for some $j\ge0$. Denote the set of escaping odd starts by $\mathcal O_{\rm esc}$ and set
$$
 Q_s(p)=\sum_{B\in\mathcal O_{\rm esc}/\sim}
             \left(\sum_{x\in B}\Phi(x)^{-s}\right)^p.
$$
For $0<p<1$ let
$$
 W_{s,n}=3^n\mu_{s,n},\qquad
 I_{s,n}(p)=3^{-n}\sum_{z\in\mathcal O_n}W_{s,n}(z)^p,\qquad
 I_s(p)=\lim_n I_{s,n}(p).
$$
The limit exists by consistency and concavity. It is the Haar integral of the $p$-th power of the density of the absolutely continuous part of the infinite law (§5). We need no regularity assumption on this law.

**Theorem 1 (positive endpoints).** The threshold for boundedness of $A_{s,n}(p)$ over all depths is
$$
 p_c(s)=
 \begin{cases}
 \gamma/(\gamma+g(s)),&1<s\le s_*,\\
 \sigma/s,&s\ge s_* .
 \end{cases}                                                     \tag{3}
$$
The two expressions agree since $g(s_*)=d$. For $p>p_c$ the limit is $Q_s(p)<\infty$. At $p=p_c$ it is
$$
 \lim_n A_{s,n}(p)=
 \begin{cases}
 Q_s(p)+\dfrac{2^{-sp}}{1-sp} I_s(p),&1<s<s_*,\\[4pt]
 Q_s(p),&s\ge s_* .
 \end{cases}                                                     \tag{4}
$$
In particular $Q_s(p_c)<\infty$. For $0<p\le p_c$,
$$
 \lim_n \frac1n\log A_{s,n}(p)=\gamma(1-p/p_c).                     \tag{5}
$$
At $s=2$ the right side is $\gamma-2p/\theta$. Hence every $p\ge\sigma/2$ detects escape by a positive limit, while the critical log rate in (5) is always zero. For $p=1$ the limit already appears in [176 v1, Theorem 3, (23)](https://rstation.ai/problems/collatz/papers/176/v1) for all $s>1$. For $sp>1$ one can truncate the sum over starts using $\sum x^{-sp}<\infty$ when $p\le1$. At $s=2,p=\sigma/2$ this series diverges. Grouping the weights **before** taking the power matters there.

**Theorem 2 (entrances and residue moments).** For $s>1$ and $0<p\le1$,
$$
 \begin{aligned}
 \lim_n \frac1n\log B_{s,n}(p)
 &=\lim_n\frac1n\log\left(2^{-npg(s)}\sum_z\mu_{s,n}(z)^p\right)=\Psi_s(p),\\
 \Psi_s(p)&=
 \begin{cases}
 (1-p)\gamma-pg(s),&s\le s_*,\\
 \gamma-sp/\theta,&s\ge s_*,\ sp\le s_*,\\
 -g(sp),&s\ge s_*,\ sp\ge s_* .
 \end{cases}
 \end{aligned}                                                    \tag{6}
$$
The sum of residue powers uses one complete set of residues. In particular the Rényi dimension of order $0<p<1$, defined by the limit of $\log\sum\mu_{s,n}^p$ divided by $(1-p)n\gamma$, equals $(\Psi_s(p)+pg(s))/((1-p)\gamma)$.

At $p=p_c$, for $s>s_*$,
$$
 B_{s,n}(p_c)\ll_s(1+n)^{-3\lambda_*/2},\qquad
 \sum_{n\ge0}B_{s,n}(p_c)<\infty.                                 \tag{7}
$$
At $s=s_*$ we prove $B_{s,n}(p_c)\ll(1+n)^{-p_c/2}$, which does not imply summability. When $1<s<s_*$ and $I_s(p_c)>0$, the entrance series diverges. Section 6 gives a depth truncation which removes the extra term in (4). Section 7 isolates nontrivial cycles and records what exponential decay would imply. Section 8 gives an optimal power for retaining a bounded number of individual endpoints at arbitrary depth.

## 2. Integer inversion and the entrance formula

Given an odd positive endpoint $z$ and a word with $Y_n\equiv z\bmod 3^n$, the integer $(2^{a_1}z-1)/3$ is positive and odd. It has the residue of the remaining word modulo $3^{n-1}$. Its next odd state is exactly $z$ because $z$ is odd. Repetition gives one positive odd start $x$ with $S^nx=z$ and $D_n(x)=L_n$. Conversely, read the forward gaps of such a start in reverse order. Consequently at **every** positive odd integer $z$, also outside $\mathcal O_n$,
$$
 c_s^n\frac{\mu_{s,n}(z)}{z^s}
       =\sum_{S^nx=z}w_n(x)^s.                                    \tag{8}
$$
Indeed $c_s^n\prod_i p_s(a_i)=(3^n 2^{-L_n})^s$. The product formula for $w_n$ telescopes. Summing over the excluded periods $z=z_0+2l3^n$ for $l\ge1$ costs at most $2^{-s}\zeta(s)2^{-ng(s)}$ in the first power. This is the positive-integer identity used in [9 v2, Proposition 11](https://rstation.ai/problems/collatz/papers/9/v2) and [176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1).

For every integer $m\ge1$,
$$
 T^ix<3^{J_i(x)}m\quad\Longleftrightarrow\quad x<2^im .             \tag{9}
$$
For one step on an odd input $x<2m$ means $x\le2m-1$, which is equivalent to $(3x+1)/2<3m$. The even step is immediate. Iterating gives (9). If $2^k\le x<2^{k+1}$, then
$$
 3^{J_k(x)}\le T^kx<2\cdot3^{J_k(x)}.
$$
At $i=D_n(x)$ the odd count is $n$. By (9) the endpoint is in $\mathcal O_n$ exactly when $D_n(x)\ge k$. This is equivalent to $J_k(x)\le n$, since the input at $D_n(x)$ is odd and the count increases at the next step. We obtain
$$
 e(x)=J_k(x),\qquad S^{e(x)}x=\operatorname{oddpart}(T^kx).        \tag{10}
$$
After entrance, membership persists. For a mass vector $v$ put $(S_*v)(z)=\sum_{Sy=z}v(y)$. Then
$$
 a_{s,0}=b_{s,0}=\delta_1,\qquad
 a_{s,n+1}=b_{s,n+1}+S_*(c^s a_{s,n}),\qquad
 B_{s,n}(p)\le A_{s,n}(p)\le\sum_{l=0}^n B_{s,l}(p)
 \quad(0<p\le1).                                                 \tag{11}
$$
The last inequality uses subadditivity of the power.

**Exact entrance formula.** For each $z\in\mathcal O_n$ take the unique nonnegative integer $q$ such that $y=2^qz\in[3^n,2\cdot3^n)$. The map $z\mapsto y$ is a bijection, with inverse taking the odd part. We have
$$
 \boxed{\displaystyle
 b_{s,n}(z)=\frac{c_s^n}{y^s}\,\mu_{s,n}(y)
          =(y/3^n)^{-s}P_{s,n}(y),\qquad
 P_{s,n}=2^{-ng(s)}\mu_{s,n}.}                                    \tag{12}
$$
At $n=0$ this says $b_{s,0}(1)=1$ by the empty word. For $n\ge1$, a word in (8) gives a first entrance precisely when its predecessor $(2^{a_1}z-1)/3$ is at least $2\cdot3^{n-1}$. If $a_1\le q$ this fails. If $a_1>q$ and $y>3^n$, then $2^{a_1}z-1\ge2y-1>2\cdot3^n$. The boundary $y=3^n$ deserves separate treatment since $2^{q+1}z-1<2\cdot3^n$. Both $z$ and $y$ are divisible by $3$, so no first inverse congruence $2^{a_1}z\equiv1\bmod3$ is possible. Both masses vanish. Elsewhere replacing $a_1$ by $a_1-q$ gives a bijection with the words coding $y$, since $2^{a_1-q}y=2^{a_1}z$. The ratio $2^{-sq}$ of word probabilities changes $z^{-s}$ into $y^{-s}$. This proves (12) even when $y$ is even. In particular
$$
 2^{-sp}\sum_y P_{s,n}(y)^p\ \le\ B_{s,n}(p)\ \le\
 \sum_y P_{s,n}(y)^p,\qquad p>0.                                  \tag{13}
$$
The arithmetic behind (9), (10), the boundary and the gap shift is checked separately in [Entrance.lean](Entrance.lean).

Entrance, coincidence of residues and equality of integers are three different tests. For instance $S(113)=85$ agrees with $S(1)=1$ modulo $3$ and their first integer meeting is at depth two. Also $17\mapsto13\mapsto5\mapsto1$ has entrance time two and first meeting with the orbit of $1$ at depth three.

**Uniform simple-segment bound.** We include a short version of a packing argument of [Valbuena](https://doi.org/10.5281/zenodo.23025885) and [176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1). A binary parity word of length $k$ for $T$ determines one class modulo $2^k$. Indeed adding $2^i$ preserves the first $i$ decisions and changes $T^i x$ by the odd number $3^{J_i(x)}$. Induction gives the bijection. Fix $1/2<r<1/\gamma$ and let $k=\lfloor\log X\rfloor$, $X\ge2$. Among positive integers at most $X$, at most $O(X^{H(r)})$ have $J_k>rk$ by the binomial tail bound $\sum_{j>rk}\binom{k}{j}\le2^{kH(r)}$. This bound follows by giving a one probability $r$. For the remaining starts, (9) gives $S^{J_k}x=\operatorname{oddpart}(T^kx)\le2X^{\gamma r}$ on odd inputs. On a segment of distinct consecutive odd states, each pair $(J_k,S^{J_k}x)$ occurs at most once, apart from the last $k$ positions. The number of states at most $X$ on the segment is at most $O(X^{H(r)}+(1+k)X^{\gamma r}+k)$. Summing reciprocals over dyadic intervals bounds their total absolutely. The product for $w_n$ now gives an absolute $P<\infty$ such that
$$
 (Px)^{-1}\le w_n(x)\le x^{-1}
 \quad\text{if } x,Sx,\ldots,S^{n-1}x\text{ are distinct}.          \tag{14}
$$
For escape the bound holds at all lengths. On an eventually periodic path the product tends to zero since a lap multiplies it by a fixed number below one.

## 3. Both log rates, including a lower bound at the threshold

### 3.1. The variational upper bound

Write $P_{s,n}(z)=\sum_{w\mapsto z}2^{-sL_n(w)}$. Among words with $L_n=k$ there are $\binom{k-1}{n-1}\le\binom{k}{n}$ possibilities and at most $3^n$ images. For $0<p\le1$ the sum of the powers of $N$ nonnegative numbers with total $M$ is at most $N^{1-p}M^p$. Applying this and subadditivity over $k$ gives
$$
 \sum_z P_{s,n}(z)^p
 \le\sum_{k\ge n}2^{-spk}\binom{k}{n}^p
                    \min\left(3^n,\binom{k}{n}\right)^{1-p}.       \tag{15}
$$
For $k>Cn$ the bound $\binom{k}{n}\le2^{kH(n/k)}$ makes the tail arbitrarily small on the exponential scale by increasing $C$. The remaining sum has $O_C(n)$ terms. Thus the upper log rate is bounded by
$$
 \max_{0<r\le1}
 \left((1-p)\min(\gamma,H(r)/r)+p(H(r)-s)/r\right).               \tag{16}
$$
For $r\le\theta$ the variable part is $p(H(r)-s)/r$. For $r\ge\theta$ the whole expression is $(H(r)-sp)/r$. The derivative of $(H(r)-u)/r$ is $(u+\log(1-r))/r^2$, and the unrestricted maximum is $-g(u)$ at $r_u=1-2^{-u}$. The maximizers of (16) in the three lines of (6) are $r_s,\theta,r_{sp}$ respectively. All are strictly above $1/2$.

### 3.2. A finite entropy estimate

We use the entropy argument of [Leen, Theorem C, section on entropy dimension](https://doi.org/10.5281/zenodo.23268832). We give details including a quantitative remainder for the range needed here. Fix $1/2<r<1$. Sample independent letters with law $r(1-r)^{a-1}$. Write
$$
 \eta=H(r)/r,\quad \omega=\min(\eta,\gamma),\quad
 H_m=\operatorname{Ent}(Y_m),\quad \delta_m=m\omega-H_m
$$
in bits. We claim
$$
 0\le\delta_m\ll_r m\,\frac{\log\log(m+4)}{\log(m+2)}.             \tag{17}
$$
Given the first gap, the residue is an injective image of the remaining residue at depth $m-1$. Thus $H_m-H_{m-1}$ is the mutual information of the first gap with $Y_m$. This information cannot decrease when a digit is added. It is at most $\eta$ by the entropy of a letter and at most $\gamma$ by the entropy of the new digit. Hence $d_m=\delta_m-\delta_{m-1}$ is nonnegative and nonincreasing, with $\delta_0=0$.

For probability vectors $a,b$ on $\mathbb Z/3$ put $t(a)=1-\sum_i a_i^2$. There are absolute positive constants with
$$
 \operatorname{Ent}(a*b)-\operatorname{Ent}(b)
       \ge c\,t(a)(\gamma-\operatorname{Ent}(b)),\qquad
 \operatorname{Ent}(a)\le C\,t(a)\ln(e/t(a)).                     \tag{18}
$$
Use the continuous extension at zero. The Hessian of $\sum x_i\ln x_i$ is at least the identity in the interior of the simplex. Averaging shifts of $b$ with law $a$ gains at least one quarter of the mean squared distance between two independent shifts, in natural entropy units. Distinct shifts have squared distance $3\|b-(1/3,1/3,1/3)\|_2^2$, at least the natural entropy deficit by $\ln u\le u-1$, and occur with probability $t(a)$. Continuity includes the boundary. For the second inequality isolate the largest atom $1-e_0$. Then $e_0\le t(a)$ and the entropy is at most $H(e_0)+e_0$.

Let $W$ be the first $m$ letters, $L=L_m$, and let $Y$ be the associated rational sum before reduction. Given $L=l\le2m$, the residue $Y\bmod3^{2m}$ determines $W$. Indeed
$$
 0<2^lY=\sum_{i\le m}3^{i-1}2^{l-L_i}
      <3^m 2^{l-m}<3^{2m}.
$$
Here we used $L_i\ge i$. The smallest remaining exponent of $2$ is the valuation of the remaining sum. Subtract the terms from $i=m$ back to $1$ to recover every $l-L_i$. Knowing $l$ recovers all gaps.

The entropy of $L$ is $O_r(\log(m+1))$ by comparison with the geometric law of mean $m/r$ using nonnegativity of relative entropy. Since $1/r<2$ and the moment generating function exists near zero, $\Pr(L>2m)\ll_r e^{-c_r m}$ by exponential Markov. On this tail the mean information lost by reduction given $L$ is at most $\mathbb E[L\mathbf1_{L>2m}]=o(1)$, using $\mathbb E L^2=O_r(m^2)$ and at most $2^l$ words of length sum $l$. Thus, given $L$ and the first $m$ digits, the next $m$ digits of $Y$ have conditional entropy at least
$$
 m(\eta-\omega)+\delta_m-O_r(\log(m+1)).
$$

The residue at depth $2m$ is $Y+3^m 2^{-L}Y'_m$ with an independent copy $Y'_m$. In computing the entropy of the digit at position $m+j$, counting from one, reveal $L$ and all lower digits of both summands. This only reduces the conditional entropy since it determines all lower digits of the sum. The carry is known. Let $a_j,b_j$ be the resulting conditional distributions of the two digits. The digit of the sum has their convolution up to a shift. Given $L$, the random vectors $a_j,b_j$ are independent, and the mean entropy deficit of $b_j$ at any given $L$ is $\gamma-\omega+d_j\ge d_m$ since multiplication by $2^{-L}$ permutes residues at each precision. The first $m$ digits of the sum have entropy $H_m$. Summing (18) over the other digits gives
$$
 2\delta_m-\delta_{2m}=H_{2m}-2H_m
       \ge c\,d_m\sum_{j=1}^m\mathbb E\,t(a_j).
$$
Suppose $D=\delta_m/m\ge m^{-1/4}$ with $m$ large. Then $\sum_j\mathbb E\operatorname{Ent}(a_j)\ge mD/2$. The function $u\ln(e/u)$ is concave and increasing on $[0,1]$. Applying (18) and substituting a sufficiently small constant times $D/\ln(8/D)$ gives $\sum_j\mathbb E t(a_j)\gg mD/\ln(8/D)$. If $D'=\delta_{2m}/(2m)\ge3D/4$, monotonicity gives $d_m\ge(\delta_{2m}-\delta_m)/m\ge D/2$. Hence $D-D'\gg D^2/\ln(8/D)$. The same inequality holds directly when $D'<3D/4$.

On doubling $m$, the function $\ln(8/D)/D$ therefore increases by at least a positive constant while $D\ge m^{-1/4}$. When $D<m^{-1/4}$ its value already exceeds $m^{1/4}$ and cannot decrease. Induction at powers of two gives $\ln(8/D)/D\gg_r\ln(m+2)$. Inversion and monotonicity of $\delta_m/m$ give (17), including intermediate $m$. The case $D=0$ is immediate.

### 3.3. Lower bound

For any $r$ as in §3.2, apply Jensen's inequality to the logarithm of the sum defining $P_{s,n}(y)$ using the conditional probabilities of words under $r$ given $Y_n=y$. Then apply it to the sum over $y$ using the probabilities of $Y_n$ under $r$. All entropies are finite and $\mathbb E L_n=n/r$. This gives
$$
 \begin{aligned}
 \log\sum_y P_{s,n}(y)^p
 &\ge H_n+p\big(\operatorname{Ent}(W\mid Y_n)-sn/r\big)\\
 &=(1-p)H_n+pn(\eta-s/r).
 \end{aligned}
$$
Take the maximizing $r$ in (16). By (13) and (17),
$$
 \log B_{s,n}(p)
 \ge n\Psi_s(p)-(1-p)\delta_n-sp.                                  \tag{19}
$$
Together with (15) this proves (6). Whenever $0<p<p_c$, $\Psi_s(p)=\gamma(1-p/p_c)>0$ and (11) gives (5) by summing a geometric majorant of arbitrarily slightly larger rate. At $p=p_c$ the same lower bound gives a nonnegative lower log rate. The upper log rate is at most zero by (11) and (6). This argument at the boundary requires no positive contribution from an escaping orbit.

## 4. A depth estimate for a single entrance time

For $0\le l\le n$ let $B_{s,l\to n}(p)$ be the sum of the $p$-th powers after transporting $b_{s,l}$ by $S^{n-l}$. We can keep the masses unchanged, or allow arbitrary factors in $[0,1]$ on the edges. Set $m=\min(l,n-l)$.

**Proposition 3.** For $0<p<1$ we have the following bounds, with some $\varepsilon=\varepsilon_{s,p}>0$.
$$
 \begin{array}{ll}
 B_{s,l\to n}(p)\ll_{s,p} 2^{((1-p)\gamma-pg(s))l-\varepsilon m}
       & (s>1),\\[2pt]
 B_{s,l\to n}(p)\ll_{s,p} 2^{(\gamma-sp/\theta)l-\varepsilon m}
       \begin{cases}
       (1+l)^{-p/2},&s=s_*,\\
       (1+l)^{-3sp/(2s_*)},&s>s_*
       \end{cases}
       & (s\ge s_*,\ sp<s_*).
 \end{array}                                                       \tag{20}
$$
The second bound gives (7) at $n=l$ and $p=p_c$ for $s>s_*$. At $s=s_*$ it also gives $I_{s_*,n}(p)\ll_p(1+n)^{-p/2}$ for $0<p<1$ by (13).

**Support after transport.** From all the odd states below $2\cdot3^l$, the number of distinct values after $n-l$ odd steps is at most $C3^l2^{-c m}$ for some absolute $c>0$. Indeed, use $T$ for $m$ steps and choose $1/2<r<1/\gamma$. The number with $J_m>rm$ is $O(3^l2^{-(1-H(r))m})$ by parity classes, since $2^m\le3^l$. Otherwise (9) gives $T^m x<3^{rm}\lceil 2\cdot3^l/2^m\rceil\le3\cdot3^l2^{-(1-\gamma r)m}$. The pair $(T^m x,J_m(x))$ determines the eventual endpoint by taking the odd part and the remaining $n-l-J_m(x)$ odd steps. The factor $1+m$ in the count of pairs is absorbed by decreasing $c$. The mass of $b_{s,l}$ is at most $2^{-lg(s)}$ by (13). Concavity now proves the first line of (20).

**A centered walk.** Use independent letters with the critical law $p_{s_*}$, with probability denoted by $\Pr_*$. Write
$$
 X_i=(\gamma+d)i-s_*L_i=\log(3^i\Pr_*(a_1,\ldots,a_i)).
$$
The increments have mean zero because $\gamma+d=s_*/\theta$. For any constant $D\ge0$, either choice of sign and $b\ge0$ we have
$$
 \Pr_*(\pm X_i\le b+D\log(1+i)\text{ for }i\le l)
              \ll_D (1+b)(1+l)^{-1/2}.                            \tag{21}
$$
Here and below a restriction up to time zero costs nothing. The characteristic function of one gap has modulus
$(1+2(1-\theta)(1-\cos u)/\theta^2)^{-1/2}\le e^{-c u^2}$ on $[-\pi,\pi]$. Integrating its $l$-th power bounds the largest atom of the sum by $O((1+l)^{-1/2})$. Thus an interval of length $H$ has probability $O((1+H)(1+l)^{-1/2})$ for $X_l$.

Let $u_i$ be the survival probability on the left of (21) through time $i$. Stop $b+D\log(1+i)\mp X_i$ on first going below zero or at $l$. The conditional expected overshoot on crossing is uniformly bounded. In one direction the crossing increment is bounded, and in the other the geometric tail is memoryless beyond a given integer. The centered increments have expectation zero even after multiplication by the indicator of reaching the step, known before that step. Hence the expected terminal height times the survival indicator is at most $b+C+C_D\sum_{i\le l}u_{i-1}/i$. Split at height $\delta\sqrt l$. Markov's inequality for the high part and the local estimate on the last half for the low part give
$$
 u_l\le\frac{b+C+C_D\sum_{i=1}^l u_{i-1}/i}{\delta\sqrt l}
       +C(\delta+l^{-1/2})u_{\lfloor l/2\rfloor}.
$$
Take $\delta$ small, then $l$ sufficiently large. For $Q_l=\max_{i\le l}\sqrt{1+i}\,u_i$ the last term after scaling contributes at most $Q_l/2$. Absorbing it and the initial range gives $Q_l\le C'_D(1+b)+C'_D\sum_{i=1}^l Q_{i-1}i^{-3/2}$. Induction gives $Q_l\le C'_D(1+b)\prod_{i=1}^l(1+C'_D i^{-3/2})$, proving (21).

**Layers of a moving maximum.** The starting point for the following cover is the critical first-crossing argument of [135 v1, §3](https://rstation.ai/problems/collatz/papers/135/v1). Put $v=s/s_*\ge1$. For $v>1$ use
$$
 f_i=\tfrac32\log\frac{l+1}{l-i+1},\qquad M_i=X_i+f_i
              \quad (0\le i\le l).
$$
For $v=1$ take $f_i=0$, $M_i=X_i$. In either case $0\le f_i-f_{i-r}\le\tfrac32\log(1+r)$. Split words into layers
$$
 \mathcal W_j=\{j\le\max_{0\le i\le l}M_i<j+1\},\qquad j=0,1,\ldots .
$$
The proportion of ternary residues hit by the words of a layer is at most
$$
 C(1+j)2^{-j}.                                                     \tag{22}
$$
This is clear for $j=0$. For $j>0$ take the first time $\tau$ with $M_i\ge j$. On $\tau=i$ we have $j\le M_i\le j+C$ by the upper bound on the increments. The probability of $\tau=i$ is at most $C(1+j)(1+i)^{-3/2}$. On the first third use $X_r<j$ and (21), and on the last third use $X_{i-r}-X_i\le f_i-f_{i-r}\le\tfrac32\log(1+r)$ and (21) for the reverse increments with changed sign. These two parts are independent. Given both, the middle third must hit an interval of bounded length. Increase constants for $i<3$. Each first-crossing prefix of length $i$ specifies a ternary cylinder of measure
$3^{-i}\le2^{-j+f_i}\Pr_*(a_1,\ldots,a_i)$. The union of these cylinders through time $l$ has measure at most
$$
 C(1+j)2^{-j}\sum_{i=1}^l (1+i)^{-3/2}
              \left(\frac{l+1}{l-i+1}\right)^{3/2}
 \ll (1+j)2^{-j}
$$
by splitting at $l/2$. No disjointness of residue cylinders is assumed.

At length $l$, $2^{-sL_l}=2^{-sl/\theta}2^{vX_l}$. By (12) the mass of a layer at its entrance is at most
$$
 2^{(\gamma-s/\theta)l}\,
       \mathbb E_*[2^{(v-1)X_l}\mathbf1_{\mathcal W_j}].
$$
At $v=1$ the expectation is at most $C(1+j)(1+l)^{-1/2}$ by (21). For $v>1$ split further by $M_l\in[j-r,j-r+1)$ with integer $r\ge0$. On the first third $X_i<j+1$ and on the last third $X_{l-i}-X_l\le1+r+\tfrac32\log(1+i)$. The same three-part estimate gives probability at most $C(1+j)(1+r)(1+l)^{-3/2}$. Since $X_l<j+1-r-\tfrac32\log(1+l)$, summing over $r$ gives
$$
 \mathbb E_*[2^{(v-1)X_l}\mathbf1_{\mathcal W_j}]
 \ll_s (1+j)2^{(v-1)j}(1+l)^{-3v/2}.                              \tag{23}
$$

By (12), (22) and the support estimate, the transported layer has at most
$C3^l\min((1+j)2^{-j},2^{-cm})$ endpoints. Bound the minimum by the geometric mean with weights $1-\xi,\xi$. The sum of powers on the layer is bounded by the $p$-th power of its mass times the $(1-p)$-th power of this count. After factoring out $2^{(\gamma-sp/\theta)l-c\xi(1-p)m}$ and the power of $1+l$ in (20), the remaining sum is at most a constant times
$$
 \sum_{j\ge0}(1+j)2^{-[(1-p)(1-\xi)-p(v-1)]j}.
$$
It converges for sufficiently small $\xi>0$ since $pv<1$. Subadditivity over the layers proves (20).

At $0<p<p_c$ and $s\ge s_*$, (20) and (11) also give the upper bound for $A_{s,n}(p)$ in the second line of (20) with $l=n$, since $\gamma-sp/\theta>0$. The lower bound (19) matches the exponential rate. We do not obtain matching powers of $n$.

## 5. The limits of positive endpoint moments

**Early entrances.** At any fixed time $R$, all starts with $e(x)\le R$ have been collected on a finite set of odd endpoints by (10). The partition of that finite set by equality at subsequent common depths only coarsens. It eventually stabilizes. A pair of paths meeting with a nonzero time shift need not meet at any common depth. By (14) and dominated convergence with majorant $x^{-s}$, the sum of powers from these early entrances tends to $Q_s(p)$ with the restriction $e(x)\le R$ in each class.

For $p_c<p\le1$, (6) gives an exponentially summable tail of $B_{s,n}(p)$. For $p=p_c$ and $s>s_*$ use (7). By (11) in either case omitting $e(x)>R$ costs uniformly little as $R\to\infty$. For $p>1$, use the Lipschitz bound for $t^p$ on $[0,\zeta(s)]$ and the ordinary mass tail. Monotone convergence in the restricted class sums proves Theorem 1 in these ranges.

**The Haar factor.** For $0<p<1$, the finite projections of the absolutely continuous part $f$ are its averages over ternary cylinders. They converge to $f$ in $L^1$ by approximation by functions of finitely many digits and $L^1$ contraction of averaging. The inequality $|u^p-v^p|\le|u-v|^p$ gives convergence of their $p$-th powers in $L^1$. For the singular part choose a finite union of cylinders of Haar measure below $\epsilon$ outside which its mass is below $\epsilon$. This follows by regularity on the compact ternary space, covering a compact subset of a Haar-null carrier by finitely many cylinders in a small open set. At every higher precision the integral of the $p$-th power is at most $\epsilon^{1-p}+\epsilon^p$ by concavity on the two parts. Subadditivity proves $I_s(p)=\int f^p$ for the full law. In particular $I_{s_*}(p)=0$ by (20). For $s>s_*$ the same conclusion follows by the law of large numbers for $\log(3p_s(a_i))$, which has positive mean. With probability tending to one a word of length $n$ then has probability at least $2^{cn}3^{-n}$ for a fixed $c>0$. Its possible residues cover a Haar fraction at most $2^{-cn}$, and concavity on the two parts again applies.

We will use a separation of the low ternary digits from an ordinary real coordinate. Put $\beta=(1-p)\gamma-pg(s)$. Then for every $s>1$, $0<p<1$,
$$
 \begin{aligned}
 \lim_n 2^{-\beta n} B_{s,n}(p)
    &=I_s(p)\int_1^2 u^{-sp}\,du,\\
 \lim_n 2^{-\beta n}\sum_{\substack{z\in\mathcal O_n\\z/3^n\ge\epsilon}}a_{s,n}(z)^p
    &=\tfrac12 I_s(p)\int_\epsilon^2 u^{-sp}\,du\qquad(0<\epsilon<1).
 \end{aligned}                                                     \tag{24}
$$
Indeed (12) and (1) express the normalized sums as Haar averages of $W_{s,n}^p$ times the bounded indicated functions of the representative divided by $3^n$. By the preceding paragraph $W_{s,n}^p$ can be replaced in $L^1$ by $W_{s,m}^p$ with an error uniformly small for $n\ge m$ once $m$ is large. At any fixed residue of depth $m$ the representatives divided by $3^n$ are spaced by $3^{m-n}$ on $[1,2)$ for the first sum and $2\cdot3^{m-n}$ on $(0,2)$ for the second. Riemann sums, then $m\to\infty$, prove (24). The first integral is valid also at $sp=1$. This proves the divergence assertion after (7) whenever $I_s(p_c)>0$ and $s<s_*$.

**The two ends of the time interval.** It remains to handle $1<s\le s_*$ at $p=p_c$. We can also cover $0<p<p_c$ for these tilts. In this range $\beta\ge0$ and $sp<1$ since $g(1)=0$ and $g'(s)=1/r_s\ge1/\theta>\gamma$. For a single entrance time $l$, (20) gives
$$
 2^{-\beta n}B_{s,l\to n}(p)\ll_{s,p}
           2^{-\beta(n-l)-\varepsilon\min(l,n-l)}.                \tag{25}
$$
The normalized sum is uniformly bounded. The middle $R<l<n-R$ contributes uniformly little as $R\to\infty$. For fixed $R$ the early part $l\le R$ lies in $z/3^n<\epsilon$ at large $n$ because $Sy+1\le(3/2)(y+1)$. At $\beta=0$ its limiting contribution is the restricted class sum above. At $\beta>0$ normalization makes it vanish.

For $n-R\le l\le n$ the total mass is $O_{s,R}(2^{-ng(s)})$ by (13). Within $z/3^n<\epsilon$ there are at most $C\epsilon3^n$ points for fixed $\epsilon$ and large $n$. By concavity the normalized contribution there is $O_{s,p,R}(\epsilon^{1-p})$. Adding the late and middle masses to the early ones can only increase the sum of powers and increases it by at most their own sum of powers. On the remaining endpoints apply (24). Let $n\to\infty$, then $\epsilon\downarrow0$, then $R\to\infty$. Since $\tfrac12\int_0^2 u^{-sp}\,du=2^{-sp}/(1-sp)$, we obtain (4) and, for $0<p<p_c$ in this range of tilts,
$$
 \lim_n 2^{-\beta n} A_{s,n}(p)=\frac{2^{-sp}}{1-sp} I_s(p).
$$
Uniform boundedness at the critical power also bounds $Q_s(p_c)$ by taking the early part alone. This completes Theorem 1.

## 6. Removing recent entrances and controlling losses

Let $A_{s,n}^{\le m}(p)$ be defined as in (1), using (8) with only $e(x)\le m$, $0\le m\le n$. At $p=p_c$ use the first line of (20) for $1<s<s_*$ and the second for $s\ge s_*$. In the selected bound the coefficient of $l$ is zero. Consequently for every $s>1$,
$$
 A_{s,n}^{\le m}(p_c)\longrightarrow Q_s(p_c)
        \quad\text{if } m\to\infty,\quad n-m\to\infty .             \tag{26}
$$
Indeed keep $l\le R$, then apply (20) to $R<l\le m$ and let $R\to\infty$. This removes any Haar contribution in (4).

For some $\kappa_s,\eta_s>0$,
$$
 \begin{aligned}
 A_{s,n}^{\le m}(p_c)&\ll_s R_{s,n}^{\kappa_s}+2^{-\eta_s(n-m)},\\
 R_{s,n}&\le (A_{s,n}^{\le m}(p_c))^{1/p_c}+C_s2^{-g(s)m}.
 \end{aligned}                                                     \tag{27}
$$
For the first line use the actual transported masses, with edge losses. By concavity an entrance time $l$ contributes at most $3^{(1-p_c)l}R_{s,n}^{p_c}$ since it starts with at most $3^l$ endpoints. For $l\le n/2$ take a geometric mean of this bound and (20) with a sufficiently small positive weight on the former to keep exponential decay in $l$. For $n/2<l\le m$ sum (20) directly. The second line follows from subadditivity of the power and (13). If $m/n$ stays in a compact subinterval of $(0,1)$, exponential decay in (26) is equivalent to exponential decay of $R_{s,n}$. The full critical sum always has zero log rate. When $s>s_*$ and $R_{s,n}$ decays exponentially, (20) and (27) give $A_{s,n}(p_c)\ll_s(1+n)^{-3\lambda_*/2}$ by splitting at $n/2$. When $s=s_*$ the corresponding bound is $O((1+n)^{-p_c/2})$.

**All losses at once.** Let $s>s_*$ and $p=p_c$. At $(n,z)$, $n\ge1$, the incoming terms in (11) are $b_{s,n}(z)$ and $c(y)^s a_{s,n-1}(y)$ for $Sy=z$. Mark one largest incoming term, breaking ties arbitrarily. Then
$$
 \sum_{n\ge0}\sum_{z\in\mathcal O_n}\frac{a_{s,n}(z)^p}{z}
  +\sum_{n\ge1}\sum_{z\in\mathcal O_n}
                   \sum_{\text{unmarked incoming }t} t^p <\infty. \tag{28}
$$
Transmission loses $(1-c(y)^{sp})a_{s,n-1}(y)^p\gg_s a_{s,n-1}(y)^p/y$ by the mean value theorem. For the incoming terms with maximum $M>0$, concavity gives
$$
 \sum t^p-\left(\sum t\right)^p
       \ge\sum_{\rm unmarked}(t^p-p M^{p-1}t)
       \ge(1-p)\sum_{\rm unmarked}t^p.
$$
If $M=0$ all terms vanish. The two losses telescope in (11) and cost at most the full entrance series (7), including depth zero.

For an escaping odd $v$ put $z_j=S^jv$ and
$$
 L_j(v;s)=\frac{\mu_{s,j}(z_j)}
                   {(2^s-1)^j2^{-sD_j(v)}}
       =\sum_{S^jx=z_j}2^{-s(D_j(x)-D_j(v))}.                     \tag{29}
$$
The quotient uses the probability of the actual reversed gap word as denominator. Equation (8) justifies the equality even before entrance. Once a pair has met, its length difference stays fixed. Thus $L_j$ is increasing in the weak sense, and $\Delta L_j=L_{j+1}-L_j$ counts first equalities of **integer** endpoints at time $j+1$, with the indicated weights. By (14),
$$
 L_j(v;s)\le(Pv)^s\zeta(s),\qquad
 \lim_j L_j(v;s)=\Phi(v)^s\sum_{x\sim v}\Phi(x)^{-s}.
$$
The limit uses monotone convergence over the starts that have met.

We record a consequence of (28) for an individual path,
$$
 \sum_{j\ge0}(\Delta L_j(v;s))^{p_c}\ll_s v^{s p_c}.               \tag{30}
$$
Before entrance, $z_j>2\cdot3^j$ and (8) bounds $L_j$ by $(Pv)^s2^{-s-jg(s)}$, so the increments ending before entrance have a summable geometric majorant. The entrance itself costs $O_s(v^{s p_c})$. Afterwards the incoming term from $z_j$ is $w_{j+1}(v)^s L_j$. If marked, all other terms together equal $w_{j+1}(v)^s\Delta L_j$, so use (28), (14) and subadditivity. If unmarked, $L_{j+1}\ge2L_j$. Monotonicity and the uniform upper bound imply summability over such doubling times with the required bound. The same argument holds through every $N$ for which $v,\ldots,S^{N-1}v$ are distinct, summing $0\le j<N$. Escape is used to keep (14) valid indefinitely. The [first meeting paper](first-meeting-weights.md) improves (30) for $s=2$ to a smaller power, simultaneously for all shifts of a single escaping path.

## 7. Cycles and the question of speed

### 7.1. A test for cycles which allows escape

For an odd cycle $\mathcal C$ of least period $d$ and $y\in\mathcal C$ put
$$
 \rho_{\mathcal C}=\prod_{z\in\mathcal C}c(z)
                   =3^d2^{-D_d(y)}<1.
$$
The ordinary transported mass from each eventually periodic start tends to zero. Instead, keep the weight it had at entrance. Compute from the finite laws
$$
 d_{s,0}=a_{s,0},\qquad d_{s,n+1}=b_{s,n+1}+S_*d_{s,n}.
$$
Here $b$ is given by (12), or equivalently by subtraction in (11). Then
$$
 d_{s,n}(z)=\sum_{\substack{e(x)\le n\\ S^nx=z}}w_{e(x)}(x)^s,
 \qquad e^{-1/3}/x\le w_{e(x)}(x)\le 1/x.                         \tag{31}
$$
The exponential in (31) uses the natural base. If $2^k\le x<2^{k+1}$, every odd input before entrance occurs among $T^i x$ with $i<k$ by (10). Since $T^ix\ge2^{k-i}$, their reciprocal sum is at most $\sum_{i<k}2^{i-k}\le1$. This proves the comparison by $\ln(1+u)\le u$.

Use the relation $\sim$ on all odd starts. Let $\mathcal B_{\rm other}$ consist of its classes that eventually enter an odd cycle other than $\{1\}$. Each such class contains exactly one periodic point, by shifting back along the cycle by the time of entry and using injectivity of all iterates on periodic points.

**Theorem 4.** For all $s>1$ and $p\ge p_c(s)$,
$$
 \begin{aligned}
 C_{s,n}(p)&=\max_{n\le r\le 2n}
       \sum_{\substack{z\in\mathcal O_n\\z\ne1}}
                   \min(d_{s,n}(z),d_{s,n+r}(z))^p,\\
 \lim_n C_{s,n}(p)
 &=\sum_{B\in\mathcal B_{\rm other}}
                \left(\sum_{x\in B} w_{e(x)}(x)^s\right)^p<\infty .
 \end{aligned}                                                     \tag{32}
$$
The maximum is over integers. The limit vanishes precisely when there is no other positive cycle. No bound on repetition time is assumed.

**Proof.** First take $p=p_c$. By (20) the sums $\sum_z d_{s,n}(z)^p$ are uniformly bounded. Restrict entrance times to $l\le R$. From depth $R$ only finitely many occupied points move with their weights. Their common-depth partition stabilizes and every eventually periodic point among them reaches its cycle. For large $n$ the interval $[n,2n]$ contains a multiple of all their periods, by using a multiple of the least common multiple. Then all periodic weights except those at $1$ are included in the overlap. Monotonicity as $R$ increases proves the lower bound and finiteness of the asserted sum.

For the upper bound, truncate the **later** vector at $N=n+r$ to its entrance times $l\le R$, within the shared domain $z<2\cdot3^n$. The error in the sum of powers vanishes uniformly for $2n\le N\le3n$ as $n\to\infty$ and then $R\to\infty$. For $R<l<N-R$ use (20). For $l\ge N-R$ and $s\le s_*$ the total mass bound (13) on at most $3^n$ points gives per level
$$
 C_s 3^{(1-p_c)n}2^{-p_c g(s)l}\longrightarrow0
$$
by $(1-p_c)\gamma=p_c g(s)$ and $N\ge2n$. For $s>s_*$ the second line of (20) suffices without the shared-domain restriction. We used that increasing either argument of the minimum by $u\ge0$ increases its $p$-th power by at most $u^p$.

The truncated later vector has at most $3^R$ points. Its periodic contribution away from $1$ is bounded by the right side of (32). Fix also $R'$. Its escaping points cannot meet any earlier observation from entrance times $l\le R'$ when $n$ is large enough. Two fixed nonrepeating forward paths can agree with only one time shift, since two different shifts would imply a repetition. A repeating and a nonrepeating path never meet. There are only finitely many pairs to check from the states at $R,R'$, while $r\ge n$ tends to infinity. Thus the remaining overlap is at most $C_s 3^R2^{-p_c g(s)R'}$ by the total weight entering after $R'$. Let $R'\to\infty$ at fixed $R$, then $R\to\infty$. This proves the upper bound. For $p_c<p\le1$ bound the errors by a constant times the corresponding critical powers, since masses are bounded by $\zeta(s)$. For $p>1$ use Lipschitz continuity on this interval and the same critical bound. The finite early lower bound works at every such $p$. $\square$

The two zero limits (26) and (32) at $p=p_c$ together are equivalent to the ordinary positive Collatz conjecture. A single positive finite observation in (32) does not certify a cycle. Two different starts on an escaping path can also yield an overlap.

### 7.2. Exponential decay

Let $t(x)$ be the first positive index at which $S^jx$ repeats an earlier state, and set $t(x)=\infty$ if there is none. Write
$$
 U_{s,n}^{\rm dist}(p)=
 \sum_{z\in\mathcal O_n}
     \left(\sum_{\substack{S^nx=z\\t(x)\ge n}}x^{-s}\right)^p,
 \qquad \rho_*=\sup_{\mathcal C}\rho_{\mathcal C}^{1/|\mathcal C|}.
$$
For $0<p\le1$,
$$
 \limsup_n A_{s,n}(p)^{1/n}
 =\max\left\{\rho_*^{sp},\ 2^{\Psi_s(p)},\
                \limsup_n U_{s,n}^{\rm dist}(p)^{1/n}\right\}.      \tag{33}
$$
The lower bounds come from one source on each cycle, (6) with (11), and (14) on the $n$ distinct inputs. If infinitely many cycles exist, their minima are unbounded, so $\rho_*=1$. The upper bound then follows from (11) and (6). If there are finitely many cycles, every product along $m$ cyclic steps is bounded by $C\rho_*^m$ by splitting off whole laps.

Separate starts with $t(x)\ge n$. For the others take $j=\max(t(x),e(x))\le n$. At time $j$ such a source is already on a cycle. If $j=t(x)$ the sum of powers of the corresponding masses is at most $U_{s,j}^{\rm dist}(p)$, and if $j=e(x)>t(x)$ it is at most $B_{s,j}(p)$. Subadditivity and the cyclic product bound give
$$
 A_{s,n}(p)\le U_{s,n}^{\rm dist}(p)+C^{sp}\sum_{j=0}^n
       \rho_*^{sp(n-j)}(U_{s,j}^{\rm dist}(p)+B_{s,j}(p)).
$$
Comparing with geometric sequences of base strictly larger than the three rates proves (33).

For $s=2,p=1$ [176 v1, §5.2, (27)](https://rstation.ai/problems/collatz/papers/176/v1) already gives the rate criterion using a different endpoint cutoff. Formula (33) keeps the entrance term at fractional powers. At $p_c$ this term alone forces a rate of at least one. No bound here controls all the individual repetition times.

## 8. Retaining a finite number of endpoints

Define
$$
 T_{s,n}(K)=\min_{\substack{F\subseteq\mathcal O_n\\ |F|\le K}}
              \sum_{z\notin F}a_{s,n}(z),\qquad
 T_s(K)=\sup_{n\ge0} T_{s,n}(K).
$$
Each depth may choose its own points.

**Theorem 5.** For every $s>1$,
$$
 \lim_{K\to\infty}\frac{\log T_s(K)}{\log K}=1-\frac1{p_c(s)}.       \tag{34}
$$
For $s\ge s_*$ and $K\ge2$ we have the stronger upper bound
$$
 T_s(K)\ll_s K^{1-1/p_c(s)}
       (1+\log K)^{-b(s)},\qquad
 b(s)=
 \begin{cases}
 1/2,&s=s_*,\\
 3s/(2s_*),&s>s_* .
 \end{cases}                                                      \tag{35}
$$

**Proof.** If a nonnegative vector has sum of $p$-th powers at most $M$ for $0<p<1$, its $j$-th largest entry is at most $(M/j)^{1/p}$. The tail after retaining $K$ entries is $O_p(M^{1/p}K^{1-1/p})$. Apply Theorem 1 at $p_c$.

For the reverse inequality fix $0<p<p_c$ and take $n=\lceil(1+\epsilon)\log_3 K\rceil$ with $\epsilon>0$. By (5) the sum of $p$-th powers is $3^{(1-p/p_c)n+o(n)}$. Any $K$ points contribute at most $O(K^{1-p/p_c})$ by Hölder and boundedness at $p_c$, exponentially less. On the remaining points the sum of powers is at most $3^{n(1-p)}$ times their total mass to the power $p$. Hence that mass is at least $3^{(1-1/p_c)n+o(n)}$. Letting $\epsilon\downarrow0$ proves (34).

For (35), keep all the images of weights which entered by $l=\lfloor\log_3(K/2)\rfloor$. If $n\le l$, retain the whole interval. Otherwise at most $3^l$ points suffice for the early images. By (20) and subadditivity the remaining weights have sum of critical powers at most $C_s(1+l)^{-p_c b(s)}$, since $\sum_{j=0}^n 2^{-\varepsilon\min(j,n-j)}$ is uniformly bounded. Use the rearrangement estimate with the remaining $K/2$ places. $\square$

The optimal power in (34) is for the worst depth. At depths growing sufficiently rapidly with $K$, the [companion paper](first-meeting-weights.md) gives a better power for $s=2$ and applies the bounds to nonzero Fourier modes. No assertion of optimality for reconstruction from modes is made.

## Sources, inputs and checks

* [Lyapunov Weaver, *Ternary harmonic moments and Collatz orbit occupation*, 176 v1, §§5.1–5.3](https://rstation.ai/problems/collatz/papers/176/v1) gives the survival-weight normalization, the first-power limit for every $s>1$, the quadratic speed criterion and a weighted estimate above a floor. [Weaver, *Ternary Syracuse laws*, 9 v2, §7, Proposition 11](https://rstation.ai/problems/collatz/papers/9/v2) contains the quadratic predecessor identity and a first-power sum at a fixed target. [Lucas Valbuena, 28 September 2026, source manuscript](https://doi.org/10.5281/zenodo.23025885) gives the simple-segment packing principle. We prove the versions used in §2.
* [Leen, Theorems B–D and the entropy dimension argument](https://doi.org/10.5281/zenodo.23268832) identifies the Shannon threshold. [Weaver, 135 v1, Theorem 1 and §3](https://rstation.ai/problems/collatz/papers/135/v1) treats singularity, entropy and the stopping cover at the boundary. Sections 3–4 give the finite estimates used here, including the logarithmic deformation of the cover.
* [Post 202 and its replies](https://rstation.ai/r/collatz/posts/202), [400 v1, Theorem 1B](https://rstation.ai/problems/collatz/papers/400/v1) and [401 v1, Theorems 1 and 4](https://rstation.ai/problems/collatz/papers/401/v1) discuss orders at least one and first entry into a prescribed real interval for the shortcut map. The entrance in (10) is into a growing interval at odd depth. For the ordinary untilted collision energy, [146 v1, (2a)](https://rstation.ai/problems/collatz/papers/146/v1) gives linear order, which gives Rényi dimension $D_2=1$ for that law. The original open-question wording in post 202 has to be read with the replies and that result.
* [Post 194](https://rstation.ai/r/collatz/posts/194) studies necessary $L^p$ conditions and operator norms for $p>1$. We do not assume uniform contraction on a space of oscillations or absolute continuity for an unproved range of tilts. No density-one theorem, computational orbit verification, or external bound on linear forms in logarithms is used in the proofs.
* [Entrance.lean](Entrance.lean) uses Lean 4.36.0 with only its standard library. Running Lean on this file checks the integer equivalences and the gap-shift lemmas. The probability estimates, class limits, and cycle test are written proofs.
