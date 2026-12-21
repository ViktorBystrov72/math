# Interior parity windows and absolute continuity of tilted Syracuse laws

21 December 2026 · Research manuscript

Write $\gamma=\log_2 3$ and let $H$ be binary entropy in bits.
Use $\mathsf H$ for Shannon entropy in bits and $\ln$ for the natural
logarithm. Let $g_j$ be independent with
$\Pr(g_j=k)=\theta(1-\theta)^{k-1}$ for $k=1,2,\ldots$. Put
$$
 L_r=\sum_{j=1}^r g_j,\qquad
 Y_r=\sum_{j=1}^r 3^{j-1}2^{-L_j},\qquad
 \rho=\lim_r Y_r\in\mathbb Z_3,\qquad \mu_\theta=\mathcal L(\rho).
$$
Let $m$ be normalized Haar measure on $\mathbb Z_3$.

**Theorem 1.** For $1/2\le\theta\le557/1000$ the law $\mu_\theta$
has a density in $L^{1+\delta}(m)$ for some $\delta>0$ depending on
$\theta$. The mean chi-square divergence of the next ternary digit
from the uniform law, conditional on the first $n$ digits, is
$O_\theta(n^{-\kappa})$ for some $\kappa>1$.

**Corollary.** Let $T(x)=x/2$ on even integers and $(3x+1)/2$ on
odd integers. Let $\tau(x)$ be the first time this map reaches $1$.
For every
$$
 a<\frac{2(1+0.057\gamma)}{\ln(4/3)}=7.58019332\ldots
$$
there is $\eta>0$ such that every sufficiently large $[X,2X)$
contains at least $X^\eta$ integers $x$ with
$a\ln x\le\tau(x)<\infty$.

The new estimate concerns the entropy of a **finite** sum $Y_r$ at
a resolution shorter than the one needed for lossless recovery by
size. Knowing the ternary residue, the count at the start of one
interior window and its parity bits recovers the entire word. This
holds for many disjoint windows. Two words sampled from the same
residue must therefore disagree on many bits if the residual entropy
is large. Given the difference of their affine numerators, these
disagreements are predictable. Their entropy cost is positive away
from the fair law.

## 1. Comparison and dependencies

* [Leen, *3-adic Syracuse laws*, DOI 23268832](https://doi.org/10.5281/zenodo.23268832)
  gives the chi-square method, logarithmic averaging and local
  densities. His interval includes $[1/2,0.550024]$. He also proves
  failure of $L^2$ on our interval and the entropy dimension formula.
  Full dimension alone does not imply the conclusion here.
* The buffered primitive Fourier energy and its affine entropy bound
  are due to [cassian_mahler, comment on post 219](https://rstation.ai/r/collatz/posts/219#comment-_gEFLdPnpcleYmG8)
  (see also [post 120](https://rstation.ai/r/collatz/posts/120#comment-teA9eSW6BRwZPvfC)).
  The stated upper endpoint there is $0.552695$. Sections 5–6
  include proofs of the necessary implications to specify exactly
  where the shorter entropy estimate enters. No numerical certificate
  from those comments is required.
* The arithmetic input is Schlickewei's integral Subspace Theorem
  as in [Bilu, Theorem 2.3](https://arxiv.org/abs/0907.2098).
  The choice of places is as in [Tilted compression, §3](../tilted-compression.md).
  The use of a common input to predict which parities differ is
  related to [Exponential convergence, §2](exponential-renewal.md).
  We use neither its first-meeting estimate nor a bias above $1/\gamma$.
* The corollary uses [Leen, *Extremal stopping-time coefficients*,
  Theorems 7.1 and 4(b)](https://doi.org/10.5281/zenodo.23268829).
  His separate finite-state certificate gives a larger coefficient,
  $7.626913$. The comparison here is with proofs requiring no orbit
  census and no finite-state policy certificate. This result about
  integers reaching $1$ leaves both obstructions to universal
  convergence open.

## 2. The shorter entropy estimate

Suppose $1/2<\theta<1/\gamma$. Choose
$$
 D=1-\gamma\theta,\qquad 0<b<D,\qquad
 \beta=1-b/D,\qquad c=\frac{1-b}{\gamma\theta}>1.
$$
For $0\le q\le1/2$ such that the argument of $H$ is in $[0,1]$ put
$$
 G_\theta(q)=H(\theta)-q-(1-q)
 H\left(\frac{\theta-q/2}{1-q}\right),\qquad
 f(H(p))=2p(1-p)\quad(0\le p\le 1/2).
$$

**Theorem 2.** With $h=\lfloor cr\rfloor$ put
$$
 \Lambda=\limsup_{r\to\infty}\frac{\theta}{r}
 \mathsf H((g_1,\ldots,g_r)\mid L_r,Y_r\bmod3^h).
$$
Then $0\le\Lambda\le b$, and
$$
 b-\Lambda\ \ge\ \beta G_\theta(f(\Lambda/b))
 \ \ge\ \frac{2\beta(\theta-1/2)^2}{\ln2}\,
             \frac{f(\Lambda/b)}{1-f(\Lambda/b)}.                \tag{1}
$$
In particular, for $0<p<1/2$, $q=2p(1-p)$, the inequality
$$
 bH(p)+\frac{2\beta(\theta-1/2)^2}{\ln2}\frac q{1-q}>b           \tag{2}
$$
implies
$$
 \mathsf H(Y_r\bmod3^h\mid L_r)
 \ \ge\ \frac{r}{\theta}\bigl(H(\theta)-bH(p)\bigr)-o(r).       \tag{3}
$$
An additional sufficient condition for the conclusions about
$\mu_\theta$ in Theorem 1 is
$$
 H(\theta)-bH(p)>\gamma\theta(1+\ln c).                         \tag{4}
$$

### The parity word

Condition on $L_r=N$ with $|N-r/\theta|\le r^{2/3}$. Write the
gaps in reverse order $g_r,\ldots,g_1$, each as one bit $1$ followed
by zeros to its full length. This gives a uniform word $X$ on $N$
positions numbered from $0$, with $X_0=1$ and $r$ ones. Put
$$
 J_t=\sum_{i<t}X_i,\qquad B_t=\sum_{i<t} X_i2^i3^{J_t-J_{i+1}},
 \qquad B=B_N=2^NY_r.
$$
The source class with this parity word is $x=-3^{-r}B\bmod 2^N$.
Indeed each parity prefix of length $t$ fixes a class modulo $2^t$
and $T^t x=(3^{J_t}x+B_t)/2^t$. Adding $2^t$ to an input changes
the next parity, proving the bijection by induction. In particular
$B$ determines the word at fixed $N,r$.

Restrict further to the set $\mathcal W$ on which
$\max_{0\le t\le N}|J_t-\theta t|\le 3N^{3/4}$. Its conditional
probability tends uniformly to one. For example, independent bits
of bias $r/N$ have exponentially small probability in $\sqrt N$ of
exceeding this tolerance, by the bounded-sum inequality and a union
bound. The conditioning $J_N=r,X_0=1$ costs $O(\sqrt N)$ by
Stirling's formula. Thus under the uniform law on $\mathcal W$,
$$
 \mathsf H(X)=NH(\theta)+o(N),\quad
 0\le B_t\le 2^{t+o(N)},\quad
 N-\gamma h=bN+o(N),\quad \gamma(h-r)=(D-b)N+o(N).              \tag{5}
$$
The size bound follows by bounding each exponent
$i+\gamma(J_t-J_{i+1})\le t-D(t-i)+O(N^{3/4})$.
All error terms here are uniform in the stated range of $N,t$.

## 3. Recovery from one interior window

**Lemma.** Put $Z=B\bmod3^h$. Fix $0<\epsilon<\beta$ and let
$\ell=\lceil(b+\epsilon)N\rceil$. For every integer
$0\le t\le(\beta-\epsilon)N$, the data
$$
                    (Z,J_t,X_t,\ldots,X_{t+\ell-1})               \tag{6}
$$
determine the entire word in $\mathcal W$ for all sufficiently large
$r$, uniformly in $N,t$. These windows fit since $\beta+b<1$.

**Proof.** Give primed symbols to a second word with the same data.
If the words differ, $B-B'=3^h u$ with $u$ a nonzero integer and
$|u|\le 2^{bN+o(N)}$. Factoring $3^{r-J_t}$ from the difference
up to the window and using coprimality with $2$ gives, for some
integer $v$,
$$
 x_1-x_2=B_t-B'_t,\qquad x_1=3^{h-r+J_t}u,\quad x_2=2^{t+\ell}v. \tag{7}
$$
Here $|x_1|\ge 2^{t+D\epsilon N-o(N)}$ by (5) and the upper
bound on $t$. Thus $x_2/x_1\to1$ uniformly. Equality $x_1=x_2$
would force $2^{t+\ell}\mid u$, impossible by size.

Use the forms $X_1-X_2,X_2$ at infinity and the two coordinate
forms at each of $2,3$. The product of absolute values is at most
$$
 |x_1-x_2|\,|x_2|\,2^{-t-\ell}3^{-h+r-J_t}
 \ \ll\ 2^{t+o(N)}|u|\,2^{-t-\ell}
 \ \le\ 2^{-\epsilon N+o(N)}.
$$
The norm of this integral vector tends to infinity and is at most
exponential in $N$. The product is below a fixed negative power of
the norm. Schlickewei's theorem leaves finitely many rational lines.
Only the diagonal can persist as $x_2/x_1\to1$, contrary to the
strict inequality above. This is the ineffective step. $\square$

## 4. The information in a predictable disagreement

Keep $N$ fixed and use the uniform law on $\mathcal W$. Sample
$X'$ independently from the conditional law of $X$ given $Z$.
Thus the two words are exchangeable and have the same $Z$. Put
$$
 L=\mathsf H(X\mid Z),\qquad U=(B-B')/3^h,\qquad
 A_i=\mathbf 1_{\{X_i\ne X'_i\}}.
$$
At fixed $X$ the value of $U$ determines $X'$. Consequently
$$
 \mathsf H(U\mid X)=L,\qquad
 \mathsf I(X;U)=\mathsf H(U)-L\le bN-L+o(N).                   \tag{8}
$$
Here $\mathsf I$ is mutual information, and we used (5) to count
possible integers $U$.

The source classes satisfy $x'-x=3^{h-r}U\bmod 2^N$. From $U$ and
$X_{<i}$ one knows both sources modulo $2^i$. The two possible
lifts of $x$ modulo $2^{i+1}$ change both next parities simultaneously,
since their respective slopes after multiplying by $2^i$ are odd.
Thus $A_i$ is determined by $(U,X_{<i})$. In particular
$$
 \mathsf H(X\mid U)\le\sum_{i=0}^{N-1}\mathsf H(X_i\mid A_i).
                                                                    \tag{9}
$$
On the event $A_i=1$ the bit $X_i$ is fair by exchangeability.
Writing $p_i(Z)=\Pr(X_i=1\mid Z)$, conditional independence gives
$$
                \Pr(A_i=1)=\mathbb E\,2p_i(Z)(1-p_i(Z)).
$$

The function $f$ of §2 is increasing and convex. On differentiating,
convexity reduces to
$(1-2p)/(p(1-p))\ge2\ln((1-p)/p)$ for $0<p<1/2$.
This follows from $x-1/x\ge2\ln x$ for $x=(1-p)/p\ge1$.
For each window (6) the chain rule and the lemma give
$$
 L\le\log_2(N+1)+\sum_{i=t}^{t+\ell-1}\mathbb E H(p_i(Z)).
$$
By Jensen, the mean of $\Pr(A_i=1)$ on **each** such window is at
least $f((L-\log_2(N+1))_+/\ell)$.

Take the disjoint windows with starts $0,\ell,2\ell,\ldots$ up to
$(\beta-\epsilon)N$. Their union is a prefix of length $m_0$ with
$m_0/N\ge\beta-\epsilon$. Its mean marginal bit probability is
$\theta+o(1)$ by the prefix condition on $\mathcal W$. Write $q_0$
for its mean disagreement probability. Average (9) first over active
bits and then over inactive ones. Concavity of $H$ gives the bound
$$
 \sum_{i<m_0}\mathsf H(X_i\mid A_i)
 \le m_0\left[q_0+(1-q_0)
 H\left(\frac{\theta-q_0/2}{1-q_0}\right)\right]+o(N).
$$
Here $q_0\le1/2$ and $\theta<1/\gamma<3/4$. The remaining suffix
costs at most $(N-m_0)H(\theta)+o(N)$ by concavity and (5). Hence
$\mathsf I(X;U)\ge m_0 G_\theta(q_0)-o(N)$.

The function $G_\theta$ is increasing by concavity of $H$ (its
derivative is the binary relative entropy from $1/2$ to
$(\theta-q/2)/(1-q)$ in bits). Concavity of $H(x)+2x^2/\ln2$
gives
$$
                  G_\theta(q)\ge\frac{2(\theta-1/2)^2}{\ln2}
                                      \frac q{1-q}.
$$
Along any subsequence of typical lengths for which $L/N\to\lambda$,
(8) gives $\lambda\le b$ and
$$
 b-\lambda\ge(\beta-\epsilon)G_\theta(f(\lambda/(b+\epsilon))).
$$
Let $\epsilon\downarrow0$. The inequality carries over to $\Lambda$
by monotonicity and the following conditioning argument. Given $N$ the
cost of recording membership in $\mathcal W$ is at most one bit.
Discarded words at that length cost at most $N$ bits apiece. The
atypical totals cost $o(r)$ in expectation since $\mathbb E L_r^2=O(r^2)$ and their probability tends to zero. Thus $\Lambda$ is at
most the limsup for the restricted typical words. This proves (1).

If (2) holds, monotonicity in (1) implies $\Lambda<bH(p)$. Also
$\mathsf H(g_1,\ldots,g_r)=rH(\theta)/\theta$ and
$\mathsf H(L_r)=O(\log r)$, for example by comparison to a geometric
law of the same mean. Since $Z$ and $Y_r\bmod3^h$ are equivalent
given $L_r$, the chain rule proves (3).

## 5. How much entropy suffices

We detail the use of the buffered primitive energy from §1.
Suppose for some $c>1$ and $\Delta>\gamma\ln c$ that
$$
 \mathsf H(Y_r\bmod3^{\lfloor cr\rfloor}\mid L_r)
            \ge(\gamma+\Delta)r-o(r).                          \tag{10}
$$
For (3) we take $\Delta=(H(\theta)-bH(p))/\theta-\gamma$.
Condition (4) is precisely the required strict inequality.

For a random $3$-adic integer $A$, let $P_z$ denote the distribution
of the block of $d$ digits at positions $h,\ldots,h+d-1$ given
$z=A\bmod 3^{h-1}$, counting from position one. Use least
nonnegative representatives. Write
$$
 E_h(A,\xi)=\mathbb E_z|\widehat P_z(\xi)|^2,\qquad
 J_h(A)=\sum_{\xi\in(\mathbb Z/3^d)^\times}E_h(A,\xi),\qquad
 J_h=J_h(\rho).
$$
The Fourier transform here is the expectation of a character of
$\mathbb Z/3^d$. The integer $d$ is fixed. Refining the conditioning
increases the averaged squared modulus by Jensen. A translation
changes only phases after the lower digits are known, and multiplication
by a unit permutes the frequencies by multiplication by that unit.
For independent $A,B$, conditioning on both lower residues fixes
the carry and leaves independent blocks. Therefore
$$
 E_h(A+B,\xi)\le E_h(A,\xi)E_h(B,\xi).
$$
Conditioning on $g_1$ in $\rho=2^{-g_1}(1+3\rho')$ gives
$J_{h+1}\le J_h$. Here and below primes on independent copies of
the random series or its gaps denote independence.

Set $F=2\cdot3^{d-1}$, and let $k_{r,h}$ be the average over
$L_r$ of $J_h(Y_r\mid L_r)/F$, where $J_h$ is evaluated on each
conditional law. For $R=r+s$, $h>R$, split
$$
 \rho=Y_r+3^r2^{-L_r}Y_s'
          +3^R2^{-L_r-L_s'}\rho''.
$$
Condition on $L_r$ and the entire middle word. The middle term
is then a translation. The first and last terms are independent
under this conditioning. For fixed $d$ the orientation $2^{-L_s'}$
tends in law to uniform on the units modulo $3^d$. Indeed $2$ has
order $F$ by $v_3(4^{3^j}-1)=j+1$, and every nonconstant character
of $g_1\bmod F$ has expectation of modulus less than one.
Choose $s$ large enough that each orientation has probability
at most $(1+\xi_0)/F$ for a given $\xi_0>0$. Averaging the
frequencywise inequality first over this orientation and then over
$L_r$ gives
$$
              J_h\le(1+\xi_0)k_{r,h}J_{h-R}.                  \tag{11}
$$

For a block law $P$, let $p_w$ be its marginal masses on $d-1$
digits and $Q_w$ its final digit laws. With $U_3$ uniform on
three symbols, Parseval on the block and on its prefix gives
$$
 \sum_{\xi\ {\rm unit}}|\widehat P(\xi)|^2
   =3^{d-1}\sum_w p_w^2\chi^2(Q_w\Vert U_3).
$$
Since the chi-square divergence here is at most two, the left side
divided by $F$, denoted by $k(P)$, is at most $\max_w p_w$.
Recording membership in the heaviest prefix, its last digit there,
and using the full block alphabet on the complement gives
$$
 \mathsf H(P)/d\le(1-k(P))\gamma+\log_2(6)/d.                  \tag{12}
$$

Suppose first that every $J_h>0$. Apply (12) conditionally to
$Y_r$ given $L_r$ and the first $h-1$ digits, for
$R<h\le\lfloor cr\rfloor$. Summing the block entropies divided by
$d$ counts every single-digit conditional entropy from $R+d$
through $\lfloor cr\rfloor$ with weight one by the chain rule.
Terms outside that range are nonnegative. Thus (10) gives the
lower bound $\Delta r-o(r)-O(s+d)$. Use (11) to bound
$1-k_{r,h}\le1-J_h/J_{h-R}+\xi_0$. Extend the nonnegative sum
to $\lfloor cR\rfloor$. For fixed $d,s$ this proves
$$
 \left[\Delta-(c-1)(\gamma\xi_0+\log_2(6)/d)-o(1)\right]R
 \le\sum_{h=R+1}^{\lfloor cR\rfloor}\gamma(1-J_h/J_{h-R}).      \tag{13}
$$
This holds for **all** sufficiently large integers $R$.

## 6. Averaging and integrability

Choose $\kappa>1$ sufficiently close to one that
$$
 \gamma\int_1^c\left[1-\left(\frac{t-1}{t}\right)^\kappa\right]\,dt
 <\Delta.                                                       \tag{14}
$$
At one the left side is $\gamma\ln c$. Choose $d$ large, then
$\xi_0$ small and $s$ as above. For all $R\ge R_0$ the coefficient
on the left in (13) exceeds (14)'s left side by a fixed margin.

Here is the logarithmic averaging argument of Leen for this case.
Put $F_0(j)=\ln(J_1/J_j)$ and $g(x)=\gamma(1-e^{-x})$. The sum
in (13) divided by $R$ is bounded above by
$$
 \int_1^c g\big(F_0(\lceil tR\rceil)-F_0(\lceil(t-1)R\rceil)\big)\,dt.
$$
Average with weights $1/(R\mathcal H)$ for $R_0\le R\le\lfloor n/c\rfloor$,
where $\mathcal H$ is the sum of $1/R$ on that range. A nonnegative
increment $F_0(j)-F_0(j-1)$ occurs only for
$(j-1)/t<R\le(j-1)/(t-1)$. The sum of $1/R$ on that range with
the stated cutoffs is at most $\ln(t/(t-1))+1/R_0$ by integral
comparison. By Jensen the averaged right side is at most
$$
 \int_1^c g\left(\frac{F_0(n)}{\mathcal H}
           \left(\ln\frac t{t-1}+\frac1{R_0}\right)\right)\,dt.
$$
If $F_0(n)\le\kappa\mathcal H$ this contradicts the margin for
$R_0$ sufficiently large, since $g$ is $\gamma$-Lipschitz.
Hence $J_n=O(n^{-\kappa})$. If some $J_h=0$, monotonicity
already gives this conclusion.

Write $I_n$ for the mean chi-square divergence in Theorem 1.
There is an $a_0>0$ such that after any positive-mass prefix of
length at least one, every child has conditional probability at
least $a_0/3$. Indeed, given the first digit of $\rho$, the parity
of $g_1$ is fixed. For each fixed independent tail $\rho'$,
the three possible $g_1\bmod 6$ of that parity give the three
possible lifts of $2^{-g_1}(1+3\rho')$ modulo $9$, each with
probability bounded below. For a prefix of length $j\ge1$,
condition first on the gaps through $j-1$. The remaining constraint
is just a prescribed first digit of the independent tail, and the
rescaling and translation permute the children. Mixing preserves
the lower bound. Thus the Parseval identity in §5 gives
$$
             I_{h+d-2}\le a_0^{-(d-1)}J_h \qquad (h\ge2)
$$
by $3^{d-1}p_w\ge a_0^{d-1}$ on each such block.

The chain rule for relative entropy and $\ln x\le x-1$ bound the
relative entropies of all ternary projections by $K=\sum_{n\ge0}I_n<\infty$ in nats. The corresponding Haar density martingale is
uniformly integrable, hence $\mu_\theta=F_\theta m$ with
$\int F_\theta\ln F_\theta\,dm\le K$. Inside any positive-mass
cylinder at depth $j$ the rescaled conditional law is a mixture
of images of $\mu_\theta$ by maps $x\mapsto ux+v$ with $u$ a unit.
This follows by conditioning on the first $j$ gaps. The same
entropy bound holds there by convexity.

For completeness, within each such cylinder stop on the first
subcylinders whose average density exceeds $A$ times the starting
average density. If their conditional mass is $\tau_0$, their
relative Haar measure is at most $\tau_0/A$. Grouping the stopped
set and its complement gives $K\ge\tau_0\ln A-1/e$. Choose $A$
so large that $\tau_0\le1/2$. Each overshoot is at most a factor
of three. Iterating, the mass reaching the $j$-th stop is at
most $2^{-j}$. On paths with exactly $j$ stops the limiting
density is at most $A(3A)^j$ almost surely under $\mu_\theta$.
Summing over $j$ proves $\int F_\theta^\delta\,d\mu_\theta<\infty$
for $(3A)^\delta<2$ and $\delta>0$. This completes the implication
from (10).

## 7. Scalar bounds and the corollary

For $1/2\le\theta\le0.55$ take $c=1/(\gamma\theta)$. At this
resolution (5) bounds the multiplicity at fixed $N$ and residue
by $2^{o(N)}$ just by size and injectivity of $B$. The typicality
proof also holds at $1/2$. Thus (10) holds with
$\Delta=H(\theta)/\theta-\gamma$. The difference
$H(\theta)-\gamma\theta(1+\ln c)$ is decreasing since its derivative
is $H'(\theta)-\gamma\ln c<0$. At $0.55$ it exceeds $0.00137$.

For $0.55\le\theta\le0.557$ use
$$
        b=0.012,\qquad p=0.187+4(0.557-\theta),\qquad
        q=2p(1-p),\qquad u=\theta-1/2 .
$$
Both margins, left minus right in (2) and (4), are decreasing.
For (4) the derivative is $H'(\theta)+4bH'(p)-\gamma\ln c<0$
since $H'(\theta)<-0.289$ and $4bH'(p)<0.102$.
For (2) use $\beta'<0$ and
$$
 \frac{d}{d\theta}\left(u^2\frac q{1-q}\right)
 =2u\frac q{1-q}\left(1-\frac{4u(1-2p)}{q(1-q)}\right).
$$
The contribution of the second term on the left of (2) to the
derivative is bounded above by
$$
 2.886\cdot0.907\cdot2\cdot0.057\cdot0.510
       \left(1-\frac{4\cdot0.05\cdot0.57}{0.224}\right)<0.075.
$$
Here $0.187\le p\le0.215$, $q(1-q)<0.224$ and $\beta<0.907$.
The derivative of the first term is $-4bH'(p)<-0.089$.

At $\theta=0.557$ the two margins are respectively in
$(0.00001824,0.00001826)$ and $(0.00007122,0.00007124)$.
All scalar comparisons can be checked with rational endpoints.
For $x\ge1$ and $z=(x-1)/(x+1)$ use
$$
 0\le\ln x-2\sum_{i=0}^{63}\frac{z^{2i+1}}{2i+1}
 \le\frac{2z^{129}}{129(1-z^2)} .
$$
Invert arguments below one. For example one can first enclose
$\gamma$ between $1.58496250072115$ and $1.58496250072116$ and
use the two resulting endpoints in $\ln c$. No subdivision of
the parameter interval is needed. This proves Theorem 1.

Finally use the gap law of bias $0.557$. For every
$1/2<\theta'<0.557$ the strong law gives
$\sup_r(\theta' L_r-r)<\infty$ almost surely, so some fixed finite
upper bound holds with positive probability. The image law is
absolutely continuous by Theorem 1. The speed theorem of Leen
cited in §1 gives $\Theta_\infty\ge\theta'$ and hence
$\Theta_\infty\ge0.557$ by taking the supremum. The transfer to
integers in his Theorem 4(b) proves the corollary. More precisely,
for each strict coefficient in the corollary any
$0<\eta<0.557\gamma$ is admissible. In his transfer theorem take
$\theta'\uparrow0.557$ and $\lambda\uparrow1/(\theta'\ln3)$.
The two limiting quantities are the stated coefficient and
$0.557\gamma$, respectively, and the strict margins absorb the
error in that theorem.
