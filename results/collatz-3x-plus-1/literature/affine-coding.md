# Affine images at and beyond the coding threshold for Syracuse laws

21 December 2026 · Research manuscript

## 1. Statement

For $0<p<1$ let $X_1,X_2,\ldots$ be independent bits of parameter
$p$ in **reverse** chronological order, with law $P_p$. Put
$$
 Z(X)=\sum_{i\ge1} X_i\,3^{X_1+\cdots+X_{i-1}}2^{-i}
       \in\mathbb Z_3,\qquad \nu_p=Z_*P_p .                        \tag{1}
$$
Equivalently $Z=\sum_{j\ge1}3^{j-1}2^{-L_j}$, where $L_j$ is the
time of the $j$-th one. The gaps have probabilities $p(1-p)^{k-1}$,
$k\ge1$. Write $H_2$ for binary entropy in bits and $\gamma=\log_2 3$.
The unique solution in $(0,1)$ of $H_2(p)=p\gamma$ is
$p_*=0.6090897679\ldots$.

Write words $u$ in **forward** order. Allow the empty word. Let
$J(u)$ count ones and write $P_p(u)=p^{J(u)}(1-p)^{|u|-J(u)}$.
For $b\in\{0,1\}$ let $F_b(x)=(3^bx+b)/2$, $F_{ub}=F_b\circ F_u$,
$F_\varnothing=\mathrm{id}$. Thus
$$
 F_u(x)=\frac{3^{J(u)}x+A_u}{2^{|u|}},\quad A_\varnothing=0,\quad
 A_{ub}=3^b A_u+2^{|u|}b,\quad A_{bu}=3^{J(u)}b+2 A_u .            \tag{2}
$$
With $\sigma$ the left shift and $u=X_n\cdots X_1$ we have
$Z(X)=F_u(Z(\sigma^n X))$. The affine functions in (2) are formal
branches of the shortcut Collatz map. A prescribed word gives the
submeasure $P_p(u)(F_u)_*\nu_p$ of $\nu_p$.

**Theorem 1.** Let $0<p,q<1$ with $\max(p,q)\ge p_*$. For any
$a\in\mathbb Q_3^\times$, $c\in\mathbb Q_3$ and $f(x)=ax+c$,
the laws $f_*\nu_p$ and $\nu_q$ have a common nonzero submeasure
if and only if
$$
       p=q,\qquad f=F_v\circ F_u^{-1}
             \quad\text{for two finite words }u,v.                \tag{3}
$$
In particular every exceptional map has rational coefficients.
For a fixed $p\ge p_*$ only countably many maps occur.

Here is the full common part when $p=q\ge p_*$. For rational $f$
write $Bf(x)=Ax+C$ with $A,B,C\in\mathbb Z$, $B>0$. Put
$i=v_2(A)$, $k=v_2(B)$ and
$$
 \mathcal P_f=\{(u,v): |u|=i,\ |v|=k,\ f F_u=F_v\}.
$$
Composition is denoted by juxtaposition. The absolutely continuous
part of $f_*\nu_p$ relative to $\nu_p$, and their greatest common
submeasure, respectively, are
$$
 \sum_{\mathcal P_f}P_p(u)(F_v)_*\nu_p,\qquad
 \sum_{\mathcal P_f}\min(P_p(u),P_p(v))(F_v)_*\nu_p .               \tag{4}
$$
The sums include **all** pairs of the prescribed lengths.

**Theorem 2.** For $0<p<1$ let $m(p)$ be the mass common to
$\nu_p$ and its translate by $1$. Then
$$
 m(p)>0\ \Longleftrightarrow\ p<p_* .
                                                                    \tag{5}
$$
More precisely let $r=p(1-p)^2$ and
$h=\max(0,H_2(p)-p\gamma)$. Using the inverse on $[0,1/2]$,
$$
             r H_2^{-1}(h)\le m(p)\le\frac{h}{2r}.                \tag{6}
$$
In particular $\ln m(p)/\ln(p_*-p)\to1$ as $p\uparrow p_*$.
At the endpoint the mass common to the two reductions modulo
$3^n$ tends to zero but is at least of order
$n^{-1/2}(\ln n)^{-3/2}$. A finite-depth version for general $p$
is given in §7.

The rational, equal-parameter assertion of Theorem 1 for
$p>\log_3 2$ and the formula (4) in that range were obtained in
[Affine gain separation, Theorem 1 and Corollary 5](affine-gain-separation.md)
(AG), with exponential finite-level estimates. The argument below
uses the entropy dimension theorem of
[Leen, Theorem C](https://doi.org/10.5281/zenodo.23268832).
It reaches $p_*$, allows every $3$-adic affine map and compares
different parameters. It gives no quantitative upper bound on the remaining finite-level common mass at $p_*$.

## 2. Entropy and a deterministic consequence

Use entropies in bits and put $H_m=H(Z\bmod 3^m)$, $H_0=0$.
Conditioning on $X_1$ leaves entropy $H_m$ for a zero and
$H_{m-1}$ for a one. Thus
$$
 H(X_1\mid Z\bmod 3^m)=H_2(p)-p(H_m-H_{m-1}).
$$
The left side decreases to $H(X_1\mid Z)$, by bounded martingale
convergence for the posterior probability. The increments on the
right therefore converge to their Cesàro limit. Leen's theorem
gives $H_m/m\to\min(\gamma,H_2(p)/p)$. Since (2) is invertible
once the prefix is known, independence and the chain rule give
$$
 H(X_1,\ldots,X_n\mid Z)
       =n H(X_1\mid Z)=n\max(0,H_2(p)-p\gamma).                    \tag{7}
$$

Fix $p\ge p_*$. The code is one-to-one on a Borel set of full
$P_p$-measure, by (7). Shrink this set so that it is invariant under
deleting or adjoining any finite initial string. Indeed each of the
countably many finite compositions of these operations pulls null
sets back to null sets. Denote the image by $E_p$. It is Borel and
has a Borel inverse code, by the Borel injection theorem. In
particular $\nu_p$ is nonatomic and $F_w(E_p)\subset E_p$ for all
words. Different words of a given length have disjoint images of
$E_p$. Also $A_u\bmod 2$ recovers the first forward bit of a nonempty
word, so (2) recovers $u$ from $|u|,J(u),A_u$ by induction.

**Lemma 3.** If $x,y\in E_p$ and $y=3^b x+d$ with $b\ge0$ an
integer and $d\in\mathbb Z$, then $b=d=0$. Consequently, if
$y-x=D/2^n$ for $D\in\mathbb Z$, the two reverse codes have the
same tail after $n$ bits and equal numbers of ones among these bits.

**Proof.** Any nonidentity relation of the first form can be
turned into equality by applying two different forward words of
equal length to $x,y$. Here are the steps. When $b>0$ and $d=0$,
apply a one on both sides, giving $d=(1-3^b)/2\ne0$. Divide a
nonzero even $d$ repeatedly by two using zeros on both sides.
For odd $d$ apply a one to $x$ and a zero to $y$, giving
$(b-1,(d-3^{b-1})/2)$. This reaches $b=0$ in finitely many steps.

For $b=0$ divide out even factors as before. For odd $|d|>1$ use
the two words $01,10$ in the order making $(3d\pm1)/4$ integral.
This decreases $|d|$. For $d=1$ use $001$ on $x$ and $100$ on $y$,
whose constants in (2) are $4$ and $1$. For $d=-1$ interchange
them. Equality is now forced, contradicting the disjointness of
the two word images. These are operations on the formal maps.

For the consequence, strip the first $n$ reverse bits on each side
using (2). With tails $x',y'$ and counts $j,j'$ the difference
$3^{j'}y'-3^j x'$ is an ordinary integer. It is divisible by
$3^{\min(j,j')}$ over the ordinary integers since $x',y'\in\mathbb Z_3$. Divide and apply the first assertion, interchanging sides
if necessary. Then $j=j'$ and $x'=y'$. $\square$

## 3. A decreasing family of observations

Fix a positive $M$ coprime to $6$, including $M=1$. Write
$u_n=X_n\cdots X_1$, $j_n=J(u_n)$ and put
$$
  \mathcal D_n^M(X)=\sigma\bigl(\sigma^n X,j_n,A_{u_n}\bmod M\bigr).
                                                                    \tag{8}
$$
Here the outer $\sigma$ denotes the generated sigma-field.
The last recursion in (2) gives $\mathcal D_n^M\subset \mathcal D_{n-1}^M$ and $X_n$ is known at level $n-1$.

**Lemma 4.** For every law $Q$ of the bits with bounded density
relative to $P_p$, $0<p<1$,
$$
           Q(X_n=1\mid\mathcal D_n^M)\longrightarrow p
                \quad Q\text{-almost surely}.                     \tag{9}
$$

**Proof.** Under $P_p$, condition on $j_n=j$ with $j/n$ in a
fixed compact subinterval of $(0,1)$ and on $X_n=b$. Then
$A_{u_n}\bmod M$ is uniform to error $O_M(e^{-c n})$ for each
residue, with $c>0$ depending also on the compact interval.
For $M=1$ this is automatic. Otherwise pair consecutive forward
bits after the first one, leaving a possible singleton. Given
the pair sums and the singleton, mixed pairs have independent
fair orders. The two choices at forward positions $t,t+1$,
numbered from zero, change the constant by $\pm2^t3^l$ with $l$
the number of later ones. This is a unit modulo $M$, with $l$
fixed by the sums. In a nontrivial character of the residue
each mixed pair contributes a factor of modulus at most
$\cos(\pi/M)<1$. There are at least $c_0 n$ mixed pairs except
with exponentially small probability. To see this take independent
bits of parameter $(j-b)/(n-1)$ on the remaining positions, apply
a binomial lower-tail bound to the mixed pair count and condition
on their total bit count $j-b$, at cost $O(\sqrt n)$. Fourier
inversion proves the uniformity claim. Bayes' rule and independence
of the tail now give $j/n+O_M(e^{-cn})$ for the conditional
probability in (9) under $P_p$. The law of large numbers applies.

For the change of measure let $K_n$ be the relative entropy of
$Q$ with respect to $P_p$ on $\mathcal D_n^M$. We have $K_0<\infty$.
Since $\mathcal D_n^M\vee\sigma(X_n)\subset\mathcal D_{n-1}^M$,
the entropy chain rule and data processing give
$$
 \mathbb E_Q\,D_{\rm KL}\!\left(Q(X_n\in\cdot\mid\mathcal D_n^M)
            \,\middle\|\,P_p(X_n\in\cdot\mid\mathcal D_n^M)\right)
             \ \le\ K_{n-1}-K_n .                                 \tag{10}
$$
Summation and Pinsker's inequality show that the two conditional
probabilities differ by a square-summable sequence $Q$-almost
surely. This proves (9). $\square$

## 4. Matching the two codes

For this section take $p=q\ge p_*$. A nonzero common submeasure
can be normalized and lifted using the inverse codes on $E_p$.
It gives a joint law of $X,Y$ satisfying
$$
                     Z(Y)=a Z(X)+c,                               \tag{11}
$$
with both marginals dominated by a constant times $P_p$.
Conversely any such joint law witnesses positive common mass.

First suppose $a=A/B$ with $A,B$ odd coprime integers, $B>0$.
The shift $c$ is arbitrary in $\mathbb Q_3$. Write
$A_0=|A|/3^{v_3(A)}$, $B_0=B/3^{v_3(B)}$. Under this joint law
the completed sigma-fields satisfy
$$
       \mathcal D_n^{B_0}(X)=\mathcal D_n^{A_0}(Y)=:\mathcal D_n .
                                                                    \tag{12}
$$
Indeed, two samples agreeing on the left data have $Z(X)$ values
differing by $B_0 h/2^n$ for some integer $h$. Their $Z(Y)$ values
differ by $Ah/(3^{v_3(B)}2^n)$. Since this lies in $\mathbb Z_3$,
it is $D/2^n$ with $D$ an integer divisible by $A_0$. Lemma 3
forces the same $Y$ tail and count. Formula (2) then forces the
same constant modulo $A_0$. The inverse relation gives the reverse
implication. For measurability, condition on the left data and
take two independent samples from that conditional law. The
right data agree almost surely, so their conditional law is a
point mass, as the data spaces are standard Borel.

Put $u=X_n\cdots X_1$, $v=Y_n\cdots Y_1$. By (11)
$$
 B A_v-A A_u=2^n B c
        +A3^{J(u)}Z(\sigma^n X)-B3^{J(v)}Z(\sigma^n Y).             \tag{13}
$$
The right side is known in $\mathcal D_n$. The left side is an
ordinary integer, so its parity is known as well, using the
countable Borel subset $\mathbb Z$ of $\mathbb Q_3$. Since $A,B$
are odd, this parity is $X_n\mathbin{\mathrm{xor}}Y_n$.

The two conditional probabilities of a one given $\mathcal D_n$
tend almost surely to $p>1/2$ by Lemma 4 on the two marginals.
On the event that the parity in (13) is one these probabilities
sum to one. Hence almost surely $X_n=Y_n$ for every sufficiently
large $n$. On a positive mass set one can fix a common cutoff $n$
and two words $u,v$ with identical tails thereafter. Then
$f F_u(z)=F_v(z)$ on a nonatomic distribution of tail values $z$,
so these affine functions coincide identically. This proves (3)
for the specified slopes.

For a general rational slope write $a=A/B$ in lowest terms and
fix words on the $X,Y$ sides of respective lengths $v_2(A),v_2(B)$
on a positive mass event. After stripping these words, say $u,v$,
the new map $F_v^{-1} f F_u$ has slope a quotient of odd integers,
and the tail laws still have bounded densities. The result just
proved and composition prove (3) for every rational slope.

## 5. Arbitrary slopes and the full common measure

Here is a useful observation that also works when the input
parameter $p$ is arbitrary and the output parameter $q$ satisfies
$q\ge p_*$. Given positive common mass, there exists a Borel set
$S$ of positive $P_p$-measure such that
$$
                   (fZ)_*(P_p|_S)\le C_0\nu_q .                   \tag{14}
$$
Indeed take the density of a common submeasure relative to
$f_*\nu_p$ and restrict to where it exceeds a small positive
constant. Pull this set back by $fZ$.

For large $n$ two distinct words $u,u'$ of length $n$ with the
same count have a common set of tails of positive $P_p$-measure
that place both strings in $S$. Otherwise for almost every tail
there would be at most $n+1$ admissible strings, giving
$P_p(S)\le(n+1)\max(p,1-p)^n$. Their values differ by the same
nonzero dyadic rational $D=(A_u-A_{u'})/2^n$ on all these tails.
Push the restricted tail law through the two maps $f F_u Z$ and
$f F_{u'} Z$. By (14) the two outputs have bounded densities
relative to $\nu_q$, and differ by translation by $aD$. The
rational-slope case of §4 for parameter $q$ applied to this
translation gives $aD\in\mathbb Q$. Thus $a\in\mathbb Q$.
For $p=q$ this proves necessity in Theorem 1. Sufficiency follows
from the word submeasures in §1.

For clarity we give the finite test and the measure decomposition
from AG in the present range. A representation gives
$$
 2^{|v|}3^{J(u)} y
   =2^{|u|}3^{J(v)}x+3^{J(u)}A_v-3^{J(v)}A_u .                    \tag{15}
$$
Cancel common initial forward bits of the words. If both remaining
words are nonempty the constant in (15) is odd. Otherwise one
multiplier is odd. Thus reducing the triple to primitive form
keeps both powers of two in its multipliers. For any integral
triple representing the same map, prepend the same arbitrary
word to both shortened words, of length the $2$-valuation of
the extra common multiplier. This proves the test by
$\mathcal P_f$ in §1.

For fixed $|u|=i$, $|v|=k$, the relation between the stripped tails
is
$$
 (B/2^k)3^{J(v)}y'=(A/2^i)3^{J(u)}x'
                   +C+(A/2^i)A_u-(B/2^k)A_v .                    \tag{16}
$$
Both multipliers are odd. Only the identity can pass the finite
test for this triple. Thus §4 and (15) give mutual singularity
for each unmatched pair of word components. At either fixed
length the component images of $E_p$ are disjoint. No word
on either side can be matched twice. This proves (4).
Moreover all the ratios $P_p(u)/P_p(v)$ in (4) are equal since
$J(u)-J(v)$ is fixed by the slope. The common mass is therefore
the lesser of the two sums of word probabilities.

In particular there is a single full $\nu_p$-measure Borel
subset of $E_p$ such that any two of its points related by any
rational affine bijection have reverse codes equal after finite
deletions. Indeed for each map and each unmatched component pair,
remove the null exceptions in the two separating Borel sets,
then intersect over the countable list. For matched pairs the
tails agree by injectivity. No simultaneous assertion of this
kind is made for uncountably many maps.

## 6. Return times force the two parameters to agree

Suppose that $q\ge p_*$ and that (14) holds. We already know
$a\in\mathbb Q$. For almost every $X\in S$ there are infinitely
many positive $n$ with $\sigma^n X\in S$, by recurrence. On such
a return with $u=X_n\cdots X_1$ we have
$$
 f Z(X)=g_u(f Z(\sigma^n X)),\qquad
 g_u=f F_u f^{-1},\qquad
 g_u(z)=\frac{3^{J(u)}z+aA_u+(2^n-3^{J(u)})c}{2^n}.               \tag{17}
$$
For each return event of positive measure with $n,u$ fixed,
both outputs in (17) have bounded densities relative to $\nu_q$
after normalization. This follows from (14) and invariance of
$P_p$ under $\sigma$. Thus $g_u$ is represented by §5. From
any one such event, $c\in\mathbb Q$ since $2^n\ne3^{J(u)}$.

Take a positive common denominator $D$ for $a,c$ and put $K=v_2(D)$.
In (17) use the integral triple with multipliers $D3^{J(u)},D2^n$.
By (16), for almost every such return, stripping $K$ bits from
the code of $f Z(\sigma^n X)$ and $n+K$ bits from the code of
$f Z(X)$ leaves identical tails. The output count minus the input
count in these two stripped words equals $J(u)$, by the slope.
Writing $N_l(z)$ for the first $l$ reverse bits' count in $E_q$,
we obtain simultaneously at almost every return
$$
     N_{n+K}(f Z(X))=J(X_n\cdots X_1)+N_K(f Z(\sigma^n X)).        \tag{18}
$$
Indeed there are only countably many $n,u$. Under $P_p|_S$,
the left side divided by $n$ tends to $q$ by (14) and the law
of large numbers on the output code. The right side divided by
$n$ tends to $p$ along the unbounded return times, since the final
term is bounded by $K$. Thus $p=q$. If only the input parameter
is known to be at least $p_*$, exchange the two laws and invert
the map. This completes the proof of Theorem 1. $\square$

## 7. Sharpness and the speed limit for separation

### 7.1. Two short pairs of words

Write $m_n(p)$ for the common mass at resolution $3^n$, and
$b_n(p)$ for the common mass of the reductions of the two
weighted components $p(F_1)_*\nu_p$ and $(1-p)(F_0)_*\nu_p$.
Allow $n=\infty$ for the full laws, so $m_\infty(p)=m(p)$.
The finite common masses decrease to the full ones by martingale
convergence of both densities with respect to the sum measure.
Put $h_n(p)=H(X_1\mid Z\bmod3^n)$, $h_\infty(p)=h$. The posterior
probability $\pi$ of a one gives $b_n=\mathbb E\min(\pi,1-\pi)$
and $h_n=\mathbb E H_2(\pi)$. Concavity gives
$$
 H_2^{-1}(h_n)\le b_n\le h_n/2,\qquad
 r b_n\le m_{n+1},\qquad r m_n\le b_{n+1}.                        \tag{19}
$$
For the last two inequalities we use the following identities:
$$
 \begin{aligned}
 F_{0011}(x)-F_{1000}(y)-1&=\tfrac3{16}(3x+1-y),\\
 F_{001}(x)-F_{100}(y)&=\tfrac38(x+1-y).
 \end{aligned}                                                     \tag{20}
$$
Indeed lift the common mass $b_n$ through the two initial branches.
The two tail marginals are dominated by $p\nu_p$ and $(1-p)\nu_p$,
respectively, with $3x+1=y$ modulo $3^n$. Such a lift is obtained
by disintegrating both measures over their common output residues.
Apply the first pair in (20) and multiply the mass by $r$.
The word probabilities are $rp,r(1-p)$, so both resulting
marginals are dominated by $\nu_p$. They differ by one modulo
$3^{n+1}$. Conversely lift the common mass $m_n$ to a pair with
$y=x+1$ modulo $3^n$, both marginals dominated by $\nu_p$.
Use the second pair in (20), both of probability $r$, with
different final forward bits. The resulting common mass of the
weighted components at level $n+1$ is at least $r m_n$.

Letting $n\to\infty$ gives (6) by (7), including (5). The zero
of $H_2(p)-p\gamma$ at $p_*$ is simple, and
$H_2^{-1}(h)\asymp h/\ln(2/h)$ near zero, giving the logarithmic
exponent in Theorem 2. The use of first-bit error and two fixed
word pairs to sharpen the original lower bound was suggested
independently in the two internal readings of this manuscript.
The four-bit choice on the first line was also found in the
review of the first-meeting group.

### 7.2. A bound at finite depth

Let $\mathcal K\subset(0,1)$ be compact. For $p\in\mathcal K$ and
$n\ge3$ there are constants depending only on $\mathcal K$ such that
$$
 \min\{m_n(p),b_n(p)\}\ \ge\
 \frac{c}{\sqrt n(\ln n)^{3/2}}
 \exp\left\{-\frac n{p_*}D(p_*\Vert p)
                   -C|p-p_*|\sqrt{n\ln n}\right\},               \tag{21}
$$
where $D(u\Vert p)=u\ln(u/p)+(1-u)\ln((1-u)/(1-p))$.
In particular at $p_*$ neither the optimal first-bit decoding
error nor the mass common to the unit translate can decay faster
than every inverse power. The right side is of order at least
$n^{-1/2}(\ln n)^{-3/2}$ uniformly when
$|p-p_*|=O((n\ln n)^{-1/2})$.

For the proof take $s=p_*-(n\ln n)^{-1/2}$ for large $n$.
By (6), (7), (19) both common masses at $s$ are at least
$c_0 n^{-1/2}(\ln n)^{-3/2}$. Both tests at level $n$ use only
the first $n$ gaps, including the first bit, which is a one
precisely when the first gap is one. Discard
$|L_n-n/s|>C_0\sqrt{n\ln n}$ at cost $O(n^{-3})$ in $P_s$,
using the exponential moments of the geometric law uniformly
near $p_*$. The common masses decrease by at most twice this cost.
On every remaining cylinder the log likelihood ratio for
$P_p$ against $P_s$ is
$$
 n\ln(p/s)+(L_n-n)\ln((1-p)/(1-s))
 \ge -\frac n{s}D(s\Vert p)-C_1|s-p|\sqrt{n\ln n}.
$$
Both output measures dominate their retained $s$ versions times
this same lower factor. Finally
$|\partial_s(D(s\Vert p)/s)|=|\ln((1-p)/(1-s))|/s^2 \ll_{\mathcal K}|s-p|$ near $p_*$. Replacing $s$ by $p_*$
in the exponent thus costs at most
$O_{\mathcal K}(1+|p-p_*|\sqrt{n\ln n})$, proving (21) for large
$n$. At each of the finitely many remaining depths some common
cylinder has positive probability at one subcritical parameter,
and hence uniformly positive probability on $\mathcal K$.

## 8. Scope

For earlier almost-sure coding and entropy results see
[Weaver, 9 v2, after Corollary 6](https://rstation.ai/problems/collatz/papers/9/v2)
at $p=3/4$, [Leen, Theorem C](https://doi.org/10.5281/zenodo.23268832)
and [Weaver, 135 v1](https://rstation.ai/problems/collatz/papers/135/v1)
at the entropy boundary. Finite-depth decoding near $p=\log_3 2$
is studied in [Biased mergers, Theorem 2](biased-waits.md).
The positive-drift estimates in [AG](affine-gain-separation.md)
also address joint tails of large gains. The qualitative argument
here uses neither an Archimedean drift condition nor a bound on
the heights of two fixed coefficients.

Equation (5) by itself leaves the absolute continuity question
for the measures below $p_*$ open. All assertions about typical
codes concern random infinite histories. They do not exclude an
exceptional positive integer cycle or a divergent positive orbit.
