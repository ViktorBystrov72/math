# Rényi dimensions of Syracuse series and bounded normalized moments

21 December 2026 · Research manuscript

Let $a\ge3$ be odd. For independent identically distributed positive
integer gaps $g_j$ with common probabilities $p_g$ put
$$
 L_i=g_1+\cdots+g_i,\qquad
 Y_n=\sum_{i=1}^n a^{i-1}2^{-L_i},\qquad
 Y=\sum_{i\ge1}a^{i-1}2^{-L_i}\in\mathbb Z_a .                    \tag{1}
$$
Here $\mathbb Z_a$ denotes the inverse limit of $\mathbb Z/a^n\mathbb Z$.
It can have several prime factors. The law of $Y\bmod a^n$ is denoted
by $\mu_n$. It depends only on $Y_n$. The unit $2^{-L_i}$ is well
defined since $a$ is odd. We use natural logarithms except where a
base is displayed.

For a discrete probability $\pi$ write
$$
 Z_s(\pi)=\sum_x\pi(x)^s,\qquad
 H_s(\pi)=\frac{-\ln Z_s(\pi)}{s-1}\quad(1<s<\infty),\qquad
 H_\infty(\pi)=-\ln\max_x\pi(x).
$$
We compute the dimension for **each** of these orders. The logarithm
of the largest cylinder mass is one endpoint of the result.

**Theorem 1.** Suppose $\mathbb E e^{c g_1}<\infty$ for some $c>0$.
With $H_1$ the Shannon entropy in nats, for every $1\le s\le\infty$,
$$
              \lim_{n\to\infty}\frac{H_s(\mu_n)}n
                     =\min\{\ln a,H_s(p)\}.                      \tag{2}
$$
More generally, retain $a$ throughout (1) and take any divisor $d>1$
of $a$ with $\gcd(d,a/d)=1$. The result holds with $\ln d$ on the
right for the laws of $Y\bmod d^n$. Section 7 gives the extension
to an arbitrary division base coprime to $a$, with one translation
for each nonzero digit. In particular the upper bound for every
Rényi dimension in [400 v1, Theorem 1B(2)](https://rstation.ai/problems/collatz/papers/400/v1)
using the single-letter entropy is attained after taking the minimum
with one.

For the geometric law $p_g=(1-q)q^{g-1}$, $0<q<1$, put
$$
 \lambda(q,s)=\frac{(1-q)^s}{1-q^s},\qquad
 U_n(q,s)=\lambda(q,s)^{-n}Z_s(\mu_n),\qquad
 Q_n^{(q)}(x)=(1-q)^{-n}\mu_n(x).                                \tag{3}
$$
We take $\mu_n(x)$ at the reduction of $x$ when necessary.

**Theorem 2.** Write $u_{\rm b}=1-1/\log_2 a$.

* If $1<s<\infty$, $\lambda(q,s)>a^{1-s}$ and $q^s<u_{\rm b}$,
  then $U_n(q,s)$ increases to a finite limit in $[1,\infty)$.
* For $q<1-1/a$,
$$
                1\le\|Q_n^{(q)}\|_\infty\ll_{a,q}1 .              \tag{4}
$$
  For $q>1-1/a$ this norm grows exponentially.

For $a=3$ under the two strict inequalities in the first part,
[Exponential convergence, Theorems 1–2](exponential-renewal.md)
now gives an exponentially small error in the finite limit. For
$q<2/3$ the description of all points with positive limiting
$Q_n^{(q)}$ in [Large moments, Theorem 3](tilted-cylinder-bounds.md)
extends to that entire open interval. Section 6 gives the details.

## 1. Relation to dimension and separation results

[Leen, Theorems C and D](https://doi.org/10.5281/zenodo.23268832)
give the Shannon dimension for the geometric law at $a=3$ and an
obstruction to square integrability. The obstruction includes the
case $q=1/2$, where the exponent of the normalized Haar second
moment vanishes but the moment grows at least linearly. See also
[146 v1](https://rstation.ai/problems/collatz/papers/146/v1)
on the order in this case. Formula (2) for $s>1$ gives the exact
exponential rate on both sides of the corresponding threshold for
that order. For $a=3,\ q=1/2$, the spectrum is already in
[9 v2, §7, Theorems 8–9](https://rstation.ai/problems/collatz/papers/9/v2).
See [El Jaouhari, §§5.4–5.5](https://doi.org/10.5281/zenodo.23377671)
for the sharp density integrability range, with energy normalized
on the units, and [the discussion on post 202](https://rstation.ai/r/collatz/posts/202#comment-Qv31on4FwXO6rUZY)
for the distinct first-entry law. In general (2) gives
$$
 \lim_{n\to\infty}\left(a^{(s-1)n}Z_s(\mu_n)\right)^{1/n}
                      =\max\{1,a^{s-1}\lambda(q,s)\}.
$$
Zero exponential growth of the Haar moment alone does not give
a density. Examples at the Shannon boundary are in
[135 v1](https://rstation.ai/problems/collatz/papers/135/v1).

The strategy is related to [Shmerkin's inverse theorem for convolution](https://doi.org/10.4007/annals.2019.189.2.1)
and to the conditional digit argument in Leen's proof of Theorem C.
Theorem 6.2 of Shmerkin concerns the real line.
[Hare and Vávra](https://arxiv.org/abs/2307.07375v2) study finite
systems over a prime field completion with contraction factors
of the form $\pm p^k$. The changing unit factor in (1) need not
have that form. Here an exact identity for relative entropy under a change of law
gives a direct proof on finite cyclic groups. A translation preserving
a distribution modulo a prime power, with increment prime to the
prime, forces uniformity on the whole group. For several primes we
apply this observation on a subgroup and keep the cost of the other
factors by induction. We use no external dimension or inverse theorem.

## 2. Conditional probabilities on blocks of digits

Fix a finite $s>1$. Write $\mu_{d,n}$ for the projection in Theorem 1
and set $h_{d,n}=H_s(\mu_{d,n})$. Include the conventions
$h_{1,n}=h_{d,0}=0$. At depth $i$ choose the representative
$0\le z<d^i$ of the lower digits. Given a gap prefix of length $i$
yielding $z$, the next $k$ digits have the law of
$$
 \frac{Y_i-z}{d^i}+(a/d)^i2^{-L_i}Y'\pmod {d^k},
$$
where $Y'$ is an independent copy of $Y$. Division in the first
term is exact in $\mathbb Z_d$. The coefficient of $Y'$ is a unit.
Hence conditional on $z$ alone, the law is a mixture of translations
and unit multiples of $\mu_{d,k}$. The same observation applies
after projection to any divisor $e$ of $d$ with $\gcd(e,d/e)=1$.
By convexity of the power sum, for such a conditional block law $m$,
$$
        H_s(m\bmod e^k)\ge h_{e,k},\qquad
        h_{d,i+k}\ge h_{d,i}+h_{d,k}.                            \tag{5}
$$
For the second inequality sum the conditional power sums weighted
by the $s$-th powers of the masses of the lower digits.

Consequently $h_{d,n}/n\to\tau_d=\sup_{n\ge1} h_{d,n}/n$.
There are $d^n$ residues, and the residue is a function of the
first $n$ letters. Therefore $\tau_d\le\min\{\ln d,H_s(p)\}$.
Suppose for a contradiction that strict inequality holds, taking
a smallest such divisor $d$. For every proper divisor $e$ as above
we have $\tau_e=\min\{\ln e,H_s(p)\}$. In particular
$$
     \Delta=\min_{e\mid d,\ e<d,\ (e,d/e)=1}
             (\ln(d/e)+\tau_e-\tau_d)>0.                         \tag{6}
$$
For $e=1$ the summand is $\ln d-\tau_d$. Write $\mu_N=\mu_{d,N}$
temporarily in §§3–4.


## 3. Convolution on one cyclic group

**Lemma 3.** Under the strict inequality assumed in §2, for each
$\epsilon>0$ there is $c_\epsilon>0$ such that whenever $N$ is large
and $\nu$ is a probability on $\mathbb Z/d^N\mathbb Z$ with
$\|\nu\|_\infty\le e^{-\epsilon N}$,
$$
          Z_s(\mu_N*\nu)\le e^{-c_\epsilon N} Z_s(\mu_N).          \tag{7}
$$
One may replace $\mu_N$ by any translate or unit multiple of it,
by making the inverse change on the convolution.

**Proof.** Otherwise along a sequence $N\to\infty$ put
$\mu=\mu_N$, $\rho=\mu*\nu$ and suppose
$\ln(Z_s(\mu)/Z_s(\rho))=o(N)$. Write $\widehat m=m^s/Z_s(m)$
for any discrete probability $m$, $H$ for Shannon entropy, and
$D(P\Vert Q)$ for relative entropy. Introduce the joint law
$$
 P(X=x,B=b)=\frac{\mu(x)\nu(b)\rho(x+b)^{s-1}}{Z_s(\rho)},
                        \qquad S=X+B .
$$
In particular $S$ has law $\widehat\rho$. Taking expectations of
the two log likelihood ratios gives the exact identity
$$
 D(P_{X,B}\Vert\widehat\mu\otimes\nu)
 +(s-1)D(P_{S,B}\Vert\widehat\rho\otimes\nu)
                       =\ln\frac{Z_s(\mu)}{Z_s(\rho)}.            \tag{8}
$$
Indeed the variable terms in the first log ratio are
$(s-1)\ln(\rho(S)/\mu(X))$, and in the second they are
$\ln(\mu(X)/\rho(S))$. Both divergences are $o(N)$. Projection
onto $B$ now gives
$$
       H_P(B)=\mathbb E_P[-\ln\nu(B)]-D(P_B\Vert\nu)
                                          \ge\epsilon N-o(N).
$$
The first divergence in (8) is at least the mutual information
of $X,B$, whence $H_P(B\mid X)\ge\epsilon N-o(N)$.

Inspect digits starting at the least significant one. At any
position $i=0,\ldots,N-1$, the past consists of $X,B\bmod d^i$,
equivalently $S,B\bmod d^i$. Denote the next $k$ digits by
$X_i^{[k]},B_i^{[k]},S_i^{[k]}$, with $i+k\le N$. Throughout
the following discussion all block laws are conditional on this
past. In particular
$$
             S_i^{[k]}=X_i^{[k]}+B_i^{[k]}+c_i\pmod {d^k},
                    \qquad c_i\in\{0,1\}
$$
with fixed carry. The sum over positions of the expected entropies
of $B_i^{[1]}$ is at least $H_P(B\mid X)$ by the chain rule.
Since each is at most $\ln d$, a positive fraction of the position
and past pairs have
$$
                         H_P(B_i^{[1]})\ge\epsilon/2 .            \tag{9}
$$
Fractions here average over uniform positions and the law of the
past. For example we can use $\epsilon/(4\ln d)$ for large $N$
in the nonvacuous range. The conclusion persists, with a smaller
fixed fraction, on omitting the last $k-1$ positions for fixed $k$.

For each fixed $k$, on all but a vanishing fraction of these pairs,
both conditional mutual informations
$$
 I_P(X_i^{[k]}\,;\,B_i^{[k]}),\qquad
 I_P(S_i^{[k]}\,;\,B_i^{[k]})
$$
tend to zero. More precisely, the fraction where either exceeds
any fixed positive tolerance tends to zero. To see this, partition
the digits into disjoint length-$k$ blocks with possibly shorter
initial and final blocks. The chain rule in (8) bounds the sum
of the expected mutual informations by $o(N)$, since both reference
laws have independent coordinates even after fixing their respective
pasts. Use all $k$ choices of the initial offset. This gives $o(N)$
also for the overlapping blocks, with $k$ fixed.

Here is the cost of a block. Write $\alpha$ for the conditional
law of $X_i^{[k]}$ under $P$ and $m$ for the law of those digits
under $\mu$ given the same lower digits of $X$. Define
$$
   C(\alpha,m)=\frac{s\sum_x\alpha(x)(-\ln m(x))-H(\alpha)}{s-1}
            =H(\alpha)+\frac{s}{s-1}D(\alpha\Vert m).
$$
The alternative identity
$C(\alpha,m)=H_s(m)+D(\alpha\Vert\widehat m)/(s-1)$
and (5) give $C(\alpha,m)\ge h_{d,k}$. For **each** partition
into blocks the sum of the expected costs, including the shorter
blocks with their own lengths, satisfies
$$
             \sum_{\rm blocks}\mathbb E_P C(\alpha,m)
                             \le h_{d,N}+o(N).                    \tag{10}
$$
In fact, expand the first divergence in (8) using
$-\ln\widehat\mu(X)=s(-\ln\mu(X))+\ln Z_s(\mu)$. Expand
$\mu(X)$ and $\nu(B)$ by conditional probabilities and
$H_P(X,B)$ by joint block entropies. The terms beyond
$(s-1)(\sum\mathbb E_P C-h_{d,N})$ are nonnegative conditional
divergences of the $B$ blocks given the past and the current
$X$ block, against the corresponding $\nu$ laws given the past of
$B$. This proves (10).

We claim that for every sufficiently large fixed $k$, on (9)
with both mutual informations sufficiently small in terms of $k$,
$$
                    C(\alpha,m)\ge k(\tau_d+\Delta/2).           \tag{11}
$$
First take both mutual informations zero. Independence of the
$X$ block and the $B$ block makes the conditional law of the $S$
block at $B_i^{[k]}=b$ a translate of $\alpha$ by $b+c_i$.
Independence of the $S$ and $B$ blocks makes all these translates
equal. By (9) some two such $b$ differ modulo $d$. Thus $\alpha$
is invariant under a translation by some $v\not\equiv0\bmod d$.

Write $d=b_0e$, putting into $b_0$ exactly the prime powers
$\ell^j\Vert d$ for which $\ell^j\nmid v$. Then $b_0>1$.
The subgroup generated by $v$ modulo $d^k$ contains a subgroup
of size at least $b_0^{k-1}$ acting trivially modulo $e^k$.
Indeed, multiply $v$ by $e^k$ and use the orders of its components
modulo $\ell^{jk}$ for $\ell\mid b_0$. The distribution $\alpha$
is uniform within each orbit of that subgroup. If bars denote
projection modulo $e^k$, then
$$
 \begin{aligned}
 H(\alpha)&\ge H(\bar\alpha)+(k-1)\ln b_0,\\
 C(\alpha,m)&\ge (k-1)\ln b_0+C(\bar\alpha,\bar m)
                         \ge (k-1)\ln b_0+h_{e,k}.
 \end{aligned}
$$
The second line uses data processing for relative entropy and (5).
By (6), for all large $k$ the last bound is at least
$k(\tau_d+3\Delta/4)$ uniformly in the finitely many choices of
$e$. This proves (11) with slack at exact independence. For fixed
$k$ it extends to a positive tolerance by compactness on finite
alphabets. In a limiting sequence we can fix the carry. Condition
(9) and the bounds (5) on $m$ and its projections are closed,
and $C$ is lower semicontinuous, including at zero masses.
This proves the claim.

Average (10) over the $k$ offsets. A fraction bounded below
independently of $k$ satisfies (11) once $N$ is large in terms
of $k$, by (9) and (8). All other full blocks cost at least
$h_{d,k}$. The short blocks have nonnegative cost. Divide by $N$
and let $N$ tend to infinity along the sequence. Since
$h_{d,k}/k\to\tau_d$, choosing $k$ sufficiently large contradicts
(10). This proves Lemma 3. $\square$


## 4. Extra digits distinguish the prefixes

Consider the first $n$ letters. Cut off $L_n>Cn$ for a large
constant $C$. The mass discarded is $O(e^{-An})$ for any prescribed
$A$ on choosing $C$ accordingly, by the exponential moment.
At a fixed total $l\le Cn$ the integers
$$
          2^lY_n=\sum_{i=1}^n a^{i-1}2^{l-L_i}
                                                 < n a^n 2^l
$$
are different for distinct words. Subtract the last term
$a^{n-1}$, whose predecessor makes the exact power of two in the
remainder $2^{g_n}$. Divide by it and repeat until the total fixes
the remaining first gap. Thus for $m=Kn$ with a sufficiently large
fixed positive integer $K$, reduction modulo $d^{n+m}$ still
distinguishes the words at each fixed total.

Partition the kept prefixes by $(z,l)=(Y_n\bmod d^n,L_n)$.
Let $b_{z,l}$ be the mass of such a group. Given the group,
the remaining $m$ digits of the full series have a law
$$
       \nu_{z,l} * ((a/d)^n2^{-l}\mu_m),
$$
where the factor on $\mu_m$ denotes scalar pushforward.
Here $\nu_{z,l}$ is the conditional law of $(Y_n-z)/d^n\bmod d^m$,
with $0\le z<d^n$. Its atoms are precisely the conditional
probabilities of the individual words by the preceding injection.

Call a nonempty group bad if
$\|\nu_{z,l}\|_\infty>e^{-\eta n}$ with $\eta>0$ small.
In each bad group one prefix has probability greater than
$b_{z,l}e^{-\eta n}$. These prefixes are distinct across groups,
so
$$
      \sum_{\rm bad} b_{z,l}^s
           \le e^{s\eta n} Z_s(p)^n
           \le e^{-c_1 n} Z_s(\mu_n)                             \tag{12}
$$
for some $c_1>0$, by $\tau_d<H_s(p)$ and small enough $\eta$.
For good groups Lemma 3 applies with $\epsilon=\eta/K$.
In bad groups convolution by a probability cannot increase the
power sum. To add the groups at a fixed $z$, use
$(\sum_{l\le Cn}v_l)^s\le(Cn)^{s-1}\sum_l v_l^s$ for nonnegative
$v_l$. Finally $\sum b_{z,l}^s\le Z_s(\mu_n)$ and the discarded
measure has power sum $O(e^{-sAn}Z_s(\mu_m))$. For the latter,
condition on the entire discarded prefix and use convexity for the
mixture of the unit multiples of $\mu_m$ on their respective fibres,
then restore the $s$-th power of the discarded mass. Consequently
$$
 Z_s(\mu_{n+m})\le
   2^{s-1}(Cn)^{s-1}(e^{-c_1n}+e^{-c_\epsilon m})
             Z_s(\mu_n) Z_s(\mu_m)+O(e^{-sAn}Z_s(\mu_m)).         \tag{13}
$$
Taking $sA>(s-1)\ln d$ suffices independently of $K$. We obtain
$Z_s(\mu_{n+m})\le e^{-c_2 n} Z_s(\mu_n) Z_s(\mu_m)$ for large
$n$, contrary to $h_{d,j}=\tau_d j+o(j)$ at $j=n,m,n+m$.
This proves (2) for finite orders.

For any probability $\pi$ one has
$(1-1/s)H_s(\pi)\le H_\infty(\pi)\le H_s(\pi)$.
Apply these inequalities at each depth and let $s\to\infty$.
They also give $H_s(p)\to H_\infty(p)$. At $s=1$ use the upper
bound by the alphabet size and the word entropy, and the lower
bound $H_1(\mu_{d,n})\ge H_s(\mu_{d,n})$ for each $s>1$. Taking
$s\downarrow1$ gives equality since $p$ has finite entropy by
the exponential moment. This proves Theorem 1.

## 5. A bound at the diagonal scale

We prove Theorem 2. The next stopping argument is a version of
[Large moments, §2](tilted-cylinder-bounds.md) with the auxiliary
norm furnished by Theorem 1. Restore the full modulus $a^n$.
Reverse the order of the gaps, writing $D_i$ for their cumulative
totals in this new order, $D_0=0$ and $h_i=D_i-i$. Then the residue
and a real number attached to the word are
$$
      \tau_i=2^{-D_i}N_i\bmod a^i,\qquad
      V_i=N_i/a^i,\qquad
      N_i=\sum_{j=0}^{i-1}a^{i-1-j}2^{D_j}.                      \tag{14}
$$
At each length, $\tau_i$ has law $\mu_i$. Use the counting norm
on the finite group. For fixed $1<s<\infty$ define
$$
 B_i(q)=(1-q^s)^{i/s}\|Q_i^{(q)}\|_s=U_i(q,s)^{1/s},
$$
and at infinity use $B_i(q)=\|Q_i^{(q)}\|_\infty$. In this section
set $q^\infty=0$ and $1/\infty=0$. Under the strict hypotheses,
choose $q'>q$ sufficiently close that the diagonal term still
dominates, meaning $\lambda(q',s)>a^{1-s}$ at finite $s$ and
$1-q'>1/a$ at infinity. Theorem 1 gives
$$
                         B_i(q')=\exp(o(i)).                     \tag{15}
$$
Choose $\delta$ so that $q^s/(1-q^s)<\delta<\log_2 a-1$.
This is possible by the drift hypothesis, also at infinity.
Taking $q'$ even closer if needed, we have
$$
     \left(\frac{1-q^s}{1-(q')^s}\right)^{1/s}(q/q')^\delta<1 .   \tag{16}
$$
Indeed, at finite order the derivative of the log of the left
side with respect to $\ln q'$ at $q'=q$ is
$q^s/(1-q^s)-\delta$.

Stop a word at the first $i$ with $h_i>A+\delta i$, for $A>0$
to be chosen. Words not yet stopped and those just stopped have
$V_i\ll_\delta 2^A$, by (14) and the geometric series over
$j<i$. At fixed $i,h_i$ the different words in a residue have
different $N_i$ by the injection in §4 and those integers are
congruent modulo $a^i$. Thus their number is $O_\delta(2^A)$.
The contribution from unstopped words to $B_n(q)$ is
$O_{q,\delta}(2^A)$. Indeed in each occupied residue sum $q^{h_n}$
from the smallest unstopped value, say $h(z)$. At finite order,
$\sum_z(1-q^s)^n q^{s h(z)}\le1$ by taking a single word in each
such residue under the geometric law of ratio $q^s$.

At the first stop $i$ with $h_i=h$ let $m_{i,h}(z)$ count the
stopped prefixes of residue $z$. For a fixed suffix $v$ of
length $n-i$ the residue of the full word $wv$ is
$$
        2^{-D(v)}N(v)+a^{n-i}2^{-D(v)}\tau_i(w)\pmod {a^n}.
$$
At fixed low $n-i$ digits this permutes the remaining $i$ digits.
By the triangle inequality over the suffixes in that low residue,
then the norm over low residues, and finally the triangle inequality
over $i,h$,
$$
 B_n(q)\le C_{q,\delta}2^A+
     \sum_{\substack{1\le i\le n\\h>A+\delta i}}
       (1-q^s)^{i/s} q^h\|m_{i,h}\|_s B_{n-i}(q).                \tag{17}
$$
Since $(q')^h m_{i,h}\le Q_i^{(q')}$ pointwise, each coefficient
of $B_{n-i}(q)$ is bounded by
$$
     \left(\frac{1-q^s}{1-(q')^s}\right)^{i/s}
             (q/q')^h B_i(q').
$$
Summing over $h$ gives $O((q/q')^A e^{-c i})$ by (15)–(16).
Choose $A$ so the sum over all $i$ is less than $1/2$. Induction
proves boundedness. At finite order $U_n$ is nondecreasing, since
each fixed additional gap maps the old residues injectively into
the next level and $(\sum x_j)^s\ge\sum x_j^s$ for $x_j\ge0$.
At infinity the all-one word gives the lower bound in (4).
For $1-q<1/a$ the mean of $Q_n^{(q)}$ already grows exponentially.
This proves Theorem 2.


## 6. Consequences for the ternary law

Take $a=3$. For $1<s<\infty$ under the two strict hypotheses
of Theorem 2, put $u=q^s$. By continuity there exists $s'>s$
such that $\lambda(u^{1/s'},s')>3^{1-s'}$. The other condition
is unchanged. Thus $\sup_n U_n(u^{1/s'},s')<\infty$, exactly
condition (4) of [Exponential convergence](exponential-renewal.md).
Its Theorem 2 gives
$$
        U_n(q,s)=U_\infty(q,s)+O(e^{-cn}),\qquad
                        1\le U_\infty(q,s)<\infty.              \tag{18}
$$
In particular the drift condition here follows from the strict
diagonal inequality for $s\ge2$. In fact if $G$ has geometric
ratio $u$, then
$$
             \lambda(u^{1/s},s)^{-1/s}
                       =\sum_g\Pr(G=g)^{1/s}.
$$
As $s$ increases, the corresponding Rényi entropy of order $1/s$
of $G$ increases, by convexity of the log power sum. The strict
diagonal condition is that this entropy be less than $\ln3$.
For $s\ge2$ the same condition thus holds at $2$, which says
$u<1/4$. This is below $1-1/\log_2 3$.

At infinity, choose $q<q'<2/3$. For any family of words at a
fixed residue with $\sum(g_i-1)\ge A$, (4) yields
$$
             \sum_w q^{\sum(g_i-1)}
                       \ll_{q'}(q/q')^A.                         \tag{19}
$$
This supplies (13) of [Large moments, §5](tilted-cylinder-bounds.md).
The rest of that section uses only (19) and the uniform bound
at $q'$. Thus for every $x\in\mathbb Z_3$,
$$
          \lim_n Q_n^{(q)}(x)=
                 L_q\!\!\sum_{\substack{w\ {\rm reduced}\\F_w(-1)=x}}
                                     q^{\sum_{g\in w}(g-1)} ,
                 \qquad L_q=\lim_n Q_n^{(q)}(-1)\in[1,\infty).     \tag{20}
$$
Here $F_g(y)=2^{-g}(1+3y)$, $F_w$ is the composition in series
order and a reduced word is empty or ends in a letter greater than
one. In particular (20) vanishes at every positive integer. The
rates in (14)–(17) there hold with these $q,q'$ as well. This
does not identify the largest cylinder at each depth for this
whole range. For $q\le1/2$ the separate paper
[The largest ternary Syracuse cylinder](../ternary-maximum.md)
locates it and gives a uniform gap.

There is a useful interpretation in terms of tilted dimension.
The endpoint $q=2/3$ of (4) corresponds to geometric success
probability $1/3$, whereas the second moment relative to Haar
changes its exponential rate at $q=1/2$. The threshold at order
$s$ is determined by $(1-q)^s/(1-q^s)=3^{1-s}$. Formula (2)
does not specify the subexponential factor at equality. Nor does
(18) control the representative moment in
[176 v1, (23)](https://rstation.ai/problems/collatz/papers/176/v1)
whose limit detects escaping positive orbits. The results here
concern residue laws, and leave the two possible obstructions
to convergence of positive integers open.


## 7. Other division bases and the stationary laws

**Theorem 4.** Let $b,a\ge2$ be coprime integers. Choose a finite
set of integers $c_j$ distinct and nonzero modulo $b$. Take iid
pairs $(g_i,j_i)$ with any common probability $P$ on positive
gaps and the given labels, and suppose $\mathbb E e^{c g_i}<\infty$
for some $c>0$. Put
$$
     Y=\sum_{i\ge1}a^{i-1}c_{j_i}b^{-L_i}\in\mathbb Z_a .
$$
For each $d>1$ dividing $a$ with $\gcd(d,a/d)=1$,
$$
      \lim_{n\to\infty}\frac{H_s(Y\bmod d^n)}n
              =\min\{\ln d,H_s(P)\}\qquad(1\le s\le\infty).      \tag{21}
$$
In particular the multiplier may be even if $b$ is odd.

**Proof.** In §2 the unit is now $(a/d)^i b^{-L_i}$. The
subgroup proof in §3 is unchanged. At fixed total $l$, the integers
to separate in §4 are
$$
                 \sum_{i=1}^n a^{i-1}c_{j_i} b^{l-L_i}.
$$
Modulo $b$ one reads $c_{j_n}$ from the last term since $a$ is a
unit. Subtract that term. If $n>1$, the remainder is divisible
by $b^{g_n}$ but not by $b^{g_n+1}$, since the next coefficient
$a^{n-2}c_{j_{n-1}}$ is nonzero modulo $b$. This works also for
composite $b$ and for signed $c_j$. Divide and continue, using the
fixed total for the last unknown gap. The absolute values are at most
$n a^n b^l\max_j |c_j|$. Use a modulus larger than twice this
bound. Thus (12)–(13) apply to the probabilities of these pairs,
and the endpoint arguments apply verbatim. $\square$

In the notation of [400 v1, Theorems 1A and 1B](https://rstation.ai/problems/collatz/papers/400/v1),
take division base $b$ (called $d$ there), common nonzero-branch
multiplier $a$ (called $m$ there), and $c_j\equiv-aj\bmod b$ for
$1\le j<b$. The letter law is $P(g,j)=b^{-g}$.
Indeed the random inverse-limit transition is division by $b$
with probability $1/b$ and $x\mapsto (ax+c_j)/b$ with probability
$1/b$ for each $j$. Unrolling from the most recent nonzero branch
gives $x\mapsto b^{-g}(ax+c_j)$ with this law. The infinite recursion
converges at every fixed depth after enough nonzero branches, which
also proves uniqueness of the stationary law there.

For $1<s<\infty$ the letter entropy is
$\Phi_b(s)=\ln((b^s-1)/(b-1))/(s-1)$, with
$\Phi_b(1)=b\ln b/(b-1)$ and $\Phi_b(\infty)=\ln b$.
For $\pi_n$ the stationary law modulo $a^n$ we therefore obtain
$$
 \begin{aligned}
 \lim_n\frac{H_s(\pi_n)}{n\ln a}
    &=\min\{1,\Phi_b(s)/\ln a\},\\
 \lim_n\bigl(a^n Z_2(\pi_n)\bigr)^{1/n}
    &=\max\{1,a/(b+1)\},\\
 \lim_n \|\pi_n\|_\infty^{1/n}
    &=1/\min\{a,b\}.
 \end{aligned}                                                     \tag{22}
$$
The existence of the limits and the binary mode exponent at
$c_1=\pm1$ are in Theorem 1B there. Its bounds on the collision
constant give intervals at $(b,a)=(2,5),(2,7),(3,5)$.
The exact constants in these three cases are respectively
$5/3,\ 7/3,\ 5/4$. At $(5,7)$ the answer is $7/6$. In the binary
case $a\ge5$, the second part of the calculation can be made more
precise. For $c_1=1$ or $-1$,
$$
           a^n Z_2(\pi_n)\sim K_a(a/3)^n,\qquad
                               1\le K_a<\infty .                 \tag{23}
$$
Use Theorem 2 with $q=1/2$, $s=2$ and negation for the negative
sign. At all odd $a\ge3$ the mode bound here for either sign
is $\|\pi_n\|_\infty\asymp_a 2^{-n}$ by (4).

**Variable multipliers.** There is an extension of (21) with a
common factor. Take positive integers $a_j=a u_j$ with
$\gcd(u_j,a)=1$ and $\gcd(a_j,b)=1$, for finitely many labels.
Require that $c_j/a_j$ be distinct and nonzero modulo $b$,
as happens for $c_j\equiv-j a_j\bmod b$ on distinct nonzero
digits. Replace $a^{i-1}$ in the series of Theorem 4 by
$\prod_{h<i}a_{j_h}$. The same (21) holds.

In §2 the extra factor $\prod_{h\le i}u_{j_h}$ is a unit. In §4
also fix the number of occurrences of each label in the prefix,
introducing at most $(n+1)^{\#\{j\}}$ possibilities. This polynomial
factor only changes the polynomial prefactor in (13). The full
multiplier $A=\prod_{i\le n}a_{j_i}$ is now known and so is the
unit on the continuation. The last term of the integral numerator
is $A c_{j_n}/a_{j_n}$, so its reduction modulo $b$ identifies
$j_n$. Subtract this term, recover $g_n$ as before and remove
the last factor from $A$. The other steps are unchanged, with
$\max_j a_j$ in the size bound. This proves the extension. It
requires a nontrivial common factor with the specified coprimality.
It gives no such assertion for $100,103$.

