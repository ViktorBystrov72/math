# Functional moderate deviations for Collatz descent in translated intervals

21 December 2026 · Research manuscript

We obtain the quadratic path rate for both Collatz first-passage clocks, at every diverging speed smaller than the logarithm of the sample size. The sampling interval may start arbitrarily far from the origin. This proves, in particular, the functional moderate-deviation conjecture in the remark near the end of §10 of [Leen, *Brownian motion in Collatz orbits*, v2](https://doi.org/10.5281/zenodo.23269488). It also identifies the Gaussian constant left open in [Weaver 191 v2, §7](https://rstation.ai/problems/collatz/papers/191/v2). Neither assertion controls the full time to the minimum on the slow side.

The central estimate is a bound for **inverse images of a fixed integer at a fixed shortcut time**, with the endpoint supremum inside the sum over odd counts. We use the rapidly summable difference estimate in [Tilted records](../tilted-records.md) (TR), which uses the nonnegative estimate in [Tao, Proposition 7.3](https://doi.org/10.1017/fmp.2022.8). It suffices to have the rapid estimate for the original fair law. We cut a long inverse word where a tilted partial sum is smallest after a prescribed time. For the lower bound we preserve invertibility modulo three at every join.

## 1. Statements

Let $T(2v)=v$, $T(2v+1)=3v+2$, and let $x$ be uniform on the positive integers in $[A,A+N)$, with $A,N$ positive integers. Write
$$
 \gamma=\log_2 3,\qquad \mu=1-\gamma/2,\qquad
 J_i=\#\{0\le j<i:T^j x\text{ odd}\},\qquad U_i=i-\gamma J_i.
$$
The notation $\ln$ and all probability exponents use natural logarithms. Let $n\to\infty$ be real, $b=b_n\to\infty$, $b=o(n)$, and put $v=\sqrt{nb}$. The interval may depend on $n$. All the conclusions hold along every allowed sequence of intervals.

The term LDP with speed $b$ and rate $I$ means that the upper limit of $b^{-1}\ln\Pr$ on each closed set is at most minus its infimum of $I$, and the lower limit on each open set is at least minus its infimum of $I$. All path spaces below have the uniform norm. For a path on $[0,H]$ put
$$
 \mathcal E_H(f)=
 \begin{cases}
   \int_0^H f'(s)^2\,ds,&f(0)=0,\ f\text{ absolutely continuous},\\
   +\infty,&\text{otherwise}.
 \end{cases}
$$

**Theorem 1.** Suppose $\log_2 N\ge n$. For any fixed $0<H<1/\mu$, linearly interpolate the values
$$
                  Z_n(i/n)=(J_i-i/2)/v                              \tag{1}
$$
and restrict to $[0,H]$. These paths satisfy an LDP in $C[0,H]$ with good rate $2\mathcal E_H$.

For $d\ge0$ let $\tau(d)$ be the first shortcut time with $T^i x<x2^{-d}$. Let $\tau_o(d)$ count ordinary steps to this crossing, so $\tau_o=\tau+J_\tau$. A skipped ordinary iterate $3y+1$ is above $y$. Define
$$
 \begin{aligned}
 \sigma_T&=\gamma/(2\mu^{3/2}),\quad
 \sigma_J=1/(2\mu^{3/2}),\quad \sigma_o=(1+\gamma)/(2\mu^{3/2}),\\
 B_n(s)&=\left(
 \frac{\tau(ns)-ns/\mu}{\sigma_T v},\
 \frac{J_{\tau(ns)}-ns/(2\mu)}{\sigma_J v},\
 \frac{\tau_o(ns)-3ns/(2\mu)}{\sigma_o v}
                   \right).                                      \tag{2}
 \end{aligned}
$$
If there is no crossing at the right endpoint of the parameter interval, assign the path the value zero throughout. The probability of invoking this convention is negligible at every exponential rate on the stated speed. All three coordinates may instead use the first weak crossing $\le$.

**Theorem 2.** Under the hypotheses of Theorem 1, on $[0,h]$ with any fixed $0<h<1$, the paths (2) satisfy an LDP in the space of bounded triples of functions with good rate
$$
             I(f_1,f_2,f_3)=
     \begin{cases}
       \mathcal E_h(f)/2,& f_1=f_2=f_3=f,\\
       +\infty,&\text{otherwise}.
     \end{cases}                                                  \tag{3}
$$
The same assertion holds on $[0,1]$ if $(\log_2 N-n)/b\to\infty$. We use the strip counting argument of [Weighted floor stages, §2](weighted-floor-stages.md) (WFS) for this extension.

For example, take $n=\log_2 N$, $0<s<1$, $z/\sqrt n\to\infty$ and $z/n\to0$. For either common choice of sign,
$$
 \begin{aligned}
 \ln\Pr\left\{\ \pm(\tau(ns)-ns/\mu)\ge z,\
     \pm(\tau_o(ns)-3ns/(2\mu))\ge c z\right\}\\
   \sim-\frac{z^2}{2ns}
                      \max\{\sigma_T^{-2},c^2\sigma_o^{-2}\}
                            \qquad(c>0).                           \tag{4}
 \end{aligned}
$$
Indeed, take $b=z^2/n$, use the infimum on straight paths up to $s$ and constant paths thereafter, and approximate the thresholds by strict inequalities. This is logarithmic equivalence. [Translated clocks, (2)](../translated-clocks.md) treats one level in total variation and gives finer information in a smaller tail range. [WFS, §5](weighted-floor-stages.md) gives two-sided bounds with unspecified constants, including a range of linear displacements.

## 2. Counting inverse records

Fix $0<\sigma<\mu$, for example $\sigma=1/16$. In forward time a record is an index where $U_i-\sigma i$ is at least every preceding value, including zero. Read a string of $t$ parity bits in reverse, starting from its proposed last state $y$. In this order use $d_i$ for the number of ones among the first $i$ bits, $u_i=i-\gamma d_i$, and $R_i=u_i-\sigma i$. The forward endpoint is a record precisely when
$$
                   R_i\ge0\qquad(0\le i\le t).                     \tag{5}
$$
This condition will apply to prefixes in the reverse order. At a cut in a reverse word, the remaining word satisfies (5) in its own coordinates if the cut is a minimum of $R$ from that cut to the end.

A reverse word is legal at $y\ge1$ when it follows the inverse operations $z\mapsto2z$ at zero and $z\mapsto(2z-1)/3$ at one through integers. These operations then give positive states of the required parities. For fixed $d=d_t$, a word is legal on exactly one residue class modulo $3^d$, by the successive inverse equations. Give it weight $2^{-u_t}=3^d2^{-t}$. For a collection $E$ of words of length $t$, write
$$
 A_{t,d}(y;E)=\sum_{\substack{w\in E,\ (5),\ d_t=d\\ w\ {\rm legal\ at}\ y}}2^{-u_t},
 \qquad
 P_t(\lambda;E)=\sum_{d=0}^t e^{\lambda(d-t/2)}
                              \sup_{y\ge1} A_{t,d}(y;E).            \tag{6}
$$
Omit $E$ for all words. Products of bounds $P_{t_i}(\lambda_i;E_i)$ bound the sum for concatenated pieces when each piece satisfies its own record restriction. Indeed, first fix all the odd counts. Conditional on a legal first piece the next state is fixed, so one may use the supremum for the next piece. The weights multiply. The same argument works with lower bounds if all successive states belong to a specified set and infima are taken on that set.

### 2.1. The input on geometric letters

Let $g_1,\ldots,g_d$ be the successive lengths ending at ones in the reverse word. The remaining $e=t-\sum g_i$ bits are zero. With
$$
 S_j=\sum_{i\le j}g_i,\qquad
 D_j=\sum_{i=1}^j3^{i-1}2^{-S_i},\qquad
 \beta=\gamma/(1-\sigma),
$$
legality is $D_d\equiv y\bmod3^d$, and (5) is $S_j\ge\beta j$ for every $j\le d$. After $i$ bits the state is $2^{u_i}(y-D_{d_i})$. In particular on (5)
$$
             0\le D_{d_i}\le C_\sigma
                   :=\tfrac13\sum_{j\ge1}2^{-(\beta-\gamma)j}.      \tag{7}
$$

Give independent positive letters the law $2^{-l}$ at $l\ge1$. Write $\pi_d(s)=\Pr(S_d=s)$ with $\pi_0$ unit mass at zero. Let
$$
 f_{d,s}(y)=3^d\Pr(D_d\equiv y\bmod3^d,\ S_d=s,\
                                 S_j\ge\beta j\ (j\le d)).
$$
Thus $A_{t,d}(y)=\sum_{e=0}^t2^{-e}f_{d,t-e}(y)$. Write $D_{a,m}^{\,*}=f_{a,m}-(f_{a-1}*\pi_1)_m$ for $a\ge1$, with convolution in the total, and put $D_{0,m}^{\,*}=1_{m=0}$. We use [TR (7)](../tilted-records.md#3-summable-errors-with-the-supremum-inside-the-sum) without prefix marks. In particular, for every $B>0$,
$$
 \begin{aligned}
 \sum_{a,m\ge0}(1+a+m)^B\sup_y|D_{a,m}^{\,*}(y)|&<\infty,\\
 f_{d,s}(y)&=\sum_{a\le d,m\le s}D_{a,m}^{\,*}(y)
                                      \pi_{d-a}(s-m).              \tag{8}
 \end{aligned}
$$
The extra weight in $m$ follows by taking $m\le C a$ first, then using the elementary bound $2\cdot3^a\pi_a(m)\le2\cdot6^a(4/3)^{-m}$ for the remaining totals, with $C$ large. The second line telescopes. Nonzero terms require $m\ge a$.

For $s\ge1$, $\pi_d(s)=(d/s)2^{-s}\binom{s}{d}$ for $1\le d\le s$. Hence $\sum_d\pi_d(s)\le1$, also at $s=0$. Summing (8) over $e,a,m$ after taking the supremum gives
$$
                            P_t(0)\le K_\sigma .                    \tag{9}
$$

### 2.2. Positivity on units and a local lower bound

The functions $L_d(y)=\sum_s f_{d,s}(y)$ converge uniformly to a nonnegative function $L$ by (8). Their averages over the corresponding ternary residue rings are bounded below. Indeed the walk $S_j-\beta j$ has positive drift. Conditional on a sufficiently large first letter, the probability of ever falling below zero is less than $1/2$ by summing the exponential Markov bounds on the subsequent increments. Thus on some entire residue class modulo $3^m$ the limit is bounded below by a positive constant, by uniform approximation with a periodic $L_m$.

For every $y$ coprime to three choose $g\ge\beta$ of bounded size so that $z=(2^g y-1)/3$ belongs to that class. This is possible since two generates the units modulo $3^{m+1}$, as follows from $v_3(4^{3^j}-1)=j+1$ by the binomial theorem. Prepending this letter in the reverse order gives $L_{d+1}(y)\ge3\cdot2^{-g}L_d(z)$. Consequently
$$
                          \inf_{3\nmid y}L(y)>0 .
$$
For each fixed $K$ we also have, uniformly in $y$ and $|s-2d|\le K\sqrt d$,
$$
                    f_{d,s}(y)=(L(y)+o_K(1))\pi_d(s).              \tag{10}
$$
For a fixed $a,m$ the ratio $\pi_{d-a}(s-m)/\pi_d(s)$ tends uniformly to one there. For $a\le d/2$ it is bounded by a constant depending only on $K$, by Stirling's formula and $\sup_s\pi_j(s)\ll j^{-1/2}$. The rest costs $o_K(1)$ by the first line of (8), even after division by $\pi_d(s)\gg_K d^{-1/2}$. This proves (10).

Let $A^*_{t,d}$ count only words whose recovered source is also coprime to three. For $d\ge0$,
$$
                  A^*_{t,d}(y)\ge\tfrac13 f_{d+1,t}(y).            \tag{11}
$$
In a word contributing to the right side replace its final one in the reverse order by zero. This is the very last bit, since $S_{d+1}=t$. Immediately before that step the state is a unit, as required for a legal odd inverse. Doubling that state gives a unit. Condition (5) only improves. The map on words is injective and the weight is divided by three. This particular replacement permits a join at an **exact** shortcut time.

It follows from (10), (11) and Stirling's formula that an absolute $c_0>0$ for the chosen $\sigma$ works for every fixed $K$, all sufficiently large $t$ depending on $K$, and $|d-t/2|\le K\sqrt t$:
$$
     \inf_{3\nmid y} A^*_{t,d}(y)\ \ge\
       c_0 t^{-1/2}\exp\big(-2(d-t/2)^2/t\big).                     \tag{12}
$$
In this application $\pi_{d+1}(t)=((d+1)/t)2^{-t}\binom{t}{d+1}$. The bounded shift by one changes the central exponential factor by $1+o_K(1)$.

## 3. An exponential moment with the sharp quadratic coefficient

We prove for each $\epsilon>0$, uniformly for all $t$ and sufficiently small $|\lambda|$ depending only on $\epsilon,\sigma$,
$$
           P_t(\lambda)\le C_\epsilon
                   \exp\big((1/8+\epsilon)t\lambda^2\big).         \tag{13}
$$
The smallness condition is independent of $t$. This matters when the target logarithmic probability is larger in absolute value than every fixed multiple of $\ln t$.

### 3.1. Transport of a short final part

Choose a fixed $0<\nu<1/8$ so small that $2\nu\gamma<\sigma(1-2\nu)$. For $j=m+h$, $h\le2\nu j$, impose any test on the last $h$ reverse bits with fair-bit probability $p$. We have
$$
                     P_j(0;\mathrm{test})\ll(j+1)^2 p.             \tag{14}
$$
Indeed, the unrestricted legal density of the tested part, summing weights at a state $z$ with no record condition, is periodic modulo $3^h$ with mean $p$. This follows by counting one class modulo $3^d$ per word with $d$ ones. For a fixed $y$ and fixed count on the first $m$ bits, (7) puts all intermediate states $z$ in an interval of length at most $C_\sigma 2^{u_m}$. They are distinct, as the forward trajectory from $z$ determines the word. Multiply the sum of the periodic density there by $2^{-u_m}$. The result is at most $(C_\sigma+2\cdot3^h2^{-u_m})p$, which is bounded by a constant times $p$ because $u_m\ge\sigma m$. We may drop the record restriction on the tested part. Summing over the prefix counts and paying a further factor $j+1$ to put the supremum inside the final count sum proves (14).

A recurring use of (14) is a suffix of length $\lfloor\nu j/2\rfloor$ with $R_j-R_{j-\lfloor\nu j/2\rfloor}\le1$. Under fair bits $R$ has strictly positive drift, so the bound is $O(e^{-c j})$ for some $c>0$, increasing the constant for small $j$. We use $c,C$ for positive constants which can change between estimates.

### 3.2. A rough bound over the entire reverse word

We claim
$$
       P_t(0;\ |d_t-t/2|\ge u)\le C(t+1)^C e^{-c u^2/t}
                                    \qquad(t\ge1).                 \tag{15}
$$
First inspect any block of $h\le\nu k$ reverse bits ending at $k\le t$. Let $j$ be the first minimum of $R$ on $[k,t]$. Both the prefix to $j$ and the remaining word satisfy (5) separately. Bound the second factor by (9). If $j-k\le\nu k$, the test on this block involves only the last $h+j-k\le2\nu j$ bits of the first factor. By (14) the cost of an absolute centered count at least $w$ is at most $C(j+1)^2\cdot 2\exp(-2w^2/h)$. If $j-k>\nu k$, then $j-k>\nu j/2$ and the short suffix just used after (14) has nonpositive increment. Its cost is $O(e^{-cj})$. In this second case $w\le h/2$ may be assumed or the event is empty. Summing over $j$ gives $C(t+1)^C\exp(-c w^2/k)$ in either case.

Partition backwards starting from $k=t$, taking $h=\lfloor\nu k\rfloor$ and replacing $k$ by $k-h$ until $k<2/\nu$. The remaining bounded number of bits is harmless. The sum of $\sqrt k$ over the blocks is $O(\sqrt t)$ by geometric decrease. For $u$ larger than a fixed constant, at least one block must have absolute centered count $\ge c u\sqrt{k/t}$. Summing proves (15), with bounded $u$ covered by (9).

### 3.3. Times up to a logarithmic factor beyond the central scale

For every fixed $D>0$,
$$
       t\lambda^2\le D\ln(2+t)
       \quad\Longrightarrow\quad
       P_t(\lambda)\ll_D e^{t\lambda^2/8}.                         \tag{16}
$$
We may suppose $t$ large. By (15) the contribution of $|d-t/2|>K\sqrt{t\ln t}$ is bounded by 1 for $K$ large depending on $D$. Indeed the quadratic decay absorbs the tilt there and then the polynomial factor, even summing over each of the $t+1$ counts. In the central range insert (8). Terms with $m+e>t^{1/3}$ cost $O_D(1)$ by arbitrary polynomial summability, since the tilt there is bounded by a fixed power of $t$ and $\sum_d\pi_d(s)\le1$. For $m+e\le t^{1/3}$ the shift factor $\exp(\lambda(a-(m+e)/2))$ is bounded. The remaining sum over $d-a$ at total $t-m-e$ is at most
$$
                      \cosh(\lambda/2)^{t-m-e}\le e^{t\lambda^2/8}
$$
by the binomial formula for $\pi$ and extension of the count range. Summation of $2^{-e}\sup_y|D_{a,m}^{\,*}|$ proves (16).

### 3.4. Arbitrarily many pieces

Let $0<|\lambda|$ be small and choose
$$
       K=\left\lceil B\lambda^{-2}\ln(2/|\lambda|)\right\rceil,
             \qquad B>4/\epsilon .
$$
Estimate (16) applies to every $t\le2K$ with $D$ depending only on $B$. For $t>2K$ cut any reverse word satisfying (5) at the first minimum $j$ of $R$ on $[K,t]$. Each part again satisfies its own record restriction. For $K\le j\le2K$ use (16) on the first part. For $j>2K$ its last $\lfloor\nu j/2\rfloor$ bits have nonpositive increment. Their cost from (14) is $O(e^{-cj})$, still exponentially small after multiplication by $e^{|\lambda|j/2}$. Divide by $e^{(1/8+\epsilon)t\lambda^2}$ and apply induction on $t$ to the remaining factor. The total coefficient on the induction constant is at most
$$
                 C_B(K+1)e^{-\epsilon K\lambda^2}
                         +C\sum_{j>2K} e^{-cj}<1
$$
for sufficiently small $|\lambda|$. This proves (13), including $\lambda=0$ by (9).

We also need the following version. Require a reverse prefix of length $i\ge a$ with $R_i\le1$. Taking a minimum $j$ on $[a,t]$ now gives $R_j\le1$. Since $R$ is nonnegative, the last $\lfloor\nu j/2\rfloor$ bits of the prefix have increment at most one. Applying (14) there and (13) to the rest, and summing over $j\ge a$, gives
$$
 P_t(\lambda;\ \exists\,i\in[a,t],\ R_i\le1)
       \le C_\epsilon e^{-ca}\exp\big((1/8+\epsilon)t\lambda^2\big). \tag{17}
$$
The case $a=0$ follows directly. Minima in §§3.2 and 3.4 are used to describe subsets of words. We do not invoke any independence at those random cuts.

## 4. Passage from records to deterministic shortcut times

Take $H<H_1<1/\mu$ and choose $\eta>0$ with $\mu H_1<1-2\eta$. Use $m=\lfloor\eta n/4\rfloor$. All implicit constants in this section may depend on these choices.

### 4.1. Estimates on short windows

For a prescribed time $r$, a record there with $U_r=u$ has endpoint in
$$
                [2^{-u}A,\ 2^{-u}(A+N)+C_\sigma]                  \tag{18}
$$
by (7). If $u\le(1-\eta)n$, the length $N2^{-u}$ is at least $2^{\eta n}$. A test on the next $k\le2m$ bits of fair-bit probability $p$ accepts $O(pN2^{-u})$ possible endpoints. Indeed the parity words correspond bijectively to the classes modulo $2^k$. At each lift after $i$ bits the two states differ by $3^{J_i}$, an odd integer. Counting preimages at fixed $d=J_r$ costs at most $2^u\sup_y A_{r,d}(y)$ per endpoint. Thus after division by $N$ and summation over $d$ this test costs at most $C p$ by (9). It may depend on $d$.

For a prescribed starting time $i\le H_1 n$, consider a test on at most $m$ consecutive bits from time $i$, with fair-bit probability $p$. Impose the additional requirement that every record through $i$ has $U_r\le(1-\eta)n$. We claim a bound
$$
                              C p+C e^{-cn}.                       \tag{19}
$$
Take the last record $r\le i$. For $a=i-r<m$ a fair word from $r$ must have no new record in its first $a$ bits, of probability at most $Ce^{-ca}$ by positive drift, followed by the independent test of probability $p$. Use the preceding estimate at each $r$ and sum in $a$. For $a\ge m$ use just the first $m$ bits after $r$ and sum over $O(n)$ possible $r$.

The probability that $U_j>(1-\eta)n$ anywhere through $H_1n$ is $O(e^{-cn})$. Indeed partition this horizon into a bounded number of intervals of length at most $m$. At the first violation the absolute centered count is at least $\eta n/\gamma$. In some interval up to that time a prefix must have absolute centered count at least a fixed positive multiple of $n$. All preceding records at the start of this interval meet the restriction in (19). The fair probability for its maximal test is exponentially small by the usual maximal inequality
$$
     \Pr_{\rm fair}\left(\max_{j\le k}|J_j-j/2|\ge u\right)
                       \le 2e^{-2u^2/k}.
$$
This follows by stopping the two exponential supermartingales with moment bound $\cosh(\lambda/2)\le e^{\lambda^2/8}$. This argument removes the additional restriction from (19) at the cost of the same exponential error.

At any fixed finite list of prescribed times through $Hn$, failure to see a record in the following $\xi n$ steps costs $O_\xi(e^{-c_\xi n})$ for fixed $0<\xi<H_1-H$. To check this, use the last preceding record. It has no successor for at least $\lfloor\min(m,\xi n)/2\rfloor$ bits, and summation over $O(n)$ possible preceding records is harmless. The bound for all $U_j$ just proved handles the height restriction.

### 4.2. Finite-dimensional upper estimate

Fix $0=t_0<t_1<\dots<t_k\le H$ and $n_i=\lfloor nt_i\rfloor$. Use the disjoint time windows from $n_i$ to $n_i+\xi n$, taking $\xi$ small enough. Outside an event of probability $O(e^{-cn})$ we may take the first record $r_i\ge n_i$ in each window, with $r_0=0$ and $U_{r_k}\le(1-\eta)n$. Write $a_i=r_i-n_i$. The block of length $l_i=r_i-r_{i-1}$ is a record in its own coordinates. Its reverse word satisfies the extra condition in (17) with $a=a_i$. Indeed the previous forward record before $r_i$ is at least $r_{i-1}$, lies strictly before $n_i$, and the increment of the running maximum at $r_i$ is at most one.

Fix the record times and their odd counts. For each final state the preimages are bounded by multiplying the suprema in (6) for the separate blocks and multiplying by $2^{U_{r_k}}$. The number of final states is $O(N2^{-U_{r_k}})$ by (18). The factors cancel. Changing the centered counts on the record blocks to the centered counts $Y_i=J_{n_i}-J_{n_{i-1}}-(n_i-n_{i-1})/2$ changes each by at most $(a_i+a_{i-1})/2$. Thus for fixed reals $\theta_i$ and $\lambda_i=\theta_i\sqrt{b/n}$, (17) bounds the contribution to $\mathbb E\exp(\sum_i\lambda_i Y_i)$ on these record times by
$$
 C_{\epsilon,k}\exp\left((1/8+\epsilon)
    \sum_i(n_i-n_{i-1})\lambda_i^2
      -\big(c-O_\epsilon(\max_i(|\lambda_i|+\lambda_i^2))\big)
                                            \sum_i a_i\right).
$$
Here we summed the counts first, dropping any remaining joint restrictions. The sums over the $a_i$ are uniformly bounded for large $n$. The exceptional probability $O(e^{-cn})$ is harmless even after a tilt by $e^{O(v)}$. Therefore
$$
 \limsup\frac1b\ln\mathbb E\exp\left(\sqrt{b/n}\sum_i\theta_iY_i\right)
          \le\frac18\sum_i(t_i-t_{i-1})\theta_i^2.                 \tag{20}
$$
The exponential Markov inequality at the optimizing parameters gives the local upper bound at any vector of increments $z_i$ with cost
$$
                        2\sum_i z_i^2/(t_i-t_{i-1}).              \tag{21}
$$
To see the closed-set upper bound, (20) with either sign on each coordinate first gives exponentially small tails outside large boxes at arbitrarily large rates. Cover the compact remainder by finitely many of the local neighborhoods.

### 4.3. Finite-dimensional lower estimate

Fix increments $z_i$ and a large constant $B$. Split each interval of length $n_i-n_{i-1}$ into
$$
                   k_i=\lceil(t_i-t_{i-1}) b/B\rceil
$$
fixed pieces as equal as possible. Each length $l$ is $(1+o(1))Bn/b$ and tends to infinity. Prescribe for this piece any integer count $d$ with
$$
 \left|d-l/2-\alpha_i l\sqrt{b/n}\right|\le\sqrt l,\qquad
                         \alpha_i=z_i/(t_i-t_{i-1}).
$$
Require a record on each piece and unit states modulo three at both ends. For $B$ fixed the allowed counts are in a fixed central window. By (12) their summed lower weight, with the infimum taken separately for each count, is at least
$$
           c_1 \exp\{-2(|\alpha_i|\sqrt{lb/n}+1)^2\},              \tag{22}
$$
where $c_1>0$ does not depend on $B$. The lower cutoff for $n$ may depend on $B$ and the target vector. The resulting vector $(Y_i/v)_i$ is within $O_{H,k}(B^{-1/2})+o(1)$ of the target.

For clarity, fix one count on every piece. Put $u=U_{n_k}=\mu n_k+O(v)$, so $u<(1-\eta)n$ for large $n$. Every integer $y$ coprime to three in
$$
              [2^{-u}A+C_\sigma,\ 2^{-u}(A+N))
$$
may be used as the final state. There are $\gg N2^{-u}$ such integers uniformly in the translate. Concatenate inverse pieces, using unit sources for the subsequent inverse steps. Their concatenation satisfies (5) because each piece does. By (7) every recovered source is in the original interval. For each $y$ the count is at least $2^u$ times the product of the individual lower weights. Different choices of full words, counts and final state produce different sources, by determinism at fixed piece lengths.

We can now sum the counts independently using (22). The $b^{-1}$ logarithm of the resulting probability has lower limit at least minus (21) minus $O_{H,k,z}(B^{-1/2}+B^{-1})$. Indeed the quadratic terms sum exactly to the limit (21), the terms linear in $\sqrt{lb/n}$ cost $O(b/\sqrt B)$ and there are $O(b/B)+O(k)$ constant terms. Taking $B\to\infty$ proves the open-set lower bound. Polygonal interpolation changes the prescribed increments by $O(1/v)$.

### 4.4. Uniform topology

For $0<\delta<\eta/16$ cover pairs of times at distance at most $\delta$ by $O_H(1/\delta)$ intervals of length at most $2\delta$ with deterministic starting times. Apply (19) and the maximal fair-bit estimate on each. For the modulus of continuity of (1) this gives, at each fixed $u>0$,
$$
       \limsup\frac1b\ln\Pr\{\omega(Z_n,\delta)>u\}
                                  \le-c u^2/\delta.               \tag{23}
$$
Here and below the limit superior is as $n\to\infty$. Interpolation and rounding change the unscaled counts by bounded amounts.

For completeness, approximate paths by their linear interpolants on equal finite meshes. At fixed mesh the finite-dimensional bounds give cost twice the integral of the squared slope of the interpolant. The probability of a uniform error larger than $u$ has rate tending to infinity as the mesh shrinks by (23). For a closed set take its closed $u$-neighborhood for the interpolants. Their rate there is at least the infimum of $2\mathcal E_H$ in that neighborhood. This infimum increases to the closed-set infimum as $u\downarrow0$, since energy sublevels are compact by Cauchy–Schwarz, Arzelà–Ascoli and lower semicontinuity. The latter also follows by taking the supremum of partition sums (21), which gives twice the energy, with infinite value off the stated domain among paths starting at zero. Indeed bounded sums give bounded $L^2$ derivatives of the interpolants, and any weak limit integrates to the given path. For the open-set lower bound approximate a prescribed finite-energy path inside the set. Interpolation does not increase its energy. Choose the mesh so that the error probability has strictly larger rate than that energy cost, then subtract it from the finite-dimensional lower bound. This proves Theorem 1.

## 5. Inverting the height and extending the depth range

### 5.1. Depths separated by a fixed proportion from the end

Fix $0<h<1$ and take $h/\mu<H<1/\mu$. Use the upper bound $U_i\le(1-\eta)n$ through $\lceil Hn\rceil$ from §4.1. Except with probability $O(e^{-cn})$, also $x\ge2^{(1-\eta/2)n}$. Since $T^i x\ge2^{-U_i}x$, on this event
$$
     0\le U_i-\log_2(x/T^i x)
       =\sum_{\substack{j<i\\ T^j x\ {\rm odd}}}
                    \log_2(1+1/(3T^j x))=o(1)
$$
uniformly on the horizon. The crossing at $hn$ occurs by $\lfloor Hn\rfloor$ except with probability $O(e^{-cn})$ by the same short-window maximal test applied to a fixed linear deviation at that time. The overshoot in logarithmic depth is at most one, for either convention and also at depth zero. Thus, uniformly in $s\in[0,h]$, for $i=\tau(ns)$,
$$
        i-ns/\mu=(\gamma/\mu)vZ_n(i/n)+O(1).
$$
For any fixed $\delta>0$ a deviation $|i/n-s/\mu|>\delta$ anywhere forces a linear deviation of the parity counts, again costing $O_\delta(e^{-c_\delta n})$. Use (23) and then let $\delta\downarrow0$. The three coordinates of (2) are exponentially equivalent at speed $b$ in uniform norm to the same path
$$
                           2\sqrt\mu\,Z_n(s/\mu).                 \tag{24}
$$
Here exponential equivalence means that the probability of a distance greater than any fixed positive number has $b^{-1}$ logarithm tending to $-\infty$. For the second and third coordinates use $J_i=i/2+vZ_n(i/n)$ and $i+J_i$.

Time and amplitude change in (24) send $2\mathcal E_H$ to (3), by choosing a constant continuation beyond $h/\mu$ to minimize energy. The linear path map is continuous. Closed neighborhoods and smaller open balls transfer the LDP across an exponentially equivalent change, using compactness of rate sublevels as in §4.4. This proves Theorem 2 for $h<1$, without any appeal to estimates on the final descent.

### 5.2. A remaining logarithmic margin much larger than the speed

Suppose $L=\log_2 N$ and $(L-n)/b\to\infty$. Two uniform estimates suffice. First, [TR (3)](../tilted-records.md) bounds the number of pairs $(x,t)$ with $t$ a record in $r\le U_t<r+1$ and $T^t x$ in prescribed sets of at most $Q$ integers, depending on $(t,J_t)$, by $C2^r Q$. Consequently a test of fair probability $p$ on the next $k\le L-r$ bits costs $C p$ **summed over the entire strip**, by (18) and complete binary periods. This is the argument of [WFS (5)](weighted-floor-stages.md). In fact TR (3) in this use follows directly from (8). Sum over $e,a,m$ there. At each fixed shift, $\sum_{j,s:\,z\le s-\gamma j<z+1}\pi_j(s)$ is bounded uniformly in $z$. After the first visit to this strip, another visit $k$ steps later requires displacement less than one for a walk of positive drift with an exponential lower-tail bound. Summing over $k$ proves the assertion.

Second, for a positive integer interval of length at least $2^w$, $1\le m\le w$, the shortcut clock and both other clocks from its uniformly chosen start differ from their linear schedules simultaneously for all depths up to $3w/4$ by at most $C\sqrt{wm}$, except with probability $C e^{-c m}$. This includes existence of the passages. To see it apply §4.1 with scale $w$ and horizon $H=7/(8\mu)$, taking $H_1$ strictly between $H$ and $1/\mu$. Partition the horizon into a bounded number of short windows. Test a centered prefix displacement larger than $\sqrt{wm}$ on each by (19). The log correction and failure of passage at $3w/4$ have the exponential bounds of §5.1, irrespective of $m$. The overshoot argument there gives the claimed simultaneous estimates for either strictness convention. Bounded $w$ can be absorbed into the exceptional constant.

Fix $0<\delta<1/2$, a large constant $K$, and write $m=\lceil Kb\rceil$. Let $w_j=\delta n\,2^{-j}$ and $D_j'=n-w_j$. Take $J$ to be the last $j$ with $w_j\ge32m$, put $D_{J+1}'=n$, and set
$$
                 m_j=m+\min(j,J-j)\qquad(0\le j\le J).
$$
For large $n$ we have $J\ge0$, $32m\le w_J<64m$, $w_j\ge32m_j$. With failure probability at most $Ce^{-cm_j}$ there is a record satisfying
$$
                        D_j'-m_j\le u=U_t<D_j'.                    \tag{25}
$$
Indeed $U$ is strictly increasing along records. If (25) is skipped, take the last record below $D_j'-m_j$, allowing no subsequent record. For its integer strip $r$ the next $\max(0,\lfloor D_j'-r\rfloor-2)$ bits contain no new record, since $U$ can increase by at most one per bit. This length is at most $L-r$. The fair probability is $O(e^{-c(D_j'-r)})$. Sum the strip estimates geometrically, including the record at zero.

At any record in (25), place the possible endpoints (18) in a positive integer interval of length $N'$ between $N2^{-u}$ and $N2^{-u}+C_\sigma+3$. Use the second estimate above with scale $w=w_j$ for $j<J$ and $w=2w_J$ for $j=J$, and with error parameter $m_j$. Indeed $\log_2 N'\ge L-u$ and $L-n\gg w_J$ with ratio tending to infinity. For the earlier pieces $D_{j+1}'-u+1\le w_j/2+m_j+1\le3w_j/4$, and for the last piece $D_{J+1}'-u+1\le w_J+m_J+1\le 3w_J/2$. At each $(t,J_t)$ the bad set thus has size at most $C N2^{-u}e^{-cm_j}$. Applying the strip bound in the $O(m_j+1)$ strips of (25) costs at most $C(m_j+1)e^{-cm_j}$.

Except with probability $O(2^{n-L})$, all chosen endpoints $y$ satisfy $0\le e=\log_2(y/(2^{-u}x))\le1$ by (7). For every $D_j'\le d\le D_{j+1}'$, no crossing could have occurred through $t$, since $U_i\le u<D_j'$ there. From $y$ the required relative depth is exactly $d-u+e$. Apply the second estimate simultaneously at that depth and at $D_j'-u+e$ and subtract. Summing over the pieces gives
$$
 \sup_{(1-\delta)n\le d\le n}
 \left|\tau(d)-\tau((1-\delta)n)-(d-(1-\delta)n)/\mu\right|
          \le C\sum_{j=0}^J\sqrt{w_jm_j}\le C'\sqrt{\delta n m}.     \tag{26}
$$
The same estimates hold for the odd count and ordinary clock with their own slopes in (2). The last bound uses $m_j\le m+j$. The exceptional probability is at most $C(m+1)e^{-cm}+O(2^{n-L})$, since each $m_j$ occurs at most twice. In particular a missing passage at $n$ has infinite rate, since $K$ can be arbitrarily large.

For any fixed error tolerance, take $K$ arbitrarily large and then $\delta$ sufficiently small. The right side of (26) divided by $v$ has limit superior at most $C'\sqrt{\delta K}$. Hence a constant continuation of the path from $1-\delta$ to 1 approximates the full centered path with an error probability of arbitrarily large rate as $\delta\downarrow0$. On the common interval the missing-passage conventions differ only with infinite rate. The closed-set and open-set arguments of §4.4, with constant continuation in place of linear interpolation, now give (3) on $[0,1]$.

## 6. Leen's question

Let $X\to\infty$ and take $x$ uniform on the integers from 2 to $\lfloor X\rfloor$. For $s\in[0,1-\eta]$, with fixed $0<\eta<1$, let $T_x(s)$ be the first shortcut time with $T^i x\le x^{1-s}$, capped at the first time of the global minimum. Put
$$
     d_0=\ln(4/3),\qquad
     \widehat Z_x(s)=
       \frac{T_x(s)-(2/d_0)s\ln x}
            {\sqrt{2(\ln 3)^2\ln x/d_0^3}} .
$$
For **any** $b\to\infty$ with $b=o(\ln X)$, the laws of $\widehat Z_x/\sqrt b$ in $\ell^\infty[0,1-\eta]$ have speed $b$ and good rate $\mathcal E_{1-\eta}/2$. Taking $b=\ln\ln X$ gives the conjecture in [Leen v2, §10, “A functional moderate-deviation principle”](https://doi.org/10.5281/zenodo.23269488). This part uses only §5.1.

Indeed, put $n=\log_2(\lfloor X\rfloor-1)$. We have $2/d_0=1/(\mu\ln 2)$ and $\sigma_T^2=2(\ln3)^2\ln 2/d_0^3$. Except with probability of infinite rate,
$$
                    |\log_2 x-n|\le \sqrt{bv}=o(v).
$$
This follows by counting the low starts, since $\sqrt{bv}/b\to\infty$. Apply Theorem 2 for weak crossings on $[0,1-\eta/2]$. The cap has no effect whenever the threshold is reached, and reaching all these thresholds costs only an exceptional probability of infinite rate. Replacing $s$ by $s\log_2 x/n$ changes the time argument by $o(1)$ uniformly. The LDP with compact sublevels consisting of continuous paths makes this change exponentially negligible. Indeed for each fixed $\epsilon>0$ the infimum of the rate on the closed set $\{\omega(f,\delta)\ge\epsilon\}$ tends to infinity as $\delta\downarrow0$. The same argument with the supremum norm bounds the effect of changing the normalizing square root by a factor $1+o(1)$. This proves the assertion. Finite sample spaces avoid any measurability issue with the supremum norm.

## 7. Scope

The rate governs an interval of depths below the full logarithmic size. The margin in §5.2 is essential to that proof. It does not give the functional assertion at the exact minimum, a law conditional on any particular minimum, or an exclusion of exceptional trajectories. The input on inverse records is [TR (7)](../tilted-records.md), a research manuscript. The strip estimate [TR (3)](../tilted-records.md) needed in §5.2 is also deduced there from (8). No quantitative subspace theorem is needed. The passage from their bounds to (13) uses reverse minima at which the record condition splits, allowing a small tilt for arbitrary lengths. The fixed-clock lower bound uses (11) to avoid restrictions at the successive joins. The [one-level result of Leen](https://doi.org/10.5281/zenodo.23269488) includes finer relative tail equivalents in its stated range and information conditional on minimum values. [Winkler](https://doi.org/10.5281/zenodo.25106985) obtains a unit-residue lower estimate for geometric letters without the record restriction in a larger central window than (10). The record restriction here bounds the real correction as well as controlling the residue.
