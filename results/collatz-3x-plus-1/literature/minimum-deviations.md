# Moderate deviations at the Collatz minimum and the largest time to reach it

21 December 2026 · Research manuscript

A slow descent can have two costs. The parity counts can deviate on the way down to a small integer, or this integer can have a long remaining descent. We give a formula at logarithmic precision for the joint cost, valid even for speeds growing more slowly than the double logarithm of the sample size. It involves only integers of size exponential in the speed.

One consequence concerns the open slow-side condition (BS$'$) in [Leen, *Brownian motion in Collatz orbits*, v2, §10](https://doi.org/10.5281/zenodo.23269488). It is equivalent to a subpower bound for the **largest** time to the minimum. We also obtain the converse from the all-integer scalar bound, mentioned in the last section of [Leen's survey](https://doi.org/10.5281/zenodo.23652463), and an exact criterion for the full functional principle. We do not establish (BS$'$).

Our input is [Functional moderate deviations for Collatz descent in translated intervals](functional-deviations.md) (FD), in particular its inverse estimates from [Tilted records (7)](../tilted-records.md). The proof uses the fair law only. The two new counting steps are an estimate summed over all times at given logarithmic depth and a local lower bound at an exact pair of clocks, with a prefactor uniform over a small interval of slopes.

## 1. Results

Use $T(2z)=z$, $T(2z+1)=3z+2$ on the positive integers and let $J_i$ count odd inputs before shortcut time $i$. Write
$$
 \gamma=\log_2 3,\quad \mu=1-\gamma/2,\quad U_i=i-\gamma J_i,\quad
 \sigma_J=(2\mu^{3/2})^{-1},\quad
 \sigma_T=\gamma\sigma_J,\quad \sigma_o=(1+\gamma)\sigma_J .
$$
Logarithms of probabilities are natural. Set
$$
 M(x)=\min_{i\ge0}T^i x,\quad \tau_*(x)=\min\{i:T^i x=M(x)\},
                  \quad J_*(x)=J_{\tau_*(x)}(x).
$$
Both clocks are finite even for hypothetical escaping orbits. For $0\le s\le1$ let $t_x(s)$ be the first time $T^i x\le x^{1-s}$, capped at $\tau_*(x)$, with an absent passage assigned the cap. In particular $t_x(1)=\tau_*(x)$. Put
$$
 C_x(s)=\big(t_x(s),J_{t_x(s)},t_x(s)+J_{t_x(s)}\big),\qquad
 h=(1/\mu,1/(2\mu),3/(2\mu)),\quad \Sigma=(\sigma_T,\sigma_J,\sigma_o).
$$
The last coordinate counts steps of the ordinary map.

Let $X\to\infty$, $n=\log_2 X$, $b=b(X)\to\infty$, $b=o(n)$ and $v=\sqrt{nb}$. Sample $x$ uniformly in $[X,2X)$ or $[2,X]$, on either all integers or just odd integers. We may also restrict to any fixed set
$$
        F=\{x:M(x)\in\mathcal R\}
        \quad\text{with some } r\in\mathcal R,\quad M(r)=r,\quad 3\nmid r .
                                                                    \tag{1}
$$
This includes the basin of 1 and the unrestricted case. Each such sample has size $\gg_F X$, as proved below. The hypothesis on $r$ excludes sets supported solely on multiples of three and their doublings. A multiple of three has no odd predecessor.

Use the following normalization, component by component:
$$
 D_x(s)=\frac{C_x(s)-hs\log_2 x}{\Sigma v},\qquad
 R_X(y)=\frac{\tau_*(y)}{\sigma_T v},\qquad u_+=\max(0,u).
$$

**Theorem 1 (slow tail).** For each fixed $a>0$, each coordinate $j$ and every sufficiently large fixed $K$ depending on $a$, put $m=Kb$. Then
$$
 \ln\Pr\{D_{x,j}(1)\ge a\}=
 \ln\!\!\!\sum_{\substack{2^m\le y\le2^{2m+2}\\y\in F,\ 3\nmid y}}
       \frac1y \exp\left[-\frac b2\big(a-R_X(y)\big)_+^2\right]+o(b).
                                                                    \tag{2}
$$
The four sampling conventions give the same answer to this precision. On the fast side we always have
$$
                \ln\Pr\{D_{x,j}(1)\le-a\}=-(a^2/2+o(1))b.           \tag{3}
$$

**Theorem 2 (endpoint criterion).** For any one of the four sampling conventions and any $F$ as in (1), the following conditions are equivalent.

1. For every fixed $C>0$,
   $$
          \max_{\substack{y\in F\\y\le\exp(Cb)}}\tau_*(y)=o(v).      \tag{4}
   $$
2. For one chosen coordinate, at every fixed $a>0$,
   $$
           \limsup_{X\to\infty} b^{-1}\ln\Pr\{D_{x,j}(1)\ge a\}
                                                     \le-a^2/2 .    \tag{5}
   $$
3. The paths $D_x$ obey a large-deviation principle (LDP) at speed $b$ on the entire interval $[0,1]$, in the uniform norm on bounded triples. The good rate is
   $$
    I(f_1,f_2,f_3)=
    \begin{cases}
      \tfrac12\int_0^1|f'(s)|^2\,ds,
          & f_1=f_2=f_3=f,\ f(0)=0,\ f\text{ absolutely continuous},\\
      +\infty,&\text{otherwise}.
    \end{cases}                                                    \tag{6}
   $$

The open-set lower bound in (6) holds unconditionally. The theorem also holds for a single coordinate with its corresponding rate, and with $\sqrt{b\log_2 x}$ in place of $v$. In particular, the latter convention in the first coordinate gives exactly Leen's normalization $\widehat Z_x/\sqrt b$. The term LDP and the convention for uniform topology are as in FD §1.

**Corollary 3.** With all positive integers allowed, (BS$'$) is equivalent to
$$
                     \max_{y\le Y}\tau_*(y)=Y^{o(1)}.                \tag{7}
$$
Equivalently one can use (5) on all integers in $[2,X]$ at $b=\ln\ln X$, or the full LDP in (6) at that speed. For arbitrary $F$ as in (1), at $b=n^\alpha$ with $0<\alpha<1$ condition (4) is equivalent to
$$
       \max_{y\in F,\ y\le Y}\tau_*(y)=o\big((\ln Y)^{(1+\alpha)/(2\alpha)}\big).
                                                                    \tag{8}
$$
Validity at every moderate speed is equivalent to $\tau_*(y)=O_F(\ln(2+y))$ on $F$.

## 2. Inverse records and exact counts

Throughout take $\sigma=1/16$. A forward record is a time $t$ when $U_i-\sigma i$ attains its running maximum. In a word read backwards from $y$, write $d_i$ for the number of ones in the first $i$ reverse bits, $u_i=i-\gamma d_i$ and $R_i=u_i-\sigma i$. An admissible word of length $t$ uses the inverse operations $z\mapsto2z$ and $z\mapsto(2z-1)/3$ through positive integers and satisfies $R_i\ge0$ throughout. Its forward endpoint is a record. Write $d=d_t$, $u=u_t$ and $A_{t,d}(y)$ for the total weight of these words at $y$ with this count, each weighted by $2^{-u}$. A unit means an integer coprime to three.

By FD (7) every intermediate reverse state after $i$ bits lies in
$$
                [\,2^{u_i}(y-C_\sigma),\,2^{u_i}y\,].              \tag{9}
$$
Fix a constant $Y_0$ so large that for $y\ge Y_0$
$$
                   1-C_\sigma/y>\max(2^{-\sigma},2^{-1/3}).
$$
Then all positive reverse times give states strictly larger than $y$. Thus a source $x$ recovered from such a word hits $y$ for the first time at $t$, and
$$
    M(x)=M(y),\quad \tau_*(x)=t+\tau_*(y),\quad J_*(x)=d+J_*(y).     \tag{10}
$$
In particular different lengths at the same endpoint cannot duplicate a source.

### 2.1. A local lower bound

For $P$ one of the requirements “unit source” and “odd source”, write $A^P$ for the restricted sum. For each $\eta>0$ there are $c_\eta,\delta_\eta>0$ such that for all large $t$, all $|d-t/2|\le\delta_\eta t$ and both choices of $P$,
$$
       \inf_{3\nmid y} A^P_{t,d}(y)
            \ \ge\ \frac{c_\eta}{\sqrt t}
                   \exp\big(-(2+\eta)(d-t/2)^2/t\big).             \tag{11}
$$
For each fixed $K_0$ and $|d-t/2|\le K_0\sqrt t$ we have the bound with 2 in the exponent and an absolute positive prefactor, for $t$ large depending on $K_0$. This is FD (12) for unit sources. For odd sources use FD (10) at total $t$ directly, since its last reverse bit is one. The prefactor follows in both cases from Stirling's formula and the uniform positive lower bound for $L$ in FD §2.2.

For the extension write $D=d-t/2$ and choose a large fixed $B\ge1$. Split the reverse word into $k=\max(1,\lceil D^2/(Bt)\rceil)$ pieces with lengths $l_i$ as equal as possible, and put $l=\lfloor t/k\rfloor$. At each interior cut $p_i=\sum_{j\le i} l_j$ choose any integer total within $\sqrt l/4$ of $dp_i/t$. Fix the last total to $d$. Each piece then has centered count $D_i=Dl_i/t+e_i$ with $|e_i|\le\sqrt l/2$ and $\sum_i e_i=0$. In particular $|D_i|\le(2\sqrt B+1)\sqrt{l_i}$. By shrinking $\delta_\eta$ after fixing $B$, and taking $t$ large, we make $l$ exceed any prescribed constant depending on $B$.

Use the central bound successively, imposing unit sources at every interior cut and $P$ on the final reverse piece. The record inequalities concatenate. We have
$$
        \sum_i D_i^2/l_i=D^2/t+\sum_i e_i^2/l_i\le D^2/t+k/4.
$$
Each of the $k-1$ interior choices contributes $\gg\sqrt l$ possibilities with an absolute constant. All the choices give disjoint words. Multiplication and summation leave at least $t^{-1/2}\exp(-2D^2/t-Ck)$ for an absolute $C$. Taking $B>C/\eta$ proves (11).

### 2.2. A tilted bound in a strip

For any $\epsilon>0$ and all sufficiently small $|\lambda|$, uniformly in the real number $z$,
$$
 \sum_{\substack{t\ge0,\ 0\le d\le t\\ z\le t-\gamma d<z+1}}
       e^{\lambda(d-t/2)-(1/8+\epsilon)t\lambda^2}
                     \sup_{y\ge1} A_{t,d}(y)\ \le C_\epsilon.       \tag{12}
$$
It is important to take the sum over $t$ here, especially when $b$ grows more slowly than $\ln n$. The case $\lambda=0$ is the untilted strip estimate in FD §5.2.

First restrict to $t\lambda^2\le D_0\ln(2+t)$ for a fixed $D_0$, using damping $t\lambda^2/8$. The contribution outside $|d-t/2|\le K_0\sqrt{t\ln(2+t)}$ is summable over $t$ by FD (15), taking $K_0$ sufficiently large depending on $D_0$. Indeed the negative quadratic bounds the tilt there and absorbs any fixed power required for summation. In the central range write, by FD (8),
$$
     A_{t,d}(y)=
        \sum_{e\le t,\ a\le d,\ m'\le t-e}
              2^{-e}D^*_{a,m'}(y)\pi_{d-a}(t-e-m').
$$
Here $\pi_j(s)=\Pr(G_1+\cdots+G_j=s)$ for independent positive letters of law $\Pr(G=l)=2^{-l}$, and $\pi_0$ is unit mass at zero. The coefficients have summable suprema with every polynomial weight in $a+m'$, and vanish unless $a\le m'$. Contributions with $m'+e>t^{1/3}$ are summable in $t$: the tilt on the central range is at most a fixed power of $2+t$, and $\sum_j\pi_j(s)\le1$.

For the remaining terms put $s=t-e-m'$, $j=d-a$. The shift in the tilt has bounded exponential because $|\lambda|(m'+e)$ is bounded. We have
$$
   e^{\lambda(j-s/2)-s\lambda^2/8}\pi_j(s)
            \le \Pr\{\operatorname{Bin}(s,p)=j\},\qquad
                  p=e^\lambda/(1+e^\lambda),
$$
by $\pi_j(s)=(j/s)2^{-s}\binom{s}{j}$ for positive $s$ and $\cosh(\lambda/2)\le e^{\lambda^2/8}$. At every fixed shift the constraint becomes a unit strip for $s-\gamma j$. The expected total number of visits of the Bernoulli walk $s-\gamma\operatorname{Bin}(s,p)$ to such a strip is bounded independently of its location. After a first visit, another visit $k$ steps later requires displacement less than one, with probability $\le C e^{-ck}$ by uniform positive drift for small $|\lambda|$ and the independence of future increments. This argument includes the initial time. Sum over $e,a,m'$ to get the bound on the restricted range.

To remove the restriction use the minimum cut of FD §3.4. Set
$$
               L=\left\lceil B\lambda^{-2}\ln(2/|\lambda|)\right\rceil,
                           \qquad B>4/\epsilon
$$
for $0<|\lambda|$ small. The restricted estimate with $D_0$ depending on $B$ covers $t\le2L$. For $t>2L$ cut at the first minimum $i$ of $R$ on $[L,t]$. The two pieces are admissible separately. Fixing the prefix time and count leaves a translated strip for the remaining piece. When $L\le i\le2L$, the damped weight of possible prefixes, summed over counts with the supremum at each count, is at most $C_B e^{-\epsilon i\lambda^2}$ by FD (16). For $i>2L$ the last $\lfloor\nu i/2\rfloor$ bits of the prefix have nonpositive $R$ increment, with $\nu$ from FD §3.1. The analogous weight is at most $C e^{-ci}$ by FD (14), absorbing the small tilt. These necessary conditions on the prefix allow us to discard the dependence of the cut on the remaining piece. With any finite upper limit on $t$, take the supremum of the left hand side of (12) over $z$. Its part above $2L$ is at most this supremum times
$$
               C_B(L+1)e^{-\epsilon L\lambda^2}
                                      +C\sum_{i>2L}e^{-ci}<1/2
$$
for small $|\lambda|$. Absorb and pass to the limit. This proves (12).

In particular if $z=n+O(b+1)$, then for $a\ge0$ in any fixed compact interval and either sign,
$$
 \sum_{\substack{z\le t-\gamma d<z+1\\
                \pm(t-n/\mu)\ge a\sigma_T v+o(v)}}\sup_y A_{t,d}(y)
                         \le\exp\big(-a^2 b/2+o(b)\big).            \tag{13}
$$
The perturbation may be any uniformly $o(v)$ quantity. Indeed put $\lambda=\pm2a\sqrt{\mu b/n}$. With $u=t-\gamma d$ the exponent in (12) is
$\lambda(\mu t-u)/\gamma-(1/8+\epsilon)t\lambda^2$. Its slope in $t$ has the indicated sign for $a>0$. At the threshold its value is at least $(1/2-4\epsilon)a^2b+o(b)$. Let $\epsilon\downarrow0$. The case $a=0$ uses the untilted estimate. Also, since $d=(t-u)/\gamma$, one may use the corresponding test on $d$ or $t+d$, with slopes and scales from §1.

### 2.3. Lifting an endpoint into an octave

Let $y\ge Y_0$ be a unit, $w=\log_2(X/y)\to\infty$. For each integer $d$ in a chosen interval of length $\sqrt w$, take the integer $t$, when it exists, such that
$$
                  w+1/3\le t-\gamma d\le w+2/3 .                   \tag{14}
$$
There are $\gg\sqrt w$ such pairs uniformly in the interval and the shift. Indeed $\gamma$ is irrational by unique factorization. The forward translates under the irrational rotation of the interior of an arc of length $1/3$ cover the circle. A finite subcover gives a uniform bound on gaps between successes. We will only use ranges with $0\le d\le t$.

Every admissible inverse word at such a pair gives $X\le x<2X$ by (9). By (10) the families for different pairs are disjoint. At each pair the number of sources is $2^{t-\gamma d}A^P_{t,d}(y)$, with $P$ as in (11), so the factor $\sqrt w$ from (14) can cancel the local prefactor. In particular take $d=w/(2\mu)+O(\sqrt w)$ in this construction. The central bound in §2.1 gives
$$
   \#\{x\in[X,2X): P,\ T^t x=y\text{ at a record }t=w/\mu+O(\sqrt w)\}
                                                    \gg X/y.       \tag{15}
$$
All these sources have $M(x)=M(y)$. Taking $y=2^k r$ for a fixed sufficiently large $k$ with $r$ from (1) proves the size assertion for every sample. The same argument in the octave starting at $2^m$, with unit sources, gives
$$
       \sum_{\substack{2^m\le y<2^{m+1},\ y\in F,\ 3\nmid y\\
                         \tau_*(y)\le C_F m}}1/y\gg_F1              \tag{16}
$$
for a suitable $C_F$ and all large $m$.

If $\ln y=O(b)$, take the interval of counts starting at $w/(2\mu)+a\sigma_J v$, with $a$ bounded and of either sign. Uniformly in this range
$$
 \begin{aligned}
   t&=w/\mu+a\sigma_T v+O(\sqrt n),\\
   d-t/2&=\mu a\sigma_J v+O(\sqrt n).
 \end{aligned}                                                     \tag{17}
$$
Using (11), summing over the pairs in (14), then letting $\eta\downarrow0$ gives at least
$$
                         (X/y)\exp(-a^2 b/2-o(b))                  \tag{18}
$$
sources of either specified kind. Indeed $t\sim n/\mu$ and $2\mu^3\sigma_J^2=1/2$. All error estimates are uniform for fixed bounds on $|a|$ and $(\ln y)/b$. In particular (18) has no power of $n$ in front of the exponential. For the cumulative sample one may use the octave starting at $X/2$ with $w$ changed accordingly.

## 3. The endpoint formula

Before the first minimum no state repeats, as a repeat would trap the orbit in already visited states. Summing the logarithms of the individual multipliers gives
$$
 0\le \tau_*(y)-\gamma J_*(y)-\log_2(y/M(y))
       =\sum_{\substack{i<\tau_*(y)\\ T^i y\ {\rm odd}}}
                  \log_2(1+1/(3T^i y))\ll\ln(2+\tau_*(y)).          \tag{19}
$$
The last bound uses distinct positive integers. For $\ln y=O(b)$ this says that after truncation at any fixed positive constant, the three coordinates of $C_y(1)/(\Sigma v)$ differ by $o(1)$ uniformly. For $\tau_*(y)=O(v)$ this follows by division, and for $\tau_*(y)/v\to\infty$ all three coordinates tend to infinity.

Fix $a>0$. Write $S$ for the sum in (2). We have
$$
                   1+m\gg S\gg_F e^{-a^2 b/2}                     \tag{20}
$$
by (16). First lift each of the indicated $y$ using (17)–(18) with parameter
$$
                    (a-R_X(y))_++\xi
$$
for fixed $\xi>0$, using odd sources even if all sources are allowed. By (10), (17), (19), the fact that $\ln y=O(b)=o(v)$ and the margin $\xi$, this gives the required event for large $X$. When $x$ is counted at several different $y$, their times are records with $U_t$ in a common interval of length $O(m+1)$ by (14). For records at $t<t'$ one has $U_{t'}-U_t\ge\sigma(t'-t)$. Thus the multiplicity is $O(m+1)$, whose logarithm is $o(b)$. After division by the sample size this gives
$$
      \liminf b^{-1}\big(\ln\Pr\{D_{x,j}(1)\ge a\}-\ln S\big)
                                      \ge-a\xi-\xi^2/2.
$$
Let $\xi\downarrow0$. For the fast side use (18) at a fixed $y=2^k r\ge Y_0$ with parameter $-a-\xi$. This gives the lower bound of (3).

For the upper bound work in an octave $[Z,2Z)$ with $N=\log_2 Z=n+O(m+1)$. In the cumulative case use $Z=X2^{-i}$, $1\le i\le\lceil m\rceil$, discarding at most $O(X2^{-m}+1)$ starts including a possible endpoint. For the original octave just use $Z=X$. Except for $O(Z e^{-cm})$ starts there exists a record with
$$
                  N-2m\le u=U_t<N-m.                              \tag{21}
$$
This is the argument for FD (25). At a last record before $N-2m$, in the integer strip $q\le U_i<q+1$, absence of (21) forces no new record in the next $\max(0,\lfloor N-m-q\rfloor-2)$ bits. Their fair probability is bounded by $C e^{-c(N-m-q)}$ by positive drift of $U_i-\sigma i$. The length fits in the remaining binary period budget. More explicitly, at fixed $i,J_i$ the endpoints lie in an interval of length $Z2^{-U_i}+C_\sigma$ by (9), so at most $O(Z2^{-q} e^{-c(N-m-q)})$ endpoints pass this test, by complete binary periods. Counting preimages using (12) at zero tilt and summing over strips proves the bound. Rounding the octave endpoints to integers changes only absolute constants.

At (21), $y=T^t x$ is in the band in (2) by (9). If $3\mid y$, all the preceding bits must be zero and $t\ge N-2m$, costing $O(Z e^{-c n})$ starts. For a unit $y$ we have (10), so $y\in F$. A fixed $y$ allows only
$$
          N-\log_2 y\le u\le N+1-\log_2(y-C_\sigma),
$$
covered by a bounded number of unit strips, and $2^u\ll Z/y$. In the slow event, if $R_X(y)<a$, the centered prefix clock in the chosen coordinate must reach at least $(a-R_X(y))\Sigma_j v+o(v)$ by (19), since $N=n+O(m+1)$. For $R_X(y)\ge a$ use the untilted bound. It follows from (13) that the number of sources per $y$ is at most
$$
              (Z/y)\exp\big(-b(a-R_X(y))_+^2/2+o(b)\big).
$$
For the fast event nonnegativity of the three remaining clocks suffices to replace $(a-R_X(y))_+$ by $a$. Sum over $y$ and the octaves, using $\sum Z=O(X)$. The exceptional fraction is $O_F(e^{-cm}+2^{-m})$ after reducing $c$ if necessary. Take $K$ sufficiently large in terms of $a$ to absorb this by (20). This proves (2) and (3).

## 4. From a tail bound to a bound on individual starts

Condition (4) implies (5) directly by (2), using $\ln(1+m)=o(b)$. Conversely suppose (4) fails. Along some sequence there is $y\in F$, $y\le e^{Cb}$ with $\tau_*(y)\ge c_0 v$ for some $c_0>0$. We can arrange that $3\nmid y$ at a loss of $O(b)$ steps and a bounded factor in $y$. Indeed strip off even steps until the state is odd, then take one odd step if the state is a multiple of three. These operations lie before or at the minimum for large indices since $\log_2 y=O(b)=o(v)$ and the time to the minimum is large. They preserve $F$. The new states tend to infinity, since each bounded set has a finite maximum time to its minimum. Now $\ln y\le (C+1)b$ and by (19) all three coordinates of $C_y(1)/(\Sigma v)$ are at least a common $2c_1>0$ eventually.

For any fixed $A>0$ use (18) at this $y$ with parameter $A$ and odd sources. Equations (10) and (17) give
$$
 \limsup b^{-1}\ln\Pr\{D_{x,j}(1)\ge A+c_1\}
                                \ge -A^2/2-C-1.
$$
Taking $A$ large enough that $(A+c_1)^2/2>A^2/2+C+1$ contradicts (5). This argument works at any growing speed under consideration. In particular it uses no lower bound such as $b\gg\ln n$.

## 5. Paths all the way to the minimum

### 5.1. Upper bound under (4)

Choose $m=m(X)$ so that
$$
        b\ll m,\quad m/b\to\infty,\quad m=o(v),\qquad
              \max_{y\in F,\ y\le2^{3m}}\tau_*(y)=o(v).
                                                                    \tag{22}
$$
This follows by taking $m/b$ to infinity sufficiently slowly in (4). Set $q=n-m$. Apply FD Theorem 2 to weak passages at depths $qs$, $0\le s\le1$, on the full, unrestricted sample interval. Its log length is $n+O(1)$ and the margin divided by $b$ tends to infinity. Use $\sqrt{nb}$ in the normalization instead of $\sqrt{qb}$, an asymptotically unit change. Denote the three centered paths so obtained by $B_x(s)$, using the FD convention when the final passage fails. Passing to any of our restrictions can multiply exceptional probabilities by at most a fixed factor. Thus the closed-set upper bound, including the infinite rate for missing the last passage, survives.

Except for a set of infinite rate we have $n-m/2\le\log_2 x\le n+1$. Before depth $q$ the cap has no effect. The state at the passage of $q$ is at most $2^{m+1}$ and belongs to $F$, since all earlier states were larger, so all remaining clocks are $o(v)$ by (22). Hence $D_x$ differs uniformly by $o(1)$ on this event from
$$
                         B_x(\min(s\log_2 x/q,1)).
$$
The discrepancy of the centering terms is at most $O(m/v)$. The change of argument is uniformly $o(1)$. By compactness of the energy sublevels in (6), all of which consist of continuous paths, the closed-set upper bound for $B_x$ gives
$$
   \lim_{\delta\downarrow0}\limsup b^{-1}\ln
             \Pr\{\omega(B_x,\delta)\ge u\}=-\infty
                                      \qquad(u>0),                 \tag{23}
$$
where $\omega$ denotes the uniform modulus of continuity. This transfers the upper bound to $D_x$ by closed neighborhoods, as in FD §4.4.

### 5.2. Lower bound without (4)

Use any $m$ with $m/b\to\infty$, $m=o(v)$ and put $q=n-m$. We use only (23) for the unrestricted weak passages to $q$. Fix a finite-energy path $f$ and an open ball about $(f,f,f)$. Let
$$
                  0=s_0<s_1<\cdots<s_p=1
$$
be a fixed fine partition, to be specified. Choose a fixed unit $y=2^k r\ge Y_0$ with $r$ from (1). Use the starting octave $[Z,2Z)$ with $Z=X$ or $Z=X/2$ as appropriate, and $w=\log_2(Z/y)=n+O_F(1)$. Prescribe cumulative forward shortcut times and cumulative odd counts at the cuts. Use zero at the origin. At interior cuts take
$$
 \begin{aligned}
  t_i&=\left\lfloor s_i w/\mu+\sigma_T v f(s_i)\right\rfloor,\\
  d_i&=s_i w/(2\mu)+\sigma_J v f(s_i)+O(\sqrt n),
 \end{aligned}                                                     \tag{24}
$$
taking every integer in an interval of length $\sqrt n$ beginning at the indicated center for $d_i$. At the last cut choose $(t_p,d_p)$ by (14), with an interval for $d_p$ starting at $w/(2\mu)+\sigma_J v f(1)$. Each cut gives $\gg\sqrt n$ choices. The times and counts are strictly increasing for large $X$ since the partition is fixed.

Read the pieces backwards from $y$, requiring an admissible piece at each increment $(\Delta t_i,\Delta d_i)$, unit sources for all except the piece nearest the start, and an odd source there. All cuts are records in forward order. For each piece
$$
    \Delta d_i-\Delta t_i/2=\mu\sigma_J v\Delta f_i+O(\sqrt n),
                   \qquad \Delta t_i\sim n\Delta s_i/\mu.
$$
By (11) the product of the lower weights, for any given choices, is at least
$$
 \gg_{f,\eta,\{s_i\}} n^{-p/2}
     \exp\left[-b\left((1/2+\eta/4)
                   \sum_{i=1}^p\frac{(\Delta f_i)^2}{\Delta s_i}
                            +o(1)\right)\right].
$$
Indeed $\mu^3\sigma_J^2=1/4$. By (9) and (14), each concatenated word gives a source in the prescribed octave. The factor converting its weight to its count is $2^{t_p-\gamma d_p}\asymp Z/y$. Distinct choices are disjoint by (10) and determinism at the prescribed interior times. Summing cancels $n^{-p/2}$. All sources belong to $F$ and are odd. Letting $\eta\downarrow0$ gives a logarithmic probability lower bound of $-\tfrac12\sum_i(\Delta f_i)^2/\Delta s_i$, at least $-I(f,f,f)$.

To see that these prescriptions describe first passages, note that every cut state $z_i=T^{t_i}x$ is at least $y$. At each cut all earlier states are strictly larger by (9) applied from $z_i$ and the choice of $Y_0$. The first weak passage of the actual depth $\log_2(x/z_i)$ occurs exactly at $t_i$. At an interior cut this depth equals $t_i-\gamma d_i+O(1)=s_i w+O(\sqrt n)$ by (9). Thus $B_x$ has the three required values $f(s_i)+o(1)$ at arguments $s_i+o(1)$, since the $O(\sqrt n)$ errors are $o(v)$. At the final cut $z_p=y$. The crossing of $q$ lies before $t_p$, and its state is at most $2^{m+1}$. The reverse lower bound $2^{\sigma i}(y-C_\sigma)$ in (9) gives at most $O(m+1)$ steps from that crossing to $y$. The remaining time to the minimum is fixed. In particular $B_x(1)=(f(1),f(1),f(1))+o(1)$, and on the constructed sources the comparison in §5.1 holds without (22).

Choose the mesh so fine that $f$ varies by less than a small fraction of the ball radius on twice the mesh, and that violating (23) with the same tolerance on twice the mesh has rate greater than $I(f,f,f)+1$. Subtract these exceptions from the count. The retained paths lie in the prescribed ball, using the comparison with $B_x$ also for the small change of argument. This proves the lower bound.

### 5.3. Equivalence

The upper and lower bounds prove (6) under (4). Evaluation at 1 in any one coordinate is continuous and the least energy at height at least $a>0$ is $a^2/2$, by Cauchy–Schwarz and a straight path. This gives (5) and completes the equivalence. The same reasoning covers a single coordinate. Replacing $v$ by $\sqrt{b\log_2 x}$ preserves the proof of the lower bound on the chosen octave and the upper bound under (4) by (23) and the corresponding supremum-norm bound. In the necessity argument of §4 the chosen octave also has $\log_2 x=n+O(1)$, so the fixed positive margin can simply be decreased.

## 6. Growth scales

With $b=\ln\ln X$ or $b=\ln n$ the two scales differ by a bounded additive constant. Now (4) is equivalent to (7). Indeed $e^{Cb}$ has polynomial size in $n$, and conversely one can take $n=Y^\epsilon$ with any fixed $\epsilon>0$ and choose $C>1/\epsilon$. The identical substitution with $n=(\ln Y)^{1/\alpha}$ proves (8). A uniform logarithmic bound gives (4) for all speeds because $b=o(v)$. If $\tau_*(y)/\ln y$ is unbounded on $F$, take a sequence with that ratio tending to infinity, $n=\tau_*(y)$ strictly increasing and $b=\sqrt{n\ln y}$. Along it $b=o(n)$ and $v=o(n)$, while $y\le e^b$. This violates (4). The sequence can be completed to an admissible speed at other sample sizes, for example by using $\sqrt n$ there.

In the notation of [Leen v2, §10, “The slow side at $s=1$”](https://doi.org/10.5281/zenodo.23269488), (BS$'$) requires that for every $B>0$ there be a fixed $\kappa_B$ such that on odd octaves $[X,2X)$,
$$
 \Pr\left\{ J_*(x)\ge \frac{\ln X}{\ln(4/3)}
                 +\kappa_B\sqrt{\ln X\ln\ln X}\right\}\ll_B(\ln X)^{-B}.
                                                                    \tag{25}
$$
Condition (5) for this coordinate implies (25) by taking the constant large, since $1/(2\mu)=\ln 2/\ln(4/3)$. Conversely if (7) fails, there is $c>0$ and a sequence $y\to\infty$ with $\tau_*(y)\ge y^c$. Remove even steps and possibly one odd step as in §4, so that $y$ is a unit, still with this bound after decreasing $c$. Take $n=\tau_*(y)$, $X=2^n$. The odd sources in (15) have relative mass $\gg1/y\ge n^{-1/c}$, and by (19) and the central count used in (15) they have
$$
              J_*(x)\ge n/(2\mu)+n/\gamma-O(\sqrt n+\ln n).
$$
This contradicts (25) for $B>1/c$ and any fixed $\kappa_B$. This proves Corollary 3 without using a slow-side upper bound from another source.

## 7. Scope

The rate statement is logarithmic. The relative Gaussian estimates in more restricted ranges in Leen v2 are different statements. Formula (2) can be evaluated, to the stated precision, using only the small starts in its sum, but no uniform bound on their times has been assumed or proved. In particular a trajectory with minimum equal to its start has $\tau_*=0$ regardless of its later behavior. A bound for this clock by itself does not dispose of nontrivial cycles or escaping orbits.
