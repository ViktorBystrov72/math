# Exact Collatz clock pairs, odd fractions and extremal stopping times

21 December 2026 · Research manuscript

We count odd positive integers that reach 1, prescribing both the first arrival time and the number of odd inputs. Near the central slope we obtain two-sided bounds by averaging Gaussian kernels against one finite positive measure on the nonnegative half-integers. On the fast side its atom at zero already gives the correct quadratic constant. On the slow side the other atoms can change the answer.

For fractions at least $1/2+\epsilon$ our lower count in **every** sufficiently large octave has loss in the power of $X$ at most $(4/\ln(4/3)+o(1))\epsilon^2$ as $\epsilon\downarrow0$. This gives the coefficient in the independent model on the lower-bound side of the comparison in [Winkler, §6](https://doi.org/10.5281/zenodo.25106985). There is a sharp obstruction to any converse power saving. A power saving even at **one exact rational fraction** strictly between $1/2$ and $\log_3 2$ would imply a uniform logarithmic bound for the total stopping time on all converging starts.

## 1. Results and comparison

Use the shortcut map $T(2z)=z$, $T(2z+1)=3z+2$ and let $J_i(x)$ count odd inputs before time $i$. For converging starts define
$$
    A(x)=\min\{i:T^ix=1\},\qquad d(x)=J_{A(x)}(x),\qquad
    \rho(x)=d(x)/A(x)\quad(x>1).
$$
All counts below are of **odd converging starts greater than one**, with the exception of the explicit condition on all convergent integers in Theorem 3. Write
$$
 \gamma=\log_2 3,\qquad \mu=1-\gamma/2,\qquad g=\ln(4/3)=2\mu\ln 2.
$$
Let $N(A,d)$ be the count at the prescribed pair of nonnegative integers $A,d$ and let $N_\eta(A,d)$ restrict the start further to $((1-\eta)L,L)$, where
$$
                    L=2^A3^{-d},\qquad D=d-A/2 .
$$

**Theorem 1.** There is a fixed finite positive measure $\nu$ on $\{0,1/2,1,3/2,\ldots\}$ with an atom of mass 1 at zero. For each $\zeta>0$ sufficiently small there is $\delta>0$ such that for all large $A$ and $|D|\le\delta A$,
$$
 \begin{aligned}
  \int e^{-(2+\zeta)(D-z)^2/A}\,d\nu(z)
        &\ll_\zeta \frac{\sqrt A}{L}N(A,d)\\
        &\ll_\zeta \int e^{-(2-\zeta)(D-z)^2/A}\,d\nu(z).
 \end{aligned}                                                     \tag{1}
$$
In particular, for $0<\eta<1$,
$$
 \frac{\sqrt A}{L}N_\eta(A,d)\gg_{\zeta,\eta}e^{-(2+\zeta)D^2/A},
 \qquad
 \frac{\sqrt A}{L}N(A,d)\ll_\zeta e^{-(2-\zeta)D^2/A}\quad(D\le0).
                                                                    \tag{2}
$$
Here the lower bound allows both signs of $D$. The measure in (1) is given in §3.

Let $P_\pm(X,\epsilon)$ be $1/X$ times the count with
$\pm(\rho(x)-1/2)\ge\epsilon$ in $[X,2X)$. The same notation may be used for $(1,X]$.

**Theorem 2.** For every sufficiently small $\zeta>0$, all large $X$ and $0\le\epsilon\le\delta_\zeta$,
$$
 \begin{aligned}
    P_\pm(X,\epsilon)&\gg_\zeta X^{-(4/g+\zeta)\epsilon^2},\\
    P_-(X,\epsilon)&\ll_\zeta X^{-(4/g-\zeta)\epsilon^2}.
 \end{aligned}                                                     \tag{3}
$$
In particular if $\epsilon\to0$ and $\epsilon^2\ln X\to\infty$, then
$$
 \frac{\ln P_-(X,\epsilon)}{\epsilon^2\ln X}\to -4/g,\qquad
 \liminf\frac{\ln P_+(X,\epsilon)}{\epsilon^2\ln X}\ge -4/g.         \tag{4}
$$
For Winkler's $E(\alpha)=\liminf_{X\to\infty}\ln\#\{x\le X:\rho(x)\ge\alpha\}/\ln X$ this gives
$$
        \limsup_{\epsilon\downarrow0}
              \frac{1-E(1/2+\epsilon)}{\epsilon^2}\le4/g .          \tag{5}
$$
The same lower exponent holds with the octave count in $E$. For the cumulative count it even holds along rational $\alpha\downarrow1/2$ with $\rho(x)=\alpha$ required exactly.

**Theorem 3.** The following are equivalent.

* On all positive integers reaching 1,
  $$
                      A(x)\ll\ln(2+x).                             \tag{6}
  $$
* For some fixed $1/2<\alpha<1/\gamma$, the count up to $X$ with $\rho(x)\ge\alpha$ is $O(X^{1-c})$ for some $c>0$.
* For some **rational** $1/2<\alpha<1/\gamma$, the count up to $X$ with $\rho(x)=\alpha$ is $O(X^{1-c})$ for some $c>0$.
* The measure $\nu$ has a finite positive exponential moment.

Under (6) both upper bounds in (2)–(3) hold on the slow side as well, with the allowed neighborhood and constants depending also on (6). If (6) fails, at every fixed rational $\alpha$ in that interval there are arbitrarily large octaves containing $X^{1-o(1)}$ such starts at a **single pair** $(A,d)$ with $d/A=\alpha$. This last assertion concerns a subsequence. We do not identify the slow-side lower limit in that case.

[Winkler, Theorem 1](https://doi.org/10.5281/zenodo.25106985) obtained $40\ln2/g^2$ in (5), with a quantitative fixed range. Our coefficient is asymptotic and the proof gives no numerical onset. Winkler's Corollary 3 gives a lower bound with a fixed prefactor and the sharp exponent when $|2d-A|\le C\sqrt{d\ln d}$. We use a small loss in the quadratic coefficient to reach a linear range and give an upper estimate too. For the overlap with Leen's moderate results at a scalar threshold see Winkler's Remark 8 and [Leen v2, §10](https://doi.org/10.5281/zenodo.23269488). The estimates below do not use a biased Fourier estimate.

## 2. Local bounds at a record

Use the same notation for admissible words as in [Minimum deviations, §2](minimum-deviations.md) (MD), with $\sigma=1/16$. In particular $U_i=i-\gamma J_i$ and a record is a running maximum of $U_i-\sigma i$. Let $A_{t,j}(y)$ be the weight of inverse words from $y$ of length $t$ with $j$ ones that end at a record in forward order. The weight of a word is $2^{-t}3^j$. Use $A^{\rm odd}$ if only odd sources are allowed. Write $D'=j-t/2$.

MD (11) gives the following lower bound for each fixed small $\xi>0$, when $|D'|\le\delta_0 t$ for sufficiently small $\delta_0=\delta_0(\xi)>0$ and $t$ is large. We include the matching upper estimate:
$$
 c_\xi e^{-(2+\xi)D'^2/t}
  \le \sqrt t\,A^{\rm odd}_{t,j}(y)
  \le \sqrt t\,A_{t,j}(y)
  \le C_\xi e^{-(2-\xi)D'^2/t}
                             \qquad(3\nmid y).                    \tag{7}
$$
The upper bound holds for all $y$. Outside this window $\sup_y A_{t,j}(y)\ll_\xi e^{-c_\xi t}$.

To verify the upper bounds use [Functional deviations](functional-deviations.md) (FD). By FD (13) with tilt $\lambda=4D'/t$ and sufficiently small error constant, the bound before multiplying by $\sqrt t$ is $O_\xi(e^{-(2-\xi/2)D'^2/t})$ in a sufficiently small linear window. Outside it use a small fixed tilt of the appropriate sign. The resulting estimates suffice when $|D'|\ge K\sqrt{t\ln t}$ with $K$ sufficiently large depending on $\xi$.

For $|D'|\le K\sqrt{t\ln t}$ use FD (8):
$$
     A_{t,j}(y)=\sum_{e,a,m}2^{-e}D^*_{a,m}(y)\pi_{j-a}(t-e-m).
$$
Here the sum is over nonnegative indices with $a\le j$, $e+m\le t$, and nonzero coefficients require $a\le m$. The coefficients are summable with every polynomial weight in $a+m$, taking the supremum over $y$ separately. The terms with $e+m>t^{1/3}$ thus contribute $O_B(t^{-B})$ for any $B$, which suffices for this fixed $K$. For $s=t-e-m$, $l=j-a$ in the remainder, $\pi_l(s)=(l/s)2^{-s}\binom{s}{l}$. Stirling's formula gives
$$
       \pi_l(s)\ll t^{-1/2}\exp(-2D'^2/t).
$$
Indeed $l-s/2=D'+O(t^{1/3})$, giving an $o(1)$ change in the quadratic exponent, and the binary entropy loss in natural logarithms is at least twice the squared deviation of the proportion. This proves (7).

For the lower bound of (2) fix a sufficiently large $k$ and use $y=2^k$, $t=A-k$, $j=d$. The reverse formula in MD (9) puts every such odd source in $((1-C_\sigma/2^k)L,L)$, strictly below $L$ because at least one bit is odd. Take $C_\sigma/2^k<\eta$. Earlier visits to 1 are impossible since a visit would keep the orbit in $\{1,2\}$. The subsequent $k$ halvings therefore give the prescribed first arrival. The number of these sources is $2^{-k}L A^{\rm odd}_{A-k,d}(2^k)$. Apply (7) with $\xi<\zeta$. The fixed shift changes the squared displacement divided by the time by $O_k(1)$ in the stated range. This proves the lower bound.

## 3. A finite measure of remaining paths

For a converging $y$ put $h_y=A(y)$, $e_y=d(y)$ and
$$
   u_y=h_y-\gamma e_y,\qquad z_y=e_y-h_y/2,\qquad w_y=2^{-u_y}.
$$
We use the simple-path estimate of [All dates, §8](../all-dates.md) in the form
$$
                   0\le u_y-\log_2 y\le C_0 .                     \tag{8}
$$
Indeed the difference is the sum of $\log_2(1+1/(3v))$ over distinct odd inputs before reaching 1. The cited packing argument bounds it by an absolute constant. Briefly, on the octave $[2^k,2^{k+1})$ look $\lfloor k/4\rfloor$ shortcuts ahead. The parity bijection and binomial concentration leave $O(2^{(1-c)k})$ exceptions to a multiplier $\le2^{-\lfloor k/4\rfloor/8}$. All other images are $\ll 2^{(1-c')k}$ by the affine formula, and distinct on the simple path except for the last $\lfloor k/4\rfloor$ positions where the look-ahead may extend past the end. Summation over $k$ gives (8).

Take the set
$$
 \mathcal B=\{y\text{ converging}:3\nmid y,\
            i-\gamma J_i(y)<\sigma i\ \text{for }1\le i\le h_y\},
          \qquad \nu=\sum_{y\in\mathcal B}w_y\,\delta_{z_y}.         \tag{9}
$$
There is a unit atom from $y=1$. For every other member,
$$
        z_y>c_*h_y,\qquad c_*=(\mu-\sigma)/\gamma>0,\qquad
                    \log_2 y\le u_y<\sigma h_y.                   \tag{10}
$$
In the octave $[2^k,2^{k+1})$ with $k\ge1$ take the first $k$ bits. They contain more than $(1-\sigma)k/\gamma$ ones. This proportion exceeds $1/2$, so by the parity bijection there are at most $2^{(1-c)k}$ candidates for some $c>0$. As $w_y\le1/y$, the measure is finite, with $\sum_{y\in\mathcal B,\ y\ge Y}w_y\ll Y^{-c}$.

The split at a minimum in inverse order has precedents in [Everywhere trace (9)](../ternary-envelope.md) and [Weighted floor stages §4](weighted-floor-stages.md). Here we use the **last record up to the first visit to 1**, with the two total clocks fixed. Suppose first that $|D|\le\delta A$ for small fixed $\delta$. At the last record $t$ write $y=T^t x$. The remaining path has length $h_y=A-t$, and no later record means exactly the strict inequalities in (9). Also
$$
            t\ \ge\ U_t=A-\gamma d-u_y
                       \ \ge\ (\mu-\gamma\delta-\sigma)A .         \tag{11}
$$
In particular $t>0$ and the odd source forces $3\nmid y$. The prefix ending at $y$ has length $t=A-h_y$, count $j=d-e_y$, displacement $D'=D-z_y$ and inverse count factor $2^{t-\gamma j}=Lw_y$.

Conversely, for $y\in\mathcal B\setminus\{1\}$ every such record prefix from an odd source gives the prescribed first visit to 1. Indeed $2\notin\mathcal B$, and no visit to 1 can precede $y>2$. The strict inequalities ensure that this record is the last one. Thus these contributions for different $y$ are disjoint. For $y=1$ the unrestricted record count is an upper bound since it allows complete laps. A lower bound at exactly this last record is given by the construction at the end of §2. Its final $k$ halvings make the terminal time a record.

Choose $\xi$ much smaller than $\zeta$ and then $\theta>0$ so small that
$$
      (2+\xi)/(1-\theta)<2+\zeta,\qquad
           (\delta+\theta/2)/(1-\theta)<\delta_0(\xi)
$$
for all sufficiently small $\delta$. If $h_y\le\theta A$, (7) applies to every indicated pair for large $A$. The factor $\sqrt{A/t}$ is bounded. Multiplying by $w_y$ and summing proves the two estimates with the integrals restricted to $h_y\le\theta A$, using §2 at $y=1$. For $h_y>\theta A$, take $\delta<c_*\theta/2$. Then $D-z_y<-c_*\theta A/2$. In the actual count, (11), (7) and its large-deviation extension bound this part of $\sqrt A N/L$ by $O(e^{-c' A})$ after summing the weights. In either comparison integral this part is likewise $O(e^{-c'' A})$. Both errors are absorbed by the zero atom after a further decrease of $\delta$. This proves (1). Since all $z_y\ge0$, (2) follows.

We record also a consequence for later use. For every fixed $\delta>0$ we have
$$
             N(A,d)/L\ll_\delta e^{-c_\delta A}
                                      \qquad(D\le-\delta A).      \tag{12}
$$
Indeed (11) holds with $\mu-\sigma$ on the right as coefficient, and $D-z_y\le-\delta A$ at every contribution. Use (7) or its large-deviation extension. Impossible pairs count as zero.

## 4. The logarithmic bound and exact rational fractions

Suppose (6) holds. By (10) and the power tail in $y$ after (10), $\int e^{c z}\,d\nu(z)<\infty$ for some $c>0$. Conversely suppose that moment is finite. Each member of $\mathcal B$ satisfies $w_y e^{c z_y}\ll1$. Thus (8) and (10) give $h_y\ll\ln(2+y)$. For any converging unit $x$ split at the last record, possibly at zero. Its remaining state $y$ belongs to $\mathcal B$, since the forward image of a unit is a unit. Moreover
$$
                \sigma t\le U_t=u_x-u_y\le\log_2 x+C_0,\qquad
                    \log_2 y\le u_y\le u_x .
$$
It follows that $A(x)=t+h_y\ll\ln(2+x)$. For any other start strip off the initial even run and take at most one odd step to get a unit. This costs $O(\ln(2+x))$ and the resulting integer is at most $2x$. Thus (6) follows.

Under (6), use (1) with a slightly smaller error parameter. For $D\ge0$ the additional factor inside the upper integral, after extracting its value at zero, is bounded by $\exp(4Dz/A)$. Take $D/A$ sufficiently small that the exponential moment applies. This gives the slow-side upper bound in (2).

For each fixed $\delta>0$ under (6) we also have the analogue of (12) for $D\ge\delta A$. Indeed the pairs counted have $u_x\ge c A$ for large $A$ by (6) and (8). In the last record split, $h_y\ll \ln(2+y)\ll1+u_y$ even if $y$ is a multiple of three. If $h_y\ge\theta A$ for a small fixed $\theta>0$, the weights of such $y\in\mathcal B$ sum to $O(e^{-c' A})$ by the tail in $y$. Use the uniform bound on $A_{t,j}$ in FD (9). If $t=0$ and $3\mid y$ the only possible source at this last record is $x=y$. Such starts have $U_i(x)<\sigma i$ for all $1\le i\le A$, and their total weight $1/L$ is still $O(e^{-c''A})$ after summation by the identical count following (10), which used no unit restriction. If $h_y<\theta A$, then $D-z_y\ge(\delta-\theta/2)A$ and $t\ge(1-\theta)A$. Use the fixed-deviation estimate from §2 and sum the finite weights. This proves the assertion for a sufficiently small $\theta$.

For all starts in an octave, $u_x=\log_2 X+O(1)$ by (8), so $L\asymp X$. Under (6) we have $A\asymp\ln X$, and the number of pairs is polynomial in $\ln X$. Thus the last estimate gives a power saving for every fixed fraction above $1/2$ in the octave and, by summation, in the cumulative count.

Suppose next that (6) fails. By removing the initial even run and at most one odd step we obtain converging units $y\to\infty$ with $h=h_y$ satisfying $h/\ln y\to\infty$. Put $e=e_y$, so $e/h\to1/\gamma$ by (8). Fix a rational $1/2<\alpha<1/\gamma$ with denominator $q$. Choose an integer $t$ such that
$$
      t=\frac{e-\alpha h}{\alpha-1/2}+O(q),\qquad
      t+h\equiv0\bmod q,\qquad j=\alpha(t+h)-e .
$$
Then $t\asymp_\alpha h$ and $j=t/2+O_\alpha(1)$ is integral. By (7) there are $\gg_\alpha 2^{t-\gamma j}/\sqrt t$ odd sources reaching $y$ at the indicated pair. They all lie in the octave starting at $X=2^{t-\gamma j}y/2$ for large $y$ by MD (9). Since $y>2$, none has hit 1 previously. They give a **single exact pair** $(t+h,j+e)$ of ratio $\alpha$ and their number is
$$
                    \gg_\alpha X/(y\sqrt t)=X^{1-o(1)},
$$
using $\ln X\asymp_\alpha h$. This rules out the asserted saving at every rational fraction in the interval. A saving for a tail at any real fraction in it would imply a saving at a larger rational fraction in it. This proves all the equivalences of Theorem 3.

## 5. Octaves and powers

For $n=\log_2 X$, let $\alpha=1/2\pm\epsilon$ and $d_0=\alpha n/(1-\gamma\alpha)$. Use the integers $d$ in
$$
          \sqrt n\le\pm(d-d_0)\le2\sqrt n .
$$
For each take the integer $A$, when it exists, with $n+1/3\le A-\gamma d\le n+2/3$. There are $\gg\sqrt n$ different pairs by the irrational rotation argument of MD (14). Since $d-\alpha A=(1-\gamma\alpha)(d-d_0)+O(1)$, these pairs meet the required threshold. Also
$$
         A=n/(1-\gamma\alpha)+O(\sqrt n),\qquad
         D=\pm\epsilon A+O(\sqrt n).
$$
All the intervals $((1-\eta)L,L)$ are in the desired octave for a sufficiently small fixed $\eta>0$. Summing the lower estimate of (2) with parameter $\xi>0$ over the disjoint pairs gives
$$
    P_\pm(X,\epsilon)
     \gg_\xi \exp\left(-\frac{(2+\xi)\epsilon^2 n}{1-\gamma\alpha}
                                  -O(\epsilon\sqrt n+1)\right).
$$
For every $\xi>0$ the error is bounded in absolute value by $\xi\epsilon^2 n+O_\xi(1)$. Since $2/(\mu\ln 2)=4/g$, choosing $\xi$ small and then restricting $\epsilon$ proves the first half of (3).

For the upper bound take the fast side unconditionally, or either side under (6). All contributing pairs have $A\asymp n$. On the fast side this follows from $A\ge u_x$ and $u_x\ge\mu A$, together with (8). The range $|D|>\delta A$ for fixed $\delta>0$ costs $O_\delta(e^{-c_\delta n})$ by (12) or its counterpart in §4, after summing over pairs. In the remaining range, by (8) there are $O(1)$ choices of $A$ per half-integer $D$, since $\mu A-\gamma D=n+O(1)$. Moreover
$$
            D^2/A\ge\epsilon^2 A\ge\epsilon^2 n/(\mu+\gamma\delta).
$$
Apply (2) with small parameter $\xi$ and reserve a factor $e^{-\xi D^2/A}$ for summation. The sum of these factors over the remaining pairs is $O_\xi(\sqrt n)$, cancelling $1/\sqrt A$. Thus the remaining contribution to $P_\pm$ is at most
$$
                O_\xi\left(\exp\left(
                   -\frac{(2-2\xi)\epsilon^2 n}{\mu+\gamma\delta}
                                      \right)\right).
$$
Take $\xi,\delta$ sufficiently small and then $\delta_\zeta$ small enough to absorb the discarded exponential tail. This proves the upper estimates.

The cumulative lower bound follows from the last octave, and the upper bound from a geometric sum over octaves since the exponent of the count is bounded away from zero. This proves (3)–(5). For the exact rational variant of (5), take $A$ the largest multiple of the denominator $q$ of $\alpha$ with $(1-\gamma\alpha)A\le n$, and $d=\alpha A$. Then $L\le X$ and $L\gg_\alpha X$. The lower bound (2) at this pair gives a cumulative exponent at least
$$
                     1-\frac{(2+\xi)(\alpha-1/2)^2}
                                  {(1-\gamma\alpha)\ln2}
$$
for $\alpha$ sufficiently close to $1/2$ depending on $\xi$. First let $X\to\infty$ at fixed $\alpha$, then $\alpha\downarrow1/2$ through rationals, then $\xi\downarrow0$. The argument uses a cumulative count here since fixing a rational fraction spaces the possible values of $\log_2 L$ by $q(1-\gamma\alpha)$.

## 6. Limits of the argument

The local comparison (1) allows slow-side excess from a remaining trajectory with many odd inputs. Nothing in the proof rules out such contributions. The logarithmic bound in (6) is open. It concerns only starts reaching 1, so even its proof would not by itself exclude a second component. No trajectory search or inversion of a finite numerical certificate is used.
