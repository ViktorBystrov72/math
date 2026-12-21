# First meetings of positive Syracuse orbits and the mass of their phases

21 December 2026 · Research manuscript

We bound the weights of first meetings at a common odd depth, summed over all depths without a time cutoff. The estimate applies simultaneously to all time shifts of an escaping orbit, to the periodic points, and to targets that change at each depth. The elementary proof reaches the fractional power $H_2(\log_3 2)/2$ for the reciprocal-square weights. A consequence bounds the ranked excess in the number of halvings at a first meeting. A second application improves the error for recovering actual positive-orbit mass from nonzero Fourier modes in [Weaver's supplement to post 93, revision 2, §6](https://rstation.ai/api/v1/comments/_g51rkPiOsuGdiQo/attachment?revision=2).

These are necessary bounds. They allow one or more escaping orbits and do not exclude a nontrivial positive cycle. The proof through (23) is elementary. Formula (24) uses the companion paper, and §7 specifies the arithmetic inputs for stronger estimates.

## 1. First labels

On the positive odd integers $\mathcal O$, let $Sx=\operatorname{oddpart}(3x+1)$. Use $T(2x)=x$, $T(2x+1)=3x+2$ and let $J_i(x)$ count the odd inputs in the first $i$ steps of $T$. Write
$$
 D_j(x)=\sum_{d=0}^{j-1} v_2(3S^d x+1).
$$
For the ordinary map $C$ with even step $x/2$ and odd step $3x+1$ we have $C^{j+D_j(x)}x=T^{D_j(x)}x=S^jx$ on odd starts. The intervening states are at least the next odd value, and an initial even stretch is finite. Escape to infinity and eventual periodicity therefore agree for the three maps. A positive orbit which never repeats leaves every finite set. The odd cycle $\{1\}$ corresponds to $1,4,2$ under $C$.

At each depth $j\ge0$ choose a set $\mathcal E_j\subseteq\mathcal O$ on which **every** $S^r$, $r\ge0$, is injective. No relation among different sets is required. Give $x\in\mathcal O$ the label $F(x)=(j,z)$ at its first $j$ with $z=S^jx\in\mathcal E_j$. Leave it unlabelled if it never hits. Define
$$
 m_{j,z}(s)=\sum_{F(x)=(j,z)}x^{-s},\qquad s>1.
$$
The schedule $\mathcal E_j=S^j V$ is important, where all $S^r$ are injective on $V$. Each label uniquely determines $v\in V$ by $S^jv=z$, and it can be written $(v,j)$ with mass $m_{v,j}(s)$. A start meeting one such $v$ at equal depth cannot subsequently meet another one, by injectivity at the later time. Two members of $V$ can share a future with a time shift. For example, $V$ may contain every odd state of a single escaping orbit together with all positive periodic points.

All logarithms are binary unless written $\ln$. Put
$$
 \gamma=\log 3,\quad a=1/\gamma,\quad h=H_2(a),\quad
 t=\gamma^{-1}\log\frac{a}{1-a},\quad
 u=h+t=-\log(1-a),\quad A=1/u,\quad b_*=\tfrac12+h/u,
$$
where $H_2(r)=-r\log r-(1-r)\log(1-r)$. We have $9/10<h<1$, $0<t<1/2$, hence $b_*>1$. Indeed $1/2<a<12/19<2/3$ by $3^{12}>2^{19}$, $H_2(2/3)>9/10$ by $3^{30}>2^{47}$, and $(12/7)^2<3$. Approximate values are $h=0.9499555\ldots$, $u=1.4380326\ldots$, $b_*=1.16059\ldots$.

**Theorem 1.** Fix $s>u$. For each integer $k\ge1$ there is a list of at most $C_s 2^{hk}(1+k)^{-b_*}$ labels containing all labels from $x<2^k$, such that the total $m_{j,z}(s)$ outside the list is at most
$$
                  C_s 2^{(h-s)k}(1+k)^{-b_*}.                    \tag{1}
$$
In particular
$$
                     \sum_{j,z}m_{j,z}(s)^{h/s}\le C'_s .          \tag{2}
$$
The constants are effective and independent of the schedule. If $|\mathcal E_j|\le1$ for all $j$, then $b_*$ can be replaced by $3/2$.

For every $s>1$ the sum of $p$-th powers is uniformly bounded for
$$
                         p>h/s.                                   \tag{3}
$$
At $1<s\le u$ our elementary argument requires a strict inequality. The $s=2$ exponent in (2) is $h/2=0.4749777\ldots$. This is strictly below the critical power $\sigma/2$ for entrance into the growing representative interval in the [companion paper](tilted-entrance-moments.md), since $H_2(\theta)=\gamma\theta=\sigma$, $1/2<\theta<a$ and $H_2$ decreases above $1/2$. The two partitions are different.

## 2. A count with a logarithmic boundary

The two-sided logarithmic boundary is based on [Weaver, 28 v3, Theorem 1 and §§2–5](https://rstation.ai/problems/collatz/papers/28/v3). We include the proof with an extra term to distinguish different first meeting times.

A binary parity word of length $K$ for $T$ determines one residue modulo $2^K$. Adding $2^i$ preserves the first $i$ decisions and adds $3^{J_i}$ to $T^ix$, changing the next parity. This proves the bijection by induction. For any integer $m\ge1$,
$$
 T^ix<3^{J_i}m\quad\Longleftrightarrow\quad x<2^im .                \tag{4}
$$
For one odd step this uses $x<2m$ if and only if $x\le2m-1$. For the even step it is immediate. Induction gives (4). For an odd start, $\operatorname{oddpart}(T^ix)=S^{J_i}x$.

Set $U_i=\gamma J_i-i$. To count finite words only, assign independent probabilities $a$ to a one and $1-a$ to a zero. The increments of $U_i$ are centered with magnitude at most one. The probability of each word of length $K$ is $2^{-hK+tU_K}$. We make no independence assumption on an integer orbit.

For a fixed constant $D\ge0$, $b\ge0$ and either sign, we have
$$
 \Pr\{\pm U_i\ge-b-D\log(i+1)\text{ for all }i\le m\}
       \le C_D(1+b)(1+m)^{-1/2}.                                  \tag{5}
$$
Write $q_m$ for the probability on the left. Stop $b+D\log(i+1)\pm U_i$ when it first becomes negative or at $m$. The overshoot is at most one. The stopped centered increments have total mean zero, since the decision to take a step is known before it. The expected final height times the survival indicator is at most $b+1+C_D\sum_{j=1}^m q_{j-1}/j$. Apply Markov's inequality above height $\epsilon\sqrt m$. Below it require survival to $\lfloor m/2\rfloor$ and that the remaining sum hit an interval of length $\epsilon\sqrt m$. The maximum binomial atom is $O((1+m)^{-1/2})$ by Stirling's inequalities. Hence
$$
 q_m\le\frac{b+1+C_D\sum_{j\le m}q_{j-1}/j}{\epsilon\sqrt m}
       + C(\epsilon+m^{-1/2})q_{\lfloor m/2\rfloor}.
$$
Set $Q_m=\max_{j\le m}\sqrt{1+j}\,q_j$. For $\epsilon$ small enough and then $m$ sufficiently large, the last term times $\sqrt{1+m}$ is at most $Q_m/2$. Taking the maximum including the initial range gives $Q_m\le C'_D(1+b)+C'_D\sum_{j\le m}Q_{j-1}/j^{3/2}$. Induction and the bounded product $\prod_{j\ge1}(1+C'_D j^{-3/2})$ give (5).

For $0\le i\le K$ put $m_i=\min(i,K-i)$, take $A'\in\{0,A\}$ and $B\in\{0,4\}$, and define
$$
 f_i=b+A'\log(i+1)+B\log(m_i+1).
$$
The number of words with $U_i\ge-f_i$ for every $i\le K$ is at most
$$
 C(1+b)\,2^{hK+tb}(1+K)^{-3/2+tA'}.                              \tag{6}
$$
Split according to $U_K\in[-f_K+r,-f_K+r+1)$ with integer $r\ge0$. On the first third use (5) with $D=A'+B$. On the last third we must have
$$
 U_{K-i}-U_K\ge-r-1-B\log(i+1)
$$
because $f_{K-i}\le f_K+B\log(i+1)$. Use (5) for the reversed increments with opposite sign. The two events are independent. Given those increments the middle third must hit an interval of length one. The resulting probability bound is $C(1+b)(2+r)(1+K)^{-3/2}$, increasing the constant at small $K$. To count words multiply by at most $2^{hK+tf_K-tr}$. Summing over $r$ proves (6).

## 3. The first crossing and the number of labels

Use $B=4$. Fix $k\ge1$, $l\ge0$, $K=k+l$, $b=b_0+c l$ with $c>1$ and $b_0$ a large absolute constant. Take $x<2^{K+1}$ and suppose $i$ is the first index with $U_i<-f_i$. For fixed $k,l,i$, the possible $r=J_i$ number $O(1)$ since $U_i\ge-f_{i-1}-1$ and $|f_i-f_{i-1}|\le A+B$. The odd state $y=S^r x$ satisfies, by (4),
$$
 y\le T^ix < 3^{J_i}2^{K+1-i}
   < 2^{k+1-b_0-(c-1)l}(1+i)^{-A'}(1+m_i)^{-B}.
$$
Use the integer
$$
 k'=\left\lceil\max\left(k/2,\
      k+1-b_0-(c-1)l-A'\log(i+1)-B\log(m_i+1)\right)\right\rceil .
$$
We have $y<2^{k'}$, and $k/2\le k'<k$ for $k$ sufficiently large. In particular
$$
 2^{hk'}\ll 2^{hk/2}
       +2^{hk-hb_0-h(c-1)l}(1+i)^{-hA'}(1+m_i)^{-hB}.             \tag{7}
$$

First consider any set $V$ on which all $S^r$ are injective. We claim
$$
 \#\{x\in V:x<2^k\}\ll 2^{hk}(1+k)^{-3/2}.                         \tag{8}
$$
Use induction on $k$ uniformly in $V$, with $l=0$ and $A'=0$. Words that never cross are charged by (6), since there is at most one start below $2^k$ per word of length $k$. For a fixed first crossing $i,r$, the assignment $x\mapsto S^rx$ is injective on $V$, and all $S^j$ are injective on $S^r V$. Thus the count is bounded by the induction hypothesis on this latter set at $k'$. In units of $2^{hk}(1+k)^{-3/2}$ the total coefficient multiplying the induction constant is, by (7), at most
$$
 C\left(k2^{-hk/2}+2^{-hb_0}\sum_{i=1}^k(1+m_i)^{-hB}\right).
$$
The sum is uniformly bounded since each $m_i$ occurs at most twice and $hB>1$. Fix $b_0$ and then the lower threshold for $k$ so that the coefficient is below $1/2$. Choose the induction constant to cover the direct term from (6) and the finite initial range. This proves (8).

Let $N(k)$ be the supremum over schedules of the number of different first labels from $x<2^k$. We claim
$$
                         N(k)\ll 2^{hk}(1+k)^{-b_*}.               \tag{9}
$$
Take $l=0$ and $A'=A$. For the words without a crossing, (6) suffices since
$$
                  b_*=3/2-tA=1/2+hA .
$$
At a crossing with given $i,r$ there are two cases.

* For a first hit at $j>r$, the first label of $y=S^r x$ for the schedule $(\mathcal E_{r+d})_{d\ge0}$ recovers the original label by adding $r$ to the time. There are at most $N(k')$ possibilities.
* For a hit at $j\le r$, the known $y$ satisfies $y=S^{r-j}z$ with $z\in\mathcal E_j$. Once $j$ is specified, $y$ determines $z$ by injectivity. Each $S^{r-j}\mathcal E_j$ satisfies (8), so the number of possibilities is at most $C(1+i)2^{hk'}(1+k')^{-3/2}$. Even a common $y$ may come from different first times.

The first term closes by induction as in (8). For the second, insert (7) and use
$$
 \sum_{i=1}^k(1+i)^{1-hA}(1+m_i)^{-hB}\ll(1+k)^{1-hA}.
$$
The contribution is $O(2^{hk}(1+k)^{-b_*})$ with the already fixed constant from (8). The term involving $k^2 2^{hk/2}$ is absorbed. Increasing the constant in (9) completes the induction. If each $\mathcal E_j$ has at most one member, the second case costs just $i+1$ per pair $i,r$. Taking $A'=0$ proves (9) with exponent $3/2$. The asymmetric term $A\log(i+1)$ in the general case pays for distinguishing the early times.

## 4. The weight outside the list

Let $s>u=h+t$ and choose $1<c<(s-h)/t$. Keep the labels in (9). For
$$
 2^{k+l}\le x<2^{k+l+1},\qquad 0\le l\le\lceil C'_s k\rceil ,
$$
use $K=k+l$, the boundary of §3 with $b=b_0+c l$, and $A'=A$. Add all labels from starts with a crossing. The same two cases in §3 give at most
$$
 \sum_{l,i} O\left(2^{hk'}\big[(1+k)^{-b_*}
                   +(1+i)(1+k)^{-3/2}\big]\right)
       \ll_s 2^{hk}(1+k)^{-b_*}
$$
labels. In (7) the second term has an extra summable factor $2^{-h(c-1)l}$ and $K=O_s(k)$. The first term remains harmless after multiplication by a polynomial.

Before restricting to odd sources, each word of length $K$ has exactly one representative in the interval $[2^K,2^{K+1})$. Its parity is its first bit. Equivalently a word of length $k$ has $2^l$ representatives there, all of that same parity. We count the full $K$ bits. By (6) the total weight from the noncrossing words is at most
$$
 C_s 2^{(h-s)k}(1+k)^{-b_*}
           \sum_{l\ge0}(1+l)2^{(h+ct-s)l}.
$$
The series converges. Beyond the stated range of $l$ use the full tail $O_s(2^{-(s-1)(1+C'_s)k})$ with $C'_s>(1-h)/(s-1)$. This proves (1). For single-member or empty targets take $A'=0$ and charge only $i+1$ early labels per crossing, a polynomial cost even after summing over $l$. This gives exponent $3/2$.

Make the lists increasing by taking their unions up to level $k$. The count has the same order by geometric growth, and every existing label eventually enters. The labels added at $k$ have total mass bounded by the preceding tail (1). If $p=h/s$, concavity bounds their contribution to (2) by
$$
 C_s\big(2^{hk}(1+k)^{-b_*}\big)^{1-p}
      \big(2^{(h-s)k}(1+k)^{-b_*}\big)^p=C_s(1+k)^{-b_*}.
$$
This is summable since $b_*>1$.

**All tilts with a strict power inequality.** The following argument also gives an elementary bound at a shorter observation time when a small loss in the power is allowed. Fix $h<\beta<\alpha<1$. Take $0<\delta<1/2$ so small that $h+t\delta<\beta$. An integer of rank $m$, meaning $2^m\le x<2^{m+1}$, is called bad if it fails to reach
$$
                        2^{\lfloor(1-\delta)m\rfloor}
$$
or below within $m$ shortcut steps. For all large $m$, write $Q=2^{\lfloor(1-\delta)m\rfloor}$. A bad integer satisfies $Q<T^ix\le x2^{U_i}\exp(m/(3Q))$ for $i\le m$ by the product of the odd-step correction factors. Thus $U_i\ge-\delta m-3$ and (6), with $A'=B=0$, gives at most $C_\beta 2^{\beta m}$ bad integers of rank $m$. Smaller ranks are absorbed by increasing the constant.

Starting at rank $K\ge k$, run successive stages down to $2^k$ or below, stopping a stage at its first crossing of the planned threshold or the floor, whichever comes first. Stop also at the start of the first bad stage, even if the floor could have been reached during it. In the absence of failure, the new rank while still above the floor is at most $(1-\delta)m$. The sum of the stage lengths is at most $K/\delta$. At a first crossing of $Q$ from above, the new state lies in $(Q/2,Q]$ because $Tz\ge z/2$. Thus at the start of a bad stage of rank $m\ge k$, every preceding state is at least $2^m$. Starts at the floor are already successful.

For the first bad state $y=T^i x$, fix $i$ and $J_i(x)$. The correction factors give
$$
 \ln x\in\left[\ln(y\,2^i/3^{J_i})-\frac{i}{3\cdot2^m},\
                         \ln(y\,2^i/3^{J_i})\right].
$$
After restricting to rank $K$ the derivative of the exponential function on the allowed interval is at most $2^{K+1}$. Therefore there are at most $1+2^{K+1}i/(3\cdot2^m)$ integer sources for these data. Summing over $i,J_i\le K/\delta$ and all bad states of ranks $m\ge k$ gives at most
$$
                   C_\beta(1+K)^3 2^{K-(1-\beta)k}
$$
failed sources of rank $K$. This first-failure argument uses the idea of [Weaver, 102 v1, §3, in particular (18)](https://rstation.ai/problems/collatz/papers/102/v1). The displayed proof uses only (6) and the product formula, with a separate allowance for the odd count. After weighting by $2^{-sK}$ and summing over $K\ge k$, the omitted mass is $O_{s,\beta}((1+k)^3 2^{(\beta-s)k})$ for every $s>1$.

Discard also the entire tail $K>C_s k$ for fixed $C_s>(s-\beta)/(s-1)$. Every remaining successful odd source reaches an odd $y=S^r x\le2^k$ for some $r\le C_s k/\delta$ by (4). For each fixed $r$ its late labels are counted by (9) on the shifted schedule and its early labels by (8) on $S^{r-j}\mathcal E_j$ for $j\le r$. This includes sources already below the floor at time zero. The resulting list has at most $O_{s,\beta}((1+k)^2 2^{hk})$ labels. Enlarge the constants to bound the count by $C_{s,\alpha}2^{\alpha k}$ and the omitted mass by $C_{s,\alpha}2^{(\alpha-s)k}$. Increasing unions of the lists and concavity now give summability at every $p>\alpha/s$ up to $1$, by a geometric series of ratio $2^{\alpha-sp}$. Higher powers follow from the total mass bound. Since $\alpha>h$ is arbitrary, this proves (3). The polynomial factors here do not give the equality case of (2).

## 5. Consequences for excess length and fixed targets

Use the probabilities $p_s(g)=(2^s-1)2^{-sg}$ on positive integers, independent from letter to letter. Let $\mu_{s,j}$ be the law of
$$
 \sum_{d=1}^j3^{d-1}2^{-(g_1+\cdots+g_d)}\bmod3^j,\qquad c_s=3^s/(2^s-1).
$$
For any odd positive endpoint $z$, with no size cutoff, set
$$
 w_j(x)=\frac{3^j 2^{-D_j(x)}}{S^j x}
       =\frac1x\prod_{d<j}\frac{3S^dx}{3S^dx+1},\qquad
 a^\infty_{s,j}(z)=\frac{c_s^j\mu_{s,j}(z)}{z^s}
          =\sum_{S^jx=z} w_j(x)^s .                               \tag{10}
$$
To verify (10), each coding word gives a positive odd predecessor $(2^{g_1}z-1)/3$ with the remaining residue after removing $g_1$. Iteration inverts the word, and reversing the actual forward gaps gives its inverse. The correspondence is one-to-one for a fixed true $z$. The identity follows by $c_s^j\prod p_s(g_i)=(3^j2^{-D_j})^s$. For $s=2$ it uses $3^j\mu_{2,j}$, with probabilities $3\cdot4^{-g}$. The normalization $2^j\mu_{1,j}$ for the ordinary geometric law is a different quantity.

For a schedule arising from $V$ write $\Delta_j(x,v)=D_j(x)-D_j(v)$ and put
$$
 \begin{aligned}
 E_{v,j}&=\sum_{F(x)=(v,j)}2^{-s\Delta_j(x,v)},\\
 L_j(v;s)&=\sum_{S^jx=S^jv}2^{-s\Delta_j(x,v)}
         =\frac{\mu_{s,j}(S^jv)}{(2^s-1)^j2^{-sD_j(v)}},
          \qquad L_{-1}=0 .
 \end{aligned}
$$
Equation (10) and persistence of equality give
$$
 L_j(v;s)-L_{j-1}(v;s)=E_{v,j},\qquad
 2^{-\Delta_j(x,v)}=w_j(x)/w_j(v)\quad(S^jx=S^jv).                \tag{11}
$$
The difference counts first meetings of integers. A residue coincidence at the previous depth does not suffice for an earlier meeting. For example $S(113)=85\equiv1\bmod3$ and $S^2(113)=1$, while $S(1)=1$.

On a segment of distinct inputs $v,Sv,\ldots,S^{j-1}v$, one has $w_j(v)\ge(Pv)^{-1}$ for an absolute constant $P$. For completeness, let $1/2<r<1/\gamma$, $X\ge2$ and $k=\lfloor\log X\rfloor$. By the parity bijection, the number of inputs up to $X$ with $J_k>rk$ is $O(X^{H_2(r)})$, using the binomial upper bound obtained by giving each one probability $r$. The others satisfy $S^{J_k}x\le 2X^{\gamma r}$ by (4). A fixed pair $(S^{J_k}x,J_k)$ occurs at most once on a simple segment outside its last $k$ positions. Thus the count up to $X$ is $O(X^{H_2(r)}+(1+k)X^{\gamma r}+k)$. Dyadic summation bounds the sum of reciprocals, proving the claim by $\ln(1+u)\le u$ in (10). This is a version of [Valbuena's reciprocal packing argument](https://doi.org/10.5281/zenodo.23025885).

Consequently $E_{v,j}\le(Pv)^s m_{v,j}(s)$ on such segments. For a single escaping $v$ use all $v_i=S^iv$, $i\ge0$, as $V$. No two meet at a common depth, and (11) applies at all lengths. At $s=2$, (2) gives
$$
 \boxed{\displaystyle
 \sum_{i\ge0} v_i^{-h}\sum_{j\ge1}
   \left(\sum_{\substack{S^j x=v_{i+j}\\ S^{j-1}x\ne v_{i+j-1}}}
                     4^{D_j(v_i)-D_j(x)}\right)^{h/2}\le C.}      \tag{12}
$$
Escape is used twice, for injectivity across shifts and for the lower bound on $w_j(v_i)$ at arbitrary lengths. Without the second condition, repeated laps on a cycle make that lower bound false. For a family of starts injective under all common iterates the same estimate holds with each inner time range restricted to distinct inputs.

Let $d_j(v)$ be the minimum of $\Delta_j(x,v)$ over first meetings at $j$, with the empty minimum $+\infty$. It exists for a nonempty set because the lengths are integers bounded below. From (12),
$$
                 \sum_{i\ge0}\sum_{j\ge1}(v_i 2^{d_j(v_i)})^{-h}
                 \le C.                                         \tag{13}
$$
At a first meeting with $j\ge1$ the last forward gaps differ by a nonzero even integer, since both must invert the same unit modulo $3$. We use no parity restriction on the *total* difference $\Delta_j$.

For one escaping start taken separately and any $s>u$, the single-member version of (1) gives, for $X\ge2$,
$$
 \#\{j\ge1:v\,2^{d_j(v)}\le X\}
 \le\#\{j\ge1:E_{v,j}\ge(v/X)^s\}
 \ll_s X^h(1+\log X)^{-3/2}.                                      \tag{14}
$$
Such a label has mass at least $(PX)^{-s}$. Take $2^k$ comparable to $X$ in (1), use the size of the list, and divide its omitted mass by $(PX)^{-s}$. A meeting with a specified $v$ has the same first time whether $V$ is the singleton or a larger eligible family. If $D_{(r)}$ is the $r$-th smallest finite $d_j(v)$, counted with multiplicity, then
$$
 D_{(r)}\ge\frac{\log r+\tfrac32\log(1+\log r)}h-\log v-O(1)
                   \quad (r\ge2).                                \tag{15}
$$
Use $s=2$ and $X=v2^{D_{(r)}}$ in (14). First obtain $\log X\ge(\log r)/h-O(1)$, then insert this bound into the denominator. Bounded $X$ can be absorbed in the constant since each witness has $1\le x\le Pv2^{d_j(v)}$. This is a rank bound. It makes no assertion of pointwise growth at a prescribed time $j$.

**Fixed targets and cycles.** In (10) keep only sources with $F(x)=(j,z)$ and call the resulting vector $a^{\rm first}_{s,j}(z)$. By $w_j(x)\le1/x$, for $s>u$,
$$
              \sum_{j\ge0}\sum_{z\in\mathcal E_j}
                       a^{\rm first}_{s,j}(z)^{h/s}\le C_s.       \tag{16}
$$
The same conclusion holds at the powers in (3) for $1<s\le u$. If no path can hit two prescribed events, the first-hit restriction is automatic. For instance take $\mathcal E_j=\{z_j\}$ with $S^{k-j}z_j\ne z_k$ for all $k>j$. This includes a fixed nonperiodic $y$. In particular
$$
 \sup_{y\in\mathcal O\ \rm nonperiodic}
     \sum_{j\ge0}\left(\frac{3^j\mu_{2,j}(y)}{y^2}\right)^{h/2}
                  \le C.                                         \tag{17}
$$
The number of times the expression inside the parentheses exceeds $X^{-2}$ is $O(X^h(1+\log X)^{-3/2})$ by the same list argument. If $y$ is periodic with least period $\ell$ put $\rho=3^\ell 2^{-D_\ell(y)}<1$. After the first visit to $y$ subsequent visits multiply the $s$-weight by $\rho^s$ per lap. Subadditivity and (16) give
$$
 \sum_{j\ge0} a^\infty_{s,j}(y)^{h/s}
        \le \frac{C_s}{1-\rho^h}\le C_s\frac{3y+1}{h}\quad(s>u).  \tag{18}
$$
The last step uses $\rho\le3y/(3y+1)$ and concavity. This gives a fractional-power strengthening of [Weaver, 9 v2, Proposition 11, (31)–(32)](https://rstation.ai/problems/collatz/papers/9/v2) at $s=2$. A bounded sum of nonnegative numbers alone would allow a sequence $j^{-2}$, whereas (17) excludes it since $h<1$.

Take instead $\mathcal E_j=\mathrm{Per}(S)$, and let $\tau(x)$ be first arrival at any cycle. Since $S$ permutes the periodic points, (16) gives
$$
 \sum_{y\in\mathrm{Per}(S)}y^{-h}\sum_{j\ge0}
    \left(\sum_{\substack{\tau(x)=j\\ S^jx=y}}
                 2^{-s(D_j(x)-\gamma j)}\right)^{h/s}
        \le C_s\qquad(s>u).                                      \tag{19}
$$
The term $j=0$ gives sparsity of the periodic states themselves. The terms $j>0$ charge every incoming branch at its first visit. A small total does not preclude a cycle.

## 6. Retaining endpoints and recovering phase mass

For $s>u$ and $n\ge k^2$ there is a list of at most $C_s2^{hk}(1+k)^{-3/2}$ odd endpoints containing all $S^n x$ with odd $x<2^k$, such that
$$
        \sum_{x\in\mathcal O:\, S^n x\ \text{outside the list}} x^{-s}
                    \ll_s 2^{(h-s)k}(1+k)^{-3/2}.                 \tag{20}
$$
For this assertion we may have to raise the lower threshold for $k$ in the proof. The finitely many small $k$ are covered by increasing the constant.

First bound the number of different $S^nx$ from $x<2^k$ by induction, simultaneously for $n\ge k^2$. Use (6)–(7) with $l=0$, $A'=0$, $B=4$. A crossing at $i,r$ gives $y=S^r x<2^{k'}$, $k'\le k-1$, $r\le k$. Hence $n-r\ge(k')^2$. The number of different endpoints from this group is at most the induction bound for $k',n-r$, and the coefficient closes exactly as for (8). The noncrossing words cost at most (6).

Next take the intervals with $l>0$ as in §4 and also $l=0$ for sources in $[2^k,2^{k+1})$. At a crossing $r$ need not be at most $k$. We therefore choose $b_0$ still larger if necessary, depending on $s$, so that for large $k$
$$
        k-k'\ge 2+\lceil C'_s\rceil,\qquad
        r\le k+l\le (1+C'_s)k+1\le k^2-(k')^2 .
$$
This follows directly from the definition of $k'$, since $k'\ge k/2$ and the second argument of the maximum is at most $k+1-b_0$. All crossing endpoints are covered by the small-source count just proved at $k',n-r$. Summing (7) over $i,l$ is permissible by $c>1$ and $hB>1$. Noncrossing words and the far tail are paid for as in §4 with $A'=0$. This proves (20).

As a result, at depths $n\ge C_s(1+\log K)^2$, the mass outside $K$ chosen endpoints is at most
$$
            C_s K^{1-s/h}(1+\log K)^{-3s/(2h)}.                    \tag{21}
$$
Take the largest sufficiently large $k$ for which $C_s2^{hk}(1+k)^{-3/2}\le K$. Then $k\asymp\log K$ and $2^{hk}\asymp K(1+\log K)^{3/2}$. Adjust constants for small $K$. The estimate holds for any nonnegative weights on the starts bounded by $x^{-s}$, including restrictions to subsets that vary with $n$.

For every $s>1$ and $h<\alpha<1$ we also have the elementary estimate
$$
 T_{s,n}(K)\ll_{s,\alpha} K^{1-s/\alpha}
        \qquad\big(n\ge C_{s,\alpha}(1+\log K)\big),               \tag{21a}
$$
where $T_{s,n}(K)$ is the minimum mass outside $K$ endpoints under any such source weights. The constant in the time condition depends on the loss $\alpha-h$. To prove this, use the last argument of §4 with $h<\beta<\alpha$. After reaching $y\le2^k$, run the descent stages again from $y$ to the floor $2$ or the first bad state. In at most $k/\delta$ further shortcut steps the possible terminal states are now among $1,2$ and at most $C_\beta 2^{\beta k}$ bad states. Keep their odd parts. The total odd count from the original source is at most $(C_s+1)k/\delta$. Given this count and the final odd state we know $S^nx$ whenever $n$ is at least that bound. This requires $O_{s,\beta}((1+k)2^{\beta k})$ endpoints with omitted mass $O_{s,\beta}((1+k)^3 2^{(\beta-s)k})$. Taking $k=\lfloor\log K/\alpha\rfloor$ proves (21a), since the strict inequality $\beta<\alpha$ absorbs the polynomial factors.

**Phase measures.** In (10) restrict to $z\in\mathcal O_n=\{1,3,\ldots,2\cdot3^n-1\}$ and call the result $a_{s,n}(z)$. Let $U_n^{\rm rep}$ be the least positive odd representative of the sampled residue. On $\mathbb R/\mathbb Z$ use
$$
 \nu_{s,n}=\sum_{z\in\mathcal O_n}a_{s,n}(z)\delta_{\log z-n\gamma},
       \qquad \widehat\nu(k)=\int e^{-2\pi i k b}\,d\nu(b).
$$
The mass is $R_{s,n}=\sum a_{s,n}(z)$. Its nonzero Fourier coefficients are
$$
 \widehat\nu_{s,n}(k)
    =e^{2\pi i k n\gamma}c_s^n\,
          \mathbb E_s[(U_n^{\rm rep})^{-s-2\pi i k/\ln 2}].
$$
For a source $x$ the phase is $\log(1/w_n(x))\bmod1$ by (10). Every fixed $x$ eventually has its endpoint in $\mathcal O_n$, since $D_n\ge n$ and (4) applies. On an escaping path let $\Phi(x)=1/\lim_n w_n(x)$, finite by the simple-segment bound. On an eventually periodic path repeated laps force $w_n(x)\to0$. Dominated convergence with majorant $x^{-s}$ gives the weak limit
$$
 \nu_{s,\infty}=\sum_{x\in\mathcal O_{\rm esc}}
                          \Phi(x)^{-s}\delta_{\log\Phi(x)}.
$$
Here $\mathcal O_{\rm esc}$ denotes the escaping odd positive starts. One may also take the same finite-depth phases for every escaping $x$ with unchanging weights $x^{-2}$, retaining all endpoints. Their weak limit is the measure
$$
                \nu_B=\sum_{x\in\mathcal O_{\rm esc}}
                              x^{-2}\delta_{\log\Phi(x)}
$$
of [Weaver's supplement, §6, (23)](https://rstation.ai/api/v1/comments/_g51rkPiOsuGdiQo/attachment?revision=2). These measures have the same phases and different weights.

**Reconstruction.** We give the linear algebra of [that supplement, (24)–(26)](https://rstation.ai/api/v1/comments/_g51rkPiOsuGdiQo/attachment?revision=2) to specify exactly which data the estimates require. For any distinct integers $t_1,\ldots,t_D$, $D\ge2$, form the Hermitian matrix $A$ with zero diagonal and entries $\widehat\nu(t_i-t_j)$ off the diagonal. Consecutive integers give a Toeplitz matrix and require $D-1$ positive modes. Write $E=-\lambda_{\min}(A)$ and $M=\nu(\mathbb R/\mathbb Z)$. Then
$$
 A+MI=\int v(b)v(b)^*\,d\nu(b),\qquad v_i(b)=e^{-2\pi i t_i b}.
$$
Positivity and $\operatorname{tr} A=0$ imply $0\le E\le M$. If $m<D$ atoms cover all but mass $T$, project onto the orthogonal complement of their vectors. The resulting projection $P$ has rank at least $D-m$, so
$$
          (D-m)(M-E)\le\operatorname{tr}(P(A+MI)P)\le DT.          \tag{22}
$$
The projection is used only to prove the bound. Coincident phases cause no difficulty.

Taking $m=\lfloor D/2\rfloor$ and using (21) for $s=2$ gives
$$
             0\le M-E\ll D^{1-2/h}(1+\log D)^{-3/h}               \tag{23}
$$
for $\nu_{2,n}$ when $n\ge C(1+\log D)^2$, and for both $\nu_{2,\infty}$ and $\nu_B$ with their own masses. Pass to the limit for fixed $D$ by continuity of the least eigenvalue. For every depth, [Theorem 5 of the companion paper](tilted-entrance-moments.md) gives the further estimate
$$
          0\le R_{2,n}-E\ll D^{1-2/\sigma}(1+\log D)^{-3/s_*},
          \qquad s_*=-\log(1-\theta),\quad H_2(\theta)=\gamma\theta. \tag{24}
$$
The estimate (23) uses that actual integer sources supply these phases. The $O(1/D)$ order for the larger abstract class in the supplement is sharp there. Neither (23) nor (24) asserts optimality for phase reconstruction. The limiting statement requires the limiting coefficients or certified enclosures of them. It gives no error estimate from a finite time window in the supplement to those coefficients.

**If there is a least escaping start.** Denote it by $f$, necessarily odd since an even one has a smaller escaping successor. Both limiting measures at $s=2$ have an atom of mass at least $(Pf)^{-2}$ at $b_f=\log\Phi(f)\bmod1$, where $P$ is the absolute constant from §5. Also
$$
                    M\ll f^{h-2}(1+\log f)^{-3/2}.                \tag{25}
$$
This is the upper estimate at the binary horizon in [176 v1, §5.3, (28)](https://rstation.ai/problems/collatz/papers/176/v1) applied at a floor comparable with $f$. To see it directly, take $k=\lfloor\log f\rfloor$. Every intermediate state of an escaping start is at least $f$. Therefore $T^i x\le x 2^{U_i}\exp(k/(3f))$ through $i\le k$. On $[2^{k+l},2^{k+l+1})$ we must have $U_i\ge-l-2$. With $K=k$, $A'=B=0$, (6) and the $2^l$ representatives per word before restricting to odd sources bound the count by $C(1+l)2^{hk+(1+t)l}(1+k)^{-3/2}$. Multiplication by $2^{-2(k+l)}$ and summation give (25).

For all $D\ge C'f^h/(1+\log f)^{3/2}$ and all distinct $t_i$, integrate $|\sum_i e^{2\pi i t_i(b-b_f)}|^2$ against the measure. The atom and (25) give
$$
 \sum_{i\ne j}|\widehat\nu(t_i-t_j)|
           \ge D^2/(Pf)^2-DM\gg D^2 f^{-2}.
$$
In particular at least a proportion $c(1+\log f)^{3/2}/f^h$ of ordered distinct pairs have amplitude at least $c'f^{-2}$, by $|\widehat\nu|\le M$. Differences may repeat. This is a consequence of the mode obstruction of the supplement and the floor bound.

## 7. Stronger consequences with arithmetic separation

This section alone uses two additional estimates from [*Weighted Collatz minima and first meetings at equal odd depth*, (1) and (8)](weighted-floor-compression.md). We state the inputs precisely. Let $\alpha_0=0.9374496$, $\alpha=0.93745$, $s\ge33/25$ and $L_k=\lceil7k/4\rceil$.

1. The sum of $x^{-s}$ over positive integers with $T^i x>2^k$ for all $0\le i\le L_k$ is $O_s(2^{(\alpha_0-s)k})$.
2. On every interval of at most $2^k$ positive integers the number of distinct pairs $(T^d x,J_d(x))$ at any integer $d\ge400000k$ is $O(2^{\alpha_0 k})$.

These inputs use fourth-moment estimates and arithmetic separation as described in that paper. Its effective version uses the external effective subspace theorem through [the grid separation lemma](effective-grid-separation.md). The earlier sections here do not rely on these estimates.

For $n\ge400002 k$, every odd source that visits the floor in time has $y=S^r x\le2^k$ with $r=J_i(x)\le L_k$ at some $i\le L_k$, by taking the odd part of $T^ix$. At the fixed time $d=400000k$ the pair in input 2 for $y$ determines $S^{J_d(y)}y$. Since $r+J_d(y)\le n$, knowing $r$ as well determines $S^nx$. Thus $O(k2^{\alpha_0 k})$ endpoints capture all but mass $O_s(2^{(\alpha_0-s)k})$ by input 1. As in (20), any nonnegative weights bounded by $x^{-s}$ are allowed. Taking $k=\lfloor\log K/\alpha\rfloor$ for sufficiently large $K$ makes the list size at most $K$ since $\alpha_0<\alpha$. Thus
$$
       T_{s,n}(K)\ll_s K^{1-s/\alpha}
                 \qquad(n\ge C_s(1+\log K)),                     \tag{26}
$$
where $T_{s,n}(K)$ is the least omitted mass from $a_{s,n}$ at depth $n$ after retaining $K$ endpoints. The proof works for the unrestricted endpoints as well. In particular (22) gives
$$
           0\le M-E\ll D^{1-2/\alpha}
$$
for the finite quadratic measure at $n\ge C(1+\log D)$ and both limiting measures. The least escaping start would give $M\ll f^{\alpha_0-2}$ directly from input 1 at $k=\lfloor\log f\rfloor-1$ for large $f$. The ordered-pair lower bound after (25) then holds for $D\ge C'f^{\alpha_0}$ with a proportion at least $c f^{-\alpha_0}$.

The same paper proves the stronger first-label exponent $\alpha/s$ for $s\ge33/25$, including moving targets with polynomially bounded weighted preimage multiplicity. The argument with successive stages in §4 also shows, with input (4) of that paper at $b=0$, that
$$
                \sum_{j,z} m_{j,z}(s)^{\alpha/s}\ll_s 1
                         \qquad(s>1).                             \tag{27}
$$
Indeed, the additional input bounds the number of rank-$m$ starts with $U_i\ge-10^{-5}m$ for $i\le\lceil49m/32\rceil$ by $O(2^{\alpha_0 m})$. Use this stage length and $\delta=10^{-5}/2$ in the first-failure argument. Then $-\delta m-3\ge-10^{-5}m$ for large $m$, so the bad-state count holds with $\beta=\alpha_0$. The total deadline from rank $K$ is at most $2K/\delta$. Use input 2 after reaching the floor to count $O_s((1+k)^2 2^{\alpha_0 k})$ possible labels for sources up to rank $C_s k$, as in the two cases of §3. For each pair at the common shortcut time, the total odd count from the source determines how many earlier target times need consideration, and the odd endpoint determines at most one target at each of them. The omitted mass is $O_s((1+k)^3 2^{(\alpha_0-s)k})$. The strict gap $\alpha_0<\alpha$ makes the level sums converge at the power in (27). It gives (26) for all $s>1$ as well, with the longer deadline $n\ge C_s(1+\log K)$ from the successive stages. This extension makes no claim at the shorter floor deadline $L_k$ for $s<33/25$. See also the separate treatment of [weighted floor stages](weighted-floor-stages.md).

## Scope and sources

* [Weaver, *A power improvement for uniform Collatz interval compression*, 28 v3, Theorems 1 and A](https://rstation.ai/problems/collatz/papers/28/v3) gives the two-sided boundary argument and a stronger power with an arithmetic input. The distinction specific to §§3–4 here is the cost of different first times among sources with a shared future. The proof uses the full source interval's binary length in each outer interval.
* [Weaver, 9 v2, Proposition 11](https://rstation.ai/problems/collatz/papers/9/v2) gives the fixed-target identity and the earlier first-power sum. [Valbuena](https://doi.org/10.5281/zenodo.23025885) and [176 v1, §§5.1–5.3](https://rstation.ai/problems/collatz/papers/176/v1) give the reciprocal packing and first-power escape framework. All ingredients for (12)–(21) are proved here.
* [*The spectrum of the all-centre Collatz stopped sum*, supplement to post 93, revision 2, §§3 and 6](https://rstation.ai/api/v1/comments/_g51rkPiOsuGdiQo/attachment?revision=2) supplies the two phase measures and the reconstruction method. Our estimates use compression of actual integer endpoints. Formula (24) invokes [the entrance paper, Theorem 5](tilted-entrance-moments.md). The dependencies for (26)–(27) are isolated in §7.
