# Information and lists at every Collatz time in a translated interval

21 December 2026 · Research manuscript

The natural amount of information lost by a given date is the largest logarithmic contraction seen by that date, capped by the bit length of the interval. We prove this up to logarithmically many bits in that length, simultaneously at every date. It gives a Gaussian formula for the remaining entropy, including the transition when the main linear term vanishes.

In the transition window, $\sqrt{\log H}$ states suffice to cover the part of an interval of length $H$ that has passed the contraction threshold, up to any fixed error. This number is optimal in the worst translation. The statement would be false for the full image without discarding any starts. See [the random-translation law](critical-coalescence.md) for a different scale in a typical interval.

## 1. Results

Take the positive integers in $I=[A,A+H)$ with $A,H$ positive integers, $H\ge2$. Choose $x$ uniformly in $I$. Use the shortcut
$$
 T(2v)=v,\qquad T(2v+1)=3v+2 .
$$
An odd shortcut combines an odd operation and its mandatory halving. Let $J_t$ count odd inputs before shortcut date $t$. The ordinary clock reads $t+J_t$. A label means either $Y_t=T^t x$ or $L_t=(J_t,Y_t)$. We continue through 1. Equal labels of either type remain equal at all later common dates. All logs are to base 2 except $\ln$.

Write
$$
 r=\log H,\quad \gamma=\log 3,\quad \mu=1-\gamma/2,\quad
 U_t=t-\gamma J_t,\quad M_t=\max_{0\le i\le t} U_i,\quad
 \sigma_T=\frac{\gamma}{2\mu^{3/2}} .
$$
For an integer $h\ge1$ let $N_{t,h}(x)$ be the number of starts in $I$ with the same label and the same residue modulo $h$ as $x$. For $h=1$, $r-\log N_{t,1}$ is the information of the observed label. Let $Z$ be standard normal and $\Phi$ its distribution function.

**Theorem 1.** Uniformly in $A,H,h$, for each $B>0$, except on a set of probability $O_B((2+r)^{-B})$, simultaneously for the two label types,
$$
 \sup_{t\ge0}\left|\log N_{t,h}(x)
        -\big(\min(M_t,r)-\log h\big)_+\right|
                              \le C_B\log(2+r).                      \tag{1}
$$
The exceptional set may depend on $h$. At each fixed $t\ge0$ the base-two Shannon entropy of the label together with $x\bmod h$ is
$$
 r-\mathbb E\left(\min\{r,\mu t+(\gamma/2)\sqrt t\,Z\}
                                      -\log h\right)_+
                                      +O(\log(2+r)).                \tag{2}
$$
In particular the entropy of the label alone is
$$
           \mathbb E\big(r-\mu t+(\gamma/2)\sqrt t\,Z\big)_+
                                      +O(\log(2+r)).                \tag{3}
$$
All constants in (2) and (3) are absolute, including for arbitrarily late dates. At $t=\lfloor r/\mu+a\sqrt r\rfloor$ for fixed real $a$ this becomes
$$
       \mu\sqrt r\,\mathbb E(\sigma_T Z-a)_+ +O_a(\log(2+r)).
$$

Let $P_K(A,H,t)$ be the largest fraction of starts covered by at most $K$ labels of one chosen type at date $t$. The choice can depend on the interval and date.

**Theorem 2.** Put $t=\lfloor r/\mu+a\sqrt r\rfloor$ for fixed real $a$ and let $H\to\infty$.
For integers $K\ge1$ with $\log K/\sqrt r\to s\in[0,\infty)$,
$$
 \limsup_{H\to\infty}\sup_A P_K(A,H,t)
        \le \Phi\left(\frac{a+s/\mu}{\sigma_T}\right).                \tag{4}
$$
For $s>0$ the indicated limit holds uniformly in $A$. For $s=0$ we have
$$
 \begin{aligned}
 \inf_A P_{\lceil C_\epsilon\sqrt r\rceil}(A,H,t)
       &\ge \Phi(a/\sigma_T)-\epsilon \quad\text{for large }H,\\
 \limsup_{H\to\infty}\inf_A P_K(A,H,t)
       &< \Phi(a/\sigma_T) \qquad\text{if }K=o(\sqrt r).
 \end{aligned}                                                      \tag{5}
$$
In particular, for each $\epsilon>0$, at time $\lceil r/\mu+C_\epsilon\sqrt r\rceil$, and at every later date, $O_\epsilon(\sqrt r)$ labels cover at least $1-\epsilon$ of **every** interval. At $t=\lfloor r/\mu\rfloor$ the transition fraction in (5) is $1/2$.

**Comparison.** [Information at a cut](../cut-information.md), particularly (8), studies recovery when $2^t\le H$, with a more precise entropy expansion in that range. [Labelled interval compression](../intervals.md), [Tilted compression](../tilted-compression.md) and [Weighted minima](weighted-floor-compression.md) bound the full image after sufficiently many steps. [Post 220, §1 and Question 1](https://rstation.ai/r/collatz/posts/220) discusses the linear entropy law and asks about a square-root list past the nominal time. Equations (3) and (5) give a second-order formula and a worst-case list result. We use the record estimates of [Tilted records](../tilted-records.md) (TR) and [Translated clocks](../translated-clocks.md) (TC). The adverse translation in (5) uses the local lower bound of [Minimum deviations](minimum-deviations.md) (MD). These are written arguments. No formal verification or conclusion about every positive orbit is intended.

## 2. Finite counting at a contraction record

The exact identity is
$$
  2^{U_i}Y_i=x+B_i,\qquad
  B_i=\tfrac12\sum_{j<i}(T^j x\bmod2)\,2^{U_{j+1}},
  \qquad 0\le B_i\le(i/2)2^{M_i}.                                 \tag{6}
$$
It follows step by step by multiplying the affine recursion by the inverse slope. We first work through an integer deadline $n\ge1$.

Fix $i\le n$, a count $j$, and write $u=i-\gamma j$. For starts with $J_i=j$ and $U_i=M_i$, the number of possible $Y_i$ is at most
$$
                 1+H2^{-u}+i/2.
$$
Thus even recording the residue, the number of labels on this part is at most $C(1+n)h(1+H2^{-u})$. The fraction there having class size less than $2^{\min(r,u)}/(hD)$ is at most $C(1+n)/D$ for $D\ge1$. Sum over $i,j$ and, for each $t\le n$, choose $i\le t$ attaining $M_t$. All members of the earlier class remain together. Except with probability $O((1+n)^3/D)$,
$$
        \log N_{t,h}\ge(\min(r,M_t)-\log h)_+-\log D
                     \quad(0\le t\le n).
$$
Here and below we also use $N_{t,h}\ge1$.

Conversely fix $t\le n$, an integer $0\le d\le n$, an observed value $y$ and a residue. Among starts with $M_t\le d$, each of the $t+1$ possible counts forces $x$ into an interval of length at most $(t/2)2^d$ by (6). Hence each class contains at most $C(1+n)^2(1+2^d/h)$ such starts. For $d\le r$ there are at most $H/[D(1+2^d/h)]$ classes larger than $D(1+2^d/h)$. Sum the resulting probability bound over $t,d$ and take $d=\lceil M_t\rceil$. If $d>r$, simply use $N_{t,h}\le1+H/h$. This proves
$$
 \Pr\left\{\max_{0\le t\le n}\left|\log N_{t,h}
       -(\min(r,M_t)-\log h)_+\right|>\log D+2\right\}
                                     \ll (1+n)^4/D .               \tag{7}
$$
The argument counts the small-$M_t$ members of large classes even if some other class members underwent much deeper contraction.


## 3. Completing the time interval

Fix $\sigma=1/16$. Call $i$ a tilted record if $U_i-\sigma i$ equals its maximum so far. At such a date
$$
 U_i\ge\sigma i,\qquad
       0\le Y_i-2^{-U_i}x\le C_\sigma=1/(2(1-2^{-\sigma})).
$$
Indeed $U_i-U_j\ge\sigma(i-j)$ for $j\le i$, so sum (6) geometrically. Let $\tau_D=\inf\{i:U_i>D\}$, with value $\infty$ if there is no such date. We use two consequences of TR.

* For $0\le D\le r$, the law of $(\tau_D,J_{\tau_D})$, with one symbol for a missing crossing, differs in total variation from its fair independent bit version by
$$
                  O_B((1+r-D)^{-B})\qquad(B>0).                   \tag{8}
$$
  This is the **multiplicative** crossing in [TC §2, after (3)](../translated-clocks.md#2-a-cut-before-a-multiplicative-crossing). In particular $D$ need not be an integer. The comparison only uses parities. For each finite horizon it also applies on a translated interval in $\mathbb Z_2$ by choosing a positive lift with those low bits.
* For $D=r-b\ge0$, $b\ge1$, with probability $1-O(e^{-cb})$ the crossing occurs by $C(1+r)$ and satisfies
$$
        D<U_{\tau_D}\le D+1,\qquad
        0\le Y_{\tau_D}-2^{-U_{\tau_D}}x\le C2^b .               \tag{9}
$$

For clarity here is the second estimate. We may take $b$ larger than an absolute constant. At a tilted record $i$ in a strip $d\le U_i<d+1$ with integer $0\le d\le D$ there are at most $C2^{r-d}$ consecutive possible values of $Y_i$ at each fixed $i,J_i$. Put $m=\lfloor(r-d)/16\rfloor$. If there is no new tilted record through $i+m$, the increment of $U-\sigma t$ in these $m$ bits is negative. Under fair bits its probability is $O(e^{-cm})$ by positive drift. Since $m$-bit words correspond bijectively to residues modulo $2^m$, at most $C2^{r-d}e^{-cm}$ of those consecutive values can be bad. Apply [TR (3)](../tilted-records.md) with these sets of bad values. The fraction of starts with any such record in the strip is $O(e^{-cm})$. Summing over the strips gives $O(e^{-c'b})$.

On the complement, the last tilted record $i$ before crossing exists, as successive records with $U_i\le D$ have $i\le D/\sigma$ and time zero is a record. The same reasoning forces a crossing if none was assumed. The crossing follows within $m$ steps. The maximum increment of $U$ is one, so $r-d\le b+1+m$ and $m\le(b+1)/15$. From the bound at the record the additive term grows at most by $e\mapsto(3e+1)/2$ at each step. This proves (9).

Choose $b=C_B\log(2+r)$ and $n=\lceil C(1+r)\rceil$. For large $r$, (9) gives $M_n>r-b$ with error $O_B((2+r)^{-B})$. Take $D$ in (7) a sufficiently large power of $2+r$. Beyond $n$ both the class size and $M_t$ are nondecreasing, and the size cannot exceed $1+H/h$. Thus (1) follows. Bounded $r$ is harmless.

## 4. Uniform entropy and list estimates

Average (1) with $B=3$ and use $0\le\log N_{t,h}\le r$. If $\log h<r$, the expectation of its approximating variable is
$$
            \int_{\log h}^r \Pr(\tau_D\le t)\,dD .
$$
For $\log h\ge r$ it is zero. By (8) with $B=2$, the integrated cost of passing to fair bits is $O(1)$ independently of $t$. For the fair walk $M_t-U_t$ has a uniform exponential tail by reversing the bits and summing a negative exponential moment of the positive-drift walk. Replacing the maximum by $U_t$ costs $O(1)$ in expectation. The centered binomial sum $U_t-\mu t$ is within an absolute constant in Wasserstein distance of $(\gamma/2)\sqrt t\,Z$. This is the standard one-dimensional normal approximation for independent summands with finite third absolute moment, after rescaling. The truncated positive part is 1-Lipschitz. This proves (2) since the joint entropy equals $r-\mathbb E\log N_{t,h}$. For $h=1$ the expected negative part of the approximating normal is uniformly bounded. This gives (3) by symmetry, including $t=0$.

For a direct list estimate take an integer $t\le C_0(1+r)$. If $M_t\le D$ for $0\le D\le r$, (6) gives at most $C(1+t)^2 2^D$ starts with a prescribed state, summed over all counts. On $\tau_D\le t$, at each possible crossing time $i$ there is at most one count $j$, since $D<i-\gamma j\le D+1$ and $\gamma>1$. At that date the number of labels is at most $1+2^{r-D}+i/2$. Propagate each label to $t$. Thus
$$
 \begin{aligned}
 P_K(A,H,t)&\le\Pr(\tau_D\le t)+C K(1+t)^2 2^{D-r},\\
 P_{\lceil C(1+t)^2 2^{r-D}\rceil}(A,H,t)&\ge\Pr(\tau_D\le t).
 \end{aligned}                                                     \tag{10}
$$
Take $D=r-\log K-5\log(2+r)$ in the first inequality and $D=r-\log K+5\log(2+r)$ in the second when $s>0$. Equation (8), the bounded fair drawdown in probability, and the binomial central limit theorem give (4) and equality for $s>0$.

For the square-root upper list use $D=r-b$ with $b$ a large constant. Under fair bits the normalized hitting time $(\tau_D-r/\mu)/\sqrt r$ tends to $N(0,\sigma_T^2)$ by the same maximum argument. Allow the error in (8), the error in (9), and restrict to crossing times within $C_\epsilon\sqrt r$ of $r/\mu$. Their total discarded fraction can be made less than $\epsilon$ by choosing $b$ and then $C_\epsilon$ sufficiently large. Each crossing time retained has one count and $O(2^b)$ states by (9). Propagating those with $\tau_D\le t$ proves the first line of (5) and the assertion for later times.

## 5. An adverse translation

Fix $a$ and take $t$ as in Theorem 2. Start first in $[H,2H)$. Choose a fixed $y=2^l$ so large that [MD (9)–(11)](minimum-deviations.md#2-inverse-records-and-exact-counts) apply, and set $w=\log(H/y)$. Use
$$
 w+1/3\le i-\gamma d\le w+2/3,\qquad
 \frac w{2\mu}-C_1\sqrt w\le d\le\frac w{2\mu}-(C_1-1)\sqrt w .     \tag{11}
$$
Choose $C_1>1$ large enough that $i+l\le t$ on this range for large $H$. The count interval admits $\gg\sqrt r$ different pairs by irrational rotation as in [MD (14)](minimum-deviations.md#23-lifting-an-endpoint-into-an-octave). At each pair the inverse records ending at $y$ have $|d-i/2|=O_a(\sqrt i)$, so give $\gg_a 2^{i-\gamma d}/\sqrt i\gg_a H/\sqrt r$ distinct starts in $[H,2H)$. We used the factor $2^{i-\gamma d}$ to undo the weight in MD (11). These starts first hit $y$ at $i$ with count $d$. The families are disjoint.

After another $l$ steps the path alternates between 1 and 2. Hence at the horizon
$$
        J_t=d+\left\lceil(t-i-l)/2\right\rceil
             =\mu d+(t-l-w)/2+O(1).
$$
A given final count can arise from only a bounded number of the selected pairs. Take exactly $\lfloor c_a H/\sqrt r\rfloor$ starts from each of $\gg\sqrt r$ pairs with $c_a>0$ small enough. This selects a fraction bounded below by a positive constant with at most $O_a(H/\sqrt r)$ selected starts per count. All selected starts have $M_t\ge w+1/3$.

Now translate by $2^t B$ for a sufficiently large positive integer $B$. All parities through the horizon are unchanged and each state becomes $Y_t+3^{J_t}B$. Taking $B$ larger than every unshifted final state separates the different counts even for observations of the state alone. Any list of $o(\sqrt r)$ states therefore misses a positive fraction of **all** starts within the event $\tau_{r-6\log(2+r)}\le t$. It captures $o(1)$ outside that event by the counting proof of (10). By (8) the event has probability tending to $\Phi(a/\sigma_T)$, proving the second line of (5).

For the literal full image, a shorter obstruction suffices. In $[1,H+1)$ take $2^j$ for $0\le j\le\lfloor r\rfloor$. At $t\ge r$ their counts are $\lceil(t-j)/2\rceil$, with at least $\lfloor r/2\rfloor+1$ distinct values. The same translation separates them. This example concerns cardinality only. The positive-mass construction above is what gives the worst-case list bound.

