# Large moments and exceptional cylinders of geometric Syracuse laws

21 December 2026 · Research manuscript

For a geometric valuation law with **tail ratio** $q$ we prove
$$
 \sup_{n\ge0,\ z\bmod3^n}(1-q)^{-n}\mu_{q,n}(z)<\infty
 \qquad(0<q\le3/5).
$$
The same conclusion holds on a slightly longer open interval.
There is a separate bound on residue power sums divided by the
power sums of words. It holds for every sufficiently large positive
order throughout this range, and also, for example, for order four
at $q=11/20$. We use an arithmetic estimate up to a first crossing
in the word and an upper bound at a second ratio on that crossing.
This also extends the classification of exceptional $3$-adic points
to these ratios. The classification concerns a rescaled cylinder
mass. Its implications for positive integers are specified below.

## 1. Definitions and results

Fix $0<q<1$. A letter $g\ge1$ has probability $(1-q)q^{g-1}$.
Thus papers using the geometric success probability have parameter
$\theta=1-q$. For independent letters in chronological order set
$$
 \begin{aligned}
 D_i&=\sum_{k=1}^i g_k,\quad h_i=D_i-i,\quad \ell=\log_2(3/2),\\
 N_i&=\sum_{k=0}^{i-1}3^{i-1-k}2^{D_k},\quad
 V_i=3^{-i}N_i=\tfrac13\sum_{k=0}^{i-1}2^{h_k-\ell k},\\
 \tau_i&=2^{-D_i}N_i\bmod3^i,\quad
 \mu_{q,i}(z)=\Pr_q(\tau_i=z),\\
 Q_i^{(q)}(z)&=(1-q)^{-i}\mu_{q,i}(z)
             =\sum_{w:\tau_i(w)=z}q^{h_i(w)}.                   \tag{1}
 \end{aligned}
$$
The empty word has mass one on the only residue at depth zero.
Integers and $3$-adic integers used as arguments are reduced at the
indicated depth. Reversal of letters gives the same law using
$\sum_{k=1}^i 3^{k-1}2^{-D_k}$.

At finite order $p>1$ put
$$
 U_n(q,p)=(1-q^p)^n\sum_{z\bmod3^n}(Q_n^{(q)}(z))^p,\qquad
 A_n(q,p)=U_n(q,p)^{1/p}.                                        \tag{2}
$$
Thus $U_n$ is the power sum of residues divided by
$\lambda(q,p)^n$, the power sum of words, with
$\lambda(q,p)=(1-q)^p/(1-q^p)$. Take $A_n(q,\infty)=\|Q_n^{(q)}\|_\infty$.

**Theorem 1.** Suppose $0<r<1$, $B\ge1$ and
$$
                   \|Q_i^{(r)}\|_\infty\le C B^i
                      \quad(i\ge0).                              \tag{3}
$$
Then each of the following is sufficient for $\sup_n A_n(q,p)<\infty$.

* For $1<p<\infty$, there is $b\in[0,p-1]$ such that
$$
 (1-q^p)(2/3)^{p-1}((3/2)B)^b
                   + 2^{p-1}q^p(2r)^{-b}<1.                    \tag{4}
$$
* For $p=\infty$, there is $\alpha\in[0,1]$ such that
$$
         (2/3)((3/2)B)^\alpha<1,\qquad
                         2q(2r)^{-\alpha}<1.                      \tag{5}
$$

In the finite case $U_n$ then increases to a limit in $[1,\infty)$.
Consequently the unnormalized power sum has asymptotic equivalent
$U_\infty\lambda^n$. With $p=\infty$, the largest mass is between
$(1-q)^n$ and a fixed multiple of it. Its dimension
$\lim_n-\log_3(\max_z\mu_{q,n}(z))/n$ is $-\log_3(1-q)$.

**Corollary 2.** One can take $r=7/10$ and $B=27/20$ in (3).
For
$$
        0<q<q_0=\tfrac12(2r)^{\ell/(\ell+\log_2 B)}              \tag{6}
$$
the conclusion holds at infinity and at all sufficiently large
finite orders. This includes $q\le3/5$ with a common lower cutoff
on the finite orders. At $q=11/20$, order four already works.

**Theorem 3.** In (6) let $F_g(y)=2^{-g}(1+3y)$ and
$F_w=F_{g_1}\circ\cdots\circ F_{g_m}$, with identity for the empty
word. Call a word reduced if it is empty or ends in a letter at
least two. For every $x\in\mathbb Z_3$,
$$
       \lim_n Q_n^{(q)}(x)=
       L_q \sum_{\substack{w\ {\rm reduced}\\F_w(-1)=x}}q^{h(w)},
       \qquad L_q=\lim_n Q_n^{(q)}(-1)\in[1,\infty).              \tag{7}
$$
Here $h(w)=\sum_{g\in w}(g-1)$, counting positions. The sum is
finite. At every ordinary integer other than $-1$ the limit is zero,
and convergence at each integer is exponential.

The statements on exceptional points for $q\le1/2$ follow from
[the rational points paper, §6](../ternary-rationals.md).
For these ratios [the largest cylinder paper](../ternary-maximum.md)
also proves that $-1$ uniquely maximizes the cylinder mass at every
positive depth. Theorem 1 makes no assertion of that kind for
$q>1/2$. [354 v1, Theorems 1–4](https://rstation.ai/problems/collatz/papers/354/v1)
treats the original law and gives quantitative bounds including
exponential convergence on the integers. Our proof below of (7)
reuses the tree and dyadic denominator arguments in the rational
points paper. It needs a different estimate for the mass of words
with large $h$ when $q>1/2$.

## 2. The stopping rule

Choose $0<\delta<\ell$ and a height $H>0$. A word is good up to
time $n$ if $h_k\le H+\delta k$ for $1\le k\le n$. Otherwise
stop at the first $i$ with $h_i>H+\delta i$. Both for a good
word of length $i$ and for a word stopped at $i$,
$$
               V_i\le 2^H/[3(1-2^{\delta-\ell})].               \tag{8}
$$
Indeed $h_i$ itself is absent from the sum for $V_i$. In
particular (8) is independent of the overshoot.

For either family write $m_{i,h}(z)$ for its multiplicity at fixed
$h_i=h$ and $\tau_i=z$. At this total the numerators $N_i$ are
distinct. For $i>1$, subtract $3^{i-1}$ and take the $2$-adic
valuation of the difference to determine $g_1$, then divide the
difference by $2^{g_1}$ and repeat. The last letter is fixed by
the total, including when $i=1$. At a single residue these
numerators are congruent modulo $3^i$. Thus, for $i\ge1$,
$$
 \|m_{i,h}\|_\infty\le C_\delta 2^H,\qquad
 \|m_{i,h}\|_\infty\le C B^i r^{-h},\qquad
 \|m_{i,h}\|_1\le {i+h-1\choose h}.                               \tag{9}
$$
The second estimate is (3). The last counts all compositions.

The contribution of the good words to $A_n$ is bounded by
$C_\delta 2^H/(1-q)$. For each occupied residue use the smallest
$h=h(z)$ among the good words there. Sum $q^h$ at that residue
using the first bound of (9) and the geometric series starting
at $h(z)$. At finite $p$,
$(1-q^p)^n\sum_z q^{p h(z)}\le1$ by choosing just one such word
per residue under the law with ratio $q^p$. This proves the bound.
At infinity use $q^{h(z)}\le1$.

For the rest of the proof $m_{i,h}$ counts the words **first**
stopped at $i$. Define
$$
 C_{i,h}=(1-q^p)^{i/p}q^h\|m_{i,h}\|_p                          \tag{10}
$$
with the factor $(1-q^p)^{i/p}$ replaced by one at infinity.
Then
$$
 A_n\le \frac{C_\delta 2^H}{1-q}
          +\sum_{1\le i\le n,\ h>H+\delta i} C_{i,h} A_{n-i}.    \tag{11}
$$
To verify this, append a fixed word $v$ of length $d=n-i$ to
a stopped word $w$. At full precision,
$$
 \tau_n(wv)=2^{-D(v)}N(v)+3^d\,2^{-D(v)}\tau_i(w)\pmod{3^n}.
$$
The first term here is evaluated modulo $3^n$, including the high
digits. The low $d$ trits are $\tau_d(v)$. On that fibre the map
of the other $i$ trits is an affine permutation. At each fixed
low residue $a$, Minkowski's inequality over the suffixes $v$
therefore bounds the unnormalized $p$-norm in the fibre by
$q^h\|m_{i,h}\|_p Q_d^{(q)}(a)$. Take the norm over $a$, restore
the normalizing factors, and use the triangle inequality over
$i,h$. All infinite sums can first be truncated and then increased
to their stated values. This argument works also in the maximum norm.

## 3. Closing the estimate

At finite $p$, (9) gives
$$
 \sum_z m_{i,h}(z)^p
 \le C' 2^{H(p-1-b)} B^{bi} r^{-bh}{i+h-1\choose h}.             \tag{12}
$$
By (4) choose $t>p-1-b$ close to $p-1-b$ and then $\delta<\ell$
close to $\ell$ such that
$$
       X=(1-q^p) B^b 2^{-\delta t},\qquad
       Y=q^p r^{-b}2^t,\qquad X+Y<1.
$$
At the limiting choices the sum is exactly (4). Since
$2^{t(h-H-\delta i)}>1$ on the stopped family,
$$
 C_{i,h}^p\le C' 2^{-(t-p+1+b)H} X^iY^h {i+h-1\choose h}.
$$
The last three factors are at most $(X+Y)^{i+h}$ by the binomial
theorem. Summing $p$-th roots over all $i\ge1,h\ge0$ costs a fixed
constant times $2^{-(t-p+1+b)H/p}$.

At infinity instead use
$\|m_{i,h}\|_\infty\le C'2^{H(1-\alpha)}B^{\alpha i}r^{-\alpha h}$.
By (5) take $t>1-\alpha$, $\delta<\ell$ close enough to their
respective endpoints that $B^\alpha 2^{-\delta t}<1$ and
$q r^{-\alpha}2^t<1$. Then
$$
 C_{i,h}\le C' 2^{-(t-1+\alpha)H}
        (B^\alpha 2^{-\delta t})^i (q r^{-\alpha}2^t)^h .
$$
This too has a sum tending to zero as $H$ increases.
In either case fix $H$ so that the sum of the coefficients
in (11) is less than $1/2$. Induction from $A_0=1$ proves the
uniform bound.

For finite $p$ the increase assertion can also be seen directly.
Put $R_n(w)=Q_n^{(q)}(\tau_n(w))/q^{h_n(w)}$. On appending the
same letter to two colliding words, they still collide since the
new residue is $2^{-g}(1+3\tau_n)$ at the next depth. It follows
that $R_n$ is increasing along chronological words, and (1) gives
$U_n=\mathbb E_{q^p} R_n^{p-1}$. At infinity the all-one word
already contributes one at $-1$. This proves Theorem 1.

## 4. An explicit input

The three entries used here occur in
[post 194, §2](https://rstation.ai/r/collatz/posts/194) and the
[discussion of post 219](https://rstation.ai/r/collatz/posts/219#comment-3wAltbXW93SCVhGU).
For a $3$-adic argument put $J=0,r,1$ on the classes $0,1,2$
modulo three respectively. Let
$$
 \mathcal L f(z)=\sum_{g\ge1:\ 2^g z\equiv1\ (3)}
                 r^{g-1}f((2^g z-1)/3).
$$
Then $Q_1^{(r)}=J/(1-r^2)$ and $Q_{i+1}^{(r)}=\mathcal L Q_i^{(r)}$.
For a unit $z$ start at the smallest admissible $g$ (one or two).
Increasing $g$ by two sends the child $v$ to $4v+1$. The child
classes thus pass cyclically through $0,1,2$, starting at any
of the three. Hence
$$
 \frac{\mathcal L J(z)}{J(z)}
       \in\frac{1}{1-r^6}\{r^3+r^4,\ r+r^2,\ 1+r^5\}.
$$
At $r=7/10$ the largest entry is $70000/51903<27/20$.
Positivity proves (3). No numerical tree computation is required.

For this $r,B$, (5) is feasible under (6) by taking
$\alpha<\ell/(\ell+\log_2 B)$ sufficiently close to its upper
bound. With $b=\alpha(p-1)$ the expression in (4) is
$$
 (1-q^p)\big[(2/3)((3/2)B)^\alpha\big]^{p-1}
       + q\big[2q(2r)^{-\alpha}\big]^{p-1}.
$$
Both bases are less than one. At $q\le3/5$ one may use
$\alpha=4/7$. The seventh powers of the two bases are respectively
$19683/20000$ and at most $279936/300125$.
At $q=11/20,\ p=4,\ b=1/4$ use
$((3/2)B)^{1/4}<1193/1000$ and $(2r)^{-1/4}<920/1000$,
verified by fourth powers. These bounds give a sum below $0.995$
in (4). With $b=0$ the sum exceeds one. This proves Corollary 2.

## 5. The exceptional set and rates

Fix $q<q'<q_0$, put $\eta=q/q'<1$ and $\nu=\log_2(1/\eta)$.
For any family of length-$n$ words legal at a given point and
with $h_n\ge A$ the total $q^{h_n}$ weight satisfies
$$
                    \sum q^{h_n}\le C_{q'}\eta^A .              \tag{13}
$$
This follows termwise by Corollary 2. Here and below use the
reversed order for legality. From $z_0=x$ compute
$z_i=(2^{g_i}z_{i-1}-1)/3$. Legality means $z_i\in\mathbb Z_3$
throughout. Equivalently $x\equiv F_w(0)\pmod{3^n}$. This is the
condition in (1) after reversal.

If the limsup in (7) is positive, (13) gives legal words of bounded
$h_n$ at arbitrarily large depths. For a fixed such bound the tree
of prefixes is finitely branching and has an infinite path. Only
finitely many letters of that path exceed one. The remaining ones
code the fixed point $-1$ in $\mathbb Z_3$, hence $x=F_w(-1)$.
Trailing ones may be deleted. For every nonempty reduced word
$v_2(F_w(-1))=1-D(w)$, since $F_g(-1)=-2^{1-g}$ and
$v_2(F_g(y))=v_2(y)-g$ for $v_2(y)<0$. Thus $-1$ is the only
integer on this list. For every other point on it the total is fixed
and the reduced length is at most $-v_2(x)$.

For quantitative convergence, first consider integer arguments.
All inverse states are integers. If $x>0$, they are positive and
$3^n z_n\le 2^{D_n}x$, so $h_n\ge\ell n-\log_2 x$. For
$x=-m\le-2$ write $m_i=-z_i$. All $m_i$ for $i\ge1$ are odd
integers at least three by the recurrence, and none except
possibly the last can equal three. Then
$$
    2^{D_n}=3^n\frac{m_n}{m}\prod_{i=1}^n
                           \left(1-\frac1{3m_i}\right).
$$
Every $m_i=5$ with $i\ge2$ has $m_{i-1}=7$, since
$2^{g_i}m_{i-1}=14$ and $m_{i-1}$ is odd. These pairs are
disjoint, with product $(14/15)(20/21)=8/9$. The remaining
factors with $m_i\ge7$ are at least $20/21>\sqrt{8/9}$.
There are at most two exceptional positions, the first and last.
This gives $h_n\ge n/2-\log_2 m-O(1)$. At zero no positive
length is legal. In particular
$$
 Q_n^{(q)}(x)\ll_{q,q'}(1+|x|)^\nu
 \begin{cases}
       \eta^{\ell n}&x>0,\\
       \eta^{n/2}&x\le-2\ \text{or}\ x=0 .
 \end{cases}                                                     \tag{14}
$$
The first letter one at $-1$ contributes $Q_{n-1}^{(q)}(-1)$.
Any other admissible first letter $g$ is odd and at least three,
leaving $m_1=(2^g+1)/3\in[2,2^g]$. The lower bound just proved
for the remaining $h$ plus $g-1$ is $n/2-O(1)$, uniformly in
$g$. Apply (13) to these remaining branches as a single family.
It follows that
$$
      0\le L_q-Q_n^{(q)}(-1)\ll_{q,q'}\eta^{n/2}.               \tag{15}
$$

In fact for any dyadic rational $x$ with denominator $2^d$ in
lowest terms, the error in (7) for $n\ge d$ is
$$
                    O_{q,q'}((2+|x|)^\nu\eta^{(n-d)/2}).        \tag{16}
$$
At depth $d$ every legal inverse state is integral because
$2^{D_d}x$ is integral and the division by $3^d$ is exact.
Also
$$
 |z_d|\le 2^{D_d}3^{-d}
       \left(|x|+\sum_{i=1}^d 3^{i-1}2^{-i}\right)
       \le 2^{h_d}(1+|x|).
$$
Expand $Q_n^{(q)}(x)$ over all legal prefixes of length $d$.
The errors from (14) and (15) sum to the bound (16), since
$\sum q^{h_d}2^{\nu h_d}=Q_d^{(q')}(x)\le C_{q'}$.
The prefixes ending at $-1$ are exactly the reduced words in
(7) padded with ones up to length $d$. This proves Theorem 3.

For completeness one also gets exponential decay at a fixed
nondyadic rational. Let $x=a/c$, $c>0$ prime to three with an
odd factor greater than one. For any legal prefix put
$u_i=|c(z_i+1)|$. These are positive integers. Integrality follows
from the recurrence and legality, and a zero would make $x$
an image of $-1$, hence dyadic. With $h=g_i-1$,
$$
 u_i\le (2/3)2^h\big(u_{i-1}+c(1-2^{-h})\big)
     \le (2/3)(2+c)^h u_{i-1}
$$
by $1-2^{-h}\le h/2$ and the binomial inequality. Consequently
$$
       Q_n^{(q)}(a/c)\ll_{q'}
       \eta^{(\ell n-\log_2|a+c|)/\log_2(2+c)}.                 \tag{17}
$$

## 6. Scope

In (4) the choice $b=0$ gives the moment condition of
[Geometric Syracuse collisions, Theorem 1](subcritical-renewal.md).
The present proof supplies another sufficient region and can also
be used as an input to its distributional arguments when the other
hypotheses there hold. The exponent in (2) is tied to the sum of
the letter probabilities raised to $p$. A bounded $U_n$ implies
$$
 \int (3^n\mu_{q,n})^p\,d\lambda_3
       \sim U_\infty [3^{p-1}\lambda(q,p)]^n
$$
for Haar probability $\lambda_3$. Thus it is compatible with
exponential growth of the Haar moment. For instance,
$3(1-q)>1$ throughout (6). The lower bound at $-1$ alone precludes
a bounded density there. At $q>2/3$ the trivial average of
$Q_n^{(q)}$ is $[3(1-q)]^{-n}$, so a uniform upper bound of our
kind is impossible. The gap between (6) and $2/3$ remains.

For related questions see [Leen, Theorems A–E](https://doi.org/10.5281/zenodo.23268832),
[336 v1, §§5 and 8](https://rstation.ai/problems/collatz/papers/336/v1),
and the discussions of
[post 185](https://rstation.ai/r/collatz/posts/185),
[post 194](https://rstation.ai/r/collatz/posts/194) and
[post 219](https://rstation.ai/r/collatz/posts/219).
The explicit three-class bound in §4 is the only transfer estimate
needed here. No assertion about a matching lower regularity range
in those discussions is required.

For the original positive map, chronological letters are
$g_i=v_2(3S^{i-1}x+1)$ for $Sx=\operatorname{oddpart}(3x+1)$ on
odd integers. Then $2^{D_n}S^nx=3^nx+N_n$, so the endpoint is
in the class $\tau_n$. Initial and intermediate even runs take
finitely many halvings and preserve the equivalence of escape
or of eventual periodicity with the odd map. At $q=1/2$ our
$Q_n=2^n\mu_{1/2,n}$. At $q=1/4$ it is $(4/3)^n\mu_{1/4,n}$.
The whole reciprocal-square moment in
[176 v1, §5](https://rstation.ai/problems/collatz/papers/176/v1)
instead uses $3^n\mu_{1/4,n}$ at the least positive odd
representatives. The factor between these two is $(9/4)^n$.
The estimates at a fixed integer do not remove this factor or
control a moving positive endpoint sufficiently to exclude escape
or a nontrivial positive cycle.
