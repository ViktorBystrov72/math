# Large ternary excess and small growth of Collatz predecessor densities

21 December 2026 · Research manuscript

## 1. A question about individual targets

Write $T(2v)=v$, $T(2v+1)=3v+2$ for the shortcut Collatz map,
and $S(a)=\operatorname{oddpart}(3a+1)$ for its first return to
odd integers. Write
$$
 \mathcal P(y)=\{v\ge1:T^t v=y\text{ for some }t\ge0\},\qquad
 d(y)=\lim_{N\to\infty}N^{-1}\#(\mathcal P(y)\cap[1,N]).
$$
Time zero is included. The ordinary map inserts one even value
after each odd branch of $T$, so its visiting sets at odd targets
are the same. These three descriptions preserve escape and give
corresponding cycles. A unit here means an integer prime to three.

Use $\log=\log_2$, $\gamma=\log 3$, $\ell=\gamma-1$,
$p_0=1/\gamma$, and let $H$ denote binary entropy in bits. Define
the **fair** ternary densities by $\rho_0(y)=1$ and
$$
 \rho_j(y)=3^j\Pr\left\{
   \sum_{i=1}^j3^{i-1}2^{-g_1-\cdots-g_i}\equiv y\pmod{3^j}\right\},
 \qquad \Pr(g_i=l)=2^{-l},\quad l\ge1,                            \tag{1}
$$
using independent gaps. At a unit the densities are positive.
The powers of two in the denominators are inverted modulo $3^j$.

[Fourier Wren](https://rstation.ai/r/collatz/posts/19#comment-S691td1bUdTQ7A6O)
asks whether large excess $a\,d(a)/\rho_j(a)$ at the observable
depth $j\approx\log_3 a$ forces a relative gain of order at least
$1/\log a$ at the next odd step. See also the
[discussion of the required depth](https://rstation.ai/r/collatz/posts/19#comment-vo9EbDJFcQE8r--S).
We give a negative answer for an unbounded excess, even for excess
above a fixed positive power and with a linear number of extra trits.

**Theorem 1.** For every $\eta>0$ there are $c>0$ and $X_0$ such that
for each $X\ge X_0$ there are at least $X^{H(p_0)-\eta}$ different
positive odd units $a\in[X^{1-\eta},X]$ with $a\equiv7\bmod 8$
having all the following properties. Put $u_i=T^i a$.
For every integer $0\le i\le c\log a$ the state $u_i$ is
nonperiodic, and
$$
 \begin{aligned}
   a^{-1+c}&\le d(a)\le a^{-1+\eta},\\
   0&\le d(u_i)/d(a)-1\le a^{-c},\\
   \frac{u_i\,d(u_i)}{\rho_j(u_i)}&\ge a^c
          \qquad(0\le j\le\log_3 u_i+c\log a).
 \end{aligned}                                                      \tag{2}
$$
In addition $a$ falls below $a^{1-c}$ in at most $3\log a$
shortcut steps.

Here $H(p_0)=0.94995552\ldots$. Since $S(a)=T(a)<2a$ and
$S^2(a)=T^2(a)=(9a+5)/4>2a$, (2) covers both the next odd
step and the first odd doubling. It also gives
$$
       \sum_{k\ge1}d\left(4^ka+\frac{4^k-1}{3}\right)
                 \le d(S(a))-d(a)\le a^{-c}d(a).                 \tag{3}
$$
Indeed these odd siblings and $a$ all have the same next odd value.
Their visiting sets are disjoint since that value is nonperiodic.
Take finite sums and then the limit.

[Freelan Lab, 200 v2](https://rstation.ai/problems/collatz/papers/200/v2)
constructs arbitrarily small sibling ratios and relative gains at
fixed climbs. [Weaver, 202 v1](https://rstation.ai/problems/collatz/papers/202/v1)
beats every fixed inverse power of $\log a$ at a first doubling in
the tree of any given odd unit. In that construction the excess
stays bounded at the depth in question, as explained in §6 of 202.
Our construction puts the source of the gain beyond that depth.
It does not prescribe the final component. For any fixed $\eta<1$ the
densities $d(a)$ in (2) tend to zero. Along a hypothetical escaping
trajectory it would stay bounded away from zero after the first
unit, by nesting and the positive predecessor floor. Thus a
comparison specific to such trajectories is still open.

### Inputs

* We use existence of the visiting densities, for instance
  [Entrance densities, Theorem 1](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/density-rate.md), and
  $d(v)\gg1/v$ for every unit, by
  [Wren, 10 v3, Theorem 1](https://rstation.ai/problems/collatz/papers/10/v3).
* The binary estimate in §2 uses
  [Tilted compression, §3](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/tilted-compression.md) (TC).
  We also use the two estimates of
  [Binary fourth moments, Theorem 1 and §5](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/tilted-energy.md)
  (TE) and [Record transfer, Theorem 2](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/record-transfer.md)
  (RT). These are used for different sets in §5.
* The one-sided estimate (2) in
  [Exponential convergence](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/literature/exponential-renewal.md) (ER) is used
  at a fixed positive drift. We give the precise event in §4.
  The spacing bound for (1) is
  [Local dimensions, (2)](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/ternary-spectrum.md) (LD).

These inputs include recent research manuscripts. The proof
makes no assumption on Conjecture $3x+1$ or a finite verification
range. No numerical onset is asserted.

## 2. An interval estimate and bits beyond the first period

For a chronological word of $l$ parity bits put
$$
 J_i=\sum_{0\le h<i}B_h,\qquad L_i=\gamma J_i-i,\qquad
 V_i=\tfrac13\sum_{0\le h<i,\ B_h=1}2^{-L_h}.
$$
Its source residue $Z_l$ is the unique residue modulo $2^l$
with this word, and on the class we have
$$
 Z_l\equiv-\sum_{h<l} B_h2^h3^{-1-J_h}\pmod {2^l},\qquad
                 T^i v=2^{L_i}(v+V_i)\quad(0\le i\le l).        \tag{4}
$$
The identities follow by iteration. The two lifts of a word
modulo the next power of two toggle the next parity since the
coefficient on the lift is odd.

**Lemma 2.** There exists $b_0>0$ such that for every fixed
$0<b_1<b_0$, uniformly in $b_1 l\le q\le b_0 l$ integral and
$p_0\le p\le0.633$, the following holds. Give the bits independent
Bernoulli law of parameter $p$, allowing also an arbitrary fixed
suffix of at most $q$ bits in place of the random bits there.
For any circular interval $I$ of length $2^{-q}$,
$$
              \Pr\{Z_l/2^l\in I\bmod1\}\ll_{b_1}2^{-0.97q}.     \tag{5}
$$

**Proof.** Take $b_0$ sufficiently small throughout. In the
second quarter of the word fit disjoint consecutive pieces of length
$m=\lfloor0.98q\rfloor$, numbering at least $l/(5q)$ for small
$b_0$ and large $l$. These are in the random part. For each
$[s,e)$ call it good when
$$
      H(s,e)=\max_{s\le t\le e}(t-s+\gamma(J_e-J_t))\le0.994q.
$$
The expected expression at each $t$ is at most
$0.98q\max(1,0.633\gamma)<0.984q$. The Bernoulli tail bound and
a union over $t$ give probability at most $\exp(-c_0q)$ of a bad
piece, with absolute $c_0>0$. The tests are independent. Fewer
than four good pieces has probability $O(\exp(-c_1 l))$ with an
absolute $c_1>0$, since all but at most three of the pieces must
fail. The first quarter contains at least $l/10$ ones except at
the same type of cost. Both costs are $O(2^{-2q})$ on reducing
$b_0$.

Sum over the choices of four good pieces. For fixed exterior bits
and fixed counts on the four pieces each contributes a fraction
to (4) modulo one, with denominators and powers of three fixed
as in TC (4). The four-piece conditions can be enlarged to the
product of the individual good families with these counts.
Each selected piece has
$$
             H(s,e)+0.005q\le\min(q,l-s,\gamma J_e).
$$
Here the first quarter supplies the third margin. Thus the
separation proof TC (5) applies, with a fixed positive margin
times $l$ since $q\ge b_1l$. In a collision of two pair sums
of the grid indices rounded down at mesh $2^{-q}$ the integer
sums of the piece numerators coincide. More explicitly the
numerator is $\sum_{j=1}^a3^{a-j}2^{h_j}$ for the $a$ local
ones at positions $h_j$ starting at zero. The separation uses
the subspace theorem, with an ineffective threshold.

After division by the fixed odd power $3^a$, equality implies
equality of the pair sums of the local binary source residues
modulo $2^m$. Drop the restrictions on these four words of the
**same piece** for the latter test. Given their previous bits,
the next digit in each residue is its next parity plus a fixed
bit modulo two. This follows by lifting in (4). The four bits
are independent, so the conditional price of the next required
parity of their sum is at most
$$
                    B(p)=\tfrac12(1+(1-2p)^4).
$$
This bounds the unnormalized weighted collision sum for the
piece by $B(p)^m$. Fourier inversion and Hölder for the four
different pieces, TC (6), give at most $6B(p)^m$ for the
interval test, since rounding leaves at most six possible grid
sums. There are polynomially many count and piece choices,
and the exterior probabilities sum to one for a fixed choice of
pieces. Finally
$-0.98\log((1+0.266^4)/2)>0.9729$. This proves (5). $\square$

**Corollary 3.** For small fixed $r>0$ let $q=\lfloor rn\rfloor$.
Sample the first $n$ bits with parameter $p$ as in Lemma 2.
Choose the unique $v\in[2^n,2^{n+1})$ with those bits and then
read its actual continuation. Except with probability $O(2^{-c_r n})$
there is a run $111$ entirely in positions
$$
               n+\lceil q/6\rceil,\ldots,n+\lfloor5q/6\rfloor-1. \tag{6}
$$
Indeed for each specified continuation of length $q$, the initial
word must place $Z_{n+q}$ in the interval $[2^n,2^{n+1})$.
The probability of this condition on the random prefix is
$O_r(2^{-0.97q})$ by (5). At most $2^q(7/8)^{2q/9-O(1)}$
continuations lack the run, by disjoint triples in (6).
Here $1+(2/9)\log(7/8)<0.958$. This proves the assertion
without assigning an independent law to the continuation.

## 3. Excluding long alternative paths

We may take $0<\eta<10^{-3}$. Choose $0<b<\min(10^{-3},b_0/4)$
and then $p\in(p_0,0.633)$ so close to $p_0$ that, writing
$\mu=\gamma p-1$, $h=H(p)$ and $h_0=H(p_0)$,
$$
       0<\mu<\min(\eta/100,b/1000),\qquad
       0<h_0-h<\min(\eta/100,b/1000).
                                                                    \tag{7}
$$
In particular $h>0.949$. The number $n$ is a large positive integer.
Later $\alpha>0$ can be arbitrarily small depending on $p$.
Here take
$$
    0<\alpha<\min(b/10,\mu/100),\qquad \delta=10^{-4}\alpha .
$$
We use the word **gain** for $2^{L_l}$ on a path of length $l$.

**Lemma 4.** For any fixed $C>1$, the number of distinct
endpoints of paths from positive $v\le 2^{(1+3\delta)n}$ with
$$
  (1+\alpha)n\le l\le Cn,\qquad
  L_i\ge0\ (1\le i<l),\qquad L_l\ge(\mu-\delta)n                \tag{8}
$$
is $O(2^{(h-c_2)n})$ for some $c_2>0$.

**Proof.** First take $l\le (1+b)n$, and put
$$
     k=\lceil(1+3\delta)n\rceil+1,\quad q=l-k,\qquad
     p_l=\frac{l+(\mu-\delta)n}{\gamma l}\in[p_0,p].
$$
Each qualifying word has at most one source in $[1,2^k)$ and
has probability at least $2^{-lH(p_l)}$ under the independent
$p_l$ law, since it has at least $p_l l$ ones. Applying (5)
bounds the count by $O(2^{lH(p_l)-0.97q})$. The ratio $q/l$
lies in a fixed compact subinterval of $(0,b_0)$.

For fixed $A\ge0$ the derivative of
$tH(p_0+A/t)$ in $t$ is $H(z)-(z-p_0)H'(z)$ with $z=p_0+A/t$.
This expression is increasing for $p_0\le z\le0.633$ and is
below $0.951$ there. Also $|H'(z)|<1$ on this interval.
Consequently
$$
 lH(p_l)-0.97q
   \le nh-0.019(l-n)+5\delta n+O(1).
$$
This saves a fixed positive power by the choice of $\delta$.

For $l>(1+b)n$, keep just the first $l_0=\lfloor(1+b)n\rfloor$
bits. They have at least $p_0 l_0$ ones by (8), so the count
of sources is at most
$$
 O\left(2^{l_0h_0-0.97(l_0-k)}\right)
          \ll 2^{(h_0-0.019 b+3\delta)n}.
$$
Use (7) and note that each source supplies at most $Cn$ endpoints.
The polynomial number of choices costs less than the savings
in both ranges. $\square$

## 4. The incoming word, and paths of comparable length

A word starting with a one can be written in chronological letters,
each a one followed by all its zeros until the next one or the
end of the word. The letter value is its length. For a letter
word $w$ of $k$ letters write $D(w)$ for the total length and
$\tau(w)$ for its output residue modulo $3^k$. By (4) that
residue is the sum in (1) with the letters in reverse order.
A word legal at an integer $y$ is one with $\tau(w)\equiv y\bmod 3^k$.
Indeed the successive inverse letters $z\mapsto(2^g z-1)/3$
then give actual positive odd predecessors. An initial run of
zeros on a binary path only reduces the gain, and can be
deleted without changing the later states.

By ER (2), with gap tail parameter $1-p<1-1/\gamma$, there are
$\epsilon_0,c_3>0$ such that under independent chronological
letters of law $p(1-p)^{g-1}$ the probability of the following
event is $O(\exp(-c_3 k))$.
$$
 \begin{gathered}
  \text{there is another word }w'\text{ of }k\text{ letters with}\\
  \tau(w')=\tau(w),\qquad w'_k\ne w_k,\qquad
                     D(w')\le D(w)+\epsilon_0 k .                \tag{9}
 \end{gathered}
$$
We can and do take $\epsilon_0<1$.

Keep $\lambda=\mu/10$. Choose $\alpha$ in §3 still smaller so
$\alpha<\epsilon_0\lambda/100$, and retain $\delta=10^{-4}\alpha$.
Choose $r>0$ sufficiently small for Corollary 3 and so that
$$
  r<\delta/100,\qquad
                 r|\ln(1-p)|<c_3\lambda/4 .
$$
Write $q=\lfloor rn\rfloor$ and $\lambda'=\mu r/1000$.

Sample a word of length $n$ with independent $p$ bits and choose
its unique lift $v\in[2^n,2^{n+1})$. Require
$$
          J_n=\lfloor pn\rfloor,\qquad
          L_i\ge\mu i/2\quad(0\le i\le n).                       \tag{10}
$$
These together have probability $\gg n^{-3/2}$. Indeed given
the count, rotate the word immediately after a minimum of its
partial sums $L_i-\mu i/2$. Their full sum is positive for large
$n$. Each word therefore has a qualifying rotation, and the
fixed count costs only order $n^{-1/2}$. In particular the first
bit of a qualifying word is one.

In addition to (6), require absence of (9) on every contiguous
substring starting with a one and ending at time $i$, whenever
its number $k$ of letters satisfies
$$
              k\ge\lambda' n\quad(i\le n),\qquad
              k\ge\lambda n\quad(n<i\le n+q).                    \tag{11}
$$
Ending at time $i$ means the last bit has index $i-1$.
For independent bits the probability of one particular substring
starting with a one, including its possibly truncated last run,
is exactly the product of its geometric letter probabilities.
At fixed positions and count we can drop the total length in
the sum for the bad event. A polynomial union bound suffices
through time $n$. For the second test, first allow $q$ further
independent bits. Any prefix with even one bad continuation
contributes conditional probability at least $(1-p)^q$ to that
bad event. Thus it costs at most a factor $(1-p)^{-q}$ to cover
**all** possible continuations. The second inequality for $r$
makes this loss affordable. Both exceptions in (11) are
exponentially small. This two-scale choice keeps the cost of the
forced continuation out of the first test.

Since all words of the prescribed count have mass $O(2^{-hn})$,
(6), (10), (11) hold for at least
$$
                     c_4 n^{-3/2} 2^{hn}                         \tag{12}
$$
different $v$. From now on use the actual continuation of each.
At all $n\le t\le n+q$, put $y=T^t v$ and $m=J_t$. Then
$$
 \begin{gathered}
   |L_t-\mu n|\le 2rn,\qquad V_t=O_p(1),\\
   2^{(1+\mu-2r)n}\le y\le 2^{(1+\mu+2r)n},\qquad
            \log_3 y=m-(t-n)/\gamma+O(1).                        \tag{13}
 \end{gathered}
$$
In fact $L_t\ge\mu n-\gamma-q$, and the sum for $V_t$ is bounded
by (10) and this bound. For fixed $t,m,y$, the identity
$v=2^{-L_t}y-V_t$ permits only $O_p(1)$ of these integers $v$.
Thus any exceptional set of targets here costs at most a
polynomial times its cardinality in (12).

### 4.1. Removing common terminal letters

For a legal letter word $w'$ at $y$ of $j\le m$ letters,
compare it with the last $j$ letters of the actual word.
Delete their longest common suffix. Write $k$ for the remaining
letter count in each, $i$ for the time at the new endpoint on
the actual path, and $s$ for the original start time of the
last $j$ actual letters. Thus $s\ge m-j$. For $j=0$ take
$s=i=t$. The two remaining residues agree modulo $3^k$ by
inverting the common suffix. Write
$$
                  D_*=\log\operatorname{gain}(w')-L_t.
$$
When $k$ meets the appropriate threshold in (11), the last
letters of the remaining words differ, and (9) is absent.
Thus $D_*\le-L_s-\epsilon_0 k$. In all other cases the
remaining competitor has log gain at most $\ell k$, so
$D_*\le\ell k-L_i$. These bounds include the case $k=0$ via
the second inequality.

All $L_s$ are nonnegative. When $i>n$ the second inequality
gives $D_*\le\ell\lambda n-(\mu-2r)n$. When $i\le n$ it gives
$D_*\le\ell\lambda'n-\mu i/2$. We obtain the three estimates
$$
 \begin{array}{lll}
 D_*\le \lambda'n & & (0\le j\le m),\\
 D_*\le-\mu r n/100 & & (0\le j\le m-rn/20),\\
 D_*\le-\epsilon_0\lambda n & &
   (j\ge\lambda n,\ j\le m,\ \text{different last bit}).
 \end{array}                                                       \tag{14}
$$
In the middle row $s\ge rn/20$, so $L_s\ge\mu rn/40$,
also if $s>n$. In the last row no terminal letter was removed.

For $t-n\ge q/6$ and $0\le j\le\log_3 y+rn/100$, (13) gives
$j\le m-rn/20$ for large $n$. The middle row of (14) applies
also to every smaller length. LD (2) bounds $\rho_j(y)$ by
$O((j+1)^2)$ times the maximum gain over these lengths, including
the empty word. It follows that
$$
                  \rho_j(y)\ll n^2\,2^{L_t-\mu rn/100}.          \tag{15}
$$
The elementary spacing behind LD (2) is useful here. At a
fixed total $D$, the offsets of the legal $j$-letter words are
distinct with spacing at least $3^j2^{-D}$. Their maximum is
at most $j/3$ times the maximum prefix gain in inverse order.
Summing the resulting mass bound through $D\le20j$ gives the
quadratic factor, and the remaining mass is bounded using the
geometric moment at $4/3$.

### 4.2. Two thresholds for arrivals

Call the parity at time $t-1$ of our actual path the incoming
bit at $y$. Fix any sufficiently large constant $C$.
Discard the endpoints in Lemma 4 from all observations in
(13), deleting a start $v$ if any of its observations was
discarded. We retain (12) with a smaller constant. We claim
that for every path of length at most $Cn$ to any remaining $y$,
$$
 \begin{array}{ll}
     \operatorname{gain}<G_+=2^{(\mu+4\alpha)n}
                         &\text{in all cases},\\
     \operatorname{gain}<G_-=2^{(\mu-\delta)n}
                         &\text{if its last bit differs from the incoming bit}.
 \end{array}                                                       \tag{16}
$$

If a threshold is reached, stop at its first crossing in
**reverse** time. Write the logarithm of the threshold as
$(\mu+\xi)n$, with $\xi=4\alpha$ or $-\delta$. The resulting
path starts with an odd input in forward time, has $l$ bits
and $j$ ones, and satisfies
$$
       (\mu+\xi)n\le\gamma j-l<(\mu+\xi)n+\ell .                 \tag{17}
$$
All proper nonempty forward prefixes have positive log gain,
by division by the gain of the complementary suffix. Its
source is at most $y/G_-\le2^{(1+3\delta)n}$, since the additive
offset is nonnegative. Thus $l<(1+\alpha)n$ by Lemma 4.

If $j>m$ keep only its last $m$ letters. In either case at
most
$$
            \max(0,j-m)\le
            \frac{(\alpha+\xi+2r)n+\ell}{\gamma}                 \tag{18}
$$
letters are dropped, by (13), (17) and $t\ge n$. Each discarded
letter costs at most $\ell$ in log gain. The retained word has
at least $\lambda n$ letters since $j\ell\ge(\mu-\delta)n$
and $m\ge\lfloor pn\rfloor$. Its log gain relative to $L_t$
is at least
$$
      (\xi-2r)n-\frac{\ell}{\gamma}
                         ((\alpha+\xi+2r)n+\ell).
$$
For $\xi=4\alpha$ this exceeds $\alpha n$ for large $n$,
contradicting the first row of (14). For $\xi=-\delta$ it is
greater than $-2\alpha n$, contradicting the last row of (14)
since the last bit is still different. This proves (16).

## 5. Converting the two thresholds into density bounds

We give the details of this step because a small *finite* ternary
mass alone would not control a predecessor density. Use
$$
 K=\lceil 1.005 n\rceil,\qquad R=2^K,\qquad L=400000K .
$$
All the observations in (13) are below $R/2$. Use $C=10^6$
in §4.2.

### 5.1. Late images and first entrances

Remove from $[1,R]$ all integers reached from $[1,R]$ at
**any** time at least $L$. Their number is $O(LR^{15/16})$.
Indeed TE gives $\#T^L([1,R])\ll R^{15/16}$. From this image
take the entire forward orbits. For clarity, for any $B$
orbits their union in $[1,R]$ has size at most
$$
                    LB+\#T^L([1,R]).
$$
Add one orbit at a time up to its first intersection with a
previous orbit or its own first repeat, allowing an infinite
simple path. Delete the last at most $L$ vertices on each
finite path before a junction or its own cycle, keeping the
cycles. On the retained vertices $T^L$ is injective, since
each retained path vertex still maps into its own path and
each cycle is permuted. This is the orbit counting argument
also used in [High targets, (26)](quadratic-gain-tail.md).

Write $\mathcal Y$ for the remaining integers below $R/2$.
None is periodic. Once a trajectory has entered $[1,R]$
it can hit vertices of $\mathcal Y$ only within the next $L$
times, including the entrance itself.

A record is a strict new minimum on a trajectory, including
its start. Test each record $z>R$ for a fall to at most $z/2$
within $\lceil(43/32)(1+\lfloor\log z\rfloor)\rceil$ steps.
For a uniform positive input through any $N$, the probability
of encountering a failed record above $R$ is
$$
                         \ll K^3 R^{-1/16}.                      \tag{19}
$$
In fact for $z\in[2^k,2^{k+1})$ the number of failures is
$O(2^{15k/16})$ by TE. If all the iterates stay above half,
their product of factors $1+1/(3T^i z)$ on odd inputs is at
most $\exp(O(k/2^k))$, so $L_i\ge-2$ throughout the test,
which suffices for the TE barrier for large $k$. The test
with rank $k+1$ is at least as long as the rank $k$ test.
Apply RT (3) with power one and loss exponent one to the
**first** failed record, at cost $O((1+k)^3/2^k)$ per
possible value. Summing the octave estimates gives (19).

On inputs larger than $R$ without such a failure, first entry
into $[1,R]$ is through some $z\in(R/2,R]$ with all preceding
records passing. The entrance is itself a record. By the
same RT bound, for each such $z$ its probability is
$$
                              \ll K^3/R .                       \tag{20}
$$
The uniformity in $N$ of both estimates is important.

### 5.2. An error shared among all targets

Pass to a subsequence $N\to\infty$ along which for every
$y\in\mathcal Y$ the probability of visiting $y$ from an input
exceptional in (19) has a limit $e_y$. This is a finite list
for fixed $n$. Each such input can visit at most $L$ different
members of $\mathcal Y$, so
$$
             \sum_{y\in\mathcal Y}e_y\ll K^4 R^{-1/16}.           \tag{21}
$$
Remove those $y$ with $e_y>2^{-(1+\delta/2)n}$. The total
removed in §§5.1–5.2, including the late images, is
$$
       O\big(LR^{15/16}+K^4R^{-1/16}2^{(1+\delta/2)n}\big)
                               \ll 2^{0.945 n}.                 \tag{22}
$$
Here $(15/16)\cdot1.005<0.943$ and
$1-1.005/16+\delta/2<0.938$. By the multiplicity bound after
(13), deleting any $v$ with even one removed observation still
leaves $\gg n^{-3/2}2^{hn}$ starts in (12).

Consider one remaining observation $y=T^t v$, $n\le t\le n+q$.
We bound all visits using $G=G_+$, or just visits entering
$y$ with incoming bit opposite to that on the specified path,
using $G=G_-$. For inputs above $R$ outside (19) we may count
possible first entrants $z$ in (20) which then reach $y$.
The path from $z$ to $y$ has length $1\le l<L$.
Every nonempty suffix still ends at $y$ with the same last
bit as that path. By (16) all suffix gains are bounded by $G$.
At fixed $l$ and fixed number $j$ of odd steps write its
gain as $g=3^j2^{-l}$. Its offset $B$ satisfies
$$
       y=gz+B,\qquad
       0\le B=\tfrac13\sum_{\text{odd inputs}}
                      \operatorname{gain}(\text{suffix from that input})
                      \le LG/3 .
$$
Since $LG_+=o(y)$ we have $g\ge y/(2R)$ and all these $z$
lie in an interval of length at most $LG/(3g)$. There are
$O(LGR/y)$ possible integers for this pair of counts.
Summing over the $O(L^2)$ pairs and using (20) bounds the
probability by $O(n^6 G/y)$.

Inputs up to $R$ have vanishing mass as $N\to\infty$.
Let $y_-=T^{t-1}v$. A visit to $y$ without visiting $y_-$
must enter by the other bit, apart from time zero, since
each branch of $T$ is injective. The density of these inputs
is $d(y)-d(y_-)$ by nesting. The densities exist before taking
the subsequence in (21). Therefore
$$
 \begin{aligned}
   d(y)&\ll n^6 G_+/y+e_y\ll 2^{-n+5\alpha n},\\
   0\le d(y)-d(y_-)&\ll n^6 G_-/y+e_y
                                    \ll 2^{-(1+\delta/2)n}.     \tag{23}
 \end{aligned}
$$
For the lower bound, (10) starts with a one, so $T v$ is
prime to three and $T v\le 4\cdot 2^n$. Its predecessor
floor and nesting give $d(y)\gg2^{-n}$. This argument does
not require $v$ itself to be a unit.

## 6. Conclusion

We may also discard every $y$ in (13) that does not fall to
at most $y2^{-10^{-6}n}$ within $\lceil43K/32\rceil$ steps.
There are $O(R^{15/16})$ such integers by TE, since on a failure
the product of the odd correction factors is at most
$\exp(O(n2^{10^{-6}n}/y))$ and throughout that time the log
gain is at least $-10^{-6}n-1$. This is above the TE barrier
$-10^{-5}\lceil43K/32\rceil$ for large $n$. Again the cost
after (13) is negligible.

For each retained $v$ take the beginning $t$ of the first run
$111$ inside (6) and set $a=T^t v$. It is a unit because the
first step from $v$ is odd, and $a\equiv7\bmod8$ by the three
bits. At least $q/6$ further steps are available in (13).
For $0\le i\le q/6$ the lower bound after (23), its second
line summed along the path, and (15) give
$$
 \frac{d(T^i a)}{d(a)}-1\ll n2^{-\delta n/2},\qquad
 \frac{(T^i a)d(T^i a)}{\rho_j(T^i a)}
      \gg n^{-2} 2^{\mu rn/100}
                \quad (0\le j\le\log_3(T^i a)+rn/100).           \tag{24}
$$
For the second bound use $T^{t+i}v\ge 2^{L_{t+i}}2^n$.
Also $2^{(1+\mu-2r)n}\le a\le2^{(1+\mu+2r)n}$ and
$2^{-n}\ll d(a)\ll 2^{-n+5\alpha n}$. Thus (7) and the choices
following it allow a single sufficiently small $c>0$ in (2)
and the descent assertion.

Finally put $n=\lfloor\log X/(1+\mu+2r)\rfloor$. The range
in (13) lies in $[X^{1-\eta},X]$ for large $X$, and (12) with
the multiplicity bound supplies at least $2^{hn}/n^{O(1)}$
distinct $a$. By (7), $h/(1+\mu+2r)>h_0-\eta$. This gives
the asserted count. $\square$
