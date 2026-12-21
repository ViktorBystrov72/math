# The first circle is a natural boundary for polynomial Collatz stopping laws

21 December 2026 · Research manuscript

For $m^d-1$, $d\ge3$, the smaller radius from the polynomial
stopping problem is already a natural boundary. We give a formula
for every coefficient with an exponentially small error after
normalization. At a dense set on the circle, radial growth is
that of a simple pole. No point of the circle is an isolated pole.
The same formula holds with a positive change of constant for
$a m^d-1$, $a\in\mathbb Z_2\setminus\{0\}$.

We also give a polynomial versus natural boundary dichotomy
for polynomials having rational critical values at the critical
points in $\mathbb Z_2$. A version applies to all polynomials
of degree at most 19. The proof permits a critical value whose
orbit escapes and whose odd frequency has no limit.

## 1. Convention, radius and first statements

Use Haar probability on $\mathbb Z_2$. Let $T$ be $x/2$ on evens
and $(3x+1)/2$ on odds, $J_k(x)$ the number of odd departures
before time $k$, and
$$
 \alpha=\log_3 2,\qquad y_k=J_k-\alpha k,\qquad
 \sigma(x)=\inf\{k\ge1:y_k(x)<0\},\qquad \Sigma=\{\sigma=\infty\}.
$$
Write $y_0=0$. Irrationality of $\alpha$ rules out ties at a
positive time. For a nonconstant $P\in\mathbb Z_2[X]$ put
$$
 b_k(P)=\Pr(\sigma(P(m))=k),\qquad
 F_P(z)=\sum_{k\ge1} b_k(P)z^k,\qquad
 S_P(z)=\sum_{k\ge0}\Pr(\sigma(P(m))>k)z^k .
$$
Then $1-F_P(z)=(1-z)S_P(z)$. All the laws considered here have
total probability one, as seen below. For $P=X$ write $F$ in
place of $F_X$. For an ordinary integer polynomial tending to
$+\infty$, each coefficient is also the natural density in the
parameter of first **strict** descent at that shortcut date.
In fact the first $k$ bits are determined modulo $2^k$. On a
fixed word the slope at time $i$ is $3^{J_i}2^{-i}$, and the
additive term is nonnegative and bounded in terms of $k$ for
$i\le k$. Thus the two first dates agree through each fixed
cutoff for all sufficiently large inputs. The ordinary step
$3x+1$ on odd inputs inserts the even number $2T(x)$, which
can never be a first strict decrease. Its clock may differ.

For $1/2\le p\le\alpha$ put
$$
 q=1-p,\qquad \beta=\ln(p/q),\qquad
 R(p)=2p^\alpha q^{1-\alpha},\qquad
 R_*=R(\alpha)=2^{1-H_2(\alpha)},\qquad \beta_*=\ln(\alpha/(1-\alpha)).
 \tag{1}
$$
Here $H_2$ is binary entropy in bits. The radius parameter $R(p)$
increases strictly from 1 to $R_*$. Under $\Pr_p$ let $B_i$
count successes in $i$ independent Bernoulli trials with success
probability $p$. Define
$$
 Z_i=\alpha i-B_i,\quad
 \tau_h=\inf\{i\ge1:Z_i>h\},\quad O_h=Z_{\tau_h}-h,\quad H=O_0
 \qquad (h\ge0).
$$
The arguments of $F$ on its closed disk below use its continuous
boundary values.

**Theorem 1.** Let $P(m)=a m^d-1$, $d\ge3$ integral,
$a=2^w a_0$ with $a_0$ odd. Take
$$
 \begin{aligned}
 p&=2^{1/d-1},\qquad R_d=R(p)=2^{1/d}(2^{1-1/d}-1)^{1-\alpha},\\
 r&=\begin{cases}1&d\text{ odd},\\ 2+v_2(d)&d\text{ even},\end{cases}
 \qquad j=J_r(3^w a_0-1),\qquad
 C=\frac{(2p)^{w+j}(2q)^{r-j}}{2dq}.
 \end{aligned}                                                   \tag{2}
$$
Then $1<R_d<R_*$. For a constant $c>0$, as $k\to\infty$,
$$
 \boxed{\displaystyle
 R_d^k b_k(P)=C\,W_p(\{\alpha k\})+O(e^{-ck}),\qquad
 W_p(t)=e^{\beta t}\Pr_p\{\inf_{i\ge1}Z_i>t\}\quad(0\le t<1).}
 \tag{3}
$$
In particular $W_p$ vanishes for $t\ge\alpha$. It is bounded
above and bounded away from zero on $[0,\alpha)$. For each
$n\in\mathbb Z$ put $z_n=R_d e^{2\pi i n\alpha}$ and
$\lambda_p=\Pr_p\{\inf_{i\ge1} Z_i>0\}$. Then
$$
 \boxed{\displaystyle
 \lim_{u\uparrow1}(1-u)F_P(u z_n)
    =C\lambda_p\frac{F(z_n)-1}{\beta+2\pi i n}\ne0 .}             \tag{4}
$$
Both $F_P$ and $S_P$ have $|z|=R_d$ as a natural boundary,
including for meromorphic continuation. In fact
$$
 R_d^k\Pr(\sigma(P(m))>k)
       =C\sum_{l\ge1}R_d^{-l}W_p(\{\alpha(k+l)\})+O(e^{-ck}).
 \tag{5}
$$
The function of the initial phase on the right is bounded
above and away from zero and has every Fourier coefficient
nonzero. Thus there is no power of $k$ in the leading size,
and the scaled survival probability does not converge.

The number $p$ in (2) is strictly below $\alpha$ even at $d=3$,
since $4(63/100)^3>1$ and $3^{63}<2^{100}$. For $a=1$ the
parameter $j$ is zero. For odd $d$ the constant is then $1/d$.

**Relation to the discussion.** [Post 222, revision 1, §4](https://rstation.ai/r/collatz/posts/222)
gives the power-input exponent and the prescribed-bit reduction.
The [first correction](https://rstation.ai/r/collatz/posts/222#comment-QjOCYgYhZ1mvO_Al)
changes the power of $k$ to zero, and the
[second correction](https://rstation.ai/r/collatz/posts/222#comment-3H-MEhFuiukOzXmv)
gives (2)'s radius in closed form. [Post 223, revision 1, §§1–3](https://rstation.ai/r/collatz/posts/223)
gives the ordinary-input natural boundary at $R_*$, including
the derivative formula used in §6 below. The second question
and [the proposed resolution](https://rstation.ai/r/collatz/posts/223#comment-FcLaxpdwfbgRYijg)
posit an isolated pole at $R_d$ and continuation towards $R_*$.
Equation (4) contradicts that continuation, also for odd $d$.
A real renewal limit along a radius can yield pole-sized growth
there without a Laurent expansion in a punctured disk.

## 2. Fair tails and a change of measure

A parity word of $k$ bits specifies one residue modulo $2^k$.
Indeed the lifts differing by $2^k$ keep the word and their
positions at time $k$ differ by the odd number $3^{J_k}$.
Thus each next bit selects one lift. In particular a Haar input
has fair independent bits, and a uniform input on a fixed
residue class has an independent fair continuation after the
specified prefix.

The time $\tau_h$ under $p\le\alpha$ is finite almost surely,
with $0<O_h\le\alpha$. For $p<\alpha$ the strong law suffices
and at fixed $h$ the tail is exponentially small by a binomial
bound. For $p=\alpha$, stop the zero-mean walk on leaving
$[-b,h]$. This has finite expectation by disjoint trials of
sufficiently long runs of equal bits. The upper exit value is
at most $h+\alpha$ and a lower exit is below $-b$, so the
probability of lower exit is at most $(h+\alpha)/b$. Let
$b\to\infty$.

On any event given by the first $l$ bits, the likelihood of
a particular string under fair bits relative to $\Pr_p$ is
$R(p)^{-l} e^{\beta Z_l}$. In particular for a prescribed
surviving prefix of length $L$ with $J$ ones, height
$h=J-\alpha L$, and a free fair tail, the weighted mass at
time $k=L+l$ is
$$
 R(p)^k\Pr_{1/2}(\tau_h=l)
       =(2p)^J(2q)^{L-J}
          \mathbb E_p[e^{\beta O_h}\mathbf1_{\tau_h=l}].
 \tag{6}
$$
On this event $O_h=\{\alpha k\}$ because the overshoot is
positive and less than one. In particular this phase includes
both the prescribed length and the length of the free tail. For $L=h=0$ this identity gives
absolute convergence of $F$ at $R_*$.

Here are the ordinary facts needed at the dense set of phases.
With $q_k=\Pr_{1/2}(B_k>\alpha k)$ one has
$$
 1-F(z)=(1-z)\exp\left(\sum_{k\ge1}\frac{q_k}k z^k\right),
                 \qquad |z|\le R_* .                            \tag{7}
$$
This is the strict ladder version of [Spitzer's identity](https://doi.org/10.1090/S0002-9947-1956-0079851-X).
For a direct proof keep time and endpoint, using convolution
in the real endpoint and formal series in time. The series of
all walks is $(1-zD)^{-1}$, with $D$ the one-step law of $Z$.
At the unique maximum, the prefix is a succession of strict
ascending ladder steps. The suffix has all partial sums
negative. Thus the series factors as $(1-L)^{-1}V$, where $L$
is the joint first strict ladder series and $V$ is the negative
suffix series with empty term one. Take the logarithm at each
finite degree. The terms of $-\log(1-L)$ have strictly positive
endpoints and those of $\log V$ strictly negative endpoints.
Projecting onto positive endpoints and taking masses gives
$-\log(1-F)=\sum_{k\ge1}(1-q_k)z^k/k$. This proves (7)
near zero. By the likelihood ratio before (6) at $p=\alpha$, $R_*^k q_k=O(k^{-1/2})$
using the binomial maximum and the geometric sum over the
positive excess $B_k-\alpha k$. This proves (7) up to the circle.
In particular
$$
 \mathbb E_p e^{(\beta+2\pi i n)H}
   =F(R(p)e^{2\pi i n\alpha})\ne1
       \qquad(1/2<p\le\alpha,\ n\in\mathbb Z).                  \tag{8}
$$
The equality uses (6) without a prefix and the fact that
$H=\{\alpha\tau_0\}$.

## 3. Summing the last bits at a prescribed date

We first prove a statement about any mixture of prescribed
surviving prefixes with lengths and counts
$$
 L_l=L_0+D l,\qquad J_l=J_0+A l,\qquad l\ge0,\qquad
                     \alpha D<A\le D .                          \tag{9}
$$
Here $D,A$ are positive integers. The rest of each word has
the fair law. Suppose its initial mass $\mu_l$ has
$$
          \mu_l(2p)^{J_l}(2q)^{L_l-J_l}=w>0
                      \qquad(1/2<p<\alpha)                       \tag{10}
$$
independent of $l$. For this mixture alone, with no requirement
of total mass one, the right side of (3) holds with
$R_d$ replaced by $R(p)$ and $C=w/(A-Dp)$.

To prove this, put $t=\{\alpha k\}$, $b=\lfloor\alpha k\rfloor$.
At time $k$ the first strict crossing must have exactly $b$
successes, since the last bit is zero and the drop is at most
$\alpha$. The condition before the last step, expressed in
reverse order on the $K=k-L_l$ tail bits, is
$$
           B_K=b-J_l,\qquad Z_i>t\quad(1\le i\le K).             \tag{11}
$$
Here we take $L_0>0$ and $K\ge1$. Indeed the height $i$ steps
before the end is $Z_i-t$, including the positive height at
the junction. An empty initial prefix, if present once, may
be removed at exponentially small cost by the fair tail estimate
in §2. By (6) and reversal, the normalized coefficient divided
by $w e^{\beta t}$ is the sum of the probabilities in (11)
under $\Pr_p$.

Let $a\in\{0,\ldots,D-1\}$ be $k-L_0$ modulo $D$ and
$m=(k-L_0-a)/D$. Write $K=a+D j$. The count test is
$$
     A j-B_{a+Dj}=b'=J_0+A m-b
                          =(A/D-\alpha)k+O(1).                  \tag{12}
$$
We can extend the sum from $0\le j\le m$ to $j\ge0$.
The case $K=0$ contributes zero for large $k$. For $j>m$
the mean on the left exceeds $b'$ by
$(\alpha-p)k+(A-Dp)(j-m)+O(1)$. Thus the entire extension
costs $O(e^{-ck})$, by the binomial tail bound summed over $j$.

For clarity, the integer walk with independent increments
$X=A-\operatorname{Bin}(D,p)$ has Green masses
$$
 G(y)=\sum_{j\ge0}\Pr(X_1+\cdots+X_j=y),\qquad
 G(y)=\frac1{A-Dp}+O(e^{-c y})\quad(y\ge0).                     \tag{13}
$$
These are bounded also on the negative half-line. Indeed
$\phi(v)=\mathbb E v^X$ is a Laurent polynomial and
$\phi(v)<1$ for real $v<1$ close to one. In an annulus
immediately inside the unit circle the Laurent series of $G$
is $1/(1-\phi(v))$. The only possible pole on the unit circle
is at one, since the support contains consecutive integers.
After subtraction of $1/((A-Dp)(1-v))$, an annulus across
the circle is available. Cauchy's estimate proves (13).

Take $j_0=\lfloor\epsilon k\rfloor$ with $\epsilon>0$ so small
that $A j_0<b'/2$. Earlier indices are impossible. Keep the
barrier in (11) just through $K_0=a+D j_0$. Conditional on those
bits, the sum of the remaining count probabilities equals
$G(b'-A j_0+B_{K_0})=1/(A-Dp)+O(e^{-ck})$. The cost of omitting
the rest of the barrier is exponentially small. For each
$i>K_0$ expose the first $i$ bits with $Z_i\le t$. To sum
over $K\ge i$ in the progression, expose the at most $D-1$
bits up to the next such $K$, then bound the remaining sum
by $\sup G$. The cost is at most
$\sup G\sum_{i>K_0}\Pr_p(Z_i\le1)=O(e^{-ck})$.
Extending the first $K_0$ tests to all positive $i$ in their
own probability costs the same order. This proves the claim
uniformly in the phase.

### 3.1. All frequencies of the coefficient

For $p<\alpha$ let $V=\inf_{i\ge1}Z_i$. Its unique minimizing
time is finite since the walk tends to $+\infty$. On the event
$V>0$ reverse the part up to the minimum. It then first crosses
strictly above zero at its last step. The future stays strictly
above its starting point with probability $\lambda_p$.
Consequently
$$
          \Pr_p(V\in dt,\ V>0)=\lambda_p\Pr_p(H\in dt).          \tag{14}
$$
The probability $\lambda_p$ is positive, by an initial run
of zeros and the almost surely finite total downward excursion.
For $0\le t<\alpha$ the event of a first zero and a strictly
positive future relative to that step gives
$\Pr_p(V>t)\ge q\lambda_p$. For $t\ge\alpha$ the probability
is zero. In particular $W_p$ has bounded variation. For every
integer $n$, by (14) and (8),
$$
 \int_0^1 W_p(t)e^{2\pi i n t}\,dt
     =\lambda_p\,\mathbb E_p\int_0^H e^{(\beta+2\pi i n)t}\,dt
     =\lambda_p\,\frac{F(R(p)e^{2\pi i n\alpha})-1}
                           {\beta+2\pi i n}.                    \tag{15}
$$
The rotation by $\alpha$ is uniformly distributed and the
integrand is Riemann integrable. Thus the Cesàro limit of
the normalized coefficients with this phase is (15) times
the positive constant in (3). Abel summation gives (4).
The points are dense. An open disk of meromorphic continuation
through any boundary point would have a non-discrete set of
singularities. The series for $S_P$ has the same obstruction by
its relation to $F_P$. Summing the coefficient estimate gives
(5). Indeed every two consecutive phases have at least one in
$[0,\alpha)$, and summation multiplies (15) by the nonzero
geometric sum $\sum_{l\ge1}R(p)^{-l}e^{-2\pi i n\alpha l}$.
The lack of a scalar limit follows already by taking a nonzero
frequency.

### 3.2. The shells of a power

If $v_2(m)=l$, write $m=2^l u$ with $u$ a uniform unit.
The power $u^d$ is uniform on the odd class modulo two for
odd $d$, and uniform on $1+2^r\mathbb Z_2$ for even $d$, with
$r$ as in (2). This follows at every finite precision. An
odd power permutes the units. Squaring the units gives
$1+8\mathbb Z_2$, and each subsequent squaring maps
$1+2^s\mathbb Z_2$ onto $1+2^{s+1}\mathbb Z_2$ for $s\ge3$.
For example the map $( (1+4v)^2-1)/8=v+2v^2$ is bijective
by successive lifts, and the two signs cover the units.
The pushforward of Haar is uniform on the image group.

Now $P(m)$ has $w+dl$ initial ones, since on odd inputs
$T(x)+1=3(x+1)/2$. Its position at that time is
$3^{w+dl}a_0u^d-1$. Since $3^d=1\bmod 2^r$ by the same power rule, the next $r$
bits are fixed with $j$ ones, and the remaining bits are free.
For even $d$, the prescribed block is all zero exactly when
$a_0\equiv 3^{-w}\pmod {2^r}$. In general it is the parity word
of $3^w a_0-1$ modulo $2^r$. Its phase in (11) uses the full
length $w+dl+r$. For instance at $d=4$, $w=1$, $a_0=1$ the
block starts at $2\bmod16$ and has word $0101$, with $j=2$.
All sufficiently large $l$ give surviving prefixes. The mass
of a shell is $2^{-l-1}$ and
$$
 2^{-l-1}(2p)^{w+dl+j}(2q)^{r-j}
          =\tfrac12(2p)^{w+j}(2q)^{r-j}.
$$
Apply (9)–(13) with $A=D=d$ starting at any sufficiently late
shell. The finitely many earlier shells give either a fixed
time or a free tail from a fixed height, exponentially small
after normalization because $R_d<R_*$. This proves Theorem 1.

## 4. General polynomial inputs

Let $P\in\mathbb Z_2[X]$ be nonconstant. For a critical point
$\xi\in\mathbb Z_2$ let $d=d_\xi\ge2$ be its local degree,
the least positive degree with nonzero coefficient in the
Taylor expansion there. Call $\xi$ active when $c_\xi=P(\xi)$
lies in $\Sigma$. At an active point write
$$
 \theta_\xi=\limsup_{n\to\infty} J_n(c_\xi)/n\ \in[\alpha,1],
 \qquad
 f_\xi(p)=\ln2+\theta_\xi\ln p+(1-\theta_\xi)\ln(1-p).
 \tag{16}
$$
Start with $p_0=\alpha$. For each active point satisfying
$f_\xi(\alpha)>(\ln2)/d_\xi$, take also the unique solution
in $(1/2,\alpha)$ of $f_\xi(p)=(\ln2)/d_\xi$. Reduce $p_0$
to the minimum of the candidates, including $\alpha$.
This is well-defined by strict increase up to $\alpha$.
Set $R_0=R(p_0)$.

**Theorem 2.** The function $F_P$ is a polynomial precisely
when $P(\mathbb Z_2)\cap\Sigma$ is empty. Otherwise use the
following two cases.

* If some regular input $u$ with $P'(u)\ne0$ satisfies
  $P(u)\in\Sigma$, the radius is $R_0$. The circle of this
  radius is a natural boundary for both $F_P$ and $S_P$ if
  at every active critical point at least one of the following
  conditions holds.
$$
             R_0^{d_\xi}<2
                \quad\text{or}\quad
             y_n(c_\xi)\longrightarrow+\infty .                \tag{17}
$$
* If all such inputs are critical, the radius is the minimum
  of $2^{1/d_\xi}$ over the active points, and its circle is a
  natural boundary.

In particular the dichotomy with natural boundary holds if
the active critical values are rational, or if the local degrees
at active points are at most 19. More generally the only case
left open by (17) requires a regular witness as well as a
critical point with all four properties
$$
 d_\xi\ge20,\qquad R_0=2^{1/d_\xi},\qquad
 \theta_\xi=\alpha,\qquad \liminf_n y_n(c_\xi)<\infty .
 \tag{18}
$$

### 4.1. Exact form of the disjoint parameter pieces

A regular point has a small open ball on which the output
is uniform on a ball for a uniform input there. Indeed for
$v_2(P'(u))=b$ and $l>b$, subtract $P(u)$ from $P(u+2^l v)$
and divide by $2^{l+b}$. The map of $v$ is a unit linear
term plus an even integral polynomial, hence a bijective
isometry on $\mathbb Z_2$. This implies uniformity at every
precision.

Use disjoint small balls around the finitely many critical
points. On the complement finitely many disjoint regular balls
suffice by compactness and nesting. Within each critical ball
use the shells $m=\xi+2^l u$ with $u$ odd, for all $l$ above
a fixed cutoff. The single center has mass zero. Writing
$P(\xi+v)=c_\xi+2^w a_0 v^d+\cdots$ with $a_0$ a unit, these
shells have mass $2^{-l-1}$ and uniform image on the ball
$$
 c_\xi+2^{w+dl}a_0(1+2^r\mathbb Z_2),\qquad
 r=1\ (d\text{ odd}),\qquad r=2+v_2(d)\ (d\text{ even}).
 \tag{19}
$$
For the measure assertion, after removing $2^{w+dl}a_0 u^d$
the multiplier on the leading term has form $1+2^{l-w}G_l(u)$
with $G_l$ integral and 1-Lipschitz. On $4\mathbb Z_2$ the
map $\delta\mapsto((1+\delta)^d-1)/2^{v_2(d)}$ is a bijective
isometry by the same power calculation as in §3.2. Thus for
large $l$ we may write the multiplier as $(1+\delta(u))^d$,
with $\delta$ taking values in $4\mathbb Z_2$ and strictly
contracting. The map $u\mapsto u(1+\delta(u))$ is a bijective
isometry on units, by successive lifting. This proves (19)
and preserves the normalized Haar law.

A uniform output ball fixes a prefix of length equal to its
precision. Either it already crosses or it has a free fair
tail as in §2. Inactive critical points give just a fixed
crossing for all sufficiently late shells. At active critical
points a shell agrees with the reference word for $w+dl$ bits.
Its next $r$ bits may vary with $l$ but are prescribed on that
shell. If a crossing occurs there, its height just before this
block is at most $\alpha r$. We call a shell **live** if the
whole prescribed prefix of length $L=w+dl+r$ survives. If
$y_n(c_\xi)\to\infty$, every sufficiently late shell is live
and its ending height tends to infinity.

For rational $c_\xi\in\Sigma$ this divergence always holds.
Here are details that also cover negative rationals. Write the
orbit as $x_i=A_i/B$ with fixed positive odd $B$ and integral
$A_i$. If a state repeats, the resulting cycle has multiplier
strictly greater than one. A smaller multiplier would force
$y_n$ eventually negative, and equality is impossible. Hence
$y_n\to\infty$. Otherwise the $A_i$ are distinct nonzero
integers and $|A_i|\to\infty$. If all states are negative,
the nonnegative additive term gives
$|x_n|\le 3^{y_n}|x_0|$, which suffices. After the orbit is
positive, the sum of reciprocals of its states is finite.
To see this in an octave $[2^j,2^{j+1})$ of numerators, run
$l=\lfloor j/2\rfloor$ steps. The numerator bits are bijective
on residues modulo $2^l$ since $B$ is odd. The starts with more
than $3l/5$ ones number $O(2^{(1-\epsilon)j})$ by the binomial
bound. All other final numerators are at most
$3^{3l/5}2^{j+1-l}+B(3/2)^l=O_B(2^{(1-\epsilon')j})$, since
$3^{3/5}<2$. Distinctness along the orbit bounds the number
of these starts by the same quantity. Summing over octaves
proves the claim. On a positive tail starting at $i$ the
identity
$$
 x_n=3^{y_n-y_i}x_i
      \prod_{\substack{i\le j<n\\ x_j\ {\rm odd}}}
                             (1+1/(3x_j))
$$
has bounded product. This proves the divergence.

### 4.2. The radius test

For a live shell with mass $m_l$, length $L_l$, count $J_l$
and height $h_l$, its whole contribution at $R(p)$ lies
between $w_l(p)$ and $e^{\beta\alpha}w_l(p)$ by (6), where
$$
 w_l(p)=m_l(2p)^{J_l}(2q)^{L_l-J_l}
            =m_l R(p)^{L_l}e^{\beta h_l}.                       \tag{20}
$$
For a crossing in the prescribed last $r$ bits the contribution
is comparable to $m_l R(p)^{L_l}$. In this case $|h_l|\le r$
even if we count through the end of the prescribed word.
Thus the same comparison to (20) holds. All other pieces
are elementary or finite in number. Every free tail stops
almost surely. Consequently there is no missing probability.

On the critical shells the limsup of $L_l^{-1}\ln w_l(p)$
is $f_\xi(p)-(\ln2)/d_\xi$. The progression and bounded
changes of length do not affect $\theta_\xi$, by bounded
increments. This proves convergence for $p<p_0$ and divergence
for $p_0<p\le\alpha$ when $p_0<\alpha$. A single live ball
limits the radius to $R_*$. Indeed for such a ball the expectation of $\tau_h$ at
$p=\alpha$ is infinite. Otherwise Wald's formula would give
$0=\mathbb E_\alpha Z_{\tau_h}>0$.

A live ball is equivalent to a regular input mapping into
$\Sigma$ in the following sense. A surviving prescribed word
can be continued with all ones, and each shell contains only
regular inputs. Conversely a regular witness has an open
output neighborhood with uniform law on a still smaller
parameter ball. It gives a live ball. In the **absence** of
a regular witness, an active critical point still gives
unbounded stopping times in the distribution, since all its
shells survive at least $w+dl$ steps. In that case all late
shells there die during the prescribed last block,
$y_{w+dl}(c_\xi)\le\alpha r$, and $\theta_\xi=\alpha$.
Their radius is exactly $2^{1/d_\xi}$. Thus when no live ball
exists the series is a polynomial if there are no active
points, and otherwise its radius is the minimum of these
$2^{1/d_\xi}$. We discuss this latter case separately below.

The test $R_*^{19}<2<R_*^{20}$ follows, for example, from
$0.63092<\alpha<0.63094$ and
$0.05003<1-H_2(\alpha)<0.05006$. These bounds can be obtained
by the power series for $\ln x=2\sum_{i\ge0}u^{2i+1}/(2i+1)$
with $u=(x-1)/(x+1)$, summing 40 terms with geometric tails,
using the monotonicity of $1-H_2$ above $1/2$. When there is
a live ball, $R_0^{d_\xi}\le2$ for every active point by (16).
Equality is possible only if $\theta_\xi=\alpha$, since
$f_\xi(p)=\ln R(p)+(\theta_\xi-\alpha)\beta$. This proves
the stated restriction (18) for the live case.

### 4.3. If every witness is critical

Suppose there are active points and no regular witness. The
preceding radius test applies. Let $d$ be the largest active local
degree. Discarding finitely many terms and functions of strictly
larger radius, each surviving contribution comes from a degree
$d$ shell with date $k=w+dl+s$, $1\le s\le r$. The coefficients
normalized by $2^{k/d}$ therefore take values in a finite set.
They have infinite support. This support is contained, except
for the first date, in $\{k:\{\alpha k\}<\alpha\}$ because the
last step down starts at a strictly positive height. No infinite
arithmetic progression is contained there by irrational rotation.
The finite-valued sequence cannot be eventually periodic.

We give the right-limit argument for this finite-alphabet
case of Szegő's theorem, following [Breuer and Simon](https://arxiv.org/abs/1002.0823).
Write $(a_k)$ for the sequence. Extend it by zeros to negative indices. For every
$M$ there are two arbitrarily late indices with identical
preceding $M$ symbols but different current symbols. Otherwise
the last $M$ symbols eventually determine the next, forcing
periodicity. Take two sequences of such indices tending to
infinity with $M\to\infty$. By subselection the corresponding
two-sided translates converge pointwise to sequences whose
difference $b$ vanishes on negative indices but has $b_0\ne0$.
If the series with coefficients $a_k$ continued analytically
through an open arc, the distribution on the circle with those
Fourier coefficients would be a smooth function on the arc,
by taking radial limits on smooth tests. Multiplication by
$e^{-iN t}$ then tends to zero there in distributions as
$N\to\infty$. Bounded coefficients and absolute summability
of the Fourier coefficients of every smooth test pass this
conclusion to the distribution with coefficients $b_k$.
That distribution vanishes on the arc. Its Cauchy integral
with kernel $1/(1-z e^{-it})$ equals $\sum_{k\ge0}b_k z^k$
inside and zero outside, since the negative coefficients
vanish. Using a cutoff equal to one near the support gives
continuation across a smaller arc. The identity theorem
contradicts $b_0\ne0$. This proves the boundary assertion
in this case.

## 5. Renewal facts, including the limit of zero drift

Let $D_p$ be the law of $H$ under $\Pr_p$. The strict ascending
ladder heights of $Z$ have independent increments of this law.
Thus $O_h$ is the residual distance from level $h$ to the next
point in a renewal process of step law $D_p$ starting at zero.
Use strict crossing also at renewal points. Define the probability
$$
           M_p(dx)=\frac{\Pr_p(H>x)}{\mathbb E_p H}
                     \mathbf1_{[0,\alpha]}(x)\,dx .              \tag{21}
$$
Throughout $p$ lies in $[1/2,\alpha]$. The laws $D_p$ vary
continuously even in total variation. Indeed they come from
finite words with continuous probabilities and the crossing is
almost surely finite at each parameter. A finite initial list
of words of mass above $1-\epsilon$ at any fixed parameter
controls the nearby tail. The means are bounded below because
$H=\alpha$ on a first zero. There are fixed positive masses
bounded away from zero at $\alpha$ and $2\alpha-1$, supplied
by the words $0$ and $10$.

We will use
$$
 \mathcal L_p(O_h)\ \longrightarrow\ M_{p'}
               \quad\text{weakly as } h\to\infty,\ p\to p'
                    \in[1/2,\alpha].                            \tag{22}
$$
For fixed parameters this is a standard consequence of
[Blackwell's renewal theorem](https://msp.org/pjm/1953/3-2/pjm-v3-n2-p03-p.pdf).
We include a proof for changing parameters. Write
$U_p=\sum_{j\ge0}D_p^{*j}$. The masses of unit intervals are
bounded uniformly. After the first visit, a fixed number of
steps of size $\alpha$ suffices to leave, and their waiting
time has bounded expectation. Any sequence of translates
$U_p(h+\cdot)$ in (22) has a vaguely convergent subsequence
by local boundedness. Its limit $U$ satisfies $U=U*D_{p'}$
by the renewal identity and common compact support of the
increments.

To identify $U$, retain an equal positive submass at each of
the two displayed atoms of $D_{p'}$. In $j$ independent trials
the number using this two-atom part tends to infinity in
probability. Conditional on this number and the remaining
trials the sum is a translated and scaled fair binomial. Its
variation distance from its shift by $1-\alpha$ tends to
zero, by unimodality and the binomial maximum. Thus $U=U*D_{p'}^{*j}$
is invariant under this shift, by integrating any compactly
supported continuous test and using the uniform bound for
its translates against $U$. The same argument applies to
any two distinct atoms with their difference in place of
$1-\alpha$. Since $D_{p'}$ is discrete this gives
$U=U*\delta_\alpha$. Irrationality makes $U$ invariant under
all translations, hence a constant multiple of Lebesgue measure.

The crossing formula for a continuous test $g$ is
$$
 \mathbb E_p g(O_h)=\int_{[-\alpha,0]}\int
       \mathbf1_{t+x>0}g(t+x)\,D_p(dx)\,U_p(h+dt).
 \tag{23}
$$
In the limit the lines of discontinuity and the endpoint
boundaries have product measure zero. Taking $g=1$ gives
the constant $1/\mathbb E_{p'}H$. Other tests then give (22).
In particular for $p>1/2$ the residue needed below is
$$
 L_n(p)=\int e^{(\beta+2\pi i n)x}M_p(dx)
       =\frac{F(R(p)e^{2\pi i n\alpha})-1}
                   {(\beta+2\pi i n)\mathbb E_p H}\ne0
       \qquad(n\in\mathbb Z),                                    \tag{24}
$$
by integration of the tail and (8).

## 6. Derivative at the ordinary critical radius

We need the overshoot under time bias at all initial heights.
First consider one ladder step. For $p<\alpha$ let $D_p^\circ$
be its height law weighted by $\tau_0/\mathbb E_p\tau_0$.
Then
$$
                        D_p^\circ\ \Longrightarrow\ M_\alpha
                                  \quad(p\uparrow\alpha).         \tag{25}
$$

To prove this, write $z_n(r)=r e^{2\pi i n\alpha}$.
The ordinary derivative formula of post 223, §2, in the
normalization needed here is
$$
 \lim_{r\uparrow R_*}\sqrt{1-r/R_*}\ z_n(r) F'(z_n(r))
       =\frac{F(z_n(R_*))-1}
              {\sqrt{2\alpha(1-\alpha)}\,(\beta_*+2\pi i n)} .
 \tag{26}
$$
For completeness, by the critical likelihood ratio, a binomial
local limit estimate at bounded distance from its mean and a
geometric tail,
$$
 \sqrt k R_*^k q_k=
 \frac{e^{\beta_*\{\alpha k\}}}
      {(e^{\beta_*}-1)\sqrt{2\pi\alpha(1-\alpha)}}+o(1).
$$
Indeed for $B_k=\lfloor\alpha k\rfloor+j$, $j\ge1$, the
factor is $e^{\beta_*(\{\alpha k\}-j)}$, and the scaled
binomial masses are uniformly bounded. Stirling's formula
suffices for each fixed $j$. By uniform distribution, the
Cesàro mean of this expression times $e^{2\pi i n\alpha k}$
is $1/(\sqrt{2\pi\alpha(1-\alpha)}(\beta_*+2\pi i n))$.
Partial summation with $u^k/\sqrt k$ as $u\uparrow1$ multiplies
the mean by $\sqrt\pi$ after scaling by $\sqrt{1-u}$, by the
integral comparison for the sum. Differentiate (7). The term
from differentiating $1-z$ is bounded and the logarithmic
derivative of the exponential contributes (26).

Now take $r=R(p)$, so the unscaled derivative in (26) is
$\mathbb E_p[\tau_0 e^{(\beta+2\pi i n)H}]$ by (6).
Wald's identity gives
$\mathbb E_p\tau_0=\mathbb E_p H/(\alpha-p)$, and
$1-R(p)/R_*\sim(\alpha-p)^2/(2\alpha(1-\alpha))$ by (1).
Hence the moments of $D_p^\circ$ against
$e^{(\beta+2\pi i n)x}$ tend to $L_n(\alpha)$.
Trigonometric polynomials are dense on $[0,\alpha]$, an arc of
length below one in these coordinates, and the exponential
weight tends uniformly to a positive function. This proves (25).

**Uniform version.** For any continuous $g$ on $[0,\alpha]$,
$$
 \sup_{h\ge0}
 \left|\frac{\mathbb E_p[\tau_h g(O_h)]}{\mathbb E_p\tau_h}
                  -\int g\,dM_\alpha\right|
                 \longrightarrow0\qquad(p\uparrow\alpha).        \tag{27}
$$
To see this use the successive strict ladder steps. Writing the
total time to cross $h$ as the sum of their durations, each
summand biases just the indicated next step. Eligibility of
this step depends only on the sum of the preceding heights
being at most $h$. By independence, the ratio in (27) is a
mixture over residual levels $b\in[0,h]$ of the overshoot
test when the first step has law $D_p^\circ$ and all subsequent
steps have law $D_p$.

With law $M_p$ for that first step, the overshoot has law
$M_p$ at every $b$. Indeed $M_p*U_p$ on $[0,\infty)$ has
constant density $1/\mathbb E_p H$, since
$\int_{[0,t]}\Pr_p(H>t-y)U_p(dy)=1$ by strict crossing.
For a residual threshold $x\ge0$, split according as the
first step exceeds $b+x$ or the last renewal before the
crossing is at $y\in[0,b]$. The resulting tail is
$$
 \frac1{\mathbb E_p H}\left[
       \int_{b+x}^\infty\Pr_p(H>t)\,dt+
       \int_0^b\Pr_p(H>b+x-y)\,dy\right]=M_p((x,\infty)).
$$

It remains to replace $D_p^\circ$ by $M_p$. Their distribution
functions differ uniformly by $o(1)$ by (25), continuity of
$M_\alpha$ and $M_p\Rightarrow M_\alpha$. For a Lipschitz test
$g$, the expected overshoot test as a function of a prescribed
first height $s\in[0,\alpha]$ has bounded variation uniformly
in $p,b$. Indeed for each fixed future renewal path it is
$g(s-b)$ for $s>b$, and otherwise evaluates $g$ at the
overshoot on that path over $b-s$. Between renewal points it
has variation at most the Lipschitz constant times length.
Its jumps are bounded by $2\|g\|_\infty$ and their expected
number is bounded by the uniform renewal bound on intervals of
length $\alpha$, plus one. Integration against the difference
of the distribution functions costs $o(1)$ uniformly, also
with one-sided endpoint choices. Uniform approximation proves
(27) for continuous $g$.

## 7. Completion of Theorem 2

Assume a regular witness exists and (17) holds. For each
$n\in\mathbb Z$ we prove singularity at $z_n(R_0)$. We may
work throughout with nonnegative masses of the pieces of §4.
Write $K$ for the total date including the prefix.

### 7.1. The circle at $R_*$

Suppose $p_0=\alpha$, take $r=R(p)$ with $p\uparrow\alpha$,
and consider the ratio
$$
   \frac{z_n(r)F_P'(z_n(r))}{r F_P'(r)} .
$$
The denominator tends to infinity by any one live ball,
(6) and $\mathbb E_p\tau_h\ge\mathbb E_p\tau_0$.
On a live piece the numerator contribution is exactly
$$
 w_l(p)\left(L_l\,\mathbb E_p e^{(\beta+2\pi i n)O_{h_l}}+
             \mathbb E_p[\tau_{h_l}e^{(\beta+2\pi i n)O_{h_l}}]
       \right),                                                  \tag{28}
$$
using the notation (20) also for the finite family of regular
balls. The denominator uses $n=0$. The second expectations
divided by $\mathbb E_p\tau_{h_l}$ tend uniformly to $L_n(\alpha)$
by (27) and uniform convergence of the tests. By (22) the
first expectations have the same limit uniformly for large
heights and $p$ close to $\alpha$. More precisely, the
limiting supremum of their errors on $h_l\ge B$ tends to zero
as $B\to\infty$.

For bounded heights the first parts have bounded total size.
For each point with $R_*^{d_\xi}<2$, the weights times lengths
at bounded height are dominated by a summable geometric sequence
with a linear factor, by (20). For the other points the heights
tend to infinity. This argument also bounds all direct
prescribed crossings in the derivative, apart from finitely
many elementary terms. The total mass for comparison, obtained
from (28) with both exponentials replaced by one, is at most
the denominator since $\beta>0$. Thus the ratio tends to
$L_n(\alpha)/L_0(\alpha)\ne0$. Each indicated derivative
is unbounded on its radius.

### 7.2. A smaller radius, even without divergence at the endpoint

Now $p_0<\alpha$. At the positive radius the series itself,
and even any fixed number of its derivatives, could have
finite limits on the information used so far. We avoid a
Tauberian assumption. For integral $m\ge1$ and $1<r<R_0$
define
$$
 A_m(n,r)=\sum_{k\ge1}\binom{k}m b_k(P) z_n(r)^k
              =z_n(r)^m F_P^{(m)}(z_n(r))/m! .                  \tag{29}
$$
There are $m\to\infty$, $r\uparrow R_0$ with
$A_m(0,r)^{1/m}\to\infty$. Otherwise the nonnegative
coefficients and the Taylor expansion of $(1+\delta)^k$
would give convergence at $R_0(1+\delta)$ for some $\delta>0$.
In detail, if some order has infinite sum at $R_0$, so do all
larger orders. Otherwise let $r$ increase to $R_0$ in each
fixed order and apply the Taylor argument to their suprema.

Along any such sequence we have
$$
           \frac{A_m(n,r)}{A_m(0,r)}
                    \longrightarrow\frac{L_n(p_0)}{L_0(p_0)}
                    \ne0 .                                      \tag{30}
$$
A bound $O(C^m)$ with any fixed $C$ will be negligible. For
fixed $B>2$, discard direct prescribed crossings and live
pieces with $h\le B$ at that cost. These contributions are
analytic in a disk of strictly larger radius. For a point
with $R_0^{d_\xi}<2$ choose $r'$ strictly between $R_0$
and $\min(2^{1/d_\xi},R_*)$. Use the geometric sum at $r'$
for the bounded heights, including the free tails by (6).
At the other points only finitely many such pieces occur
by (17), and any fixed free continuation has finite generating
function up to $R_*$. The binomial bound follows by expanding
$(1+\delta)^k$ with $R_0(1+\delta)$ in this larger disk.

Write $r=R(p)$. In each remaining piece first stop $Z$ at its
first crossing of $h-B$ under $\Pr_p$, after $i$ tail bits.
The date so far is $s=L+i$. The residual height is some
$b\in[B-\alpha,B]$. Conditional on this prefix of the walk,
the continuation has its original law. By (6) its contribution
inside the expectation, apart from the factor (20), is
$$
             \mathbb E_p\left[\binom{s+\tau_b}m
                       e^{(\beta+2\pi i n)O_b}\right].           \tag{31}
$$
There is no extra phase from the earlier stopping time.
The phase depends on the fractional part of $\alpha K$,
which is precisely the final overshoot. Uniformly for
$p\le p_0$ and $b\le B$, $\tau_b$ has an exponential moment
bounded by a constant depending on $p_0,B$, by the strictly
positive drift of $Z$ and the binomial tail bound.

Fix $D>2$. Histories with $s<Dm$ contribute at most
$O_{B,D}(C_{B,D}^m)$. Indeed $L<Dm$, the weights (20) for
these pieces sum to at most $2^{Dm}$ by the disjoint parameter
partition, and
$\binom{s+\tau_b}m\le\delta^{-m}(1+\delta)^{Dm+\tau_b}$
for sufficiently small fixed $\delta>0$. On $s\ge Dm$,
$$
  1\le \frac{\binom{s+j}m}{\binom sm}
             \le (1+1/(D-1))^j\qquad(j\ge0).
$$
Thus for fixed $B$ we can replace (31) by
$\binom sm\,\mathbb E_p e^{(\beta+2\pi i n)O_b}$, with error
per unit $\binom sm$ tending uniformly to zero as $D\to\infty$.
The sum of the weights times $\binom sm$ here is at most
$A_m(0,r)$ by positivity. Next (22) replaces the remaining
expectation by $L_n(p_0)$ to any desired accuracy by choosing
$B$ large and $r$ close enough to $R_0$. Apply both replacements
also at $n=0$. Formally, choose $B$ first for the renewal error,
then $D$ for this $B$, then pass to the stated sequence. The
common nonnegative factor in the two replacements gives (30).

If $F_P$ were analytic at $z_n(R_0)$, Cauchy's estimate in
a fixed neighborhood would bound (29) by $O(C^m)$ along
the same sequence. This is impossible. Density of the phases
and the relation to $S_P$ finish the proof.

## 8. Periodic critical orbits above the threshold

There is a stronger alternative to (30) when the active points
which set a smaller radius have eventually periodic orbits.
Assume $p_0<\alpha$. For every active $\xi$ with
$f_\xi(p_0)=(\ln 2)/d_\xi$ suppose $T^j c_\xi$ is eventually
periodic. Then for some $C_P,c>0$ one has
$$
       R_0^k b_k(P)=C_P W_{p_0}(\{\alpha k\})+O(e^{-ck}).         \tag{32}
$$
Equations (4)–(5) hold with the corresponding replacements.
All other pieces have finite mass at a slightly larger radius
by (20) and the strict inequalities for the finitely many
other critical points.

Indeed $J_n(c_\xi)=\theta_\xi n+O(1)$ with rational
$\theta_\xi>\alpha$. The last block of $r$ bits in (19)
is prescribed by
$$
           T^{w+dl}c_\xi+3^{J_{w+dl}(c_\xi)}a_0\bmod 2^r .
$$
Split $l$ into a finite number of progressions such that in
each one, after a finite beginning, the first summand is
fixed and the added odd count per period is a multiple of
the order of 3 modulo $2^r$. This is possible by taking a
multiple of the eventual period and of that order. Thus
$L_l,J_l$ on the progression are as in (9), with
$A/D=\theta_\xi$. The defining equation at $p_0$ makes
(20) a constant $w$ on that progression, since the mass is
$2^{-l-1}$ before reindexing. Apply §3 on each progression.
In particular $C_P$ is the finite sum of their positive
$w/(A-Dp_0)$, independent of the split chosen.

All statements concern densities of finite first coefficient
crossings. They leave open both a nontrivial positive cycle
and escape from a positive integer.
