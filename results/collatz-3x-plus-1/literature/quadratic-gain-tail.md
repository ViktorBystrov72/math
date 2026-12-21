# Quantitative high targets and a positive-integer observation of the quadratic Syracuse moment

21 December 2026 · Research manuscript

The reverse history of a high Collatz target remembers the tilted
Syracuse law up to a sharp number of ternary digits. We prove a
Gaussian transition in total variation, a relative estimate on every
shorter residue class in a fixed linear range, and a power bound for
ambiguity of the reverse history. For distinct positive integers
reached from smaller starts we use the common last steps to read a
measure on **individual positive starts**. Its limiting mass at a
start is positive exactly for escape. The result does not prove
that this measure vanishes.

## 1. Statements

Write $T(2x)=x,\ T(2x+1)=3x+2$. Each odd step uses $3x+1$ and
the forced halving of the ordinary positive map. On positive odd
integers $Sx=\operatorname{oddpart}(3x+1)$, and
$$
       S^m x=T^{D_m(x)}x,\qquad
       D_m(x)=\sum_{i=0}^{m-1}v_2(3S^i x+1).
$$
Insertion of each omitted doubled state recovers the ordinary orbit.
Halvings between odd states stay at least as high as the next odd
state. Every repeated state forces a bounded periodic future, and
an unbounded positive orbit therefore leaves every finite set.
Thus the three maps give the same escape question and cycles
correspond, with $1,4,2$ giving the single odd state $1$.

Use the notation
$$
 \begin{gathered}
 \gamma=\log_2 3,\quad \ell=\gamma-1,\quad p=3/4,\quad
 \mu=p\gamma-1,\quad \sigma=\gamma\sqrt{p(1-p)},\\
 d_*=\gamma-4/3,\qquad \tau=1/32.
 \end{gathered}
$$
The symbol $\Phi$ denotes the standard normal distribution function.
Let $\Pr_*$ give probability $p$ to a one and $1-p$ to a zero,
independently. Successive positive gaps to ones have probabilities
$3\cdot4^{-g}$ for $g=1,2,\ldots$. Write $P_m$ for $m$ independent
such gaps and set
$$
       L_i=\sum_{j=1}^i g_j,\qquad S_m^*=\gamma m-L_m,\qquad
       Y_m=\sum_{i=1}^m3^{i-1}2^{-L_i}\pmod{3^m},\qquad
       \mu_m=\mathcal L_{P_m}(Y_m).                               \tag{1}
$$
Thus $\mu_m$ has geometric **tail ratio** $1/4$. For a residue
or integer $z$ let $U_m(z)$ be its least positive odd representative
modulo $3^m$, including $U_0=1$.

On the ternary integers $\mathbb Z_3$ use additive Haar probability
$\pi$. The reverse steps are $z\mapsto2z$ for a zero, and
$z\mapsto(2z-1)/3$ for a one, the latter legal only at $2\bmod3$.
A legal word of $n$ bits with $j$ ones has gain $3^j2^{-n}$.
Let $G(z)$ be the supremum of legal gains, including one, and
$G_h$ the maximum through $h$ steps. Put $D=2^b$, $b\ge1$.
The distance in total variation of probabilities is the supremum
over events, equal to half the sum of absolute differences on a
countable set.

**Theorem 1 (gain and visible digits).** For a positive constant
$\kappa$ and uniformly in the deadline $h\ge0$,
$$
 \begin{aligned}
  D^2\pi(G>D)&=\kappa+O(b^{-\tau}),\\
  D^2\pi(G_h>D)&=
      \kappa\,\Phi\!\left(\frac{h-b/\mu}{\sigma\sqrt b/\mu^{3/2}}\right)
                                                    +O(b^{-\tau}).
 \end{aligned}                                                     \tag{2}
$$
For $Z$ sampled from $\pi$ conditional on $G>D$, uniformly for
every $m\ge1$,
$$
 \begin{aligned}
 d_{\rm TV}(\mathcal L(Z\bmod3^m),\mu_m)
      &=P_m(S_m^*>b)+O(b^{-\tau/2})\\
      &=\Phi\!\left(\frac{d_*m-b}{(2/3)\sqrt m}\right)
                                       +O(b^{-\tau/2}).           \tag{3}
 \end{aligned}
$$
There is an absolute $c>0$ such that for all $m\le cb$, on
**each** class $a\bmod3^m$,
$$
             \Pr(Z\equiv a\bmod3^m)=
                             (1+O(b^{-\tau}))\,\mu_m(a).           \tag{4}
$$
At zero masses this means equality to zero. Also for $1\le A<D$
the conditional probability that two legal words of gain $>D$
differ when stopped at their first strict crossing of $A$ is
$O((A/D)^c)$.

For the integer result put $k=\lfloor\log_2 M\rfloor$,
$X=MD$, $J=\lfloor2k/5\rfloor$ and
$$
 \mathcal H_{M,D}=[X,2X)\cap
     \{T^i v:1\le v\le M,\ v\text{ integral},\ i\ge0\}.
$$
Count distinct targets. We allow either all times as written or
the restriction $0\le i\le J$. For $h\ge0$ let
$\mathcal H_{M,D}(h)$ further restrict arrivals to $i\le h$.
Let $a_0=H_2(1/\gamma)=0.94995552\ldots$, where $H_2$ denotes
binary entropy in bits. One may instead take $a_0=0.9374496$
using [Weighted minima, (8)](weighted-floor-compression.md),
with its additional inputs. In either case assume
$$
             M,D\longrightarrow\infty,\qquad
      1<D\le M^\delta,\qquad 0<\delta<\frac{1-a_0}{1+a_0}.       \tag{5}
$$
Constants for integer results can depend on $\delta$.

**Theorem 2 (positive targets).** Under (5), uniformly in $h$,
$$
 \begin{aligned}
   |\mathcal H_{M,D}|&=\frac M{2D}\{\kappa+O(b^{-\tau})\},\\
   |\mathcal H_{M,D}(h)|&=\frac M{2D}
          \left\{\kappa\,\Phi\!\left(
               \frac{h-b/\mu}{\sigma\sqrt b/\mu^{3/2}}\right)
                    +O(b^{-\tau})\right\}.                        \tag{6}
 \end{aligned}
$$
For a uniform $Y$ on $\mathcal H_{M,D}$, equations (3)–(4)
hold with $Y$ in place of $Z$, reducing $c$ if needed.
These results also hold when sampling only odd targets, with
the counts in (6) then halved.

Read every permitted arrival backwards from $Y$ to its start.
If they all extend to the $m$th one and agree through that one,
write $W_m(Y)$ for the common $m$ gaps. Otherwise put
$W_m(Y)=\partial$. For some $\epsilon,c'>0$ and every
$1\le m\le\epsilon b$, uniformly for sets of gap words $\mathcal A$,
$$
      \Pr(W_m(Y)\in\mathcal A)
            =(1+O(b^{-\tau}))P_m(\mathcal A)+O(e^{-c'b}),\qquad
      \Pr(W_m(Y)=\partial)\ll e^{-c'b}.                            \tag{7}
$$
The first error multiplies the actual probability of the event.
We give in §6 a joint version concerning the **other** end of
the trip, the first steps of the least source.

### 1.1. Reading the quadratic moment

Sample odd $Y$ as in Theorem 2. On $W_m(Y)\ne\partial$ start
at $U_m(Y)$ and follow the common reverse word through the
$m$th one, now on positive integers. Write $\widehat x_m(Y)$
for the result. Otherwise use $\partial$. Let
$$
 w_m(x)=\frac{3^m2^{-D_m(x)}}{S^m x},\qquad
 R_m=3^m\sum_{a\bmod3^m}\frac{\mu_m(a)}{U_m(a)^2}.                 \tag{8}
$$
The factor is $3^m$, as in
[Weaver, 176 v1, §5.1](https://rstation.ai/problems/collatz/papers/176/v1).
The normalization $(1-q)^{-m}$ used for the cylinder maximum
in [354 v1](https://rstation.ai/problems/collatz/papers/354/v1)
equals $(4/3)^m$ at $q=1/4$ and $2^m$ at $q=1/2$.

**Theorem 3 (individual starts).** For some $c,c_1>0$ and
$1\le m\le cb$ we have
$$
 \begin{aligned}
 \mathbb E\frac{3^m}{U_m(Y)^2}
    &=(1+O(b^{-\tau}))R_m,\\
 \mathbb E\!\left[\frac{3^m}{U_m(Y)^2}
                    \mathbf1_{\{\widehat x_m(Y)\in B\}}\right]
    &=(1+O(b^{-\tau}))
          \sum_{\substack{x\in B\\ S^m x<2\cdot3^m}}w_m(x)^2
                                     +O(e^{-c_1 b})               \tag{9}
 \end{aligned}
$$
uniformly in subsets $B$ of the positive odd integers. When
$m\to\infty$ in this range the second line, as a finite measure
on individual starts, converges in total variation to
$$
        \sum_{x\ {\rm odd,\ escaping}}
                     \left(\lim_{j\to\infty} w_j(x)\right)^2\delta_x .
                                                                    \tag{10}
$$
For every fixed escaping odd $v$ and all sufficiently large
$m$, setting $z_m=S^m v$,
the odd targets with $\widehat x_m(Y)=v$ have proportion
$$
          (1+O_v(b^{-\tau}))\frac{z_m^2}{3^m}\,w_m(v)^2 .         \tag{11}
$$
They have the form $z_m+3^m r$ for nonnegative even $r$.
**Every** permitted arrival passes through $v+2^{D_m(v)}r$
and then follows the translated $m$ odd steps from $v$.
In particular the ratio of their proportion to $3^{-m}$
tends to infinity. The last implication uses escape. We treat
cycles separately in §7.

### 1.2. Earlier results and the differences here

[Post 94, attachment revision 2](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2),
abbreviated HT, already gives the limits in (2), the shell
asymptotic for some positive range in (5), the time window,
exponential tightness of the length spread, and the common
reverse word up to a gain $A$ with $D/A\to\infty$ in total
variation. Its §9 implies the limiting law of any fixed number
of trits. See also [146 v1, §§3–6](https://rstation.ai/problems/collatz/papers/146/v1)
on stopped supports and [249 v1, (3)–(4)](https://rstation.ai/problems/collatz/papers/249/v1).
The scalar limits and the fixed-digit conclusion are prior
results. The arguments here give rates, a new representation of
the constant, a moving trit threshold with matching upper and
lower bounds, and relative accuracy on rare classes. Equations
(9)–(11) concern finite sets of reached integers with every
arrival retained. The escape criterion for $R_m$ itself is
already 176, Theorem 3, (23).

Selection by slope and inheritance along prefixes occur for
positive integer targets in [Largest slopes](../peaks.md).
See also [Comparing paths](../contacts.md) for the comparison
with minimizing the source. We use this ordering under Haar
measure with a tilted word. Our main probabilistic input is the
one-sided form of Theorem 1 of
[Exponential convergence](exponential-renewal.md), abbreviated ER.
The estimate needed is stated explicitly in §2.2. We use
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24)
for the rate in the scalar renewal. The proofs are written
arguments without machine formalization.

## 2. A maximizing word and its first loss

### 2.1. Chronological bits

For a bit word $w$ write the bits in **forward** order as
$B_0,\ldots,B_{n-1}$. Let $J_i=\sum_{r<i}B_r$,
$U_i^*=\gamma J_i-i$, and put
$$
 g(w)=2^{U_n^*},\qquad
 V(w)=\frac13\sum_{\substack{0\le i<n\\B_i=1}}2^{-U_i^*},
 \qquad F_w(x)=g(w)(x+V(w)).
                                                                    \tag{12}
$$
Thus $F_w$ performs the indicated affine branches with no parity
test. On a positive integer with the indicated parities it
equals $T^n$. On $\mathbb Z_3$ it maps Haar probability to
conditional Haar probability on the legal output class modulo
$3^{J_n}$. Indeed $g(w)V(w)=\sum_{i:B_i=1}3^{J_n-J_{i+1}}2^{i-n}$
is a dyadic rational, and the linear coefficient generates
$3^{J_n}\mathbb Z_3$. The residue of the output is (1) for
the reverse gaps, ignoring any zeros left after the last
reverse one. Successive inverse steps recover the input.
In particular
$$
       \pi\{w\text{ legal at }z\}
            =3^{-J_n}=\Pr_*(w)/g(w)^2 .                          \tag{13}
$$
All gains and offsets used for comparison are ordinary real
rationals, even when the input is ternary.

At a ternary target choose the largest gain, breaking ties by
the largest $V$. There is a unique such word almost surely.
In fact words of gain at least one at length $n$ have total
Haar mass at most the fair binomial probability of at least
$n/\gamma$ ones, since $3^{-J_n}\le2^{-n}$ on that range.
These probabilities are summable. Equality of gains fixes $n$
and $J_n$. For fixed counts $3^{J_n}V$ is an integer whose
binary valuation gives the position of the first one when
there is one. Subtract that summand and repeat. This proves
uniqueness also for words with leading zeros.

Independently choose $x\sim\pi$ and an infinite stream of
$\Pr_*$ bits, and put $Z_n=F_{w[0:n]}(x)$. Use $\mathbb P_*$ and
$\mathbb E_*$ for this product experiment. Let $E_n$ mean that
the native word through time $n$ wins at $Z_n$, including
$E_0=\{G(x)=1\}$. All required maxima exist simultaneously
almost surely by (13). The events decrease with $n$. Any
better word to a prefix output remains better on appending
the remaining steps, by the affine composition rule, including
the tie comparison. Write $E_\infty=\bigcap_n E_n$.

### 2.2. A summable bound with exponential weight

We prove
$$
             \mathbb P_*(E_{n-1}\setminus E_n)
                                    \ll e^{-c_0 n}\qquad(n\ge1) . \tag{14}
$$
Here and in the proof $c_0>0$ may decrease. Our input ER (2)
is as follows. For a forward word beginning with a one,
write it in letters consisting of a one and the zeros before
the next one or the end. Under independent letters with law
$3\cdot4^{-g}$ the probability that some word of the same
number $r$ of letters has

* the same legal output class modulo $3^r$,
* a different last letter, and
* total bit length at most the original length plus $\epsilon r$

is $O(e^{-c_0 r})$, for some fixed $\epsilon>0$. This is the
one-sided assertion at tail ratio $1/4<1-1/\gamma$.
For fixed $n$, a word starting with a one, written with its
possibly incomplete final zero run, has exactly the product of
these letter probabilities. Summing over its possible letter
counts and dropping the total constraint in an upper bound
requires no conditional version of ER.

Take $n\ge2$ and a first loss at $n$. Every proper nonempty
native prefix has positive log gain, since it beat the empty
word and a nonempty word cannot have gain one. Thus the first
bit is one. Outside probability $O(e^{-c_0 n})$ we have
$U_n^*\ge\mu n/2$ by a binomial bound. Choose a better word
with as few ones as possible and remove any leading zeros,
which can only improve the gain. The native and competing
numbers $i,r$ of ones are both $\gg n$, since log gain is
at most $\ell$ times the number of ones. Their last bits
must differ. Otherwise stripping that bit would give a better
word at $Z_{n-1}$ by invertibility on the legal class. In
particular their last letters differ.

If $r\le i$, the competitor beats or matches the gain of the
last $r$ native letters, since the omitted native prefix has
gain at least one. It has the same output residue through
$r$ trits. Apply the quoted estimate to these $r$ letters,
summing over at most $n^2$ choices of $i,r$ and using product
measure on the other letters. This part is exponentially small.

If $r>i$, let $v$ be the last $i$ competing letters and $w$
the entire native word. Write $e=|v|-n$ in **bits**.
Again the estimate applies when $e\le\epsilon i$, now just
summing over $i$. For $e>\epsilon i$, every suffix of $v$
starting with a one has gain at most $g(w)$ by minimality of
$r$. Each summand in $V(v)$ is the gain of such a suffix
divided by $3g(v)$. Hence
$$
       V(v)\le i2^e/3,\qquad V(w)\le i/3,\qquad
       F_v^{-1}(Z_n)=2^e x+c_v,\quad c_v=2^e V(w)-V(v).
$$
The common output class makes $c_v$ ternarily integral.
Its denominator divides $3^i$, so it is an ordinary integer.
For fixed native bits and $e$, there are $O(i2^e)$ possible
values. For each, $2^e x+c_v$ is Haar before imposing any
winning conditions. The remaining competing prefix must reach
it with gain at least $2^e$, necessarily strictly greater
since $e>0$. For every $u\ge1$,
$$
                        \pi(G>u)\le u^{-2},                     \tag{15}
$$
by summing (13) over the prefix-free reverse words first
crossing $u$. Thus the conditional upper bound for this case,
given the bits only, is $\sum_{e>\epsilon i}O(i2^{-e})$.
This proves (14).

### 2.3. The exact expansion

Define $f(v)=4^{-v}\mathbf1_{\{v>0\}}$ and
$F(b)=4^b\pi(G>2^b)$ for all real $b$. Then $F(b)=4^b$ for
$b<0$, and $F(b)\le1$ everywhere. With $n^\circ$ and $i^\circ$
the bit length and odd count of the chosen word, (13) gives
$$
   F(b)=\sum_{n\ge0}\mathbb E_*
                  [\mathbf1_{E_n}f(U_n^*-b)].                   \tag{16}
$$
A test on the maximizing word, its input or output can be
inserted on both sides. In particular the $n$th term selects
$n^\circ=n$. This identity counts the winner once. Replacing
the indicator by the number of competing words would change
the measure.

Write $K(b)=\sum_{n\ge0}\mathbb E_* f(U_n^*-b)$.
This is bounded on the whole real line. Indeed the expected
number of visits to any unit interval is bounded. After first
entry a visit $j$ steps later requires displacement at most
one, exponentially unlikely in $j$ by positive drift. Sum
over the intervals with the geometric weights of $f$.
By (14) and independence of bits after a first loss,
$$
 \sum_{n\ge L}\mathbb E_*
             [(\mathbf1_{E_L}-\mathbf1_{E_n})f(U_n^*-b)]
                    \ll e^{-c_0 L}\qquad(L\ge0).                \tag{17}
$$
In fact at a first loss at $j>L$ the sum over $n\ge j$,
conditionally on the input and the first $j$ bits, is
$K(b-U_j^*)$. Formula (17) also bounds a sum in which the
earlier index can vary with the whole word, as long as it is
between $L$ and $n$, by monotonicity.

For positivity in (2) we recall a proof of the lower order
$F(b)\gg1$ from HT §2, to make explicit what is required of
the stopped words. Stop reverse tilted bits at the first gain
$>D$, with stopping time $R$ finite almost surely. Their gain
process $g_i$ satisfies $\mathbb E_*(g_{i+1}\mid g_i)=5g_i/4$.
Telescoping up to $R\wedge n$ gives
$\mathbb E_*\sum_{i<R}g_i\le6D$ on passing to the limit,
since $g_{R\wedge n}\le3D/2$. For the stopped word in forward
notation $g(w)V(w)=\frac12\sum_{i<R:\,\text{next reverse bit }1}g_i$.
So words with $V(w)\le K_1$ have tilted probability bounded
below for a fixed large $K_1$. Let $X_1$ count these words
legal at a Haar root. By (13), $\int X_1\,d\pi\gg D^{-2}$.

For two intersecting words order them by odd counts $j\le j'$.
The second word through its $j$th reverse one has bit length
that of the first plus $e\ge0$, since the gain overshoot
factor is below two and the prefix has not crossed if $j'>j$.
Its $V$ is at most $(3/2)2^e K_1$, by positivity of the
partial sums for $gV$. For each $e$ such prefixes have $V$
in one class modulo the ordinary integers, since their
output residues agree, their gains are equal and their
denominators divide $3^j$. They are distinct by §2.1. This
gives $O_{K_1}(2^e)$ choices. Their individual tilted weights
are $4^{-e}$ times that of the first word, and the extensions
through the stopping time do not increase the total weight.
Intersection mass is bounded by $D^{-2}$ times the tilted
weight of the second full word. Sum over $e$, first words and
both orders. Thus $\int X_1^2\,d\pi\ll D^{-2}$, proving the
lower order by Cauchy–Schwarz.

## 3. The scalar kernel and the common reverse segment

### 3.1. A uniform deadline

For $K_h$ defined as $K$ with $n\le h$, we have, uniformly
in real $h$ and also at $h=+\infty$,
$$
 K_h(b)=\frac{1}{\mu\ln4}\,
    \Phi\!\left(\frac{h-b/\mu}{\sigma\sqrt b/\mu^{3/2}}\right)
                                          +O(b^{-\tau}).          \tag{18}
$$
Here $b\to\infty$. Extend the sum by zero for $h<0$.
We detail the lattice averaging since a single time would
retain a phase.

Set $n_0=b/\mu$. Restrict to
$|n-n_0|\le\sqrt b\ln b$, $0<u=\gamma j-n-b\le(\ln b)^2$.
The omitted terms cost every inverse power by boundedness of
$K$ for large $u$, and by binomial tails in the other ranges.
For $n>C b$ with sufficiently large $C$ the latter bounds
are exponentially small in $n$. By Stirling's formula,
uniformly in the retained range,
$$
 \begin{aligned}
  \Pr_*(J_n=j)&=w_n\{1+O(b^{-1/2}\ln^4 b)\},\\
  w_n&=\frac{\gamma}{\sigma\sqrt{2\pi_{\rm c} n_0}}
    \exp\!\left(-\frac{\mu^2(n-n_0)^2}{2\sigma^2 n_0}\right),
 \end{aligned}
$$
where $\pi_{\rm c}$ is the circle constant. Indeed
$\gamma(j-pn)=u-\mu(n-n_0)$, and the cubic term in the
logarithmic binomial expansion and changes in the Gaussian
center and denominator are within the stated error.
The sum of the weights is bounded. Extending in $j$ leaves
the bounded variation periodic function
$$
 \sum_{j>x}4^{-\gamma(j-x)},\qquad x=(n+b)/\gamma,
$$
of mean $1/(\gamma\ln4)$. Its value at the jump is prescribed
by strict crossing.

Lagarias's bound quoted in §1.2 gives
$\|r/\gamma\|_{\mathbb R/\mathbb Z}\gg r^{-13.3}$ for every
positive integer $r$. The geometric sum and the Erdős–Turán
inequality at cutoff $\lfloor m^{1/14.3}\rfloor$ yield interval
discrepancy $O(m^{-1/14.3})$ on any $m$ consecutive phases:
the frequency sum is at most $C m^{-1}\sum_{r\le m^{1/14.3}}r^{12.3}$.
This also bounds the error for the average of the displayed
function by bounded variation. The total variation of $w_n$
plus its maximum is $O(b^{-1/2})$. Partial summation on the
central interval, cut anywhere by $h$, therefore permits
replacement by the mean with cost $O(b^{-\tau})$, since
$1/32<1/28.6$. The remaining Gaussian sum differs from its
integral by $O(b^{-1/2})$ by the same variation bound. The
full integral is $\gamma/\mu$. This proves (18).

In (16) take the terms through $h$ and put
$L=\lceil C\ln b\rceil$. For large $b$ no $n<L$ contributes.
Replace $E_n$ by $E_L$ at cost $O(b^{-1})$ by (17), taking
$C$ large. What remains is
$\mathbb E_*[\mathbf1_{E_L}K_{h-L}(b-U_L^*)]$.
Uniformly for the first $L$ bits the changes of center and
scale in (18) cost $O((\ln b)/\sqrt b)$ in the distribution
function, since both the normal density and its product with
the argument are bounded. By (14) we obtain
$$
 D^2\pi(G>D,\ n^\circ\le h)
     =\kappa\,\Phi\!\left(
           \frac{h-b/\mu}{\sigma\sqrt b/\mu^{3/2}}\right)
                  +O(b^{-\tau}),\qquad
           \kappa=\frac{\mathbb P_*(E_\infty)}{\mu\ln4}>0.        \tag{19}
$$
Positivity follows from the lower bound of §2.3 at infinite
deadline. In particular conditioning on $E_\infty$ below is
well-defined.

**Optional rate with another input.** More generally if
$\|r/\gamma\|\gg r^{-\lambda}$ with $\lambda>1$, the proof
allows every fixed $0<\tau<1/(2(\lambda+1))$ throughout, with
$\tau/2$ in (3). In particular
[Explicit all-height bounds, Theorem 1.6](https://doi.org/10.5281/zenodo.24706337)
states
$|k\ln2-m\ln3|\ge\ln(4/3)m^{-4.054323765}$ for every integer
$k$ and $m\ge1$. See also
[259 v1, (1)](https://rstation.ai/problems/collatz/papers/259/v1)
and [401 v1, Theorem 3](https://rstation.ai/problems/collatz/papers/401/v1).
Take $k=r$ and $m$ the nearest integer to $r/\gamma$ to obtain
the required inequality. With this additional input one can use
$\tau=1/16$ and hence $1/32$ in (3). The stated $\tau=1/32$ in
§1 uses only the classical bound. We have checked the statement
of the stronger input without reproducing its certificates.

### 3.2. Multiplicity with a power saving

For $1\le A<D$, let $X_A$ count distinct reverse words first
crossing $A$ that can be extended legally to some gain $>D$,
allowing the extension to be empty. We claim
$$
                D^2\int(X_A-1)_+\,d\pi\ll(A/D)^{c_2}.            \tag{20}
$$
Write $a=\log_2 A$. A prefix $w$ with gain $g_w$ has conditional
Haar endpoint. Thus, writing $p_w$ for its tilted probability,
$$
 D^2\int X_A\,d\pi=\sum_{w}p_w F(b-\log_2 g_w).
$$
The sum of the $p_w$ is one by positive drift, so this is at
most one. To bound the excess use (16) at each of the arguments
in this last sum. In forward order we have appended the fixed
segment corresponding to $w$ after a winning input segment of
length $k'$. For each full word of length $n$ with $U_n^*>b$,
the reverse first crossing determines just one split $n=k'+|w|$.
Consequently the displayed expression is exactly (16) with
$E_{k'}$ instead of $E_n$. This uses only the product law of
the full bits. The test of the first crossing of $A$ on the
reverse side sees just the appended bits. Since
$\log_2 g_w\le a+\ell$, we have $k'>(b-a-\ell)/\ell$.
Apply (17) with a common integer lower bound for $k'$ and
use $\{X_A>0\}=\{G>D\}$. This proves (20), absorbing bounded
$b-a$ in the constant. In particular a cancellation of scalar
oscillations gives a power in $D/A$, without requiring a power
in $D$ for the scalar error in (2).

For completeness the spread in HT (20) at infinite deadline
also follows. For $s\ge1$ take $A=D2^{-\eta s}$ with $\eta>0$
sufficiently small when $A\ge1$. Except on Haar mass
$O(D^{-2}e^{-c_3s})$ all words of gain $>D$ have the same
prefix through that crossing. A continuation of length at
least $s$ still above $D$ has relative gain $>2/3$, so by
the fair binomial bound in §2.1 its Haar cost at the new
root is $O(e^{-c_4s})$. Sum over first crossings, of total
Haar mass at most $A^{-2}$. Choose $2\eta\ln2<c_4$. If
$A<1$, use the empty prefix and $D^2<2^{2\eta s}$.
We have shown
$$
 \pi\{\operatorname{diam}\{n:\text{a legal gain }>D
                 \text{ occurs at time }n\}\ge s\}
                          \ll D^{-2}e^{-c_5s},                   \tag{21}
$$
using diameter zero on an empty set. If $G_h>D$ and
$n^\circ>h$, either this spread exceeds $C\ln b$ or
$h<n^\circ\le h+C\ln b$. Apply (19) twice and (21) to obtain
(2).

## 4. Fixed numbers of reverse ones

For the maximizing word take its first $m$ reverse gaps when
$i^\circ\ge m$. For $\mathcal A$ any set of $m$-gap words,
let $H_m(\mathcal A)$ denote the event that these gaps exist
and belong to $\mathcal A$. We show, uniformly in $m\ge1$,
$$
 \begin{aligned}
 D^2\pi(G>D,H_m(\mathcal A))
    &=\mathbb E_{P_m}[\mathbf1_{\mathcal A} F(b-S_m^*)]
                                             +O(b^{-1/2}).
 \end{aligned}                                                     \tag{22}
$$
If $m\le(1-\xi)b/\ell$ with fixed $0<\xi<1$, the error is
$O_\xi(e^{-c_\xi b})$. In this latter range one also has
$$
   D^2\pi(G>D,H_m(\mathcal A))
       =(\kappa+O_\xi(b^{-\tau}))P_m(\mathcal A)
                                       +O_\xi(e^{-c_\xi b}).      \tag{23}
$$

In fact split a chronological word with at least $m$ ones
just before the last $m$ ones and their intervening and final
zeros. The split index $k'$ is the index of the first one of
that suffix, with the first bit indexed zero. Expand $F$ in
the expectation in (22) by (16). The result is the full
word sum for the left with the selection event $E_{k'}$
in place of $E_n$. Each suffix probability is its product
letter probability, and the split is unique. Since
$S_m^*\le\ell m$, the exponential assertion follows from
(17) when $m\le(1-\xi)b/\ell$, and (23) from (2).

Here is a uniform estimate of the difference in the remaining
range $m>b/(2\ell)$. It counts first losses at $l$ with
$k'<l\le n$. When $l>m/2$ the total cost is exponentially
small by (14) and boundedness of $K$, since the split is
unique. Otherwise freeze the input and bits through $l$.
There are at most $l$ choices for $k'<l$. For each, at least
$m-l\ge m/2$ more ones, say $r$ exactly, are needed in the
fresh bits. In the sum over their lengths $d\ge r$, the
probability of exactly $r$ ones is
$$
       \binom dr p^r(1-p)^{d-r}=p^{-1}\Pr_*(L_{r+1}=d+1)
                                            \ll (1+r)^{-1/2}.
$$
The bound follows from Stirling's formula, or from the maximum
atom of the binomial law. The remaining factor
$f(U_l^*+\gamma r-d-b)$ has sum at most $4/3$ over $d$.
Thus the cost is $O(m^{-1/2}\sum_l l e^{-c_0 l})$, proving (22).

Replacing $F(b-S_m^*)$ in (22) by
$\kappa\mathbf1_{\{S_m^*\le b\}}$ costs $O(b^{-\tau/2})$
in $L^1(P_m)$, uniformly in $m$. For $m\le b/(2\ell)$ use
(2) directly. Otherwise each atom of $S_m^*$ costs
$O(b^{-1/2})$ by the preceding negative binomial estimate.
On $S_m^*>b$ use $F(v)=4^v$ for negative $v$. On
$0\le b-S_m^*\le\sqrt b$ sum $O((1+b-S_m^*)^{-\tau})$
on the shifted unit lattice with that atom bound. The rest
follows immediately from (2). Dividing by $F(b)$, the part
with $i^\circ\ge m$ therefore has trit law within
$O(b^{-\tau/2})$ on every event of the subprobability obtained
by restricting (1) to $S_m^*\le b$. This proves the upper
bound in (3), since the remaining part is nonnegative and
both full laws have mass one.

For the opposite bound use the event, determined by the
first $m$ trits, that **some** legal $m$-letter word has
log gain $>b+\log_2 b$. For $Z$ its probability is $O(b^{-2})$
by (15) and (2). Under (1) its probability is at least
$P_m(S_m^*>b+\log_2 b)$ by the sampled word itself. Replacing
this boundary by $b$ costs $O((1+\ln b)/\sqrt b)$ by the
atom bound or the deterministic maximum at small $m$.
This proves equality up to the first stated error in (3).
The normal form follows from Berry–Esseen for the independent
gaps, with mean $4/3$ and variance $4/9$, when $m>b/(2\ell)$.
For smaller $m$ the displayed normal probability is exponentially
small in $b$.

For (4) note that any unit has an admissible first letter
$g\le4$ whose successor remains a unit. Indeed the two
possibilities of the required parity differ by two, and
their successors are $z'$ and $4z'+1$, which cannot both be
multiples of three. Hence
$$
                     \mu_m(a)\ge(3/256)^m\qquad(3\nmid a).      \tag{24}
$$
For $m\le b/(2\ell)$ every winning word at gain $>D$ has
at least $m$ ones. Take $\xi=1/2$ in (23), use the gap event
$Y_m=a$ and choose $c$ small enough in (4) to absorb the
exponential error by (24). Nonunits cannot have any reverse
one. This completes Theorem 1.

## 5. A finite comparison on positive integers

We give the details needed for the range (5). All losses from
this comparison, after division by $M/D$, are $O(M^{-\eta})$
for some $\eta>0$. In particular this term can be absorbed
in an exponential error in $b$.

### 5.1. Late visits

First,
$$
 \begin{aligned}
   D^2\pi\{\exists n>J:\text{a legal gain at length }n>D/2\}
                                                   &\ll M^{-\eta},\\
   \#\{Y\in[X,2X):Y=T^n v,\ 1\le v\le M,\ n>J\}
                                           &\ll (M/D) M^{-\eta}.
 \end{aligned}                                                     \tag{25}
$$
Indeed $(1-a_0)/(1+a_0)<0.033<(2/5)\mu$ in both cases
of (5). For $n>J$ we have $b\le(\mu-\eta_1)n$ for a fixed
$\eta_1>0$ at large $M$. The union bound in (13) costs
$\sum_{n>J}\mathbb E_*[4^{b-U_n^*}\mathbf1_{U_n^*>b-1}]$
after scaling. Split at $U_n^*=(\mu-\eta_1/2)n$ and use
a binomial bound below the split, giving the first line.

For $J<n\le k$, every parity word represents one residue
modulo $2^n$. This follows by induction: two lifts after
$i$ fixed bits differ in their $i$th images by an odd power
of three. The offset in (12) obeys
$0\le g(w)V(w)\le(3/2)^n-1$ by iteration. Hence an arrival
in this range needs gain $>D/2$ for large $M$. There are at
most $2M/2^n$ inputs per word. Since the fair weight of
a word is $2^{-U_n^*}$ times its tilted probability, this
part of the second line follows from the same split, using
$2^{b-U_n^*}$ in place of $4^{b-U_n^*}$.

At time $k$ the whole image of $[1,M]$ has size $O(M^{0.966})$.
For words with more than $qk$ ones, $q=609/1000$, count the
words and at most two lifts of each. For the rest the endpoints
are at most $2\cdot3^{qk}+(3/2)^k$. Both $H_2(q)$ and
$\gamma q$ are below $0.966$. The entropy inequality, for
example, is the integer comparison
$1000^{1000}<2^{966}609^{609}391^{391}$.

For $K_2$ complete positive orbits the number of distinct
states at most $R\ge2$ is
$$
                  \ll (1+\ln R)^2(K_2+R^{a_0}).                 \tag{26}
$$
To see the reduction, add the orbits one at a time. The new
part is a simple infinite ray, a finite path joining the old
union, or a finite path followed by a new cycle. For an integer
$h$ delete at most $h$ states at the end of each finite path
before its junction. Then $T^h$ is injective on all retained
states: images stay in their disjoint paths or cycles, and
within a piece the assertion is immediate. For
$a_0=0.9374496$ take $h=400000\lceil\log_2 R\rceil$
and use Weighted minima (8) on $[1,R]$.

Here is the elementary alternative from
[Power weights, §3.3](weighted-avoidance-transition.md).
At rank $r=\lfloor\log_2 x\rfloor$ wait up to $r$ steps for
a fall below $2^r$. Restart at lower rank after a fall, and
otherwise mark the state at the start of the stage. Mark at
once at bounded ranks. For a failed large rank the parity
word has $U_r^*\ge-2$, by the offset bound and $x<2^{r+1}$.
There are $O(2^{a_0 r})$ such starts in this rank by the
parity bijection and the fair binomial bound with cutoff
$r/\gamma-O(1)$. The total time to a mark is $O((1+\ln R)^2)$.
At a common $h$ larger than this bound the mark and the elapsed
time determine the image. This proves (26) with the entropy
exponent.

Apply (26) to the orbits of the time-$k$ image with $R=2X$.
Both $0.966<1-\delta$ and $a_0(1+\delta)<1-\delta$ are
strict, so the second line of (25) follows. The bound includes
late visits to targets that also have early visits, even when
the latter are counted only once.

### 5.2. Legal paths and marks

For $Y$ a positive integer, a legal reverse word gives an
actual positive integral path with the indicated parities.
The odd inverse is positive since its input is at least two.
Its output is odd, while the even inverse has even output.
Thus legality is sufficient, and (12) gives the exact source
$Y/g(w)-V(w)$. For every word of length at most $J$,
$$
  \frac Y{g(w)}-V(w)\le M
        \quad\Longleftrightarrow\quad
          Y\le Mg(w)+g(w)V(w),\qquad
       0\le g(w)V(w)\le(3/2)^J .                                 \tag{27}
$$
All these tests of legality are fixed by $Y\bmod3^J$.

On the short paths to $Y\ge X$, minimizing the actual source
is the selection in §2.1. Indeed unequal gains differ by at
least $2^{-J}$, while
$X2^{-J}>(3/2)^{2J}$ for large $M$, since
$(2/5)(1+2\ell)<1$. Cross multiplication of the two source
values in (27) shows that the larger gain gives the smaller
source. At equal gains the larger $V$ gives the smaller
source. Thus even a tie at the minimum source cannot involve
different short paths. The global least source on the reached
targets, with first arrival in case of a repeat, is covered
by this comparison outside the exceptional set of (25).
For the version with only times through $J$ use the least
source among those times.

Here is the transfer rule used below. Put $u=Y/X$ and on the
model side integrate $u$ from $1$ to $2$ independently of $z$
with measure $du\,d\pi(z)$. In a count divided by $M/D$ one
can replace membership in the shell of reached targets by
the model test $G(z)>Du$ with factor $D^2$. One can include

* an interval test on $u$, any set of at most $J$ initial
  trits considered jointly, and a test on the chosen word,
* up to $\lfloor k/16\rfloor$ initial trits of its source,
* up to $\lfloor k/16\rfloor$ outgoing parity bits of $Y$,
  sampled independently and fairly in the model.

Here a test on the initial trits means any event determined
by them. All discrete marks may be tested jointly. For just
a deadline on arrival, use $G_h(z)>Du$ instead. The error is
$O(M^{-\eta})$ in the scaled count, uniformly for the tests.
For odd targets force the first outgoing bit to be one,
giving the factor $1/2$ and the conditional law of the other
bits.

Indeed first restrict to $J$ steps on both sides by (25).
All discrete data for the maximizing word and $r$ trits of
its source are fixed by $Y\bmod3^{J+r}$ since inverting an odd
step costs one trit. The $l$ outgoing bits require $Y\bmod2^l$.
On each joint class the height test is an interval by (27).
Changing its endpoint to $M G_J$, or $M G_{\min(h,J)}$ in
the deadline count, moves it by at most $(3/2)^J$. Counting
on the progressions with one rounding error per class gives
total unscaled error
$$
                     O(2^l3^{J+r}+(3/2)^J).
$$
This suffices since $\gamma(2/5+1/16)+1/16<0.8<1-\delta$.
This argument only needs the selected word on the event
being counted. For example, for a deadline count alone no
assumption about the time of a global maximizer is needed.
Finally undo the truncation by (25). On the model side,
a maximizer changing on the event $G>Du$ entails some
gain $>D$ beyond $J$.

Integrating (2) proves (6): the mass factor is
$\int_1^2 u^{-2}\,du=1/2$, and changing $b$ to
$b+\log_2 u$ changes the normal approximation uniformly by
$O(b^{-1/2})$. For (3) and $m\le J$ the law of $Y\bmod3^m$
is within $O(M^{-\eta})$ on every event of the corresponding
conditional mixture with thresholds $Du$. Its part where
the maximizing word has at least $m$ ones is within
$O(b^{-\tau/2})$ on every event of the law in (1) restricted
to $S_m^*\le b$, by the proof of (22) and the same atom
bound on a displacement of at most one. The lower test for
(3) applies to the mixture too, using $b+\log_2 b$ as before.
For $m>J$, project onto $J$ trits. Both the distance there
and $P_m(S_m^*>b)$ are $1+O(b^{-\tau/2})$ since
$(2/5)d_*>\delta$ and the tilt has an exponential deviation
bound. Total variation cannot increase under projection.
For (4) use (24) to absorb $O(M^{-\eta})$ by reducing $c$.
An actual target above $M$ cannot be divisible by three:
the last odd departure produces a unit and subsequent
halvings preserve it.

### 5.3. Agreement of every permitted arrival

Take $m\le\epsilon b$ with $\ell\epsilon<1/2$ and
$A=2^{\ell m}$. Except for the late set in (25), all permitted
arrival words have gain $>D/2$ by (27). They therefore
have at least $m$ reverse ones before or at their first
strict crossing of $A$. Indeed at most $m$ ones give gain
at most $A$. Disagreement before this point is bounded by
(20) with $D/2$ in place of $D$. To transfer the bound it
suffices to count the event of two such disagreeing short
words of gain $>D/2$, determined modulo $3^J$. This gives
exceptional proportion $O(e^{-c'b})$ in the reached shell
after (6) and the progression bound. In particular the
maximizing word chosen by §5.2 supplies the common segment
outside this exception. Use (23) at $b+\log_2 u$, integrate
as in §5.2, and divide by (6). This proves (7), including
the assertion about the cemetery symbol.

## 6. Marks at both ends

In the experiment of §2 let $\mathcal P_L$ be the law, given
$E_\infty$, of the ternary input $x$ and the first $L$ bits
in forward order. The distribution need not be the original
product. As above let $Y$ be uniform on reached integer targets.
Use the least source and its first arrival. For a set
$\mathcal B$ determined by its first $r$ trits and its first
$L$ forward bits denote the corresponding event by $\mathcal B_Y$.
Take $r,l\le k/16$, $L\le b/4$ and
$1\le m\le\epsilon b$ with $\epsilon$ as in §5.3. For
any interval $I\subset[1,2)$, any test $\mathcal C$ of the
first $l$ outgoing bits of $Y$, and any $\mathcal A,\mathcal B$
as above,
$$
 \begin{aligned}
 &\Pr\{Y/X\in I,\ \mathcal C,\ \mathcal B_Y,\ W_m(Y)\in\mathcal A\}\\
 &\quad=(1+O(b^{-\tau}))
        \left(2\int_I u^{-2}\,du\right)
        \Pr_{\rm fair}(\mathcal C)\,
             \mathcal P_L(\mathcal B) P_m(\mathcal A)
                              +O(e^{-c_6 b}).                    \tag{28}
 \end{aligned}
$$
For odd sampling take the fair law given first bit one.
A missing prefix is treated as a failed test. This can only
affect the exceptional estimates since every short arrival
has gain $>D/2$.

To prove the formula for the Haar law with threshold $Du$,
split off the last $m$ ones as in (22). In the remaining
segment retain $L_0=\lceil b/4\rceil$ initial bits. Indeed
$n-L_m>L_0$ on the contributing words for large $b$,
since $\ell m<b/2$ and log gain is at most $\ell$ per bit.
In (16) replace $E_n$ by $E_{L_0}$ using (17), retaining all
tests. After the initial and terminal pieces are fixed, the
middle contributes
$$
                    K(b+\log_2 u-U_{L_0}^*-S_m^*).
$$
The argument is $\gg b$. The test on $x$ is before any
steps and independent of the future bits, and the outer
pieces have precisely the original bit and gap laws.
Use (18) without a deadline. The joint probability of
$\mathcal B$ and $E_{L_0}$ differs from that with $E_\infty$
by $O(e^{-c_0L_0})$ by (14). This proves the claimed product
with its relative and absolute errors on the model side
after using (19). Sections 5.2–5.3 now give (28).

## 7. Lifting the common history and separating cycles

For any $m$ gaps take the odd representative $z=U_m(Y_m)$
from (1). A reverse letter sends it to $(2^g z-1)/3$.
This is a positive odd integer. Its residue is that of the
remaining letters and its next odd state is $z$. Iterating
gives a bijection
$$
 \{m\text{ positive gaps}\}\ \longleftrightarrow\
          \{x\text{ positive odd}:S^m x<2\cdot3^m\}.             \tag{29}
$$
In the inverse direction read the actual $m$ forward gaps
backwards. The representative condition in (29) is essential.
It includes all starts already admitted by depth $m$, not just
ones first admitted at that depth. The case $z=3^m$ never
occurs for $m\ge1$ since it fails the first inverse test.
The empty word corresponds to $x=1$ at depth zero.

If the word in (29) gives $x$, then
$$
            P_m(w)=3^m4^{-D_m(x)}
                   =3^{-m}(S^m x)^2 w_m(x)^2 .                  \tag{30}
$$
Equation (4) on the integers proves the first line of (9)
by a nonnegative weighted sum. In the second line use (7)
on the corresponding set of words, multiplying by
$3^m/U_m^2$. More precisely, integrate tests of its superlevel
sets up to $3^m$. The relative part stays relative, and the
additive error becomes $O(3^m e^{-c'b})$, absorbed by taking
$c>0$ small. This proves (9).

The increasing union of the sets on the right of (29) is
all odd starts. Indeed $Sx\le2x$, and once admitted a start
stays admitted at all later depths. At each such start,
$$
 w_m(x)=\frac1x\prod_{i=0}^{m-1}\frac{3S^i x}{3S^i x+1}.
                                                                    \tag{31}
$$
For an escaping start the product has positive limit. One
can use (26) with $K_2=1$ and the elementary exponent.
There is no repetition, so summing over dyadic bands gives
$\sum_i1/S^i x<\infty$. This use of distinct states is the
simple-path estimate of
[Valbuena](https://doi.org/10.5281/zenodo.23025885) and 176,
§5.1. On an eventually periodic path the product tends to
zero. Domination by $x^{-2}$ after squaring gives convergence
in the sum of absolute differences of the weights in (9).
This proves (10), including the case of zero total mass.

For clarity the unweighted observation is uniform even for a
range of moving starts. For $x\le2^{cb}$, $m\le cb$ and
$S^m x<2\cdot3^m$, equations (7) and (30) give
$$
        \Pr(\widehat x_m(Y)=x)
          =(1+O(b^{-\tau}))3^{-m}(S^m x)^2 w_m(x)^2.             \tag{32}
$$
Indeed $w_m(x)\ge(3/4)^m/x$ by (31), so decreasing $c$ further
absorbs the additive error uniformly. In particular (11)
holds. Given this event, $Y=S^m x+3^m r$ with $r$ even and
nonnegative since the representative is least positive odd.
Applying the same $m$ inverse letters lifts the source by
$2^{D_m(x)}r$ by (12). The word was common to all permitted
arrivals. This proves the trajectory assertion. More generally
the outgoing-bit factor of (28) makes $r$ equidistributed
among even classes modulo $2^l$ to relative error $O(b^{-\tau})$
for $l\le cb$, after decreasing $c$. Indeed the first $l$
outgoing bits are in bijection with $Y\bmod2^l$, and
multiplication by $3^m$ permutes these residues. Each specified
even class for $l\ge1$ has conditional fair weight $2^{1-l}$.

If $v$ lies on an odd cycle of period $r_0$, put
$g_0=3^{r_0}2^{-D_{r_0}(v)}$. Equation (31) gives
$g_0<1$, and at $m=j r_0$ we have the relative estimate
$$
          3^m\Pr(\widehat x_m(Y)=v)
                       =(1+O(b^{-\tau}))g_0^{2j}                \tag{33}
$$
for all sufficiently large $m$ in the stated range.
For $v=1$ the rate per odd step is $9/16$. On a nontrivial
cycle each odd state is at least three, so each factor
$3S^i v/(3S^i v+1)$ exceeds $3/4$ and the rate would be
strictly larger. More generally for any fixed $v$ the
$m$th root of $3^m\Pr(\widehat x_m(Y)=v)$ has limit
$g_0^{2/r_0}$ on an eventually periodic path. For an escaping
$v$ even the sequence before taking roots tends to infinity,
although its root need not stay above one by a fixed amount.

These consequences distinguish the signatures required of an
escaping start and of a periodic start. They do not give an
upper bound that excludes either possibility. In particular
(10) is a positive-integer realization of the weighted limit,
not an independent proof that the limit is zero. The
connection of an exponential estimate for the original $R_m$
with cycles and time to repetition is already in 176, (27).
