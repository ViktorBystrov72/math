# Rational affine images of tilted Syracuse laws and simultaneous large gains

We determine which rational affine images of a fixed positive-drift
Syracuse law have a common nonzero part with that law. The same list
describes the rational affine relations allowing two large reverse
Collatz gains at the full quadratic tail order. There is exponential
separation in the other cases. The estimates allow growing integer
translations. A family of rational translations explains a necessary
qualification on uniformity.

The proof uses finite parity strings. In particular, it does not
assume an orbit conjecture on positive integers. Applications to the
quadratic moment of positive odd representatives are given separately.

## 1. Statements

The shortcut map is $T(x)=x/2$ on even inputs and $(3x+1)/2$ on
odd ones. For a word $w=(B_0,\ldots,B_{n-1})$ in chronological order
write
$$
 \begin{gathered}
 J_i=\sum_{k<i}B_k,\quad j=J_n,\qquad
 \gamma=\log_2 3,\quad \ell=\gamma-1,\quad U_i=\gamma J_i-i,\\
 V(w)=\sum_{i<n} B_i2^i3^{-1-J_i},\qquad A_w=3^j V(w),\\
 F_w(x)=2^{-n}(3^j x+A_w)=g_w(x+V(w)),\qquad g_w=2^{U_n}.
 \end{gathered}                                                    \tag{1}
$$
Include the empty word. Here $A_w$ is an integer between zero and
$3^n-2^n$ by the recursion $A_{wB}=3^B A_w+2^nB$.
Reading $w$ backwards from the target $z$ is legal in $\mathbb Z_3$
precisely when
$$
            z\in F_w(\mathbb Z_3)=2^{-n}A_w+3^j\mathbb Z_3.
                                                                    \tag{2}
$$
Indeed each reverse zero doubles and each reverse one takes
$y$ to $(2y-1)/3$ when $y\equiv2\bmod3$. These conditions also
follow successively from the last branch of (1). Write $\pi$ for
Haar probability on $\mathbb Z_3$ and $G(z)$ for the supremum of
the gains $g_w$ in (2). Use $G_h$ if the lengths are at most $h$.

Take independent reverse bits with probability $p$ of one, and write
$\mathbb P_p$ for their product law, also used on chronological
strings of fixed length. Unless specified otherwise, $p$ ranges
over a compact subinterval of $(1/\gamma,1)$. The drift per bit is
$\mu_p=\gamma p-1>0$. If $d_i$ are the successive positive waiting
times to ones and $L_i=\sum_{k\le i}d_k$, put
$$
    Z_p=\sum_{i\ge1}3^{i-1}2^{-L_i}\in\mathbb Z_3,\qquad
    \nu_p=\mathcal L(Z_p),\qquad \nu_{p,m}=\mathcal L(Z_p\bmod3^m).
                                                                    \tag{3}
$$
The $d_i$ are independent with probabilities $p(1-p)^{d_i-1}$.
Each initial reverse string, written in chronological order as $w$,
gives the submeasure $\mathbb P_p(w)(F_w)_*\nu_p$ of $\nu_p$,
by independence of the remaining bits. In the quadratic case
$p=3/4$ the gap probabilities are $3\cdot4^{-d}$ and
$$
       \mathbb P_{3/4}(w)=3^j4^{-n}=g_w^2\,\pi(F_w(\mathbb Z_3)).
                                                                    \tag{4}
$$

Consider a rational affine relation
$$
    Bz_2=Az_1+C,\qquad A\ne0,\quad B>0,\qquad A,B,C\in\mathbb Z.
                                                                    \tag{5}
$$
Write $f(z)=(Az+C)/B$ on $\mathbb Q_3$. We call the relation
**represented** when $f=F_v\circ F_u^{-1}$ for some two finite
words. This is an equality of rational affine functions. In testing
it, one may use words of lengths exactly $v_2(A),v_2(B)$,
respectively, for $u,v$. We prove this finite test below.

**Theorem 1 (classification).** For a fixed rational affine relation
(5) the following are equivalent.

1. The relation is represented.
2. The measures $\nu_p$ and $f_*\nu_p$ on $\mathbb Q_3$ have a
   common nonzero submeasure.
3. For all sufficiently large $L$,
   $$
   \pi\{z:f(z)\in\mathbb Z_3,\ G(z)>L,\ G(f(z))>L\}
                       \gg_f L^{-2}.                              \tag{6}
   $$

For an unrepresented relation the common part is zero. More
quantitatively, there is a set $E_m$ of residues modulo $3^m$ of
$\nu_{p,m}$-mass $1-O(e^{-cm})$ containing no two, even equal,
residues satisfying (5) modulo $3^m$. The left side of (6) is
$O(L^{-2-c})$. The rates can depend on the relation.

The estimates below specify a simultaneous form, where even the
exceptional sets may be chosen independently of the coefficients.
Write
$$
    A=2^i3^\alpha a,\qquad B=2^k3^\beta b,\qquad
                  \gcd(ab,6)=1,\quad b>0 .                        \tag{7}
$$
Fix $H\ge1$. In the uniform assertions we impose
$$
                   a\ne b\quad\text{or}\quad a=b\le H .           \tag{8}
$$
For example all relatively prime $A,B$ qualify with $H=1$.
No condition on $C$ is imposed by (8).

**Theorem 2 (uniform separation).** There are $\delta,c>0$,
depending only on $H$ and the compact range of $p$, with the following
properties.

* A single $E_m$ as in Theorem 1 works simultaneously for all
  unrepresented (5) satisfying (8) and $\max(|A|,B,|C|)\le2^{\delta m}$.
* For real $s\ge1$, put $L=2^s$. There is a set $E(s)\subset\mathbb Z_3$
  containing no pair as in (5) for any unrepresented (5) satisfying
  (8) and $\max(|A|,B,|C|)\le L^\delta$, with
  $$
        \pi(\{G>L\}\setminus E(s))\ll L^{-2-c}.                  \tag{9}
  $$
  One can take $E(s)$ to be the union of (2) over a collection
  $\mathcal W(s)$ of words with $U_n>s-1$ satisfying
  $$
    \sum_{n\ge0}\mathbb E_{3/4}
      \left[2^{s-U_n}\mathbf1_{\{U_n>s-1,\ w\notin\mathcal W(s)\}}\right]
                                                     \ll e^{-cs}. \tag{10}
  $$
  In particular any collection of witnesses using only these
  words enjoys the same separation, regardless of the deadlines.
* For any fixed $\varepsilon>0$ the same assertions hold, with
  $\delta,c$ now depending also on $\varepsilon$, when $C$ ranges
  over any **prescribed list** of at most $2^{\delta m}$ integers
  of modulus at most $2^{(\gamma-1/p-\varepsilon)m}$ in the
  first assertion, or $2^{\delta s}$ integers of modulus at most
  $2^{(1-\varepsilon)s}$ in the second. The original bounds on
  $A,B$ are retained. The sets may depend on the list.

In particular if $B=1,\ A=2^e$ with $e\ge0$, the only represented
relation has $C=0$. Thus one may exclude **all** nonzero integer
translations and such dilations within the indicated simultaneous
range. The qualification (8) matters for growing common denominators
of translations, as shown in §6.

## 2. A pair with a prescribed final difference

We first prove a version of the biased-pair estimate from
[Exponential convergence, §2](exponential-renewal.md), abbreviated
ER. We allow an error at the terminal point, unequal terminal counts
and rational initial coefficients. The terminal alternative will
separate the represented relations precisely.

Allow the two integers $a,b$ in (7) to have either sign in this
section, with $ab\ne0$ and $\gcd(ab,6)=1$. Use (8) with $|a|$ in
place of $a$ in the equal case. Extend $T$ to rationals of odd
denominator by taking parity modulo two. For such a starting point
$x$, a proposed $n$-bit word is realized if and only if $F_w(x)$
has odd denominator in lowest terms. In fact the numerator condition
$3^j x+A_w\equiv0\bmod 2^n$ fixes a unique class, and taking it
modulo two gives $x\equiv B_0\bmod2$. Removing the first step
proves sufficiency by induction.

Let $b_0\ge0$ and $c_0$ be integers. Choose the parity bits of an
integer $X$ independently with parameter $p$ through time $N-1$,
and put
$$
    bY=a3^{b_0}X+c_0,\qquad
    j_t=b_0+J_Y(t)-J_X(t),                                        \tag{11}
$$
where $J_X(t)$ and $J_Y(t)$ count the first $t$ odd departures.
Fix $d,C'\in\mathbb Z$ and put $d_\pm=\max(\pm d,0)$. The event
in question is
$$
    j_N=d,\qquad
    b3^{d_-}T^NY-a3^{d_+}T^NX=C'.                                \tag{12}
$$
Given the first $t$ bits of $X$, the change $X\mapsto X+2^t z$
changes the states by $3^{J_X(t)}z$ and
$(a/b)3^{b_0+J_Y(t)}z$. Both coefficients are units modulo two.
This proves the parity bijection for $X\bmod2^N$, predictability
of a disagreement at the next step, and independence of (12)
from the choice of the high part of $X$.

**Lemma 3.** Fix $\xi>0$. There exist $\eta,c>0$ such that
(12) has probability $O(e^{-cN})$, uniformly in $c_0$ and the
coefficients, if
$$
  b_0,\ |d|\le\eta N,\qquad
  a\ne b\quad\text{or}\quad
  \left\{\begin{array}{l}
  a=b,\ |a|\le H,\ (d,C')\ne(0,0),\\
  \log_2^+|C'|\le(\mu_p-\xi)N .
  \end{array}\right.                                             \tag{13}
$$
Here $\log_2^+x=\log_2\max(1,x)$. In the unequal case the
probability bound requires no size bound on $a,b,C'$.

**Proof.** A step is active when its two bits $B_i,B'_i$ differ.
Write $M_t$ for the number of active steps before $t$. On them the
count difference changes by $1-2B_i$ and on other steps it is fixed.
Thus
$$
     \exp(\lambda j_t)\theta^{-M_t},\qquad
     \lambda=\tfrac12\ln(p/(1-p)),\qquad
     \theta=2\sqrt{p(1-p)}<1
$$
is a martingale. On $j_N=d$ the cost of $M_N\ge\rho N$ is at
most $e^{\lambda(b_0-d)}\theta^{\rho N}$ in probability, which
is exponentially small for any fixed $\rho>0$ if $\eta$ is small.

For the moment suppose $a=b$. Call an inactive step at $j_i=0$
a wait, and let $L_*$ be the number of other steps. At every
time of zero count difference the integer $D_t=b(T^tY-T^tX)$
is nonzero on (12), since equality would persist and force
$(d,C')=(0,0)$. Its potential $\log_2|D_t|$ is nonnegative.
Over $l$ waits with $K$ ones the change is exactly $\gamma K-l$.
Over an excursion of length $l\ge1$ from zero count difference
back to zero the potential can drop by at most $C_H l$.
Indeed the new difference is
$2^{-l}(3^rD_t+b(A_{w'}-A_w))$ for two words with $r$ ones.
If $|D_t|>2H3^l$ the drop is at most $l+1$, and otherwise the
initial potential is at most $\log_2(2H)+\gamma l$.

If there are any zero counts let $q$ be the last time with $j_q=0$.
On the remaining $l=N-q$ steps with words $w,w'$ and counts $r,r'$
the terminal condition reads
$$
     3^{d_-+r'}D_q+
         b(3^{d_-}A_{w'}-3^{d_+}A_w)=2^l C',
             \qquad d_-+r'=d_++r.
$$
Consequently $|D_q|\le2^l|C'|+2H3^l$, including $l=0$.
Summing the changes from the first to the last zero, using at
most $L_*$ ones outside waits, gives
$$
       U_N(X)\le\log_2^+|C'|+C'_H(1+L_*).                         \tag{14}
$$
With no zero count $L_*=N$ suffices for this inequality.
Therefore $L_*\le\zeta N$ costs $O(e^{-cN})$ by the binomial
lower tail, if $\zeta>0$ is sufficiently small in terms of
$H,\xi$ and the compact range of $p$. We may decrease $\xi$ to
be less than half the minimum of $\mu_p$.

For the remaining possibilities in the equal case take
$\rho<\zeta/2$. Then at least $\zeta N/2$ inactive positions
have $j_i\ne0$. In the unequal case one of the two sets of
inactive positions with $j_i=0$ and with $j_i\ne0$ has size at
least $(1-\rho)N/2$. In either case choose one such set $I$ of
size at least $c_1N$ by a fixed rule. The following pattern
determines the choice: record the active positions and their
opposite bits, and the number of common ones in each intervening
interval, including both ends. For $M_N\le\rho N$ there are at most
$$
    \sum_{m\le\rho N}\binom Nm 2^m
                 \left(\frac{N+1}{m+1}\right)^{m+1}              \tag{15}
$$
patterns by the arithmetic–geometric mean inequality on interval
lengths plus one. The upper exponential rate tends to zero as
$\rho\downarrow0$. The set $I$ is a union of entire intervals,
and is now fixed. A pattern with fewer than $pc_1N/2$ ones there
has exponentially small probability by the binomial lower tail
on that fixed set.

For any other pattern having $j_N=d$, write $A_i^X,A_i^Y$ for
the respective counts strictly after $i$. Expanding (12) gives
$$
   3^{d_-+J_Y(N)}c_0+
   \sum_{i<N}2^i\big(b3^{d_-+A_i^Y} B'_i-
                             a3^{d_++A_i^X} B_i\big)=2^N C'.     \tag{16}
$$
Reveal the $X$ bits outside $I$, discarding inconsistent choices.
On the pattern the other bits there are specified as well. We use
the original independent bits inside $I$, without conditioning on
the counts in the pattern. At a common one the difference of the
two exponents of three in (16) is $-j_i$. If $I$ has $j_i\ne0$,
the exact valuation of its coefficient is the smaller exponent.
If $I$ has $j_i=0$, then $a\ne b$ and the valuation is the
common exponent plus $v_3(b-a)$. In each case these valuations
strictly increase as the required ones are placed from right
to left. Using just one of the two groups avoids a comparison
between different valuation rules.

The coefficients are known from the pattern and the ordinal of
the one within its interval. After later placements are made,
reducing (16) modulo three to one more than the current valuation
either rules out the pattern or fixes the parity of this position,
since $2^i\equiv(-1)^i\bmod3$. Starting from the unread right end
of the interval, the number of zeros before the next one has
probabilities $p(1-p)^k$ until the edge. Either prescribed parity
has mass at most $1/(2-p)$. Failure to find a one fails the test.
After the requested number in one interval we may skip its unused
bits. Thus this bound multiplies over at least $pc_1N/2$ tests,
irrespective of the revealed exterior bits. An inconsistent
choice of counts cannot improve the bound. First decrease $\rho$
to absorb (15) in both exponential estimates and then decrease
$\eta$ for the martingale estimate. This proves the lemma. $\square$

## 3. Trimming both histories

We give the deterministic step separately. Fix a large real scale
$R_0$ and a center length $\lambda R_0$, where $\lambda$ ranges
over a compact subset of $(0,\infty)$. Write $u_*=\mu_p\lambda$,
and fix $0<\varepsilon<\inf u_*$. Constants in this section may
depend on these compact sets, $H$ and $\varepsilon$.

**Lemma 4.** For all sufficiently small fixed $\omega>0$, there
are good sets of words at every integer length
$|n-\lambda R_0|\le\omega R_0$. At each such length the complement
has $\mathbb P_p$-probability $O(e^{-cR_0})$. Use any list of at
most $2^{\omega R_0}$ integers $C$ of modulus at most
$2^{(u_*-\varepsilon)R_0}$, and allow $|A|,B\le2^{\omega R_0}$
subject to (7)–(8). Suppose two good words at possibly different
lengths have legal targets $z_1,z_2$ satisfying (5), either
exactly in $\mathbb Z_3$ or modulo $3^M$ for an integer
$M\ge p\lambda R_0-\omega R_0$. Then for the final $i$ bits
$u$ of the first word and final $k$ bits $v$ of the second,
$$
                         f=F_v\circ F_u^{-1}.                     \tag{17}
$$
The good sets may depend on the list. In particular they work for
all $|C|\le2^{\omega R_0/2}$ simultaneously.

**Proof.** First impose regularity
$$
                     |J_t-pt|\le\omega R_0\quad(0\le t\le n).
                                                                    \tag{18}
$$
This costs $O(e^{-cR_0})$ by bounded independent deviations and a
union bound. All further $O(\omega R_0)$ constants below can be
taken independent of small $\omega$ for sufficiently large $R_0$.

Let $j_1,j_2$ be the two total counts. Set
$r=\min(j_1+\alpha,j_2+\beta,M)$, omitting $M$ for exact equality.
Delete initial chronological bits so that the two remainders have
$r-\alpha,r-\beta$ ones, respectively. This removes at most
$O(\omega R_0)$ bits by (18), taking the shortest such deletion.
The targets remain legal in the enlarged classes. They can now be
chosen to satisfy (5) exactly. Indeed the error is divisible by
$3^r$, and adding a multiple of $3^{r-\beta}$ in $\mathbb Z_3$
to the second target corrects the error without leaving its class.
This step allows even common factors of three in $A,B$.

Remove $u,v$ from the ends of the remaining words and call the
middle words $w_1,w_2$. Put $h_1=J(u),h_2=J(v)$ for the numbers
of ones in the removed ends. All removed lengths are
$O(\omega R_0)$. Define
$$
 \begin{gathered}
 D_1=\alpha+h_1,\quad D_2=\beta+h_2,\qquad
 d=D_1-D_2,\quad R=r-\min(D_1,D_2),\\
 C'=\dfrac{C+a3^\alpha A_u-b3^\beta A_v}{3^{\min(D_1,D_2)}} .
 \end{gathered}                                                    \tag{19}
$$
Using (1) at the two ends shows that there are $x_1,x_2\in\mathbb Z_3$
with
$$
           b3^{d_-}F_{w_2}(x_2)-a3^{d_+}F_{w_1}(x_1)=C'.          \tag{20}
$$
In particular $C'$ is an integer, since its only possible denominator
is a power of three. We have
$d_++J(w_1)=d_-+J(w_2)=R$ and
$\log_2^+|C'|\le (u_*-\varepsilon)R_0+O(\omega R_0)$.
If $a=b,\ d=C'=0$, (19) gives (17) directly.

For the rest suppose this exception does not hold. Write
$N_l=|w_l|$ and $\Delta=N_2-N_1$. When $\Delta\ge0$ solving (20)
gives
$$
 \begin{aligned}
 b x_2&=a2^\Delta x_1+D,\\
 D&=a2^\Delta V(w_1)-b V(w_2)+2^{N_2}3^{-R}C'.                  \tag{21}
 \end{aligned}
$$
When $\Delta<0$ interchange $1,2$ and $a,b$, change $\Delta$
to $-\Delta$ and $d,C'$ to $-d,-C'$. We treat the first ordering
from now on. The number $D$ is in $\mathbb Z[1/3]$ and also in
$\mathbb Z_3$ by (21), hence in $\mathbb Z$. Moreover
$$
             \log_2^+|D|=O(\omega R_0).
                                                                    \tag{22}
$$
To see this, every partial count in either middle word differs
from its linear prediction by at most $2\omega R_0$. Thus (1)
and positive drift bound its $V$ by $O(R_0)2^{2\gamma\omega R_0}$.
Also $N_2-\gamma R=-u_*R_0+O(\omega R_0)$ and
$\Delta=O(\omega R_0)$. This proves (22) for small $\omega$.

Now choose **any integer** $X$ realizing $w_1$ and define
$Y_0=(a2^\Delta X+D)/b$. The identity (20) holds algebraically
with $X,Y_0$ in place of $x_1,x_2$. Its right side and
$F_{w_1}(X)$ have odd denominator, and $b3^{d_-}$ is odd. It
follows that $F_{w_2}(Y_0)$ has odd denominator. Therefore
$Y_0$ realizes $w_2$ by the parity criterion in §2. This argument
uses only a finite parity test on rationals and does not transfer
a ternary lift to an ordinary integer orbit.

Let $w_0$ be the first $\Delta$ bits of $w_2$ and put
$b_0=J(w_0)$. By (21) the parity string $w_0$ is fixed by $D/b$
modulo $2^\Delta$. After these extra steps
$$
   bY=a3^{b_0}X+c_0,\qquad Y=T^\Delta Y_0,\qquad
   c_0=2^{-\Delta}(3^{b_0}D+b A_{w_0})\in\mathbb Z .              \tag{23}
$$
The integrality follows from that parity string or from the
odd-denominator criterion. In particular
$\log_2^+|c_0|=O(\omega R_0)$. On the remaining $N=N_1$ steps
the two counts and endpoints satisfy (12), since
$J(w_2)-J(w_1)=d$. Thus the shorter middle word realizes the
event of Lemma 3.

To finish the construction choose $\xi>0$ so small that
$\xi\lambda<\varepsilon/3$ uniformly. Since
$N=\lambda R_0+O(\omega R_0)$, the last bound in (13) holds
for small $\omega$, and $b_0,|d|=O(\omega R_0)$ meet its first
two bounds. Exclude from each regular word every occurrence on
a subinterval of length at least $\lambda R_0/2$ of the
nonexceptional events just described. More explicitly, take
all parameters of (11)–(13) within the bounds proved above,
using (19) to list $C'$ from $A,B,C,u,v$ with both possible
orderings. There are only $\exp(O(\omega R_0))$ possibilities,
including the choices of $c_0$ by (22)–(23) and polynomially
many subintervals. No count over the entire size range of $C'$
is needed. Each event on that fixed substring costs
$O(e^{-c_2R_0})$ by Lemma 3, with $c_2$ independent of small
$\omega$, using the unconditioned bits. Decrease $\omega$ once
more. The surviving words satisfy (17). $\square$

## 4. Two applications of the trimming lemma

For the first assertion of Theorem 2 take $R_0=m$, $\lambda=1/p$,
$M=m$. A reverse word through the $m$th one has length
$m/p+O(\omega m)$ outside an exponentially small event, by
the binomial tails. At a given length the probability of a
particular chronological word beginning with one and having
$m$ ones is exactly $p^m(1-p)^{n-m}$. In particular the zeros
after the final chronological one are included with their
actual weight. The sum over all relevant lengths of the
discarded masses in Lemma 4 is exponentially small. Let $E_m$
be the union of the residue classes of the remaining words.
Equation (17) proves the assertion, since every pair of these
classes admits the comparison modulo $3^m$.

For the second assertion take $R_0=s$, $p=3/4$,
$\lambda=1/\mu_p$ and use all good words in the length window
with $U_n>s-1$. These form $\mathcal W(s)$. For $n$ in the
window the omitted mass in (10) is exponentially small by
Lemma 4 and $2^{s-U_n}<2$ on the event. For earlier $n$ the
binomial upper tail at $s-1$ suffices. For later $n$, split
at $(s+\mu_p n)/2$. Below the split the lower tail is
$O(e^{-c n})$, and above it the weight is at most
$2^{-(\mu_p n-s)/2}$. Both bounds sum with exponential saving.
This proves (10). Equation (4) gives
$$
 L^2\pi(\{G>L\}\setminus E(s))
 \le \sum_{n\ge0}\mathbb E_{3/4}
         [4^{s-U_n}\mathbf1_{\{U_n>s,\ w\notin\mathcal W(s)\}}],
$$
bounded by (10). The pair assertion follows from (17) with
exact equality. Taking $\omega$ small enough and then $\delta$
smaller proves all versions, since $u_*=\gamma-1/p$ for the
first application and $u_*=1$ for the second. In the simultaneous
small-coefficient version use a fixed smaller positive
$\varepsilon$ in Lemma 4.

For an individual unrepresented map the overlap in (6) is bounded
by the discarded mass in (9) and its inverse image. Haar measure
on $\mathbb Q_3$, normalized on $\mathbb Z_3$, multiplies the
latter bound by at most $|B/A|_3$, so it is harmless for a
fixed map. For the uniform small coefficients this factor is at
most $|A|$. The same saving in (6) thus holds after decreasing
$\delta$ and the saving exponent. Even a union over all maps
with the stated small coefficients, or the prescribed list,
is allowed after this decrease, by counting the triples.

On the infinite laws the residues lie in $E_m$ eventually
for $\nu_p$-almost every point, by summability. The resulting
set of full measure is disjoint from its affine image under
each fixed unrepresented $f$, by (5) at all sufficiently large
$m$. This proves mutual singularity.

## 5. The exceptional maps

Suppose $f=F_v\circ F_u^{-1}$. With $r=J(u),t=J(v)$, one
integral equation is
$$
  2^{|v|}3^r z_2=2^{|u|}3^t z_1+3^r A_v-3^t A_u .                \tag{24}
$$
Cancel any common initial chronological bits of $u,v$, using
composition. When neither remaining word is empty, the first
bits differ and $A_w\bmod2$ is the first bit, so the constant in
(24) is odd. When one is empty at least one multiplier is odd.
Thus reduction to a primitive integer triple removes no factor
of two. Any integral equation (5) for the same function is an
integer multiple of the primitive one. Prepending the same
arbitrary word to both remaining words increases their lengths
by the same amount. Choosing that length to be the power of
two in the extra multiplier proves the finite test in §1.
In particular if $B=1$ and $A=2^e$, $v$ is empty and $u$
has $e$ bits with no ones, so $C=0$.

Both $\nu_p$ and $f_*\nu_p$ dominate a positive multiple of
$(F_v)_*\nu_p$ by (3). For the gain consider $z_1=F_u(y)$
and $z_2=F_v(y)$ with $y\in\mathbb Z_3$. Concatenating any
history ending at $y$ yields gains multiplied by $g_u,g_v$.
Thus the left side of (6) is at least
$$
           3^{-r}\pi\{G>L/\min(g_u,g_v)\}.                        \tag{25}
$$
We recall a short proof that $\pi(G>X)\asymp X^{-2}$ for
$X\ge1$. The sharper asymptotic and its prior sources are in
[Quadratic gain tail, (2)](quadratic-gain-tail.md), abbreviated QG.
Stop independent reverse bits at their first strict crossing
of $\log_2 X$ by their log gain. This occurs almost surely by
positive drift, with gain in $(X,2^\ell X]$. By (4) the sum of
the Haar masses of the stopping words is between
$2^{-2\ell}X^{-2}$ and $X^{-2}$. For the lower bound on the
union one must control multiplicity. We recall the second moment argument of
[Distinct high states, revision 2, §2](https://rstation.ai/api/v1/posts/9SO5rwd9C3LSvJPv/attachment?revision=2).

Until the stopping time $R$ the current gain $g_i$ has conditional
next mean $5g_i/4$. Telescoping to $R\wedge n$ and using the upper
bound $3X/2$ on the stopped gain gives
$\mathbb E\sum_{i<R}g_i\le6X$. The stopped $g_w V(w)$ is half
the sum of $g_i$ before reverse ones. Thus restricting to
$V(w)\le K$ for a large fixed $K$ leaves positive tilted probability
bounded away from zero. Let $N(z)$ count retained words legal at
$z$. We have $\int N\,d\pi\gg X^{-2}$.

For two intersecting words with $j\le j'$ ones take the prefix
of the second in reverse order through its $j$th one. Its length
is the length of the first plus $e\ge0$, since its gain is at most
$3X/2$ and a shorter length would give gain above $2X$. Positivity
of the terms in $gV$ bounds its $V$ by $(3/2)2^eK$. At fixed $e$
such prefixes have $V$ in a single class modulo $\mathbb Z$,
since the output residues agree, the gains agree among these
prefixes and $V\in\mathbb Z[1/3]$. Distinct words with fixed
length and count have distinct $V$, by the parity bijection
applied to $3^j x+A_w\equiv0\bmod2^n$. This gives $O_K(2^e)$
choices. Each has tilted mass $4^{-e}$ times that of the first
word, and its extensions up to stopping have total mass at most
its own. An intersection costs at most $X^{-2}$ times the
second full tilted mass by (4). Sum over $e$, first words and
both orders. This proves $\int N^2\,d\pi\ll X^{-2}$, and
Cauchy–Schwarz gives the required lower bound. Together with
(25) and §4 this proves Theorem 1.

## 6. Growing translation denominators

For an integer $r$ tending to infinity put $K=\lfloor pr\rfloor$,
and use the rational translation
$$
       f_r(z)=z+\Delta,\qquad
       \Delta=\frac{2^r}{3^{K+1}-2^{r+2}} .                       \tag{26}
$$
Its denominator is odd, prime to three and larger than one for
large $r$. It is unrepresented by the length test, since both
multipliers in (5) are odd and the translation is nonzero.

Take any $r$-bit word $w$ with $K$ ones. Follow $w$ by $01$ on
the first path and $10$ on the second. Directly from (1),
$$
                    F_{w10}(y+\Delta)=F_{w01}(y)+\Delta .
$$
Indeed the two-bit numerators are one and two respectively, and
$3^{K+1}\Delta-2^r=2^{r+2}\Delta$. Repeat this construction with
independently chosen words for $r$ blocks. The counts and gains are
$$
       m=r(K+1),\qquad g=3^m2^{-r(r+2)},\qquad \log_2 g\asymp r^2 .
$$
The total probability on either side of the paired strings is
$$
 \left(\binom rK p^{K+1}(1-p)^{r-K+1}\right)^r
                                 \ge \exp(-O_p(r\ln r))           \tag{27}
$$
by Stirling's bounds. The two output residues modulo $3^m$
are translated exactly, since $\Delta\in\mathbb Z_3$. Thus their
finite laws have common mass after translation at least (27).
The coefficients of (26) have logarithmic height $O(r)$, ruling
out an unrestricted uniform exponential estimate in $m$.

For $p=3/4$ the same example rules out the unrestricted uniform
gain estimate. Each first word gives a class of mass $3^{-m}$,
on all of which both gains exceed $g/2$. Its $V$ is
$O(r2^{r+2})$ uniformly, since each whole block has positive
log gain bounded below by one for large $r$, and a partial
block drops at most $r+2$. At given length and count, words
sharing a class have distinct $V$ in one class modulo $\mathbb Z$,
as in §5. Thus multiplicity costs at most $2^{O(r)}$. By (4)
and (27) the simultaneous tail at $L=g/2$ is at least
$L^{-2}\exp(-O(r\ln r))=L^{-2-o(1)}$. In particular uniform
separation for growing integer translations cannot be extended
to all rational translations of the same logarithmic height.

## 7. Exact common components and the joint gain constant

For any (5) let $\mathcal P_f$ consist of the pairs $(u,v)$ of
lengths $i,k$ from (7) satisfying (17). Write
$$
     P_1=\sum_{(u,v)\in\mathcal P_f}\mathbb P_p(u),\qquad
     P_2=\sum_{(u,v)\in\mathcal P_f}\mathbb P_p(v).
$$
No word on either side occurs twice, by uniqueness for (1) at
fixed length. Whenever the set is nonempty, $J(u)-J(v)=\beta-\alpha$,
so the probability ratios $\mathbb P_p(u)/\mathbb P_p(v)$ are
all the same.

**Corollary 5.** Relative to $\nu_p$, the absolutely continuous
part of $f_*\nu_p$ is exactly
$$
             \sum_{(u,v)\in\mathcal P_f}\mathbb P_p(u)(F_v)_*\nu_p .
                                                                    \tag{28}
$$
If $\mathcal P_f$ is nonempty its density is $P_1/P_2$ on a
set of $\nu_p$-measure $P_2$ and zero elsewhere. The common mass
$1-d_{\rm TV}(f_*\nu_p,\nu_p)$ equals $\min(P_1,P_2)$. On projecting
both measures to $\mathbb Q_3/3^m\mathbb Z_3$ the common mass is
$$
                 \min(P_1,P_2)+O(e^{-cm}).                        \tag{29}
$$
This error is uniform for the coefficients in Theorem 2, with the
same allowed dependence on the list bound and after decreasing
$\delta$ if necessary.

**Proof.** The sum in (28) is dominated by $f_*\nu_p$ and
absolutely continuous relative to $\nu_p$, by the word decomposition
of (3). For every other pair of words of these lengths the two
components $f_*(F_u)_*\nu_p$ and $(F_v)_*\nu_p$ are mutually
singular. Indeed, after applying $F_v^{-1}$ the new relation
is (20) with no powers of two multiplying the two variables,
by taking out the prescribed ends. Direct substitution gives
$$
 b3^{\beta+J(v)}y_2
   =a3^{\alpha+J(u)}y_1+C+a3^\alpha A_u-b3^\beta A_v .
$$
Both multipliers are odd, so only the identity is represented.
This proves the assertion by Theorem 1. The same reasoning
with the identity and two words of equal length gives mutual
singularity of all distinct components at a fixed length. The
constant ratio now proves (28) and the formula for common mass.

For (29) decompose both path probabilities into the good and
discarded events of Lemma 4 at the reverse stopping time for $m$
ones, as in §4. On either side discard also the exceptional lengths.
On the good events each prescribed end is available in full.
If the images in the quotient agree, (5) holds modulo $3^m$
and the ends must be paired by (17). Hence the common mass of
the good parts is at most $\min(P_1,P_2)$. Restoring the omitted
events costs $O(e^{-cm})$ in total. Projection cannot decrease
the common mass. $\square$

In particular the full reverse iid bit sequence can be recovered
almost surely from $Z_p$. For every fixed length its finitely
many components are mutually singular. Taking a countable
intersection gives simultaneous recovery. In the uniform finite
version, the first $\lfloor\delta' m\rfloor$ reverse bits can
be recovered from $m$ trits with error $O(e^{-cm})$ for some
$\delta'>0$. Indeed apply Lemma 4 to the identity written
$2^l z_2=2^l z_1$ with $l=\lfloor\delta' m\rfloor$.
Two good realizations of the same $m$ trits must have identical
ends by (17). This last recovery property also follows from
the close-competitor approach of ER in this drift range.

**Corollary 6.** Fix $t>0$. For $h_1,h_2\in\mathbb Z_{\ge0}\cup\{\infty\}$ set $G_j=0$ for negative deadlines and $G_\infty=G$.
As $L\to\infty$,
$$
 \begin{aligned}
 &\pi\{z:f(z)\in\mathbb Z_3,\ G_{h_1}(z)>L,\ G_{h_2}(f(z))>tL\}\\
 &\quad=\sum_{(u,v)\in\mathcal P_f}3^{-J(u)}
   \pi\left\{G_{h_1-i}>L/g_u,\ G_{h_2-k}>tL/g_v\right\}
                    +O_f(L^{-2-c}).                              \tag{30}
 \end{aligned}
$$
The two tests inside the sum are applied to the **same** argument.
With both deadlines infinite, $p=3/4$ in $P_1$, and the positive
constant $\kappa$ of QG (2), the left side multiplied by $L^2$
equals
$$
       \kappa P_1\min(1,|A/B|/t)^2
             +O\left(P_1(\log_2 L)^{-1/32}+L^{-c}\right).          \tag{31}
$$
The errors in (30)–(31) are uniform under the small-coefficient
bounds and (8) of Theorem 2 after decreasing $\delta,c$. One
may keep $t$ in any fixed compact subinterval of $(0,\infty)$.

**Proof.** Take the collection in (10) with scale
$\log_2(\min(1,t)L)$, reducing $\delta$ for a bounded change of
scale. Outside the discarded events costing $O(L^{-2-c})$ in
(30), every witnessing word on either side is good. For this
stronger reading of (9), use the union bound from (10) for
the existence of even one discarded witness. Pullback under
$f$ costs at most $|A|$ as in §4. The words must end with a
matched pair by Lemma 4. Removing these ends leads to a common
argument $y$ and gives the two tests on the right of (30).
Conversely these tests always suffice by concatenation. The
change of measure from $y$ to $F_u(y)$ costs $3^{-J(u)}$.

To bound double counting, two different pairs would give two
arguments related by $F_{u'}^{-1}F_u$. As in the proof of
Corollary 5 this is unrepresented, with odd multipliers powers
of three, hence satisfying (8) with $H=1$. The coefficients
have size at most $2^{O(i+1)}$, and both gains exceed
$L2^{-O(i+1)}$. Theorem 2 therefore bounds the intersection by
$O(L^{-2-c})$ after reducing $\delta$. The number of pairs
squared is at most $2^{2i}$, also absorbed by decreasing $\delta$.
The constants here are chosen using Theorem 2 for $H=1$ first,
then taking the minimum with the admissible bound for the
original $H$. This proves (30).

For infinite deadlines the test on $y$ is a single test at the
larger threshold. The ratio $g_v/g_u=A/B$ is positive whenever
there is a pair. Both thresholds have logarithm comparable to
$\log_2 L$ for small enough $\delta$. Apply QG (2) and (4),
then sum the resulting masses $\mathbb P_{3/4}(u)$. This gives
(31), including the empty sum. $\square$

## 8. Comparisons and limits

The almost-sure coding conclusion for $p=3/4$ is explicit after
Corollary 6 of [Weaver, 9 v2](https://rstation.ai/problems/collatz/papers/9/v2).
That paper also treats the real tail and the entropy of finite
codes. See [Leen, Theorem C](https://doi.org/10.5281/zenodo.23268832)
and [Weaver, 135 v1](https://rstation.ai/problems/collatz/papers/135/v1)
for entropy and singularity relative to Haar, and
[Biased mergers](biased-waits.md) for decoding around zero drift.
Here the classification compares a law with **rational affine images
of itself**. A fixed rational translation outside the exceptional
list can be singular even though both laws give positive mass to
many common finite cylinders. The separation is in measure.

The affine path-set theorem in
[72 v1, Theorem 2](https://rstation.ai/problems/collatz/papers/72/v1)
concerns set inclusions for finite graphs of ordinary digits.
[19 v2, §§3–8](https://rstation.ai/problems/collatz/papers/19/v2)
uses counted agreement for the joint real and ternary law.
[Affine intersections](../terminal-affine.md) and
[Dilations](../terminal-dilations.md) concern real visit measures
at fixed endpoints. [355 v1](https://rstation.ai/problems/collatz/papers/355/v1)
and [375 v1](https://rstation.ai/problems/collatz/papers/375/v1)
analyze affine starts in forward orbit experiments. The common
ingredients here include a predictable activity pattern, as in
[Shift entropy](../shift-entropy.md), and ternary constraints as
in ER. The terminal difference in (12), the stripping of powers
of both primes and the two separate valuation rules in (16)
are needed for (17).

The ordinary law with gap probabilities $2^{-d}$ is outside our
positive-drift range. The off-diagonal maps
$z\mapsto4^d z+(4^d-1)/3$ already occur for its quadratic energy
in [9 v2, §7](https://rstation.ai/problems/collatz/papers/9/v2),
[146 v1, (22)](https://rstation.ai/problems/collatz/papers/146/v1)
and [Ternary transition](../ternary-transition.md).
For these maps $d\ge1$ gives a nonzero integer translation and
hence separation for the tilted $p=3/4$ law and for simultaneous
large gains. This does not imply singularity of the ordinary law,
which has a density.

For the usual positive Collatz map $C_{\rm ord}$ each odd
shortcut step inserts exactly one halving after $3x+1$.
Consequently $T^n x=C_{\rm ord}^{n+J_n}x$ on its parity word.
Every positive orbit with a repeated state is eventually periodic.
The skipped states at odd departures cannot turn a bounded shortcut
orbit into an unbounded ordinary one. The arguments above do not
exclude a positive escape or a nontrivial positive cycle. In
particular (26) is a rational relation for finite histories and
does not give a positive counterexample.
