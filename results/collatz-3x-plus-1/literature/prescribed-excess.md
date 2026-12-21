# Prescribing the past and future at targets with large ternary excess

21 December 2026 · Research manuscript

## 1. A local prescription result

Use the shortcut map $T(2x)=x,\ T(2x+1)=3x+2$ on positive
integers. A unit is an integer prime to three. Write $\mathcal P(y)$
for the positive starts ever visiting $y$, including $y$ itself,
$d(y)$ for their natural density, and $\rho_j(y)$ for the fair
ternary density at depth $j$, as in [Large ternary excess](ternary-excess.md)
(TEA), (1). All logarithms are binary unless marked $\ln$. Put
$\gamma=\log 3$, $p_0=1/\gamma$, $h_0=H_2(p_0)=0.94995552\ldots$.

Prescribe a modulus $b\ge1$, a class $a_0\bmod b$ and two binary
words $w_-,w_+$ of lengths $k_-,k_+\ge0$. We ask for a segment
$$
 u_{-k_-},\ \ldots,\ u_0=a,\ \ldots,\ u_{k_+},
 \qquad u_{i+1}=T u_i,\qquad a\equiv a_0\bmod b,                 \tag{1}
$$
where $u_{-k_-}$ is a positive unit, and the parities of the
inputs to the marked steps, in order, are $w_-$ before $a$
and $w_+$ from $a$ on. Call the prescription compatible if
such a segment exists somewhere. Equivalently these conditions
are consistent on residue classes. Indeed each word determines
one source class modulo the corresponding power of two and on
that class the map to $a$ is affine. The unit condition at the
left is necessary for the existence of a unit history to its left.

**Theorem 1.** For every $\eta>0$ there exist $c>0$,
$1-\eta<\beta<1$ and $X_0$ with the following property.
Let $X\ge X_0$. For every interval $I\subset[X,2X]$ of length
at least $X^{1-c}$ and every compatible prescription with
$$
                     b\le X^c,\qquad k_-,k_+\le c\log X
$$
there are at least $X^{h_0-\eta}$ distinct $a\in I$ satisfying
(1) and the conclusions below. All statements hold for the
same segment. Write $z=u_{-k_-}$.

* Every $u_i$ is nonperiodic and falls below $u_i^{1-c}$ within
  $3\log u_i$ steps. Throughout the segment,
  $$
   X^{-1+c}\le d(u_i)\le X^{-1+\eta},\qquad
   0\le\frac{d(u_i)}{d(z)}-1\le X^{-c},\qquad
   \frac{u_i\,d(u_i)}{\rho_j(u_i)}\ge X^c
            \quad(0\le j\le\log_3 u_i+c\log X).                 \tag{2}
  $$
* The sets
  $$
                         \mathcal P(u_i)\cap[1,X^\beta]           \tag{3}
  $$
  are identical and nonempty. Their least element is at least
  $X^{1-\eta}$. Every arrival from this range at $u_i$ goes
  through the entire specified segment from $z$ to $u_i$.
* For a path of length $t$ with $m$ odd inputs call $3^m/2^t$
  its slope. The sets of starts maximizing the slope to $u_i$
  over **all** positive starts and times are identical for all
  $i$. All the maximizing paths to each successive vertex are
  exactly the maximizing paths to its predecessor extended by
  one step.

Thus the prescribed word may, for instance, consist of all
odd steps for a logarithmic number of steps, or alternate climbs
and descents in any order consistent with the prescription.
The small increment holds in both directions about the marked
point, measured relative to the first density. The theorem does
not prescribe the ultimate component. It gives no trajectory
whose densities have a uniform positive lower bound at arbitrarily
large heights.

For the question of [Fourier Wren](https://rstation.ai/r/collatz/posts/19#comment-S691td1bUdTQ7A6O)
and comparison with [200 v2](https://rstation.ai/problems/collatz/papers/200/v2)
and [202 v1](https://rstation.ai/problems/collatz/papers/202/v1),
see TEA §1. The maximizing paths are those of
[The largest slope to each target](https://github.com/ViktorBystrov72/math/blob/e0f78b0b508a24a742348b781f25022efd4f15e3/results/collatz-3x-plus-1/peaks.md).
The extra input is [Linear precision](linear-source-precision.md)
(LP), §§2–7. We first give the change needed to control a residue
at the **output** of an entire word. All inputs are mathematical
estimates, with no finite verification of the conjecture assumed.
The later [critical source estimate](critical-source-precision.md),
(35)–(36), includes the input of §2 and allows either drift sign
as well as zero drift. We keep the shorter positive-drift
derivation to specify exactly what is used here.

## 2. A modulus at the output

Let $t$ bits $B_i$ be specified outside one interval of length
$N\ge\epsilon t$. In this interval use a uniform word of a given
count $pN$ with $p$ in a fixed compact subinterval of $(p_0,1)$.
The law can also be independent Bernoulli of parameter $p$.
Use $J_i=\sum_{j<i} B_j$ as in LP. Given $3\nmid Q$, put
$$
       P=2^t Q,\qquad
       Z=-\sum_{i<t}B_i 2^i3^{-1-J_i}\pmod P .
$$
This time $Q$ can be even.

**Lemma 2.** For the fixed-count law there exists $\kappa>0$ such
that, uniformly for $Q\le2^{\kappa t}$, every output residue $A\bmod Q$
and every interval $J$ of consecutive positive integers of size
$|J|\ge P\,2^{-\kappa t}$, we have
$$
 \mathbb E\#\{v\in J:\ v\text{ has the given word of }t\text{ bits},
                     \ T^t v\equiv A\bmod Q\}
               =\frac{|J|}{P}(1+O(t^{-2})).                     \tag{4}
$$
The given word in the count is the entire sampled word including
its fixed bits. Constants depend only on $\epsilon$ and the compact
parameter interval.

**Proof.** By the affine formula TEA (4), the two conditions on
$v$ are equivalent to
$$
                         v\equiv Z+2^t3^{-J_t}A\pmod P .          \tag{5}
$$
Indeed reduction modulo $2^t$ first ensures the parities.
The translated term is fixed at given count. We prove
$$
 \sum_{1\le f\le 2^{\lambda t}}
  \mathbb E\left|\mathbb E[e(fZ/P)\mid\mathcal R]\right|
                                  \ll t^{-3}                    \tag{6}
$$
for some $\lambda>0$ and $Q\le 2^{\lambda t}$, with $e(x)=e^{2\pi i x}$
and the adjacent-pair record $\mathcal R$ of LP. Only positive
integer frequencies are used. In particular there is no question
of inverting denominators divisible by a factor of $Q$.

Here are the details of adapting the prescribed-ends case of LP.
Use $n=t$ in LP, and a fixed large number $K$ of windows. To avoid
conflict with LP's notation for the fixed suffix we use $n$ for
the word length in the rest of this proof. At pair start $i$ put
$r_i=n-i$ and take $z_i$ to be the centered representative of
$f3^{-1-J_i}$ modulo $2^{r_i}Q$, $x_i=z_i/(2^{r_i}Q)$.
The integer and normalized recurrences of LP (6) become
$$
  3^{a_i}z_{i+2}=z_i+2^{r_i-2}Q c_i,\qquad
  3^{a_i}x_{i+2}=4x_i+c_i,\qquad a_i=J_{i+2}-J_i.
$$
The pair factor and LP (7) are unchanged. In LP §3 a zero carry
still removes a power of three exactly. At the first nonzero carry
after a long gap, $v_3(z_j)=v_3(c_j)<a_j$ as $Q$ is a unit at three.
In LP (11) the sum is now multiplied by $2^{n-j-l}Q$ where $l$
is the length of the short continuation read there. Its valuation
and the order test determining $j$ are unchanged. Thus LP (9),
including its uniformity in the preceding history, holds with
the same constants.

Use the windows, endpoint tests and lists of LP (14)–(15), with
$L=c_1 N/K^2$, requiring $\log Q\le L$. Work with $0\le f\le 2^L$.
For two frequencies with a common window description the $Q$
in the carry terms is common, so these terms again cancel.
Using the notation of LP (16), the comparison gives
$$
  3^{B^*_l}u_l\equiv P_0\pmod{2^{r_l}},\qquad
  \log |u_l|\le r_l-\gamma(B^*_l-A_l)+M_0+\log Q .
$$
Here $P_0$ is the product of the positive frequency differences
over the nonseparating windows. The congruence uses only the
power of two, and the size bound uses the full modulus.
No other use of the old denominator is required. In particular
LP (18)–(19) hold with $M_0$ increased by $\log Q$, and the added
coordinate in LP (21) satisfies
$$
 W_1-P_0=2^{r_1} C_0,\qquad
 \log|C_0|\le\gamma A_1+M_0+\log Q+1,\qquad
 v_3(W_1-P_0)=v_3(P_0).
$$
The increased $M_0$ is still arbitrarily small compared with
the window width on decreasing $c_1$. The product in LP (22)
retains its fixed negative exponent times $N$, and the height
in LP (23) is still at most exponential in $n$. Hence LP §4.3
with its qualitative Evertse input gives the same positive
proportion of separating windows for all large $n$.

The coding by distances in LP (26)–(28) is unchanged. There is
one common fixed $Q$ for each application. Choosing $K$ large,
then $c_1$ small, gives (6) with any sufficiently small fixed
$\lambda>0$, including the $O(\sqrt N)$ conditioning cost.
Apply the interval estimate LP (30) with test denominator one
and both signs of these integer frequencies, after removing
complete periods from $J$. With $\kappa<\lambda/4$ the additive
smoothing error relative to $|J|/P$ is exponentially small. This
gives (4). $\square$

## 3. Selecting the time and the two strings

Take $0<\eta<10^{-3}$, decreasing it if necessary. We use the
parameters of TEA §§3–4 through the choice of $\alpha$ and
$\delta$. In particular
$$
 \begin{gathered}
   p_0<p<0.633,\quad \mu=\gamma p-1,\quad h=H_2(p)>0.949,\quad
   \mu,\ h_0-h<\eta/100,\\
   0<\alpha<\mu/100,\qquad \delta=10^{-4}\alpha,\qquad
   \lambda_0=\mu/10 .
 \end{gathered}                                                     \tag{7}
$$
Here $\lambda_0$ is the parameter called $\lambda$ in TEA (11).
In particular the constant $c_2>0$ of TEA Lemma 4, with $C=10^6$,
is fixed before the choice of $r$ below.

Under independent Bernoulli $p$ on the first $n$ bits use
$$
 J_i=\sum_{0\le j<i} B_j,\qquad L_i=\gamma J_i-i,\qquad
 V_i=\tfrac13\sum_{0\le j<i,\ B_j=1}2^{-L_j}.
$$
Call an interval of bits regular if its proportion of ones is
in $[p-\xi,p+\xi]$, with $\xi>0$ so small that
$p-\xi>p_0$ and $\gamma(p-\xi)>1+\mu/2$.
The probability that any interval of length at least $n/5$
in the first $n$ bits fails regularity is $O(2^{-\tau n})$
for some $\tau>0$. In particular on regularity all long
prefixes have $L_i\ge\mu i/2$.

Use the two exclusions in TEA (11), with $q=\lfloor rn\rfloor$
and $\lambda'=\mu r/1000$. Recall that the excluded event for a
substring starting with a one is the existence of another path
with the same odd count, the same ternary class, a different
last letter and a total length at most the original plus
$\epsilon_0$ times the count. In TEA the last letter includes
any final zeros of the substring.

* For substrings ending after $n$ and by $n+q$ we can require
  the exclusion for **all** continuations. Its failure costs
  $O(2^{-\tau n})$ after decreasing $\tau$ and taking all
  sufficiently small $r>0$, by the second test of TEA (11).
  The threshold here is $\lambda_0 n$, independent of $r$, and
  the union over continuations costs at most $(1-p)^{-q}$.
* For substrings ending by $n$ of length at least $n/2$, impose
  regularity first. Their counts are then at least
  $(p-\xi)n/2$. The same bound $O(2^{-\tau n})$ follows from
  TEA (9), decreasing $\tau$ again.
* For shorter substrings ending by $n$, TEA (9) gives failure
  probability $O(2^{-\tau_r n})$ for some $\tau_r>0$ at the
  threshold $\lambda'n$. This exponent need not exceed $r$.
  We handle this case separately in §4.

Fix $\kappa$ from Lemma 2 with $\epsilon=1/6$ and this compact
range of regular proportions. Choose $r>0$ satisfying the
requirements for TEA (11) and
$$
       r<\tfrac1{100}\min(\delta,\kappa,c_2,\tau,h-0.945).
                                                                    \tag{8}
$$
Take $0<c<\mu r/10^5$ sufficiently small. All estimates below are uniform on further decreasing $c$. Set
$$
 n=\left\lfloor\frac{\log X}{1+\mu}\right\rfloor,\quad
 s=\lfloor q/2\rfloor,\quad t=n+s,\quad
 m_0=\lfloor pn\rfloor,\quad m=m_0+\lfloor s/\gamma\rfloor .
$$
We prescribe a string of length $s$ at positions $n$ through
$t-1$ with exactly $\lfloor s/\gamma\rfloor$ ones. The first
$n$ bits will have count $m_0$. Thus
$$
            L_t=\gamma m-t=\mu n+O(1),\qquad
            2^{L_t}2^n\asymp X.                                 \tag{9}
$$

Write $b=3^g b'$ with $3\nmid b'$ and fix a witness to compatibility
in (1), with central value $a_*$ and leftmost value $z_*$.
The string ends in $w_-$. Immediately before it use $g$ letters
(one followed by zeros, counted by total length) with output
class $z_*\bmod 3^g$. Indeed from an odd or even unit $z_*$
go backwards by $x\mapsto(2^d x-1)/3$ a total of $g$ times.
At each step one of $d=1,2$ makes this an integer and replacing
$d$ by $d+2$ if necessary makes it a unit, since for $w=(2^d x-1)/3$
the other choice gives $4w+1$. Each inverse value is positive
and odd. The letters in forward order have total length at most
$4g$. They fix the desired output class by TEA §4.
The combined suffix costs $4g+k_-\le s/10$ for large $n$,
so one can fill the remaining places to give the stated count.
Fix any one such filling.

The marked leftmost vertex now agrees with $z_*$ modulo $3^g$.
The last $k_-$ steps have the prescribed bits, hence map this
agreement to $a\equiv a_*\bmod 3^g$ by the affine formula.
There is a one before the marked segment, so its leftmost vertex
is a unit even when $g=0$. For the remaining congruence and the
future word impose just
$$
              T^t v\equiv a_*\pmod Q,\qquad
              Q=\operatorname{lcm}(b',2^{k_+}).                 \tag{10}
$$
Then $3\nmid Q$, $\log Q\le 2c\log X$, and the parities of
the next $k_+$ steps are fixed by (10).

## 4. Why the shorter tests still hold after selection

Let $I_0$ be the middle half of $I$ and put
$J=2^{-L_t}I_0\cap\mathbb Z_{>0}$. Write $\Delta=|J|/(2^tQ)$. By (9),
$$
        v\asymp 2^n\ (v\in J),\qquad
        \Delta\gg 2^{-s} X^{-3c}\ge 2^{-rn}
                       \quad\text{for large } n .                \tag{11}
$$
The last bound holds even after absorbing any fixed factor.
Also $|J|<2^t$ for large $n$. When the first $n$ bits are
sampled, with the string in §3 appended, there is at most one
$v\in J$ with that word and (10). Write $E$ for its existence.

At count $J_n=m_0$, an event depending only on the bits outside
a **fixed** free interval of at least $n/5$ of the first $n$ bits
and on the count inside it, and requiring that count to be regular,
has probability multiplied by $\Delta(1+O(n^{-2}))$ on intersection
with $E$. To see this, condition on everything outside and on
that count. The remaining order is uniform, and (8), (10), (11)
allow (4). In this assertion the event can include $J_n=m_0$
itself. All probabilities here are with respect to the original
independent law, before imposing that total.

Impose $J_n=m_0$ and the barrier $L_i\ge\mu i/2$ through
$\lfloor n/2\rfloor$, with regular count on the last $\lfloor n/4\rfloor$
bits. This has probability $\gg n^{-3/2}$ by TEA (10) and
the regularity bound. With that last quarter as the free interval
we obtain probability $\gg\Delta n^{-3/2}$ also imposing $E$.
Delete failures of regularity anywhere on intervals of length at
least $n/5$, and the first two exceptional events of §3. These
cost $O(2^{-\tau n})$ altogether, negligible by (8), (11).
The barrier now holds through $n$.

For each shorter substring in the third test of §3, at least
one of the first or last $\lfloor n/4\rfloor$ bits as a whole
is disjoint from it. Fix such a quarter before sampling.
The event of a failure for that substring, together with total
count $m_0$ and a regular count in that quarter, uses the quarter
only through its count. Discard the barrier and further tests
for this upper bound. Its intersection with $E$ therefore has
probability at most $O(\Delta 2^{-\tau_r n})$. A polynomial
union costs $o(\Delta n^{-3/2})$. This is the step that prevents
a loss of $1/\Delta$ in the short-substring estimate.

Each word of the given count has probability $O(2^{-hn})$.
Distinct words give distinct sources. For all the retained words
$V_t=O_p(1)$ by the barrier and $s\le q\ll\mu n$. Since
$T^t v=2^{L_t}(v+V_t)$, the buffer in $I$ ensures $a\in I$.
We have at least
$$
                   \gg\Delta n^{-3/2}2^{hn}                     \tag{12}
$$
distinct sources, with the exclusions in TEA (11) for their
actual continuations through $n+q$.

## 5. All arrivals and the maximizing paths

Use TEA §§4–6 for all observations $y=T^l v$ with
$n\le l\le n+q$. We detail the uniformity needed here.
The lift condition $2^n\le v<2^{n+1}$ of TEA was used for
finding the run of ones and for bounds by constant multiples
of $2^n$. We do not use that run. By (11) the latter bounds
hold, and
$$
 \begin{aligned}
  |L_l-\mu n|&\le2rn,\qquad V_l=O_p(1),\\
  2^{(1+\mu-2r)n}&\le y\le2^{(1+\mu+2r)n},\\
  \log_3 y&=J_l-(l-n)/\gamma+O(1).
 \end{aligned}                                                     \tag{13}
$$
The slack for the constants in the second line follows from
$-q-O(1)\le L_l-\mu n\le(\gamma-1)q$. At fixed $l,J_l,y$
there are only $O_p(1)$ choices of $v$, since
$v=2^{-L_l}y-V_l$. Thus deleting an exceptional set for even
one observation costs at most a polynomial times its cardinality.

The exceptional target sets in TEA Lemma 4, (22) and §6 have
total cardinality
$$
                O(2^{(h-c_2)n}+2^{0.945n}).
$$
The estimates are over all targets, before the restrictions here.
In particular the limiting errors in TEA (21) are chosen once
for a fixed $n$. By (8), (11), the deletions cost less than half
of (12) for large $n$. The proofs of TEA (14)–(18) now apply
unchanged, since they use only the two thresholds of TEA (11),
the barrier and (13). Every remaining observation is nonperiodic
and has the power descent of TEA §6.

For clarity, write $R=2^{\lceil1.005 n\rceil}$ and
$L=400000\lceil1.005 n\rceil$. No path from $[1,R]$ to an
observation has length at least $L$, by the late-image deletion
in TEA §5.1. Every path to it has slope below
$G_+=2^{(\mu+4\alpha)n}$, and a path entering by a different
last bit from the marked history has slope below
$G_-=2^{(\mu-\delta)n}$. This is TEA (16) up to time $L$.
For a source above $R$ the slope is at most $y/R<1$ by
positivity of the affine offset, so the two conclusions in fact
hold at arbitrary times.

Take
$$
                  \beta=\frac{1+\delta/5}{1+\mu}.
$$
Then $1-\eta<\beta<1$, and $v<X^\beta\le 2^{(1+\delta/4)n}<R$
for large $n$. For any path to $y$ from $x\le X^\beta$ we have
$y>X^\beta$ by (13). Its length is positive and less than $L$.
Each suffix ends at $y$, so by the offset bound in TEA §5.2 its
slope $g_x$ satisfies
$$
           g_x x\ge y-LG_+/3\ge y/2,\qquad
           g_x\ge y/(2X^\beta)>G_- .                            \tag{14}
$$
The last inequality uses $2r+\delta/4<\delta$. Hence the
last bit agrees with that of the marked history. The branch
is injective, so the preceding vertex agrees as well.
Iterating at the earlier observations proves (3) and the
common path assertion, since the marked segment lies wholly
in the observation interval. Also
$$
       x\ge y/(2G_+)\ge 2^{(1-2r-4\alpha)n-1}\ge X^{1-\eta}.
$$

The slope from $v$ to $y$ equals $2^{L_l}$. A maximizing path
exists because a competitor of at least this slope has source
at most $y2^{-L_l}=v+V_l<X^\beta$ and length below $L$.
All maximizers therefore pass through the preceding marked
vertex whenever it exists. The slope is multiplied by the
same positive factor upon extending every path to this predecessor.
It follows that the maximizing paths are precisely the stated
extensions, including every tie.

Finally $t-k_-\ge n+q/6$ and $t+k_+\le n+q$ for large $n$.
For all marked vertices TEA (15), (23) and its lower bound give
$$
 \begin{aligned}
  2^{-n}&\ll d(u_i)\ll 2^{-n+5\alpha n},\\
  0&\le d(u_i)/d(z)-1\ll n\,2^{-\delta n/2},\\
  u_i d(u_i)/\rho_j(u_i)&\gg n^{-2}2^{\mu rn/100}
                     \qquad(0\le j\le\log_3 u_i+rn/100).
 \end{aligned}
$$
The last line uses $v\asymp2^n$. The estimates and descent imply
(2) and its stated time bound by our choice of $c$, decreasing
it if necessary. Lastly (12) with the multiplicity bound gives
$2^{(h-r)n}/n^{O(1)}$ or more different $a$, enough since
$(h-r)/(1+\mu)>h_0-\eta$. This completes the proof. $\square$
