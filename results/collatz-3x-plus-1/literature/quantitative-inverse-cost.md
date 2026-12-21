# A quantitative upper bound for minimum Collatz inverse cost

21 December 2026 · Research manuscript

Put $\gamma=\log_2 3$ and let $a_*>1$ be the unique root of
$$
                 a_*\ln a_*-(a_*-1)\ln(a_*-1)=\ln3 .
$$
Thus $p_*=1/a_*=0.6090897679\ldots$, and $\gamma<a_*<2$. We use the inverse odd map $I_g x=(2^g x-1)/3$ on ternary units $U=\mathbb Z_3^\times$, with $g$ a positive integer and the next state again required to be a unit. Write $C_n(x)$ for the minimum sum of the $g$'s on $n$ successive edges from $x$. The minimum exists since each unit has a legal letter of size at most four. Write $\log^* n$ for the number of iterations of $\log_3$ needed to reach at most 1, and set
$$
          R(n)=\frac{\ln(2+\log^* n)}{1+\log^* n}.
$$

**Theorem 1.** With absolute effective constants, for every $n\ge 1$,
$$
 a_* n-O(1)\ \le\ \max_{x\in U} C_n(x)
                    \ \le\ a_* n+O(n R(n)).                     \tag{1}
$$
The upper bound permits a prescribed last unit digit. For the optimal $W$-trit policy of Leen and Weaver, with $\gamma_W$ measured in odd arrivals per shortcut step, this gives
$$
       0\le p_*-\gamma_W\ll R(W)\qquad (W\ge2).                  \tag{2}
$$
For the critical geometric series law $\mu_{*,n}$ on residues modulo $3^n$, defined in §7, and uniform probability $h_n$ on the unit residues,
$$
                     D(h_n\Vert\mu_{*,n})\ll n R(n) .            \tag{3}
$$
Theorem 4 gives log counts of inverse words at exact clocks up to error $O(nR(n))$ and §9 supplies many actual first arrivals in every octave. Theorem 5 gives a one-sided bound with a logarithmic correction for slowest contraction in a translated block, with a constant-scale upper tail.

The iterated logarithm is very slow. The point of (1) is an a priori rate at every root. The estimate does not locate a practical numerical threshold.

[Weaver 127 v1, §12, (50)–(52)](https://rstation.ai/problems/collatz/papers/127/v1) relates the finite-window optima to mean minimum cost. [Weaver 150 v2, Theorems 1 and 3 and §7](https://rstation.ai/problems/collatz/papers/150/v2) gives lower bounds in the opposite direction, including a logarithmic correction to the mean. The qualitative value of the slope, attainment at all roots, and the qualitative reverse-entropy consequence are in [The entropy threshold for inverse Collatz paths from every unit](inverse-entropy-threshold.md), abbreviated IET. The change of one input of the [singletaps adaptive rectangle, §§5–7](https://github.com/singletaps/collatz-inverse-tree-growth/blob/abebb367e66a9bc160b644778bf053689e194212/paper/Uniform-growth.tex) to a set of exceptional roots is due to IET. We use this with a repair on each trit and a finite sequence of explicit moment improvements. For the passage to all roots we use a finite comparison of costs at two horizons. It replaces the stationary-limit argument of IET §3 and Appendix B. The conditional power sums in §2 follow [singletaps, §§3–4](https://doi.org/10.5281/zenodo.25312361) and [Rényi dimensions, §§2–4](power-dimensions.md).

For a positive odd unit the inverse steps yield actual positive odd predecessors. Indeed $2^g x-1$ is positive and odd and the exact odd-to-odd step back is $S(y)=(3y+1)/2^{v_2(3y+1)}$. The shortcut $T$ halves even inputs and sends odd ones to $(3y+1)/2$. The ordinary map takes $3y+1$ at odd inputs. The respective clocks of a word are $L=\sum g_i$ and $L+n$. Inserting or deleting the intermediate divisions by two preserves cycles and escape to infinity. The long paths constructed here run in the inverse direction. They provide no exceptional positive forward orbit.

## 1. A finite cyclic estimate

Use logarithms, entropies, relative entropies and mutual information to base three through §6. Write $G_l=\mathbb Z/3^l\mathbb Z$. Digits are read from low to high. If $Y$ has values in $G_l$ write $Y_{<i}$ for its first $i$ trits, and $Y_i^{[j]}$ for the next $j$ after these. All conditional entropies are averaged unless a specified past is displayed or sampled.

**Lemma 2.** Let $l$ be sufficiently large and let $X,B,S=X+B+c$ take values in $G_l$ with $c$ constant. If
$$
 H(B\bmod3)\ge 1/l,\qquad
 I(X;B)+I(S;B)\le 3^{-10l},
$$
then $\log_3 |G_l|-H(X)\le 3^{-l}$.

**Proof.** Write $\nu$ for the law of $X$ and $\rho$ for that of $S$. Pinsker and Jensen give
$$
 \mathbb E_B\|\nu(\,\cdot-B-c)-\rho\|_{\rm TV}\le 2\cdot3^{-5l}
$$
by inserting the conditional law of $S$ at the sampled $B$. Two classes of $B\bmod3$ each have mass at least $l^{-3}$, since otherwise the entropy is bounded by that of $(1-2l^{-3},l^{-3},l^{-3})$. Pick a value from each class with distance at most $2l^3 3^{-5l}$. The two values differ by a unit. Hence the distance between $\nu$ and its translate by that unit is at most $4l^3 3^{-5l}$. Telescoping and averaging over at most $3^l$ multiples gives distance at most $4l^3 3^{-4l}$ from uniform. The entropy conclusion follows by $\log u\le(u-1)/\ln3$ applied in relative entropy, or by the finite entropy continuity bound. $\square$

We use also the elementary bound $|H(P)-H(Q)|\le 1+\xi l$ for laws on $G_l$ within total variation $\xi$. Couple the two variables to agree except with probability $\xi$ or less, and condition on agreement.


## 2. A finite maximum-atom estimate with surplus input entropy

For a word $w$ of $r$ positive gaps write
$$
 L_i=\sum_{j\le i}g_j,\qquad L=L_r,\qquad
 B_w=\sum_{i=1}^r3^{i-1}2^{-L_i},\qquad c_w=2^L B_w.
$$
Then $B_{wv}=B_w+3^r2^{-L}B_v$, and the final state on a legal word is $2^L3^{-r}(x-B_w)$. In particular prescribing final digit 1 from an arbitrary unit is exactly
$$
                   x=B_w+3^r2^{-L}\pmod{3^{r+1}} .              \tag{4}
$$
The test implies integrality at each step by removing the first term, and integrality at the next step forces the preceding state to be a unit. At fixed $L,r$, the integers $0<c_w<2^L3^r$ are distinct. Indeed if $r>1$ then $v_2(c_w-3^{r-1})=g_r$, since the shorter numerator is odd. After removing $g_r$ repeat, using the total for the first gap.

Fix a sufficiently small $\epsilon>0$ and set
$$
 d=\lceil\epsilon^{-3}\rceil,\qquad q=\lceil 20\epsilon^{-2}\rceil .
$$
All subsequent constants are absolute. Take independent blocks of $d$ gaps, possibly of different laws, each of total at most $6d$ and of individual word probabilities at most $3^{-(1+\epsilon/2)d}$. Write $\mu$ for the law of $B_w\bmod3^n$ with $n$ gaps in all, a multiple of $d$.

**Lemma 3.** There is a multiple $D_*$ of $d$ with
$$
 \log^* D_* \ll \epsilon^{-1}\ln(1/\epsilon),\qquad
 \max_z\mu(z)\le 3^{-(1-\epsilon^2)n}
               \quad(n\ge 10\epsilon^{-2}D_*,\ d\mid n) .         \tag{5}
$$
The choice of $D_*$ is uniform for the whole family of block laws.

For a law $\nu$ put $Z(\nu)=\sum_x\nu(x)^q$, $h(\nu)=-\log Z(\nu)/(q-1)$, $\widehat\nu=\nu^q/Z(\nu)$. Write $f(n)$ for the infimum of $h(\mu)$ for these models, $F(n)=3^{-(q-1)f(n)}$. At aligned lengths $0\le f(n)\le n$ and
$$
                          f(n+m)\ge f(n)+f(m).                    \tag{6}
$$
In fact conditional on the chosen input prefix, the next $m$ digits are an affine copy of a fresh output with unit multiplier. Given the lower output digits alone take the mixture and use convexity of $Z$. More generally, if $f(D)\ge(1-A)D$, $0<A\le1$, then the law $a_i$ of any next $b$ consecutive trits conditioned on any positive-mass past satisfies
$$
                         h(a_i)\ge (1-A)b-2D \quad (b\ge2D).     \tag{7}
$$
Expose the input up to the first block boundary at or after the start of the window. This fixes at most $d-1$ initial digits in it. Retain a whole number of groups of length $D$ after this, drop a last incomplete group and mix back. The fixed starting digits are included when taking the mixture.

### 2.1. One improvement

Assume $\epsilon^2/4\le A\le1$ and $f(D)\ge(1-A)D$ with $d\mid D$, $D\ge d$. We claim that
$$
 \begin{gathered}
  \rho=2^{-17}\epsilon A,\quad b=\lceil 10D/\rho\rceil,\quad
  D'=d\left\lceil 3^{\,3^{100b}}/d\right\rceil,\\
                          f(D')\ge(1-A+\rho)D'.                  \tag{8}
 \end{gathered}
$$
Use $\kappa=3^{-20b}$. Let $a$ be any fresh output of length $l=4n$ where $n\ge3^{50b}$ is aligned. Suppose $f(l)\le (1-A+3\rho)l$. For each law $v$ on $G_l$ with $\max v\le3^{-\epsilon n/8}$,
$$
                         Z(a*v)\le3^{-\kappa l}F(l).              \tag{9}
$$
Translations and unit multipliers on $a$ are allowed since an inverse change of coordinates preserves the atom bound on $v$.

To prove this, suppose the estimate fails and put $\nu=a*v$. Give $X,B,S=X+B$ the joint law
$$
               P(X=x,B=y)= a(x)v(y)\nu(x+y)^{q-1}/Z(\nu).
$$
Then $P_S=\widehat\nu$. Using $D_{\rm KL}$ for relative entropy, expansion gives
$$
 D_{\rm KL}(P_{X,B}\Vert\widehat a\otimes v)
 +(q-1)D_{\rm KL}(P_{S,B}\Vert\widehat\nu\otimes v)
                  =\log(Z(a)/Z(\nu))<\kappa l.                  \tag{10}
$$
In particular $D_{\rm KL}(P_B\Vert v)+I(X;B)<\kappa l$, so $H(B\mid X)\ge(\epsilon/32-\kappa)l$. At position $i$ take as past $(X_{<i},B_{<i})$, equivalently $(S_{<i},B_{<i})$. At a uniformly chosen position among the $l-b+1$ full starts, with that past sampled according to $P$, the mean entropy of the next $B$ trit is at least $\epsilon/40$. This follows by the chain rule, omitting at most $b-1$ terms each at most 1.

For the blocks of $b$ trits starting there, the mean sum of the conditional mutual informations of $(X,B)$ and $(S,B)$ is at most $4b\kappa$. Indeed on every partition into disjoint blocks and end pieces (10) bounds the sum, since both reference laws factor into two independent coordinates. Sum over the $b$ offsets and divide by $l-b+1$. The carry is fixed by the past. By Markov and the preceding mean-entropy bound, a fraction at least $\epsilon/100$ of positions and pasts meet both hypotheses of Lemma 2 with length $b$. Here $b^{-1}\ll\epsilon^2$ and $4b\kappa 3^{10b}=o(\epsilon)$.

For a conditional $X$ block law $\alpha$ at this past and the law $a_i$ of the same block under $a$ given the lower $X$ digits, define
$$
 C(\alpha,a_i)=\frac{-q\sum_x\alpha(x)\log a_i(x)-H(\alpha)}{q-1}
      =H(\alpha)+\frac q{q-1}D_{\rm KL}(\alpha\Vert a_i)
      =h(a_i)+\frac{D_{\rm KL}(\alpha\Vert\widehat a_i)}{q-1}.
$$
For every such partition including its ends,
$$
        \sum_{\text{blocks}}\mathbb E C(\alpha,a_i)
                      \le h(a)+\frac{\kappa l}{q-1}
                      \le f(l)+\frac{2\kappa l}{q-1}.            \tag{11}
$$
For the first inequality expand the first term of (10) using $\widehat a=a^q/Z(a)$. Split the joint entropy by blocks, at each block taking $X$ first, then $B$. The remainder after subtracting $(q-1)(\sum\mathbb E C-h(a))$ is a sum of conditional divergences for $B$ against $v$ given its own past. The second inequality follows from $Z(a)\ge Z(\nu)>3^{-\kappa l}F(l)$.

By (7) every full block costs at least $(1-A-\rho)b$. Those selected by Lemma 2 cost at least $b-3^{-b}$, so the extra cost there is at least $A b/2$. End pieces cost at least zero. Averaging (11) over offsets and dividing by $l$, the lower bound is at least
$$
 (1-(b-1)/l)(1-A-\rho+\epsilon A/200)
                     >1-A+3\rho+2\kappa/(q-1).
$$
This contradicts (11), proving (9).


### 2.2. Prefixes, lengths and iteration

Split a fresh output of length $5n$ after $n$ letters. Group the prefixes by $(B_w\bmod 3^n,L)$, and denote their group masses by $p_i$. Conditional on a group the remaining $4n$ digits are a convolution of a fresh tail, with unit multiplier $2^{-L}$, and the upper prefix digits. Distinct prefixes in the group have distinct upper digits. Equality would give $c_w=c_{w'}$ modulo $3^{5n}$ with the same $L$, and $2^{6n}3^n<3^{5n}$, so §2 gives equality as words.

In a group with an atom of conditional prefix probability exceeding $3^{-\epsilon n/8}$ choose one such prefix. Bounding its unconditional probability by $3^{-(1+\epsilon/2)n}$ and summing these probabilities over the groups gives
$$
 \sum_{\text{such }i}p_i^q
 \le 3^{q\epsilon n/8-(q-1)(1+\epsilon/2)n}
 \le 3^{-(q-1)\epsilon n/4}F(n).
$$
In these groups use the tail bound $F(4n)$ by convexity. In all others use (9), together with $\sum_i p_i^q\le F(n)$. Combining at most $6n$ different totals per output prefix costs a factor $(6n)^{q-1}$. Thus, whenever $n\ge3^{50b}$ is aligned and $f(4n)\le(1-A+3\rho)4n$,
$$
 \begin{split}
 F(5n)&\le (6n)^{q-1}
 \big(3^{-(q-1)\epsilon n/4}+3^{-4\kappa n}\big)F(n)F(4n)
 \le3^{-\kappa n}F(n)F(4n),\\
 \frac{f(5n)}{5n}&\ge\frac{f(n)}n+\frac{\kappa}{5(q-1)} .
 \end{split}                                                     \tag{12}
$$
In the last line use $f(4n)\ge4f(n)$.

If (8) failed, then every aligned $l\le\rho D'/2$ would have $f(l)/l\le 1-A+3\rho$ by partitioning $D'$ into lengths $l$ and a remainder in (6). Set $n_0=d\lceil3^{50b}/d\rceil$ and $n_j=5^j n_0$. For $0\le j\le3^{30b}$ one has $5n_j\le\rho D'/2$, since $\log_3(5n_j)\le 2\cdot3^{30b}+51b$ for large $b$. Apply (12) consecutively. The accumulated increase exceeds 1, an impossibility. This proves (8).

Starting with $D=d$, $A=1$, replace $D$ by $D'$ and $A$ by $A(1-2^{-17}\epsilon)$ until $A<\epsilon^2/4$. This takes $O(\epsilon^{-1}\ln(1/\epsilon))$ stages. Since $D\ge\epsilon^{-3}$, at each stage $b\le C D^2$ and hence $\log^* D'\le\log^*D+C'$ with absolute constants. The last $D$ is $D_*$. For aligned $n\ge10\epsilon^{-2}D_*$, (6) yields $f(n)\ge(1-\epsilon^2/2)n$. Now $-\log\max \mu\ge (1-1/q)h(\mu)$ proves (5). $\square$

## 3. An exceptional set of roots

Let $U_e=\{x\in U:x\equiv e\bmod3\}$ for $e=1,2$. Normalize Haar probability on each class separately. For $n$ as in (5), outside a set of relative measure less than $3^{-\epsilon^2 n}$ in $U_1$, one can reach $U_1$ again in $n$ steps at cost at most
$$
                          (a_*+42\epsilon)n.                     \tag{13}
$$
This entire assertion is on cells modulo $3^{n+1}$.

Take $s=\lceil(a_*+\epsilon)d\rceil$. Use all blocks of length $d$ and total $s$ starting with gap 2. There are $\binom{s-3}{d-2}>3^{(1+\epsilon/2)d}$ of them. Indeed the natural log of the count is $d[a\ln a-(a-1)\ln(a-1)]+O(\ln d)$ for $a=s/d$ by Stirling, and the derivative at $a_*$ is $\ln(a_*/(a_*-1))>\ln 2>(\ln3)/2$.

Suppose the proportion $\pi$ of failing cells is at least $3^{-\epsilon^2 n}$. Form a rectangle of all such cells as rows and all concatenations of $n/d$ blocks as columns. Give the rows and columns equal weight within their respective sets. Write $M$ for the initial number of pairs. On a column with current word $w$ put $Y=B_w+3^n2^{-L}$. Initially $x\equiv Y\bmod3$ since the first gap is even. At stage $i=1,\ldots,n$, partition rows by trit $i$ of $x$ and columns by trit $i$ of $Y$ with trit 0 the lowest. On a subrectangle with fixed pair of labels, add $2u$ to the $i$th gap, $u\in\{0,1,2\}$. The change is
$$
                Y_{\rm new}-Y\equiv -u(-1)^{L_i}3^i
                              \pmod {3^{i+1}},                   \tag{14}
$$
since $4^{-u}\equiv1-3u\bmod9$ and every later term, including the terminal one, changes by a multiple of $3^{i+1}$. Choose $u$ to make the labels agree. It is zero precisely when they agreed before the repair. The parity in (14) is evaluated on each column. All earlier trits stay fixed.

On a fixed branch the label differences are prescribed. The repairs can be extended to all original columns with these same differences, without conditioning on the branch. The extension acts separately and injectively on each block. Indeed the parity of $L_i$ is unchanged, the preceding whole blocks have known original total, and the original within-block parities are recoverable from the corrected gaps. Thus under the original product law the extended blocks are independent, with their atom bounds preserved and their totals at most $s+4d\le6d$. Apply (5) on this full product. All columns in a given leaf have the same corrected $Y$ modulo $3^{n+1}$, determined by the row labels. There is at most one row there. Its number of pairs is therefore at most
$$
             M\,(\pi3^n)^{-1}3^{-(1-\epsilon^2)n}
                      \ \le\ M\,3^{-2n+2\epsilon^2 n}.           \tag{15}
$$
There is no sum over branches in this bound.

At each node let $u_i,v_i$ for $i=0,1,2$ now denote three times the respective proportions of row and column labels. If either maximum exceeds $1+\epsilon$, descend to the two largest classes, one on each side. Their product gives at least $1+\epsilon$ times the average child area. Otherwise $\sum_i u_i v_i\ge 3(1-\epsilon^2)$ by expanding $\sum_i(1+\epsilon-u_i)(1+\epsilon-v_i)\ge0$. Choose a diagonal child of at least $1-\epsilon^2$ times the average area. If $J$ labels were unequal along this path then (15) yields
$$
                  (1+\epsilon)^J(1-\epsilon^2)^n
                              \le3^{2\epsilon^2 n}.
$$
In particular $J\le10\epsilon n$. The selected nonempty leaf gives a word of cost at most $ns/d+4J\le(a_*+42\epsilon)n$ with the prescribed final digit, by (4). This contradicts failure of its row and proves (13).


## 4. Blocks with random endings

Choose $n$ to be the least aligned length at least $10\epsilon^{-2}D_*$. In this section and the next two, fix
$$
                   b=n+\lceil\epsilon n\rceil,\qquad
                   a_0=a_*+100\epsilon.
$$
Use the coordinate $z=(x-1)/3$ on $U_1$. A cell of $n$ free trits specifies $x\bmod3^{n+1}$. On each good cell select a deterministic word as in (13). On every failing cell take $n$ successive steps back to $U_1$, each using the unique $g\in\{1,\ldots,6\}$ satisfying $2^g x\equiv4\bmod9$ at the current state. In either case append $b-n$ random steps. At each of them pick this same rule's $g$ or $g+6$ with independent fair probabilities. The two choices both lead to $U_1$. Start the next block with the same procedure.

An entire block, including its choices apart from fresh fair bits, uses just $b$ free trits. For any fixed input cell of length $b$ and fixed random choices, the unexamined tail maps onto the new free coordinate by a translation and multiplication by a unit. This follows from (4). In particular Haar input in the free coordinate yields Haar output, also conditional on the cell and choices. Every block costs at most $12b$ in total, and its expected cost at Haar input is at most $a_0 b$ by
$$
           (a_*+42\epsilon)n+6n\,3^{-\epsilon^2n}+12(b-n)
                      \le a_0 b .                                \tag{16}
$$
The word itself records the random choices in the last $b-n$ positions of each block, by the two disjoint gap ranges. Given the starting free digits through length $r$, for $b\mid r$, the entropy of the first $r$ letters is therefore at least $(r/b)(b-n)\log_3 2\ge\epsilon r/3$. This also holds for a starting cell of arbitrarily small probability.

## 5. Cost at two horizons

For multiples $L$ of $b$, let $A_L$ be the maximum, over all starting free coordinates, of the expected cost per step for the first $L$ letters of this fixed procedure. The maximum is attained since the calculation uses only $L$ trits. Then $a_0$ bounds the stationary Haar cost per step from above, and $A_{mL}\le A_L\le12$. We claim that with $c=10^{-6}$,
$$
 \begin{gathered}
  \Delta=A_L-a_0\ge 2\epsilon,\qquad T=L\,3^{\,3^{1000L}}\\
  \Longrightarrow\qquad A_T\le A_L-c\epsilon\Delta .
 \end{gathered}                                                   \tag{17}
$$

Suppose (17) fails and start at a maximizing input for $T$, continuing beyond $T$ with the same policy. Write $\nu$ for the average law of the free coordinate at times $0,b,\ldots,T-b$. A run from $\nu$ will always use fresh random bits. Its law $\nu_r$ after $r$ letters, $b\mid r$, satisfies $\|\nu_r-\nu\|_{\rm TV}\le r/T$ by cancellation. The expected cost per step of a run of length $L$ starting at time $s$ from this experiment, $b\mid s$, is at least
$$
                          A_T-12(s+L)/T .                         \tag{18}
$$
Indeed average the expected costs of single blocks at the offsets $s,s+b,\ldots,s+L-b$. Shifting the average of the original $T/b$ terms by each offset affects that average by at most 12 times the offset divided by $T$.

Set $D=2L$, $\eta=\epsilon^2/10^4$. Sample $z$ with law $\nu$. For every integer $0\le j\le T^{1/3}$ we have
$$
 \Pr\left\{ H_\nu\big(z_j^{[D]}\mid z_{<j}=u\big)
                   \ge D-\eta\ \text{at }u=z_{<j}\right\}
                   \le 3c\epsilon .                             \tag{19}
$$
To see this take $s=b\lceil j/b\rceil$. In each past $u$ in the event, replace the next $D$ trits by uniform, conditionally on that past. This changes their law by total variation at most $\sqrt{\eta\ln3/2}\le\epsilon/100$ by Pinsker. The first $s+L$ steps use no trit beyond this window and the given past. Under the replacement, conditional on the first $s$ trits and the choices through time $s$, the next $L$ input trits are uniform. The next $L$ trits in the current coordinate at time $s$ are then uniform by the affine formula of §4. The cost per step for those $L$ steps thus has conditional mean at most $a_0$ under replacement and at most $a_0+12\epsilon/100$ originally on the event. On every other past use $A_L$, since bits used after $s$ are fresh. The gap between these bounds is at least $\Delta/2$. Apply (18) and failure of (17), noting that $12(s+L)/T\le c\epsilon\Delta/2$. This proves (19).


## 6. Entropy accumulated during the run

For $r$ a multiple of $b$ in the range
$$
      r_0=b\lceil3^{50D}/b\rceil\le r\le T^{1/3}/20 ,
$$
start the process at $z\sim\nu$ and write $z=B+3^r Z$, $0\le B<3^r$. Let $w$ be the first $r$ gaps, with total $t\le12r$. Given $B$, $(w,t)$ depends only on the fresh bits. Given $(B,t)$, the output free coordinate is the sum of two independent variables
$$
      X=2^t Z,\qquad Y=\frac{2^t(1+3B)-c_w-3^r}{3^{r+1}} .       \tag{20}
$$
The term $Y$ is an integer since the endpoint belongs to $U_1$. At fixed $B,t$ the values of $Y\bmod3^{8r}$ distinguish the words. Indeed $|c_w-c_{w'}|<2^{12r}3^r<3^{9r}$, and use the distinctness after (4). Thus
$$
              H(Y_{<8r}\mid B,t)\ge \epsilon r/3-\log(12r+1)
                                    \ge\epsilon r/4.             \tag{21}
$$

For each $0\le i<8r$, sample $(B,t)$ and the separate pasts $X_{<i},Y_{<i}$. By (21), summed over $i$, the probabilities that the conditional entropy of the next $Y$ trit is at least $\epsilon/100$ add up to at least $\epsilon r/7$. This follows by the chain rule, the bound 1 on each trit and conditional independence. Meanwhile the probabilities that the conditional $X$ window of length $D$ at $i$ has entropy at least $D-\eta$ sum to at most $24c\epsilon r$ by (19) at $j=r+i$. Indeed multiplication by $2^t$ is a bijection on the pasts and induces bijections on conditional windows. Given $B$, revealing $t$ does not change the prior on $Z$, and $Y_{<i}$ gives no further information on $Z$ given $B,t$. Consequently a sum of probabilities at least $\epsilon r/8$ satisfies both the $Y$ lower bound and the strict $X$ upper bound.

Write $H_j$ for entropy modulo $3^j$. For a fixed $B,t$ put
$$
               g_j=H_j(X+Y)-H_j(X)=I((X+Y)_{<j};Y).
$$
The mutual information is well defined using the finite support of $Y$ here and shows that $g_j$ is nondecreasing. For the difference $g_{i+D}-g_i$, condition the new $D$ digits of the sum on both separate pasts instead of just the sum past. This can only decrease their entropy, while the conditional entropy of the new $X$ digits is unchanged by adding the $Y$ past. Hence this difference is at least the mean conditional entropy gain from adding the $Y$ window to the $X$ window with the known carry. Each gain is nonnegative. On the joint event above it exceeds $3^{-10D}$ by Lemma 2, since $1/D<\epsilon/100$, $\eta>3^{-D}$ and the windows are conditionally independent.

Take $K=9r$. In the sum over $i$ each increment $g_{j+1}-g_j$ is counted at most $D$ times. Averaging over $B,t$ gives
$$
 \frac{\epsilon r}{8D}3^{-10D}
 \le \mathbb E g_K
 \le H_K(\nu)+1+K r/T-H_{K+r}(\nu)+H_r(\nu).                    \tag{22}
$$
For the upper bound drop the conditioning on $B,t$ in the sum entropy and use the continuity estimate of §1 with $\nu_r$. For the subtracted entropy, it equals $H_{K+r}(\nu)-H_r(\nu)$ after averaging by the bijection and independence in (20). Since $r\ge r_0$ and $K r/T\le1$, we get
$$
                H_{10r}(\nu)\le H_{9r}(\nu)+H_r(\nu)
                                     -3^{-20D}r.                \tag{23}
$$

Now take $J=20\cdot 3^{20D}$ and start with length $10^J r_0$. At each of $J$ successive levels split every length in proportions $9:1$. Every parent has length $10r$ with $r$ an allowed multiple of $b$. In fact $\log_3(10^Jr_0)\le 3^{21D}$ for large $D$, whereas $\log_3 T\ge3^{500D}$. Thus (23) incurs a loss of $3^{-20D}/10$ times the total length at every level. At the leaves entropy is at most length. Telescoping gives a negative bound for the initial entropy. This contradiction proves (17).

Start at $L=b$ and iterate (17) with $T$ as the next $L$, stopping at $A_L<a_0+2\epsilon$. This takes at most $O(\epsilon^{-1}\ln(1/\epsilon))$ iterations, each increasing $\log^* L$ by a bounded amount. By (5) and the choice of $n$ we have
$$
    \log^* L\ll \epsilon^{-1}\ln(1/\epsilon),\qquad
    A_L\le a_*+102\epsilon .                                    \tag{24}
$$
From every point of $U_1$ there is a realization reaching $U_1$ at this cost per step or less. For a general initial unit, take one step to $U_1$ at cost at most 6, repeat the length-$L$ construction from each resulting endpoint, and fill a final remainder by steps of cost at most 6. One may reserve the very last letter to enter either prescribed unit class, since 2 generates the units modulo 9. For every $m\ge 10L/\epsilon$ this gives cost at most $(a_*+110\epsilon)m$. Now choose $\epsilon=C R(m)$ with a sufficiently large absolute $C$. For large $m$, the upper bound on $\log^*(10L/\epsilon)$ is strictly smaller than $\log^*m$, proving the upper estimate of (1). A bounded range of smaller $m$ is absorbed by the trivial bound $6m$.

Conversely, the proportion of Haar units with $C_m(x)\le a_*m$ is at most $\binom{\lfloor a_*m\rfloor}m3^{-m}=O(m^{-1/2})$. Each word has relative probability $3^{-m}$ of being legal with unit endpoint by (4) and the analogous formula for digit 2. The count is the number of compositions with total at most $\lfloor a_*m\rfloor$, and the last estimate follows from Stirling. This suffices for the lower estimate in (1).


## 7. Window and cylinder estimates

Let $a_n$ denote the maximum of the two conditional Haar means of $C_n$ on $U_1,U_2$. The finite-window theorem [127 v1, (50)–(52)](https://rstation.ai/problems/collatz/papers/127/v1) gives $\gamma_{n+1}\ge n/a_n$ and $\sup_W\gamma_W=\lim_n n/a_n$. The Haar union bound at the end of §6 and (1) give $a_n/n\to a_*$. Since $\log^*(n+1)\le\log^*n+1$, this proves (2).

We return to natural logs in relative entropy. For $0<p<1$ let $\mu_{p,n}$ be the law of $B_w\bmod3^n$ for independent gaps of probabilities $p(1-p)^{g-1}$. It is also the law modulo $3^n$ of the infinite series. In the notation of IET (24), let $W_{p,n}(z)=3^n\mu_{p,n}(z)$ and let $V_{p,n}(z)$ be $3^n$ times the probability that the word is legal from the specified unit $z$ with unit endpoint. Set $\mu_{*,n}=\mu_{p_*,n}$, $t_p=-\ln(1-p)$ and
$$
                   \Psi_p=\ln(3p)+(a_*-1)\ln(1-p).
$$
A single word from (1) contributes to both probabilities at $z$. Its weight times $3^n$ is $\exp(n\Psi_p-t_p(L-a_*n))$. Thus
$$
           W_{p,n}(z)\ge V_{p,n}(z)
                  \ge \exp(n\Psi_p-Ct_p n R(n))                  \tag{25}
$$
with the same absolute $C$ for every $0<p<1$. Relative to $h_n$ the first density is multiplied by $2/3$. As $\Psi_{p_*}=0$, this proves (3), even with the maximum of the log likelihood ratio in place of its Haar mean. The direction of the relative entropy is important in [150 v2, §7](https://rstation.ai/problems/collatz/papers/150/v2). $\square$

Write $h$ for Haar probability on $U$. For $F=V_{p,n}$ or $W_{p,n}$ and $0<u<\infty$ use the notation $M_{-u}(F)=-u^{-1}\ln\int F^{-u}\,dh$, $M_0(F)=\int\ln F\,dh$ and $M_{-\infty}(F)=\ln\inf_U F$. For $p_*\le p<1$ we have
$$
  n\Psi_p-Ct_p n R(n)
   \le M_{-u}(F)\le n\Psi_p+\frac{t_p}{t_{p_*}}\ln(3/2)
                         \qquad(0\le u\le\infty).                 \tag{26}
$$
Indeed these quantities are between $M_{-\infty}$ and $M_0$. At $s=t_{p_*}/t_p\in(0,1]$, subadditivity of $x^s$ over the words before grouping, as in IET (27), gives
$$
 \int W_{p,n}^s\,dh\le\tfrac32
       \left(3^{s-1}\frac{p^s}{1-(1-p)^s}\right)^n
                         =\tfrac32 e^{sn\Psi_p}.
$$
Here the congruence for a single word with integral last state has $h$-probability $(3/2)3^{-n}$. Apply Jensen to get the upper bound. We give the complementary range below, including arbitrarily small $p$.


## 8. How many paths remain at the specified clocks?

Write $F_0(a)=a\ln a-(a-1)\ln(a-1)$ for $a>1$. The method gives the following quantitative form of IET (17)–(18), including the approach to $a_*$.

**Theorem 4.** Fix $A>a_*$. For all sufficiently large $m$, every $z\in U$, and integers $t$ with
$$
                    a_*+C_A R(m)\le a=t/m\le A,                  \tag{27}
$$
there are at least
$$
                 \exp\{m(F_0(a)-\ln3)-C'_A m R(m)\}              \tag{28}
$$
legal words of length $m$ and exact total $t$. One may prescribe the terminal unit class modulo $3^h$ for any $h\ge1$ with $3^h\le m R(m)$. Simultaneously one can avoid any one specified first letter and impose
$$
  0<B_w\le 2^{-\sqrt m},\qquad
  \min_{1\le j\le m}(L_j-\gamma j)\ge2\sqrt m,\qquad
  \max_{1\le j\le m}|L_j-aj|\ll_A \sqrt m+m R(m).                \tag{29}
$$
Here and in (28) increase $C_A$ after choosing $C'_A$ if needed to make the exponent positive throughout (27). Without any additional restrictions the minimum count over unit roots is at most $3^{-m}\binom{t-1}{m-1}$ by averaging. In particular for $t-a_*m=o(m)$ with $(t-a_*m)/(m R(m))\to\infty$ the log of the minimum count is asymptotic to $t_{p_*}(t-a_*m)$, even with all the restrictions.

### 8.1. Uniform log counts with a cost ceiling

First allow a budget instead of an exact total. For any $a_*\le a'\le A$ and $l$ large, from every unit one has at least
$$
           \exp\{l(F_0(a')-\ln3)-O_A(lR(l))\}                    \tag{30}
$$
legal words of length $l$ and total at most $l(a'+O_A(R(l)))$. All implicit constants here are uniform in $a'$.

Here are the changes to §§2–6 in detail. In Lemma 3 allow totals at most $H d$ where $H$ is a fixed integer exceeding $A+6$. In §2.2 replace $4n$ by $Pn$ where $P$ is fixed, $P\ge4$, $2^H<3^P$. Replace $5n$ by $(P+1)n$ and $6n$ by $Hn$. In the proof of (9), now of length $l=Pn$, use the same heavy threshold $3^{-\epsilon n/8}$, so the conditional entropy bound becomes $(\epsilon/(8P)-\kappa)l$. Use a mean of $\epsilon/(10P)$, a selected proportion $\epsilon/(25P)$ and $\rho=2^{-17}\epsilon A_{\rm def}/P$ where $A_{\rm def}$ denotes the previous $A$ in (8). Thus the extra normalized cost is at least $\epsilon A_{\rm def}/(50P)$ and still dominates $4\rho$. The consecutive scales are now $(P+1)^j n_0$ and give an increment $\kappa/((P+1)(q-1))$. Their logarithms are $O_P(3^{30b})$, within the same limit. This proves (5) with constants depending on $A$.

In §3 use $s=\lceil(a'+\epsilon)d\rceil$. All column requirements hold by monotonicity of the binomial count. Call a cell good when it has at least
$$
                \exp\{n(F_0(a')-\ln3)-C_A''\epsilon^2 n\}
$$
distinct words of cost at most $(a'+42\epsilon)n$ ending in $U_1$. The proof of (13) still gives failure proportion below $3^{-\epsilon^2 n}$. Indeed if $\pi\ge3^{-\epsilon^2 n}$, the selected leaf has at least
$$
         \pi\,3^{-n}(1-\epsilon^2)^n\binom{s-3}{d-2}^{n/d}
$$
columns, all distinct after repair for its single row. Stirling's lower error is $O_A(n\ln(d)/d)=O_A(\epsilon^2 n)$. This is enough with a fixed $C_A''$.

In the procedure of §4 select uniformly among the qualifying words on each good cell. Choices use independent randomness conditional on each current cell. Keep the same random endings on every block. In §§5–6 use as cost the fraction of blocks begun in failing cells, so a block contributes either $0$ or $b$. Take $a_0=\epsilon$ since the Haar failure probability is smaller. This cost is bounded as required in (18)–(19). The actual gap total of $r$ steps is at most $(A+13)r$. In §6 replace $8r$ by $P' r$ for an integer $P'\ge8$ with $2^{A+13}<3^{P'}$. Take $K=(P'+1)r$, the threshold $\epsilon/(20P')$ in place of $\epsilon/100$, $c=10^{-6}/P'$ in (17), and restrict $r\le T^{1/3}/(2P'+4)$. The sums giving the simultaneous events are at least $\epsilon r/4-\epsilon r/20-3cP'\epsilon r\ge\epsilon r/8$ for small $\epsilon$. The entropy tree splits in proportions $(P'+1):1$ with $2(P'+2)3^{20D}$ levels. The length fits as before. All statements used here about independence hold conditional on the first $r$ free trits, since the uniform selections use only the corresponding cells and fresh randomness.

Thus at some aligned horizon $L$ satisfying the first bound of (24) with constant depending only on $A$, the mean failure fraction is at most $3\epsilon$ from every input in $U_1$. With probability at least $1/2$ the actual fraction is at most $6\epsilon$. Each such realization costs at most $L(a'+O_A(\epsilon))$ in actual gaps. The probability of any one such word is at most
$$
                   \exp\{-L(F_0(a')-\ln3)+O_A(\epsilon L)\}.
$$
Indeed at least $(1-6\epsilon)L/b$ blocks are good, and the full past word at a fixed input determines the next cell. The uniform probability of each good choice supplies the corresponding factor, with the independent endings only decreasing probabilities. If the exponent in the good count is negative the same estimate follows from the trivial bound 1. Counting words, absorbing the factor $1/2$, and concatenating as after (24) prove (30). In this last step reserve the first letter, and allow an incomplete last piece of length at most $L$ when $l\ge10L/\epsilon$. Choose $\epsilon=C(A) R(l)$ as before.


### 8.2. Adjusting every prefix

For two gaps of total $D_0$ from a unit $y$, the final state is $(2^{D_0}y-2^v-3)/9$ where $v$ is the last gap. To prescribe it modulo $3^h$ as $u$, solve
$$
                 2^v\equiv 2^{D_0}y-3-9u\pmod{3^{h+2}},
                        \qquad 1\le v\le 2\cdot3^{h+1}.          \tag{31}
$$
This is IET (19). The right side is a unit, and the order of 2 follows by iterating $v_3(4^{3^j}-1)=j+1$ via cubing. Take $D_0>2\cdot3^{h+1}$. Then the first gap $D_0-v$ is positive, the intermediate state is integral by reduction modulo 3 and a unit by integrality of the next state.

We prove a little more than (29). Let $l$ be an integer with
$$
     \ln^2 m\le l\le\sqrt m+1,\qquad R(l)\le 3R(m).
$$
For instance one can use $l=\lceil\sqrt m\rceil$ or $l=\lceil\ln^2 m\rceil$. Choose the first letter $G$ from the interval $[(4A+12)l,(4A+12)l+12]$ to be legal and avoid the forbidden value. Reserve $D_{\rm end}=2\cdot3^{h+1}+1$ for two final letters. Divide the remaining $m-3$ positions into pieces of integer lengths $l_i\in[l,2l]$. Write $b_i$ for their cumulative lengths starting with $b_0=0$ and let
$$
           a_1=\frac{t-G-D_{\rm end}}{m-3},\qquad
           T_i=\lfloor a_1 b_i\rfloor-\lfloor a_1 b_{i-1}\rfloor .
$$
These positive budgets add up to $t-G-D_{\rm end}$, with $a-O_A(R(m))\le a_1\le a$. In each piece apply (30) to its first $l_i-2$ gaps with $a'=a_1-B_A R(m)$. For a sufficiently large fixed $B_A$, then a sufficiently large $C_A$ in (27), we have $a'\ge a_*$ and a remaining budget of at least 19 in every piece. Indeed $R(l_i-2)\le4R(m)$ for large $m$ and $l R(m)\to\infty$. Apply (31) with $h=1$ and terminal digit 1 to finish that piece at its exact budget $T_i$. Use (31) with the requested $h,u$ on the last two gaps. All choices remain distinguishable. Since $F_0'$ is bounded on $[a_*,A]$, multiplication of (30) proves (28). The loss from the omitted positions is $O_A(m/l)$, absorbed by the stated error.

At every completed piece $L_{1+b_i}=G+\lfloor a_1b_i\rfloor$, with $a_1\ge a_*>\gamma$. Inside a piece $L_j$ is nondecreasing and the piece length is at most $2l$. Thus including the first gap and the two last ones,
$$
 \min_{1\le j\le m}(L_j-\gamma j)\ge 2l,\qquad
     B_w\le m2^{-2l}/3\le 2^{-l},\qquad
 \max_{1\le j\le m}|L_j-aj|\ll_A l+3^h.                         \tag{32}
$$
The last estimate follows at the cuts from $|a-a_1|m\ll_A l+3^h$ and between them from the bounds on length and cost of each piece. Taking $l=\lceil\sqrt m\rceil$ gives (29), in fact with $3^h$ instead of $mR(m)$ in its last estimate. The mean count follows from (4). The stated asymptotic follows by Taylor expansion with $F_0'(a_*)=t_{p_*}$. $\square$

### 8.3. Uniformity at small geometric parameters

With the notation of §7 we claim also
$$
        -C n R(n)\le M_{-u}(F)\le \ln(3/2)
               \qquad(0<p\le p_*,\quad 0\le u\le\infty),         \tag{33}
$$
with an **absolute** constant. The upper bound is Jensen and $\int_U W_{p,n}\,dh=3/2$. For $1/8\le p\le p_*$ use (30) with $a'=1/p$. Each word has log weight at least $-n F_0(1/p)-O(nR(n))$ since $t_p$ is bounded. This gives (33).

We supply the parameter details for small $p$ to avoid a dependence on the size of the typical gap. Use $\epsilon>0$ small and $8\le a'=1/p\le1/\epsilon$. We verify (30) with error $O(\epsilon l)$ in the log count and in the total, with absolute constants once $\log^* l>C\epsilon^{-1}\ln(1/\epsilon)$. In §8.1 take
$$
   H=\lceil1/\epsilon\rceil+7,\qquad P=P'=2H+20.
$$
Since $s=\lceil(a'+\epsilon)d\rceil$ and $a'\ge8$, the input count per block exceeds $3^{(1+1/2)d}$ by Stirling. Its log equals $d F_0(s/d)+O(\ln(s+1))$, with error per gap $O(\epsilon^2)$ even at these totals. In §§2.1–2.2 use heavy threshold $3^{-n/8}$, mean entropy $1/(10P)$, selected proportion $1/(25P)$ and $\rho=2^{-17}A_{\rm def}/P$, as in §8.1 with the surplus parameter set to 1. Keep $d,q$ and the target deficit $\epsilon^2/4$ unchanged. The inequalities still hold since $b\ge10D/\rho$, $P=O(1/\epsilon)$, $b\ll D^2$, and $\log_3(P+1)\,3^{30b}<3^{31b}$. The number of improvement stages is $O(P\ln(1/\epsilon))$. The rectangle uses the original tolerance $\epsilon$, giving the same good-cell log count as in §8.1 with an absolute constant. In particular it is at least $n\ln3$ for small $\epsilon$ since $F_0(8)>2\ln3$.

Now take $b=n$ with **no appended letters**. Use the good uniform selection as above. On a failing cell use independent fair choices of the two gaps from §4 at every step. This reads only $n$ free trits and still ends in $U_1$. The word entropy conditional on any input cell is at least $n/2$ in base three. Use the same fraction of failing blocks as cost and set $a_0=\epsilon^2$. In (17) require $\Delta\ge2\epsilon^2$ and conclude a drop $c\Delta$, $c=10^{-6}/P'$. To verify it, take $\eta=\epsilon^4/10^4$ in (19), giving the bound $3c$ on its probability since the variation loss is at most $\epsilon^2/100$. In §6 take the sizes of §8.1. The entropy before conditioning on the total is at least $r/2$, and after conditioning at least $r/3$ by subtracting $\log_3(Hr+1)$. Take the next-trit threshold $1/(20P')$, leaving at least $r/8$ simultaneous events since $3cP'<10^{-5}$. Thus (22)–(23) hold with the entropy gain on the left of (22) at least $r3^{-10D}/(8D)$. The split lengths of §8.1 fit because $P'=O(D)$. The new (17) needs $O(P'\ln(1/\epsilon))$ stages, each still adding $O(1)$ to the iterated logarithm.

We obtain failure fraction at most $6\epsilon^2$ with probability at least $1/2$. The lost log count per gap is $O(\epsilon^2(1+\ln(1/\epsilon)))$, since $F_0(a')\le1+\ln a'$. One can take the last incomplete piece of length at most $\epsilon^2 l$ by increasing the iterated logarithm threshold by a constant. Its cost is bounded by 6 per gap, as is the first reserved step. This proves the asserted uniform form of (30). Use it at $l=n$, $\epsilon=C_1R(n)$ for a sufficiently large absolute $C_1$ to conclude (33) for $\epsilon\le p\le1/8$.

Finally if $p<\epsilon$, the gap modulo 6 has mass $p(1-p)^{j-1}/(1-(1-p)^6)=1/6+O(p)$ on each class $1\le j\le6$. Exactly two classes lead to units at each state. Hence $V_{p,n}\ge(1-O(p))^n$ by successive conditioning. This finishes (33) for large $n$. For bounded $n$ use positivity on the six classes and their continuous limit at zero.


## 9. First arrivals on the two integer clocks

Take $X$ large, $K=\log_2 X$, and write $d_*=a_*-\gamma>0$. There are integers $m,t$ and at least $\exp(c K R(K))$ distinct positive odd starts in $[X,2X)$ having their **first** arrival at 1 at the same pair of times $t,t+m$ on the shortcut and ordinary clocks. These times satisfy
$$
 \begin{aligned}
    t&=\frac{\ln X}{\ln2-p_*\ln3}+O(KR(K)),\\
    t+m&=\frac{(1+p_*)\ln X}{\ln2-p_*\ln3}+O(KR(K)).
 \end{aligned}                                                    \tag{34}
$$
The two main coefficients are $41.67764765\ldots$ and $67.06307639\ldots$. The supply of starts applies in each prescribed unit class modulo $3^h$ with $3^h\le K R(K)$. The times can be common to all the classes.

Indeed take $m$ within bounded distance of $K/(d_*+B R(K))$ with $t=\lceil K+\gamma m\rceil$ chosen so $t-K-\gamma m\in[1/4,3/4]$. As in IET §4.2 one can do this by a fixed finite net of translates of the irrational rotation by $\gamma$. Then $t/m=a_*+B R(K)+O(1/K)$ and $R(m)/R(K)\to1$. Fix $A=2$ and take $B$ large enough for (27)–(28) to yield the stated count, using $F_0'(a_*)>0$. The start recovered from a word is $(1-B_w)2^{t-\gamma m}$, in the desired interval by (29). Different words give different starts by the unique odd steps forward. At 1 the only cyclic first inverse odd letter is 2. Since this is excluded, a return to 1 at any earlier odd step is impossible by forward determinism. An earlier visit along the inserted halvings would also be an earlier odd visit. This proves (34).

There is even a single infinite family of nested paths at the endpoint. Begin at 1 by a fixed large legal letter other than 2, and then use successively blocks of lengths $j=j_0,j_0+1,\ldots$, with $j_0$ large, totals $\lceil(a_*+B R(j))j\rceil$ and (29) at each block. Take $B$ large enough that (28) supplies $\exp(c j R(j))$ choices per vertex. At block boundaries of total depth $m$ this gives at least $\exp(c' mR(m))$ distinct starts at one common pair of clocks. Along **every** ray, uniformly through all intermediate depths,
$$
       L_m=a_*m+O(m R(m)),\qquad
       \ln x_m=(L_m-\gamma m)\ln2+O(1),                           \tag{35}
$$
where $x_m$ is the $m$th predecessor. For the first bound the current block costs $O(\sqrt m)$, and $\sum_{j\le J}jR(j)\ll J^2 R(J^2)$ by splitting at $\sqrt J$. For the second, the real offsets in concatenation are a uniformly bounded sum by (29) and $a_*>\gamma$. Choose the initial letter so their contribution including its own term is below $1/2$. This whole family belongs to the tree **terminating** at 1 in forward time. There is no upper bound for the record first-arrival time over positive starts in (34)–(35).


## 10. Slowest contraction in a translated block

We use the observables of [374 v1, §6](https://rstation.ai/problems/collatz/papers/374/v1), [383 v1, §§1–2](https://rstation.ai/problems/collatz/papers/383/v1) and IET §7. For $A\in\mathbb Z_2$, $D\ge2$, $k=\lfloor\log_2D\rfloor$, let $q_j(x)$ count the odd inputs in the first $j$ shortcut steps from $x$, and put
$$
   d_j(x)=j-\gamma q_j(x),\quad
   \sigma(x)=\inf\{j:d_j(x)\ge k\},\quad
   J_D(A)=\max_{0\le i<D}\sigma(A+i).
$$
This concerns the multiplicative coefficient, without testing the size of the additive term. Set
$$
 \begin{gathered}
 c_*=(1-\gamma p_*)^{-1}=28.88874396\ldots,\quad
 w_*=(1/\gamma-1/2)(c_*-1),\\
 \nu=t_{p_*}(a_*/\gamma-1)=0.03367944\ldots .
 \end{gathered}
$$

**Theorem 5.** For every anchor,
$$
                     J_D(A)\ge c_* k-O(kR(k)).                   \tag{36}
$$
For a Haar anchor and integer $t$ with $v=\tfrac32\ln k+\nu(t-c_*k)\ge0$,
$$
                        \Pr\{J_D>t\}\ll(1+v)e^{-v}.              \tag{37}
$$
In particular, with $u\ge0$,
$$
 \Pr\!\left\{J_D>c_* k-\frac3{2\nu}\ln k+u\right\}
                               \ll(1+u)e^{-\nu u}.
$$
The coefficient $3/(2\nu)=44.53755517\ldots$ is exactly that of [383 v1, Theorem 2](https://rstation.ai/problems/collatz/papers/383/v1). Here the upper tail is bounded on the scale of a constant after this correction, removing the additional $C_3\ln\ln k$ in (8)–(9) of that paper. We do not obtain a matching lower correction. Estimate (37) uses [150 v2, Theorem 3](https://rstation.ai/problems/collatz/papers/150/v2) on the original ternary source. The issue in transferring it is that the real intercept can place the final value in far more than a bounded number of target cells. The prefix test below handles this without a factor growing with $k$.

### 10.1. Deterministic supply

For testing $J_D>t$ one can replace $A$ by an integer in $[1,2^t]$, since the length-$t$ parities are unchanged. Choose $t=\lfloor c_*k-B kR(k)\rfloor$ and $m=\lfloor(p_*-B' R(k))t\rfloor$ for fixed positive $B',B$. Take $B'$ sufficiently large for (27) at $a=t/m$, then $B$ sufficiently large that $d=t-\gamma m\le k-kR(k)$ for large $k$. In particular $m,t\asymp k$. For each integer $y$ prime to three in
$$
                  A2^{-d}+1<y<(A+D)2^{-d}
$$
apply (28)–(29). These targets need not be odd. Their first inverse step is to a positive odd predecessor and the physical shortcut word still has the prescribed length and count. The integer $x=2^d(y-B_w)$ is in the given block. All its prefix deficits are less than $k$, since
$$
                   \max_{0\le l\le t}d_l(x)
                  =d+\max_{0\le j\le m}(\gamma j-L_j)=d.         \tag{38}
$$
A maximum occurs at the end or just before an odd step, whose suffix has length $L_j$ with $j$ odd inputs. There are $\gg 2^{k-d}$ targets and different targets produce disjoint sets of starts. This proves (36) for all large $k$, and one can adjust the constant for the other $k$. In fact there are $\exp(\Omega(kR(k)))$ different surviving pairs $(q_t,T^t x)$ and at least that many starts per constructed pair when $B'$ is chosen large enough.


### 10.2. A joint estimate for the cost and the real offset

Let $A_n(y)$ denote minimum cost permitting an integral last state, possibly a nonunit. This notation will be used only for ternary roots in this subsection. Set $\tau=t_{p_*}$ and $\phi(b)=(1+b_+)\exp(-b_+)$, where $b_+=\max(b,0)$. For integers $n\ge1$ and $j$, put
$$
                b=\tfrac32\ln(n+1)-\tau(j-a_* n).
$$
By $A_n(y)\ge C_{n-1}(y)+1$ and [150 v2, (7)](https://rstation.ai/problems/collatz/papers/150/v2),
$$
                      h\{A_n\le j\}\ll\phi(b).                    \tag{39}
$$
The change of barrier parameter is bounded. For $n=1$ use $j\ge1$ on a nonempty event.

Consider words of length $n$ of total at most $j$ integral from $y$ and satisfying $L_i\ge\gamma i$ for every $1\le i\le n$. Write $\mathcal E$ for the event that such a word exists, and $B_{\max}(y)$ for the largest **real** $B_w$ among them, set to zero off $\mathcal E$. Both depend only on $y\bmod3^n$. We claim that for some absolute $\delta>0$,
$$
              \int_{\mathcal E} e^{\delta B_{\max}(y)}\,dh(y)
                                \ll\phi(b).                     \tag{40}
$$

Fix $\gamma<\alpha<a_*$, and for each $1\le i\le n$ let $\mathcal E_i$ require a witnessing word with $L_i\le\alpha i$. For $i<n$, sum over the corresponding prefixes $w'$ of $i$ gaps, of cost $s\le\alpha i$. For each prefix the relative mass where it is legal and ends at a unit is $3^{-i}$, and conditional on this, its endpoint is Haar on $U$ by the affine bijection. Apply (39) to the remaining length $n-i$ and cost $j-s$. The new barrier parameter is
$$
 b'=b-\tfrac32\ln\frac{n+1}{n-i+1}-\tau(a_*i-s)\le b .
$$
Thus
$$
 h(\mathcal E_i)
 \ll\phi(b)(1+i)^{3/2}
             \sum_{\substack{|w'|=i\\L_i\le\alpha i}}
                    3^{-i}e^{\tau(a_*i-L_i)}
 \ll \phi(b)e^{-c i}.                                             \tag{41}
$$
Indeed $\phi(b')\le\phi(b)e^{b-b'}$ and $(n+1)/(n-i+1)\le1+i$. The sum is the lower-tail probability of $i$ independent geometric gaps of mean $a_*$, by (25) at $p_*$. It decays exponentially by the moment bound at a small negative parameter. For $i=n$ the word has mass $(3/2)3^{-n}$, and only $s\le j$ are relevant. Use the same bound since $b'=-\tau(j-s)\le0$ in this case. No condition on the terminal digit was added.

For any witness, terms with $L_i>\alpha i$ in $B_w$ have bounded total by geometric summation. Every other term is at most $1/3$. Consequently $B_{\max}$ is at most a constant plus one third of the largest $i$ for which $\mathcal E_i$ holds, taking the largest index as zero when there is none. Now (39) and (41) prove (40). This use of (39) **after** an exceptional prefix retains the entire barrier saving when the intercept is large.

### 10.3. First crossings and their distinct outputs

At a first crossing at date $j$ we have $k\le d_j<k+1$, since an increment is at most 1. Thus there is at most one integer $n$ in $[0,j]$ with $k\le d=j-\gamma n<k+1$. Use the representative $A_0=A\bmod 2^j$ in $[0,2^j)$. Write $\mathcal Y_j$ for the set of distinct integer outputs $y=T^j(A_0+i)$ of first crossings at $j$, and $R_j(y)=y-2^{-d}A_0$ for their intercepts. If no such count is possible the set is empty. For $j>k$, $n\ge1$ on any nonempty set.

Read the inverse gaps back from $y$, including each odd shortcut in its gap. Their total is at most $j$, with only initial forward halvings omitted. For each reverse prefix of length $i'$ the earlier forward deficit was $d+\gamma i'-L_{i'}<k$, so $L_{i'}>\gamma i'$. The last reverse state can be a multiple of three. By construction $y\in\mathcal E$ of §10.2, and
$$
                       0\le R_j(y)=2^{-d}i+B_w<2+B_{\max}(y).
$$
The point $2^{-d} A_0$ runs uniformly over a grid of $2^j$ points on the circle of circumference $3^n$, with spacing $2^{-d}\le1$. For a residue class $y_0\bmod3^n$ in $\mathcal E$, the expected number of its lifts satisfying this interval restriction is at most
$$
 \frac{2^d(2+B_{\max}(y_0))+1}{2^j}
                   \le \frac{3+B_{\max}(y_0)}{3^n}.
$$
To see this, lift the grid periodically as $y$ ranges over the class. This is a count of grid points in a single real interval, even when it wraps on the circle. Sum over $y_0$ and absorb the linear factor in (40). We obtain for some $\delta'>0$
$$
      \mathbb E\sum_{y\in\mathcal Y_j} e^{\delta' R_j(y)}
               \ll\phi\!\left(\tfrac32\ln(n+1)-\tau(j-a_* n)\right).
                                                                    \tag{42}
$$
At $j=k$ the left side is bounded since $n=0$ and the interval has bounded length. For every date this gives a uniform exponential tail for the intercepts and a bounded mean number of distinct first-crossing outputs.

For large $k$ and $j>t$ as in (37), one has $n\gg k$ and
$$
       \tfrac32\ln(n+1)-\tau(j-a_* n)
                          \ge v+\nu(j-t)-O(1).
$$
Use $n=(j-k)/\gamma+O(1)$ and $\nu c_*=\tau a_*/\gamma$. Every individual crossing is finite almost surely under Haar by the ordinary law of large numbers for fair parities, since $1-\gamma/2>0$. Hence summing (42) over $j>t$ proves (37), also for the expected total of the displayed exponential weights after $t$. Bounded $k$ are included by the same argument for large $j$ and adjustment of the constant for bounded dates. $\square$

In particular
$$
  c_*k-O(kR(k))\le\mathbb E J_D
                 \le c_*k-\frac{3}{2\nu}\ln k+O(1).
$$
Let $W$ be the range of the counts $q_{64k}$ over the block, and $\kappa_D$ the fixed-block limit of $\sqrt t$ times the probability that the pairs $(q_t,T^t x)$ have not all coincided. By [374 v1, (4),(21)](https://rstation.ai/problems/collatz/papers/374/v1),
$$
     \mathbb E|W-w_* k|\ll k R(k),\qquad
                  \kappa_D=\frac{2w_*}{\sqrt\pi} k+O(k R(k)).    \tag{43}
$$
The $O(\sqrt{k\ln(2k)})$ transfer errors in those formulas are absorbed in (43). They do not give a logarithmic correction to the range. These results compare finite prefixes of many trajectories. They do not imply synchronization for each supplied positive anchor, and neither a nontrivial cycle nor an orbit escaping to infinity is excluded.
