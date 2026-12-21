# Disjoint descents from a common Collatz phase

21 December 2026 · Research manuscript

## 1. A finite estimate

Use binary logarithms and write $\gamma=\log_2 3$. Put
$$
 T(x)=\begin{cases}
 x/2&x\text{ even},\\
 (3x+1)/2&x\text{ odd},
 \end{cases}
 \qquad S(x)=\frac{3x+1}{2^{v_2(3x+1)}}\quad(x\text{ odd}).
$$
In [Phase visits, (10)–(12)](phase-visits.md) a simple segment
was charged for the rises needed to revisit a phase. Here we
charge the descents as well. The alignment in the proof compares
different starting heights at different elapsed times. Only
integer arithmetic is used for the finite estimate.

Fix $1\le u<2$ and an integer $H\ge1$. Suppose that distinct odd
positive integers $z_i$, $1\le i\le n$, satisfy
$$
       z_i\le 2^{h_i}u<z_i+1/3,\qquad h_i\ge H                \tag{1}
$$
with integers $h_i$. Necessarily $h_i=\lfloor\log z_i\rfloor$.
For each descent let $t_i$ be its first shortcut time below $2^H$,
assumed finite. Write $q_i(s)$ for the number of odd inputs in the
first $s$ steps and $Q_i=q_i(t_i)$.

**Theorem 1.** Suppose the intermediate states $T^s z_i$ for
$0<s<t_i$ are disjoint between different descents. Then
$$
                  \sum_i Q_i\ge \frac{649}{1000}(n-6)_+^2.       \tag{2}
$$
It suffices that two different descents never have the same triple
$$
                    (h_i-s,\ q_i(s),\ T^s z_i)
                   \quad\text{at intermediate times}.           \tag{3}
$$
In particular the estimate is uniform in the location of the
floor. Nothing about the trajectories below the floor is assumed.

**Corollary 2.** In $L$ consecutive distinct odd states of a
positive trajectory the number $N$ of visits to one given phase
$v\in\mathbb R/\mathbb Z$, meaning $v\in[\log z,\log(z+1/3))\bmod1$,
satisfies
$$
 N\le \left(\frac{3}{2(\gamma-1)}+\frac{649}{1000}\right)^{-1/2}
          \sqrt L + O(\log(L+2)).
                                                                    \tag{4}
$$
The coefficient is less than $0.557862$. This uses a finite
irrationality measure for $\gamma$. We give the precise point
of use below. A cycle may be treated as one simple segment.

## 2. Counting at equal residual exponents

Two distinct heights in (1) differ by at least three.
Indeed at difference $h>0$ the larger start $z'$ satisfies
$0\le z'-2^h z<2^h/3$, by integrality. The difference is odd,
excluding $h=1$. At $h=2$ one has $z'=4z+1$ and
$Tz'=4Tz$, so $T^3z'=Tz$. Both are above the floor and the
two triples (3) are equal. Equal heights are impossible by (1).

Use the coordinate $\ell=h_i-s$ and write
$$
       T^s z_i=3^{q_i(s)}2^\ell u + A_i(s).                     \tag{5}
$$
The initial error belongs to $(-1/3,0]$. The next error belongs to
$(0,1/2]$. From then on it stays positive. At an even input it is
halved, and at an odd input it is replaced by $(3A_i(s)+1)/2$.
Every state after the initial odd input is prime to three.

At an intermediate time mark the integer positions
$$
      q_i(s)+j,\qquad 0\le j\le3,\quad 3^j A_i(s)<1             \tag{6}
$$
in row $\ell$. The number marked is $w(A_i(s))$.
All marks in the same row are distinct. Indeed if two marks
coincide, multiply the two instances of (5) by their respective
$3^j$. The main terms agree. The two integers differ by less
than one and so coincide. Their valuations at three give the
same $j$, hence the same odd count and state, contrary to (3).

We next bound the number of unmarked positions along one descent.
For $a\ge0$ put
$$
 D(a)=\sum_{j=0}^3{\bf1}_{3^ja\ge1},\qquad
 V(a)=\sum_{b\ge0}D(a/2^b),\qquad
 K(a)=V((3a+1)/2)-V(a/2).
$$
Thus $D=4-w$ at positive errors. At an even input the drop of
$V$ equals $D$. At an odd input the drop equals $D-K$.
Also $V(A_i(1))\le V(1/2)=8$. We claim
$$
                 \sum_{0<s<t_i}(4-w(A_i(s)))\le (17/2)Q_i.       \tag{7}
$$
In fact $K(a)$ counts, with the four multiplicities $j=0,1,2,3$,
the powers $2^b$ for $b\ge1$ in $(3^ja,3^j(3a+1)]$.
For $a\ge1$ the ratio is at most four, giving $K(a)\le8$.
For $0\le a<1$ the following exact expression uses $x=81a$ and
indicators of half-open intervals evaluated at $x$,
$$
 \begin{split}
 K(a)={}&8+{\bf1}_{[5,6)}+{\bf1}_{[9,12)}
             +{\bf1}_{[45,48)}\\
        &-{\bf1}_{[18,21)}-{\bf1}_{[24,27)}
             -{\bf1}_{[36,37)}-{\bf1}_{[54,69)}-{\bf1}_{[72,81)}.
 \end{split}                                                      \tag{8}
$$
This follows by adding one at each upper-end crossing of a power
and subtracting one at each lower-end crossing. If $K(a)=9$, then
$3x+81$ is in $[96,99)$, $[108,117)$ or $[216,225)$.
At the next odd input the scaled error is $(3x+81)/2^g$ for some
integer $g\ge1$. None of the three intervals divided by such a
power of two can meet $[5,6)$, $[9,12)$ or $[45,48)$.
Hence two successive odd inputs cannot both cost nine.
Telescoping the drops from $s=1$ through $t_i-1$ proves (7)
since the first odd input was already charged eight.

## 3. Summing the rows

Order the descents by nondecreasing $Q_i$. Use the first $j$
descents and set $Q=Q_j$, $U_j=\sum_{i\le j}Q_i$.
Write a position as $(\ell,b)$ with $b=q_i(s)+j'$ as in (6).
Always $1\le b\le Q+3$. Moreover
$$
              t_i>h_i-H+\gamma Q_i                              \tag{9}
$$
by the strict exit and the nonnegative error at time $t_i$.

First take $\ell=H+d$ with $d\ge0$. Every $h_i>H+d$ contributes
an intermediate time, by (9). There are at least $j-1-d/3$
such heights by their spacing. At most $Q+3$ positions can
be marked. Thus the total unmarked count here is at least
$$
  \sum_{d\ge0}\big(4(j-1-d/3)-Q-3\big)_+
                   \ge 6(j-2-Q/4)_+^2 .                         \tag{10}
$$
For the last comparison integrate the decreasing positive part.

Now take $\ell=H-d$ with $d>0$. Each descent supplies at least
$\gamma Q_i-1$ intermediate times on these rows by (9).
If a mark is made, its error in (5) is less than one and
$T^s z_i\ge2^H$. Since $u<2$ and $H\ge1$, we must have
$\gamma q_i(s)> d-2$. Thus the total number of marks on these
rows is at most
$$
            \sum_{d\ge1}(Q+6-d/\gamma)_+
                         \le\frac{\gamma}{2}(Q+6)^2 .             \tag{11}
$$
Combining both parts with (7) gives
$$
 (17/2-4\gamma)U_j
   \ge6(j-2-Q/4)_+^2-\frac{\gamma}{2}(Q+6)^2-4j.                \tag{12}
$$

Put $c=649/1000$. Prove $U_j\ge c(j-6)_+^2$ by induction.
If the conclusion first fails at $j>6$, write $m=j-6$. Then
$Q=U_j-U_{j-1}<2cm$. Substitution in (12) is impossible since
$$
 6((1-c/2)m+4)^2-\frac{\gamma}{2}(2cm+6)^2-4(m+6)
          -(17/2-4\gamma)cm^2>0 .                               \tag{13}
$$
All three coefficients are strictly positive using
$1.58496<\gamma<1.58497$. This proves (2).

## 4. The rise and the descent use different steps

Take $u=2^{\{v\}}$ in (1). An arc does not straddle the end of an
octave, so (1) applies at each visit. For two successive visits
$z_i,z_{i+l}$, in odd time here, the telescoping identity in
[Phase visits, (10)](phase-visits.md) gives
$$
 \lceil l\gamma\rceil-l\gamma
       \le \sum_{h=i}^{i+l}\log(1+1/(3z_h)).
$$
A finite irrationality measure, for example
[Lagarias, Lemma 2.2(1)](https://arxiv.org/html/math/0512006v4#S2.E24)
applied to $1/\gamma$, gives a lower bound $c_0 l^{-\rho}$
on the left for fixed $c_0,\rho>0$. This is the only use of
that input. Hence each gap, including its endpoints, contains an
odd state below $2^H$ for a common $H=O(\log(L+2))$ with $H\ge1$.

Discard the first and last visits and the ones below that floor.
This leaves $n\ge N-H-2$ visits, since each octave has at most one.
Each retained visit is preceded and followed by a low odd state.
For its descent use the first shortcut crossing below $2^H$.
Completing any remaining divisions by two reaches the first low
odd state and adds no odd inputs. All these descent segments are
disjoint. An intermediate shortcut state shared by two segments
would force a repetition of the next odd state within the given
simple segment, which is impossible. Theorem 1 therefore applies.

For the rise to each retained visit use the segment from the last
preceding low odd state. The sets of odd inputs used in all rises
and descents are pairwise disjoint, including when the end of one
descent is the start of a rise. Since $Sy+1\le(3/2)(y+1)$, the
rise to height $h_i$ takes at least $(h_i-H)/(\gamma-1)$ odd
inputs. Their sum is at least $3n(n-1)/(2(\gamma-1))$ by spacing.
Therefore
$$
              L\ge\frac{3n(n-1)}{2(\gamma-1)}+c(n-6)_+^2 .
$$
Solving for $N$ gives (4). The [arithmetic check](checks/phase-descents-check.py)
verifies (8), the incompatibility at successive odd inputs, the
roundings and selected finite examples. The bound is on phase
visits, with no assertion of termination or of a sharp constant.
