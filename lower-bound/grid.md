# A unit-sign counterexample above 1/m

The [proposed threshold of $1/m$](https://arxiv.org/pdf/1801.04761#page=2)
can fail even for real amplitudes of absolute value one. Here is
a self-contained example using only integer grid positions, the
interpolation formula for a polynomial and a short sine calculation.
It is independent of the stationary point and the upper proof.

**Example.** Set $m=219$. There is a 216-atom measure $\mu$ with
all coefficients in $\{-1,1\}$ for which
$$
       \Delta=\frac{219}{47960}>\frac1{219},\qquad
       (m+1)\Delta=\frac{219}{218}.
$$
A measure $\nu$ on the same grid has precisely the same 439 Fourier
observations and $\|\nu\|_{\rm TV}<216-1/200000$.

## 1. The positions and signs

Take $H=5995$ and $N=8H=m^2-1$. For $0\le j\le26$ put
$$
 \begin{aligned}
 x_j&=219j+41(1+\mathbf1_{j\ge8}+\mathbf1_{j\ge19}),\\
 s_j&=\begin{cases}
 +1&8\le j<13\text{ or }19\le j\le26,\\
 -1&\text{otherwise}.
 \end{cases}
 \end{aligned}
$$
In each of eight copies $0\le r<8$, give the site $(x_j+rH)/N$
mass $(-1)^r s_j$. This defines $\mu$. In grid units one cell
has 25 gaps of 219 and two of 260, including the gap across
the cell boundary. This gives the claimed separation.

Inside one cell take the set of 55 integers
$$
         Y=\{0\}\ \cup\ \{x_j,x_j-s_j:0\le j\le26\}.
$$
Define signed weights and a signed measure by
$$
   w_y=\prod_{\substack{z\in Y\\z\ne y}}
          \left(2\sin\frac{\pi(y-z)}H\right)^{-1},
   \qquad
   h=\sum_{r=0}^7\sum_{y\in Y}(-1)^r w_y\,\delta_{(y+rH)/N}.
$$
Use the competitor $\nu=\mu-h/64$.

## 2. Why every observation matches exactly

Summation over $r$ in $\widehat h(k)$ gives zero unless
$k\equiv4\pmod8$. For such a $k$ with $|k|\le219$ the number
$d=53/2-k/8$ is an integer between 0 and 53.

Put $\zeta_y=e^{2\pi i y/H}$ and $P(X)=\prod_{z\in Y}(X-\zeta_z)$.
Factoring each difference in $P'(\zeta_y)$ into a sine times
a phase gives
$$
 w_y e^{-2\pi i k y/N}=
 i^{54}\exp\!\left(\frac{\pi i}H\sum_{z\in Y}z\right)
              \frac{\zeta_y^d}{P'(\zeta_y)}.
$$
The sum over $y$ vanishes. Indeed
$\sum_y\zeta_y^d/P'(\zeta_y)$ is the coefficient of $X^{54}$
in the Lagrange interpolation formula for $X^d$ at these 55
distinct points. This proves the Fourier identity with no
approximation of roots of unity.

## 3. Why the TV decreases

All points of $Y$ lie in $[0,H)$. In increasing order from
zero the signs of $w_y$ therefore alternate, starting at plus.
Each original $x_j$ is first in its two-point pair for $s_j=-1$
and second for $s_j=+1$. Thus $\operatorname{sgn}w_{x_j}=s_j$.
Put $A=\sum_j |w_{x_j}|$ and $B=\sum_{y\in Y}|w_y|-A$.
The [integer check](../verification/check_grid.py) gives
$$
  \begin{aligned}
   87.1267096&<A<87.1267097,\\
   87.1266691&<B<87.1266692,\qquad \max_y|w_y|<64 .
  \end{aligned}
$$
Consequently no original coefficient changes sign. Each copy
loses variation $A/64$ on the original sites and gains $B/64$
elsewhere. Hence
$$
   \|\mu\|_{\rm TV}-\|\nu\|_{\rm TV}=(A-B)/8>1/200000 .
$$

To repeat the calculation with the standard Python library run

~~~sh
python3 verification/check_grid.py
~~~

Here are the rounding rules. For $D=10^{16}$ the checker
bounds $\pi$ between the adjacent grid points
$31415926535897932/D$ and $31415926535897933/D$ using
$16\arctan(1/5)-4\arctan(1/239)$ and alternating series.
For $a=|y-z|$ use the angle $\pi\min(a,H-a)/H$ in $(0,\pi/2)$.
On the lower angle use the first 12 terms of the sine series,
and on the upper angle use 13 terms. The successive absolute
terms decrease, so these give bounds by alternation. Multiply
by $2D$ and round down and up to integers. For each weight
divide $D^{55}$ by the product of the 54 upper integers and
round down for a lower bound on $D|w_y|$. Use the 54 lower
integers and round up for the upper bound. All operations are
on integers or fractions.

## 4. Arbitrarily high bandwidths

For every positive integer $a$, replace each atom of both
measures by a copy at each of its $a$ preimages under
$t\mapsto at\bmod 1$, keeping the same mass at each copy.
The observations vanish on frequencies not divisible by $a$
and equal $a$ times the original observation at $k/a$ otherwise.
Thus they match through $M=220a-1$. Both TVs scale by $a$.
The original coefficients still have modulus one, and
$$
            M\frac{\Delta}{a}=\frac{219}{218}
                           -\frac{219}{47960a}.
$$
This is above one for every $a$. It proves the asymptotic
lower bound $C_{\rm TV}\ge219/218$. The [sharp example](../angle-proof/README.md#2-the-cell-that-determines-the-constant)
improves this bound to the full $S_*$.
