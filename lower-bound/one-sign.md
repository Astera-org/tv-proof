# A counterexample to the $1/m$ conjecture by hand

Can one guarantee recovery of **every** signed spike train on the unit circle
once $m\Delta\ge1+\varepsilon$ and $m$ is sufficiently large for that
$\varepsilon>0$? **No.** For every integer $k\ge16$ there is a train of
$255k$ unit signs with
$$
 m=256k-1,\qquad m\Delta>1+\frac1{5000}
$$
and a strictly cheaper real atomic measure with the same Fourier coefficients
through degree $m$. This proves the negative answer without numerical
certificates. The [exact replacement for one](../angle-proof/README.md)
requires a separate sharp bound.

## One quadratic is enough

Write $t$ for the angle on $\mathbb R/\pi\mathbb Z$, so the frequencies
are $e^{2ijt}$ and the unit-circle coordinate is $t/\pi$. At degree $m$
put sign $+1$ at zero and $-1$ at $m-1$ other distinct angles $t_i$. Set
$$
 u_i=\cot t_i,\qquad A=\sum_i u_i,\qquad R=\prod_i |u_i|.
$$
**Optimality implies $|A|R\le1$.** Indeed it requires a real
trigonometric polynomial $q$ of degree at most $m$, bounded by one and
interpolating those signs. To see this, take the convex hull of signed
point evaluations on the real polynomial space. It contains zero in
its interior since evaluations span the dual. If the average of the
signed evaluations lies in the interior, a slightly larger multiple
still lies in the hull, and scaling back gives a cheaper real atomic measure
with the prescribed data. On the boundary
a supporting polynomial normalized in sup norm must attain every sign.

Put $p=(1+q)/2$ and $x=\cot t$. Then
$$
 (1+x^2)^m p(t)=(x^2+2Ax+B)\prod_i(x-u_i)^2 .
$$
Indeed $e^{2it}=(x+i)/(x-i)$, so the left side is a polynomial.
It is monic since $p(0)=1$ and its next coefficient vanishes since
$p'(0)=0$. Each $u_i$ is a zero of order at least two. Nonnegativity now
gives $B\ge A^2$, while $x=0$ gives $BR^2=p(\pi/2)\le1$.

## Two blocks

Take $n=128$, $m=2n-1$, $\theta=\pi/(2n)$, $b=1/16$, $s=1+b/n$.
Use the negative sites
$$
              js\theta,\qquad -(js+b)\theta,\qquad 1\le j<n .
$$
The least spacing is $s\theta$ since the far gap in units of $\theta$
is $2n-2(n-1)s-b>s$. Using $\sin x\le x$ in the integral of $\csc^2 x$,
the first three pairs alone give
$$
 A\ge\frac{b}{\theta s(s+b)}
       \left(1+\frac14+\frac19\right)>6
$$
by $\pi<22/7$ and $s(s+b)<9/8$.

Replace each cosine in $R$ by a complementary sine and reverse the
numerator indices. Since $ns=n+b$,
$$
 R=\prod_{j=1}^{n-1}
 \frac{\sin((js-b)\theta)\sin((js-2b)\theta)}
      {\sin(js\theta)\sin((js+b)\theta)}
 \ge\prod_{j=1}^{n-1}\left(1-\frac{1}{4j}\right)
 \ge (3/4)^6>\frac16.
$$
Indeed $\sin x/x$ decreases on $(0,\pi)$, so the paired ratios are
at least $1-b/j$ and $1-3b/j$. Concavity of $\log$ gives
$1-1/(4j)\ge(3/4)^{1/j}$. Finally $H_{127}=\sum_{j=1}^{127}1/j\le6$.
After the first term the six dyadic blocks each sum to at most
$1/2+1/3$ since replacing $1/j$ by $1/(2j)+1/(2j+1)$ decreases it.
Thus $AR>1$, contradicting optimality.

## Repeat the example

Copy both measures to all $k$ preimages under multiplication by $k$.
Both TVs multiply by $k$. Frequencies not divisible by $k$ cancel,
and the rest match through degree $256k-1$. The new separation is
$s/(256k)$, so
$$
 m\Delta=\left(1-\frac1{256k}\right)\left(1+\frac1{2048}\right)
       >1+\frac1{5000}\qquad(k\ge16).
$$
This supplies the claimed strict failures against the full class of
finite complex Borel competitors.
