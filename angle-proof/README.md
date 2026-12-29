# Sharp TV recovery by matching angles

Given Fourier modes $-m,\ldots,m$ on $\mathbb R/\mathbb Z$, $m\ge1$, the sharp universal condition on the least circular separation of a finite support is
$$
 (m+1)\Delta\ \ge\ S_*=1.00542743404204161968\ldots .
$$
For any complex amplitudes let $\mu=\sum_j a_j\delta_{t_j}$ on that support. Every distinct finite complex Borel measure $\nu$ satisfying
$$
 \int e^{-2\pi i k t}\,d\nu=\int e^{-2\pi i k t}\,d\mu,\qquad |k|\le m,
$$
has $\|\nu\|_{\rm TV}>\|\mu\|_{\rm TV}$. Strict failures approach this score at $m=54$.

The proof is computer-assisted. Failure forces an alternating sum of heights to be positive. To show it cannot be, cut the circle into strips. Match each to a small example by equating arguments of sine products at equal depth. Stokes' theorem then gives **one square** controlling the error. This same comparison works through equality.

## 1. From measures to heights

Put $N=2(m+1)$ and use a circle of length $\pi N$. Write $\delta=2S_*$, specified exactly below. At spacing $\pi\delta$ packing gives $n\le m$ original sites. Zero and one site follow from the zeroth and first modes by equality in the triangle inequality.

Suppose every sign list on the sites is attained by a real trigonometric polynomial of degree at most $m$ and uniform norm one. For a nonzero real measure annihilating the band, interpolate the signs of its masses on the sites, arbitrary at zeros. For a constant list use that sign times $1-\prod\sin^2((x-x_j)/N)$. Integration bounds its variation on the support by its variation outside. Equality would concentrate the measure on the contacts, among at most $2m$ zeros of the derivative. The Fourier columns there are independent by Vandermonde. Thus the inequality is strict. Apply this to $\Re(e^{i\theta}h)$ for a nonzero complex annihilator $h$, nonzero for almost every angle. Averaging multiplies both variations by $2/\pi$ by polar decomposition. The triangle inequality now gives uniqueness.

If a list is missing, minimize the norm $M>1$ of a real interpolant stationary at the originals. Variations are the squared sine product above times the band of degree $m-n$ by polynomial division. Thus the $2n$ conditions have full rank. The minimum exists by finite dimensionality.

A minimizer has at least $N-2n$ alternating extrema of modulus $M$ off the support. Otherwise place a sine zero between each successive pair of cyclic sign runs of the extreme points. The even number of factors is at most $2(m-n)$. Their product, possibly empty, times the squared product gives a variation decreasing all active absolute values, hence the norm. Keep exactly $N-2n$ alternating extrema as **witnesses**.

Give originals order two and witnesses one. Form
$$
 P(z)=\pm\prod_j(2\sin((z-x_j)/N))^{d_j},\qquad r_j=\operatorname{Res}_{x_j}(1/P).
$$
Choose the sign so the minimizer has values $M\sigma_j$ at the witnesses with $\sigma_j=-\operatorname{sgn}r_j$, possible by alternation. Elsewhere use the prescribed signs. The sum of the residues of the minimizer divided by $P$ vanishes by periodicity and decay at both imaginary ends. Consequently
$$
 \sum_j \sigma_j r_j=(M-1)\sum_{\rm witnesses}|r_j|>0.
$$

In a gap of sign $\epsilon$ define $\epsilon H=\tfrac12\int_\mathbb R ds/P(x+is)$. It is constant in the gap and jumps by $\pi r_j$ at a site. The line of constant argument starting at the maximum modulus in the gap gives
$$
 H=\int_0^\infty |P|^{-1}\,ds>0 .
$$
Indeed $-\arg P$ increases strictly horizontally above the real axis by the cotangent formula. Its level at the gap continues to the unique maximum there by strict log concavity. Deform the half-line in the integral of $dz/P$ to this curve and take its imaginary part. At infinity $-\arg P=x+O(1)$ and $\log|P|=s+o(1)$, uniformly modulo the period.

Between consecutive witnesses the product keeps one sign $\epsilon$, with witness signs $-\epsilon,\epsilon$. Thus summation by parts gives $\pi/2$ times the residue sum as a sum over arcs, the changes of sign on each contributing in order
$$
               -H,\quad +H,\quad -H,\quad\ldots,\quad -H.
$$
Call these valleys and peaks. Delete a peak and a neighboring selected valley whenever the peak is no higher. This can only increase the sum. A lone valley is allowed. It remains to show the sum of valley heights dominates the sum of peak heights.

## 2. The cell that determines the constant

Take two copies of a cell of length $55\pi$, each starting with a witness numbered 0 followed by 27 originals. In units of $\pi$ every gap equals $\delta$ except
$$
 (g_0,g_8,g_{19},g_{27})=(\alpha,\delta+h,55-26\delta-h,\delta-\alpha).
$$
The signs in successive runs are $-9,+5,-6,+8$, reversed on the second copy. Orient $P$ positive on the first arc. By sine doubling the product reduces to one copy with divisor 55. In the variable $\phi=z/55$ let $F$ be twice the signed residue sum on this copy. By the gap formula
$$
        55 F=4D,\qquad \pi D=H_{13}-H_8-H_{19}.
$$

Set $t=\tan(\pi(\alpha,h,\delta)/110)$ componentwise with principal angles. Solve $F=F_1=F_2=0$, subscripts denoting partials in $t$. Use the cube of radius $10^{-16}$ about $(.0064212736065096,.0099999867196671,.0574931023870328)$.
In **cell.py**, $G=(F,F_1,F_2)$ and $B=G'(\text{center})^{-1}$ give $\|BG(\text{center})\|_\infty$ less than half the radius and $\|I-BG'\|_\infty<.01$ throughout. This isolates a unique zero by contraction. Four Newton steps suggest a second center with radius $10^{-150}$ verified by the same test inside the cube. Both interior exceptional gaps exceed $\delta$, $0<\alpha<\delta$ and $F_3<0$.

Decrease $\delta$ slightly at fixed $\alpha,h$. The sum becomes positive. At each original $x_j$ let $c_j$ be the leading coefficient of $1/P$ in order $-2$. Split that double factor into two simple ones at $x_j$ and $x_j-\varepsilon\sigma_j\operatorname{sgn}c_j$. The residues of the new reciprocal product as masses annihilate the band by the same contour integral. The mass at $x_j$ is $\sigma_j |c_j|/\varepsilon+O(1)$ and the pair sums to $r_j+o(1)$ by integration around both. Thus the 54 original masses and the negatives of the other 56 have identical data, with TV difference tending to $55F>0$. Dividing each measure equally among the $k$ preimages under multiplication by $k$ preserves TV and divides spacing by $k$. The lifted data agree through $m_k=55k-1$ since only frequencies divisible by $k$ survive. Hence failure scores $m_k\Delta$ approach $S_*$ as well.

**Pressures.** Return to the zero. Write the differential in physical lengths $l_i=\pi g_i$ as
$$
 dD=-\sum_i \lambda_i\,dl_i,\qquad \lambda_8=0 .
$$
Then $\lambda_{19}=0$ and $\lambda_0=\lambda_{27}$ by stationarity. Moving all $\phi_j$ with $j>i$ at speed one gives $4(\lambda_{27}-\lambda_i)$ as the derivative of $F$. The same program with **sharpfields.py** gives $.004<\lambda_i<.25$ except at the two zeros.

There is a unique interpolant $2q$ of all signs, stationary at the originals, in degree 54. Indeed the 110 data have rank 109 by zero counting, and the residue identity is their one relation. Both $q$ and $P$ change sign on translation by $55\pi$. Move one site and its copy, keeping $q$ fixed. Subtract the zero residue sum of $2q/P$ from $4D$. The difference at a moving site is
$(\sigma_j-2q(x_j))r_j-2q'(x_j)c_j$, with $c_j=0$ at the witness. Its derivative there is $-2\operatorname{Res}_{x_j}(q'/P)$ at the reference. The copies agree, so
$$
 \lambda_j-\lambda_{j-1}=\partial_{x_j}D=-\operatorname{Res}_{x_j}(q'/P).
$$
Thus the real part $U$ of a primitive of $-i q'/P$ can be chosen to have bottom values $\pi\lambda_i$, by integration around the simple poles from left to right. It is bounded and positive in the upper half-plane by the Poisson formula. At infinity it tends to the mean $C=\sum l_i\lambda_i/55$. These are exactly the fields we will use at equality.

## 3. The square

Unwrap $\theta=-\arg P$. Use gap lines and, at each double root, the line midway in angle between its two gaps. This line starts at the root. Consecutive labels differ by $\pi$. Call an end through a root closed and one through a gap open.

Use a trial product $A$ with the same orders and angle labels. In its strip with possibly curved sides use $z=x+is$ and write
$$
t-i\theta=\log A,\qquad k=\theta_x>0,\quad \ell=t_x.
$$
At an end let $x'=p$ in the variable $s$ and $u=ds/dt=1/(k(1+p^2))$. The angle and depth are coordinates as in Section 5. Require simple slits in the logarithm plane from each gap tip towards $t=-\infty$, and $t=s+O(1)$, $k\to1$, $\ell\to0$ at the top. We use trials and cuts with exponential convergence there.

Take a holomorphic function $q$, real on the bottom, with $q-q_j$ vanishing to at least the order of each root $j$. Use
$$
 G_j=(q-q_j)/A,\qquad \Omega'=-i q'/A,\qquad U=\Re\Omega.
$$
Assume $G_j\to0$ at infinity and $U$ bounded positive. On each bottom gap $\Omega'$ is imaginary, so $U$ has constant value $\Lambda_i\ge0$. Require trial length at most actual length wherever $\Lambda_i>0$. At an open end include an artificial site of order zero with $q_j$ the corner value and adjacent pressure zero. The charge in gap $i$ between roots $i,i+1$ is $c_i=\operatorname{sgn}(A)(q_{i+1}-q_i)$. We may negate $A,q$ together to align signs.

Match a trial point to the actual point $w=z+B$, at its angle and depth. Then $B$ is real and $R=A/P(w)>0$. Split the block along all the gap lines and use the form
$$
 J=R U\,dB-\Re\frac{-i(q-q_j)\,dw}{P(w)}
$$
in the region coming from root $j$. At an end use its own index. With $a=e^t$, it is $|P|^{-1}(f\,d\Re w+b\,ds)$, where
$$
 f=a(U-\Im G_j),\qquad b=-a(pU+\Re G_j).
$$

**Comparison.** Integrate upwards. Then
$$
 \sum c_iH_i\ \ge\ \int_{\rm right} J-\int_{\rm left} J.
$$
Charges may therefore be increased. Equal end prices $f,b$ cancel.

Indeed with $k_1=k/(1+B_x)>0$ the matching gives
$$
 d\log R=-\ell\,dB+k(B_x\,ds-B_s\,dx)-k_1|\nabla B|^2ds.
$$
This follows by differentiating the equality of angles. The terms with $dU$ cancel in $dJ$ since $dz\wedge dw=dz\wedge dB$. The result is just
$$
                 dJ=-R U k_1|\nabla B|^2\,dx\wedge ds .
$$
On each internal cut the left form minus the right contributes $-c_i H_i$. Changing to the artificial end value at an open cut gives the same contribution for its gap. The top integral vanishes since $B_x\to0$ and $R$ stays bounded.

On the bottom the contribution on each full gap is $\Lambda_i\int R\,dB$. Here match real slopes $\rho=-(\log |A|)'=-(\log|P|)'$ and put $r=R(0)$ in this coordinate. Then $d\log R=\rho\,dB$. Hence $\int R\,dB$ equals
$$
 r(g_{\rm actual}-g_{\rm trial})
 +\int_{\mathbb R}(R-r-r\log(R/r))\,d\rho/\rho^2\ge0.
$$
Indeed $\rho$ increases onto the real line in either gap since $\rho'=k_s>0$ by the boundary point lemma. Matching at small depth converges to matching slopes on compact slope intervals by Taylor expansion. These intervals exhaust both horizontal length measures. At a root of order $d$ the modulus on a root side at distance $\omega$ from the nearest bounding gap angle is comparable to $(s/(s+\omega))^d$ by factoring the root. Thus $R$ is bounded, $G_j$ is bounded and is real on the bottom. The integration by parts uses $R-r=O(\rho^2)$ at zero and $\log R=O(\log|\rho|)$ at infinity. This proves the comparison by integration between two height cutoffs.

We may merge a trial witness with an adjacent original when their $q_j$ agree. Keep the intermediate angle line with zero charge, giving a triple root instead of a slit there. The trial order increases and the angular distance to a bounding gap can only increase, so $R$ remains bounded. On compact subintervals of the unmatched actual gap it tends to zero, while the corresponding trial interval shrinks to a point. This gives zero bottom contribution. On the remaining gaps the same argument applies.

## 4. Price the ends to second order

To replace $f,b$ by prescribed $F,B_0$, take $e=1$ on the left, $-1$ on the right, and put
$$
 g=(F-f)/a,\qquad d=e\big((B_0-b)/a+p g\big),\qquad D=\int_0^\infty d\,ds .
$$
Take $A_1$ piecewise smooth, zero at bottom and top, with bounded derivative near the bottom and only upward jumps. Set $w=d+A_1'$ in physical depth. Let $y$ be the increasing side parameter in Section 5 and put $v=1-e^{-y/2}$. Use lower bounds $l,h$ for the end values of $u,k$, constant multiples of $(v,1/v)$ at closed ends and $(1/v,v)$ at open ends. Set $\sigma=1$ at closed ends and $\sigma=v$ at open ends, and $m=m_0\sigma$. At open ends use as $m_0$ a lower bound on $U/\sigma$ along the end above the current point. At closed ends use the sum of lower bounds on $U$ on the two half-lines from that point. For $M>1$ at closed ends use twice the global lower bound. These choices can be made per interval.

The angular width is $n\pi$. Use $r=e(\theta-\theta_{\rm end})$ and work only for
$$
 0\le r\le M=\min\{n/2,1+(y-4n)_+/8\}.
$$
The two regions are disjoint. Take $b_0\ge(1+|M_t|)/M$. With all data evaluated on the end at the same $t$, it suffices that
$$
 L=\frac{b_0|A_1|+u|d|}{\sqrt l}+\frac{b_0|g|+|g_t|}{\sqrt h},\qquad
 9L/\sqrt l+6|g|\le 4m/5,\qquad 5M L^2\le m u w.                  \tag{1}
$$
Assume exponential decay of the corrections at infinity. At the bottom assume bounded $g,g_t,d$ at closed ends and $g=O(s^3),g_t=O(s),d=O(s^2)$ at open ends.

**Proof.** All three functions $u,k,U$ are positive harmonic up to the first slit at distance $\pi$. For $u$ use the imaginary part of the inverse derivative in logarithm coordinates. For $k$ compose the harmonic function in the physical plane with the same inverse. For $r\le M$ we claim
$$
 U\ge m/3,\qquad uU\ge lm/9,\qquad kU\ge hm/9.
$$
First let $M\le1$. Positive harmonic functions dominate Poisson extensions of their nonnegative data on one side, by exhaustion. The strip kernel $\sin r/(2\pi(\cosh w-\cos r))$ has mass $(\pi-r)/(2\pi)\ge1/3$ on either half-line. At a closed cut use the half-line where the relevant bound increases and both for $U$. At an open cut work above the corner value of $t$ and use $t'\ge t$ throughout, applying Cauchy–Schwarz to $v$ and $1/v$ for $uU$.

For $M>1$ we have $y>4n$. By Section 5 all slits end at or below $T=n\log4$, and $t>T+4M$. On width $4M<n\pi$ above $T$ use the same kernel rescaled and subtract its reflection in $T$. The half-line $t'\ge t$ has mass at least $3/8$ before reflection and loses at most $e^{-2\pi}/(\pi(1-e^{-2\pi}))$. The entire side above $T$ has mass at least $3/4-2e^{-\pi}/(\pi(1-e^{-\pi}))>2/3$. These estimates follow by integrating $1/(\cosh w-1)$ on the omitted tails. Since $v(t)\ge1-e^{-6}$ here, the same bounds follow, using $1/v(t')\ge1$ on the upper half-line.

Add $R\omega$ to $J$, where $\xi=r/M$ and $\chi=1-\xi$,
$$
 \omega=e A_1\,d\xi+e\chi u d\,dt+\chi g\,dB
       =\Phi\,dx+\Psi\,ds+\Gamma\,dB.
$$
At $r=0$ this adds exactly the requested difference. At $r=M$ its tangential component vanishes. Near a closed root $A_1,ud=O(s)$, $\nabla t,\nabla\xi=O(1/s)$ and the horizontal intervals shrink to points in both charts. The top terms vanish. At an open cut use this correction only above the tip level $t_0$, with $g\to0$, $u d\to0$. Its tangential component then vanishes on $t=t_0$ too.

Write $H=k^2+\ell^2$, and from now on use $u_0$ for $u$ at the end. The curl of the first two terms is $-H u_0 w/M$. The coefficient of $d(J+R\omega)/R$ is
$$
 -H u_0 w/M+k(\mathbf a\cdot\nabla B-W|\nabla B|^2/(1+B_x)),\quad
 W=U+\Gamma-\Phi,\quad
 k\mathbf a=(-\ell\Psi-k\Phi-\Gamma_s,-k\Psi+\ell\Phi+\Gamma_x).
$$
Set $Q=b_0|A_1|+u_0|d|+H^{-1/2}(b_0|g|+|g_t|)$. Orthogonality gives $|\mathbf a|\le Q/u$ since $u=k/H$. Moreover
$$
 T=2W-a_x=2(U+\Gamma)-A_1/(Mu)+\Gamma_s/k\ge2U-2|g|-Q/u.
$$
Here $a_x$ denotes the first component. Using $1/\sqrt{uH}=1/\sqrt k$ and the Poisson bounds gives
$$
 Q/\sqrt{uU}\le 3L/\sqrt m,\qquad
 (Q/u+2|g|)/U\le(9L/\sqrt l+6|g|)/m\le4/5.
$$
Thus $T\ge6U/5$, $|\mathbf a|\le 4U/5$ and $W>0$. Maximizing the bracket first in $B_s$, then in $1+B_x>0$, gives
$$
 T-\sqrt{T^2-|\mathbf a|^2}\le|\mathbf a|^2/(2U).
$$
Multiplication by $k$ gives at most $H Q^2/(2uU)\le5HL^2/m\le H u_0 w/M$. Upward jumps add only negative curl, so the comparison persists.

This gives a simple integral test. Integrate $A_1'=-d+w$ inwards from each end, choosing $w\ge 0$ on successive intervals to pay for the square. The two primitives can be joined precisely when $\int w\,ds\le D$. To see this, the value from above minus the one from below is $D-\int w\,ds$.

Let $P$ denote the primitive for $w=0$. On one interval suppose
$$
 \frac L{\sqrt u\,\sigma}\le L_0+K c
$$
when the cost of the new interval is $c=\int w\,ds$. Bound $|A_1|$ by $|P|$ plus all costs so far, including $c$. It suffices to choose $w=5M\sigma b^2/m_0$ with $b\ge L_0+K\int w$. Put $a=5K L_0\int M\sigma\,ds/m_0$. For $a<1/4$, $b=L_0/(1-2a)$ works by substitution. Check $9 b\sqrt{u/l}+6|g|/\sigma\le4m_0/5$ too. On the infinite last interval use an exponentially decreasing bound for $L_0$, hence a squared exponential for $w$ and its integral. At the initial interval of a closed end use that both $P$ and the accumulated cost vanish linearly with $y$ before dividing by $u$. If a parameter is factored out, use its square for $w$.

## 5. Constructing the trials

Use $0<\Re z_0<n\pi,\ \Im z_0>0$ and
$$
 r=\tan(\pi/4-z_0/(2n)),\qquad v=\cos(z_0/n)=2r/(1+r^2).
$$
These map to the lower half disk and lower half-plane respectively. Assign weights $k_j$ of one to closed ends, zero to open ends and the given orders to interior roots. Their sum is $n$. Place them in order from $0$ to $n\pi$. With $v_j$ the corresponding real nodes take
$$
 A=2^n\prod(v-v_j)^{k_j},\qquad
 z=z_0+Z(r),\qquad q/A=H(r)+\sum_j q_j T_j(v).
$$
Here $T_j$ is the principal part of $1/A$ at $v_j$. By partial fractions $G_i=H+\sum_j(q_j-q_i)T_j$. In particular the interpolation conditions hold even at the ends, where $v-v_j$ vanishes quadratically. In a moving group subtract the common $q_j$ from all values. This avoids its principal parts even at coincidences. The functions $Z,H$ are analytic on the disk, real on the diameter, regular on the sides with $H(-i)=0$. One can also use $\tan((n\pi/2-z_0)/(2L))$, $L\ge n$, in the two analytic corrections, evaluated on the resulting smaller domain. It suffices to have continuous extensions at the top with exponential convergence of the functions and decay of their $z_0$ derivatives.

At an open end impose $G_{\mathrm{end}}=0$ at the corner and zero pressure on the adjacent gap. With $F=O(s^3),B_0=O(s^2)$, reflection gives the stated orders of $g,g_t,d$ since $U-\Im G$ vanishes at the tip and has $t$-derivative $\Im G=O(s)$.

Measure trial lengths in $z$. On the ends $z_0=iy$ or $n\pi+iy$. Check that physical depth $s$ increases strictly on both, with positive speed. This suffices for the geometry. In $z_0$ each factor of $A$ is a product of two real-rooted sine factors by cosine subtraction. Thus angle increases horizontally and $t$ increases with depth at fixed angle. The sides have constant angles. The gap maxima give precisely the slits of Section 3. In logarithm coordinates the new depth is positive harmonic with zero boundary on slits. Its difference under positive translation in $t$ is nonnegative on the slits and ends, tends to zero at the lower infinities and to the translation at the upper infinity. Thus $s_t>0$ inside by the maximum principle. Hence $\Re z$ increases with $\theta$ at fixed $s$, giving injectivity. On the base $s_y>0$ by the boundary point lemma.

The slit tips obey $t\le n\log4$, and on the sides
$$
 t\ge y+2n\log(1-e^{-y/n}),\qquad t_y\ge\tanh(y/(2n))
$$
by the exponential form of the sine factors. For $y>4n$ these give $t>n\log4+4M$ and $|M_t|<.15$ as used above.

For all strips choose the same positive leading coefficient $C$ of $F e^{-s}$ at infinity. Normalize $U(\infty)=C\exp(\Im Z(-i))$. All of $\Omega'$ is determined by the data, with at most simple poles on the bottom. On the sides
$$
 \begin{aligned}
 U-\Im G&=U(\infty)-\int_t^\infty\Im G\,dt,\\
 g_t&=uF'(s)/a-F(s)/a-\Im G,\\
 d&=e\left(B_0/a+\Re G+p(F/a+\Im G)\right).
 \end{aligned}
$$
At a bottom site the pressure drops by $\pi k_j G_j$ evaluated there, counting only half the actual order at either end. This follows from the residue of $q'/A$ or integration around a small arc in the base strip. Thus starting from $U$ at the left corner gives all the $\Lambda_i$. If these are nonnegative and the side values are positive, the maximum principle gives $U>0$ throughout. Near a site the real part of the logarithmic term interpolates the two limiting values linearly in angle. All checks now involve only real sites or functions of a single side variable, including the integrals in (1).

**Calibration.** Without changing $Z$ or the charges, add to $H$ a polynomial in $r$ times $1+r^2$ to impose the open conditions, zero pressure in every gap without a length bound, and equal values of $D$ on the two ends. Use one coefficient per equation starting in degree zero. Nonzero determinants certify exact solvability.

## 6. Cutting any circle

Cut labels name price pairs in **labels_verified.py** and Section 7. Reflection negates $B_0$ and preserves $F$. Use identical prices at a shared cut in a common orientation. Convex mixtures work by averaging the inequalities.

Charge $+1$ at each valley and $-1$ at each peak. Every ordinary original gap has lower bound $\pi\delta$. Across a witness this lower bound applies to the sum of the two mixed gaps when both neighbors are originals.

**Peak strips.** On an arc between witnesses take a peak with the neighboring selected valleys, which may be many gaps away. Let $a,b\ge1$ count the originals on its left and right arms between peak and valley. The two outside valleys on an arc are terminal. For an arc with only one valley, cut through its gap with open label 0 and give half its charge to each adjacent witness strip.

If the first peak has $a=b=1$ and there is another peak, include it in the next strip instead of making it a center. Do the same at the other end, always leaving at least one center. Use the following four rules for the left end of a centered strip and their reflections on the right.

* At an ordinary terminal valley (T) cut through the first original towards the peak, or the second for labels 5 and A. The valley is charged entirely in the witness strip. The label rule is given just below.
* For a peak included from the end (Z), cut through the first original towards that included peak, using label 2. Thus the first two gaps carry $-1,+1$ for the included peak and its next valley. The outermost valley again belongs to the witness strip.
* Cut on each valley gap shared by centers. Call an arm short if it has fewer than 28 originals and is no longer than the other arm of its center. Mark the cut S or L according as the **neighbor's** arm here is short or long. For $\epsilon$ equal to our short indicator minus the neighbor's, charge $1/2-.03945158\,\epsilon$. Use the open price for two short, two long or mixed arms, with the mixed $B_0$ signed by $\epsilon$ before reflection. The charges sum to one and the signs give identical prices. Additionally transfer $\max(0,2/(5a)-1/(3\min(b,28)))$ from this peak to this valley, adding at the valley and subtracting at the peak. This only decreases the sum because of the deletions in Section 1.
* For $a\ge28$ use a prefix X with the appropriate preceding rule, ending on the 14th original after the valley (15th for T, which starts on the first original). Then repeat single original steps, leaving a cut original and 13 full originals on the central side (R). Use the same closed price R facing towards the center at every such join. No extra transfer is made on this long arm.

For T use label $\min(a,7)$ with the following choices. When both ends are T and the smaller count is 1, use B for two ones, otherwise 7 opposite the one and label 2 for the one facing two. With the other end not T, use 2 for two ones, and $a+1$ for $2\le a\le3,\ b\le2$. Use C for $a=1,b=2$ with opposite end S. Replace 5 by A. Here B and C are mixtures with weights $3/10,7/10$ on $(1,6)$ and $(3,1)$ respectively, all cutting through the same original.

**The sharp exception** is a single peak with arms 5 and 6. Orient it in that order. Use 5 and 6, hence exactly the two cuts at sites 10 and 19 of the cell, enclosing its gap 13. Section 7 supplies these comparisons directly. **cover.py** checks all central pairs up to reflection, capping counts at 28. A pair with counts $1,1$ and a terminal end cannot have its other end shared by centers after the inclusion rule. See **cases.py** for the resulting lists.

**Witness strips.** From a terminal cut go outwards through the valley towards the witness. Before the valley there is one full original for 5 or A, none for the other labels. Beyond the valley let the two counts of originals before reaching the witness be $a,b\ge0$. For $a\ge23$ take a prefix V ending on the 14th original from that valley and then use the same repeating step towards the witness until nine originals remain. Replace the label by the repeated end and $a$ by 9. Its valley has already been charged in V. Apply the reflected rule to $b$.

Write $M=a+b$. Both labels 5 with $M=15$ require moving both cuts from 10 to 13 in their respective cells. Call these cuts K. They leave four full originals before each valley. The adjacent exact peak comparison simply starts at 13 instead of 10. No charged gap passes through the cut.

For $M\ge2$ index the $M$ originals between the valleys from 0. Use the fractional position
$$
 p=a-1+l_{\rm left}/(l_{\rm left}+l_{\rm right})
$$
when $ab>0$, with the two lengths at the witness. At $a=0$ use $p=0$, at $b=0$ use $p=M-1$. For a trial place the witness at this fractional position in the **physical** piecewise linear interpolation of its original sites. Check trial steps between these originals against $\pi\delta$. Splitting the step in this ratio respects both mixed lengths. At either extreme merge as in Section 3, collapsing the uncharged mixed gap. For $M=1$ merge with the sole original, for $M=0$ there is just the witness.

The unrestricted counts remaining on a side run from 0 through 22, so the union of required positions is
$$
 [\max(0,M-23),\min(22,M-1)] .
$$
For equal labels take just the left half by reflection. With a repeated end on the left the range is $[8,9]$, or just 8 for $M=9$. These ranges include both repeated ends. For each certified parameter interval the trial positions at the two ends bracket the specified fractional positions, so the intermediate value theorem covers the interval. For step $j$ to $j+1$ check the pressure without the witness if the range reaches above $j$ and with it if it reaches below $j+1$. Only its own drop changes sides. At merged endpoints use the combined drop.

Thus the finite checks suffice for every number of sites and every arrangement of vacancies. After adding the strip inequalities all end terms cancel. The valley heights pay for the peaks, contradicting Section 1.

## 7. Through equality

On the cell the signs give exactly the charges $+1,-1,+1$ in gaps $8,13,19$ by Section 3. The prices at sites 10, 13 and 19 are the exact end terms of this cell. This proves the exceptional peak comparisons at once, using the ordinary floor and the positive pressures inside those cuts. The end at 6 uses the reflection of the price at 19 when oriented like 5.

Here are details of their evaluation in **sharpfields.py**. Center at a site $j$ of interest. With $w=\exp(i(z-x_j)/55)$ write
$$
 P=\gamma w^{-55} A(w),\quad A(w)=\prod_i(1-b_i w^2)^{d_i},\quad
 b_i=e^{-2i(x_i-x_j)/55},\quad J_i=\lambda_i-\lambda_{i-1}.
$$
The unit constant $\gamma$ follows by expanding the sines. By the jumps and mean in Section 2,
$$
 \Omega=C+i\sum_i J_i\log(1-b_i w^2)
$$
up to an imaginary constant. Thus $dq/dw=2P\sum_i J_i/(w(1-b_i w^2))$. Form $V$ by dividing coefficient $l$ of $2A\sum J_i/(1-b_iw^2)$ by $l-55$, omitting the absent odd term 55. Then
$$
    G_j=(V(w)-V(1)w^{55})/A(w).
$$
Cancel $(1-w)^{d_j}$ before evaluation. To follow the end line put $r=e^{-s/55}$, $\Re z=x_j+(1-r)X$ and solve for zero imaginary part of $-P e^{-s}/(1-r)^2$. Check the unwrapped argument $(55-2j)\pi$ at the panel center. Continuity and strict monotonicity fix the branch. The normalized derivative $J=(1-r)iP'/P$ gives $p=\Im J/\Re J$ and $(1-r)t_s=|J|^2/\Re J$. Tabulate $e^{-s}$ times the two prices divided by $(1-r^{55})^2$ and the similarly scaled $f'(s)$ divided by $1-r^{110}$, using $f'(s)=aU t_s$.

**The critical witness.** For $(M,\text{left},\text{right})=(16,6,5)$ the split $p_*=8-\alpha/\delta$ leaves no margin. Use $\beta=\delta(8-p)-\alpha$ for $|\beta|\le .048$ and ordinary trials away from this interval.

In **anchor.py** take the interval of the sharp example from the middle line at 19 through the witness to the middle line at 10. Choose $A_*$ by matching log moduli at all gap maxima up to a constant $c$. Solve for the nodes, critical points and $c$ by contraction as in Section 2, with factor below $.1$. In the two log charts all slits now agree after translation. Thus
$$
                  P(z_*)=\pm e^c A_*(z_0)
$$
defines the exact coordinate change, with a real translation understood. The inverse maps extend across the bottom by reflection. Both have the same order at every branch, including square roots at gap maxima. Their difference $Z_*=z_*-z_0$ extends at the ends too, and tends to a constant of imaginary part $c$ at the top with exponential error, by the leading terms of the two products. Use the exact stationary interpolant divided by two with the corresponding choice of sign. Divide it by $A_*$ and subtract the principal parts in $v$ to obtain $H_*$. Along the sides the corresponding $G$ and $U$ are the original fields times $e^c$, so both prescribed end forms hold exactly. To evaluate the chart on a side, solve for $(s-y)/(1-e^{-y/n})$ by matching moduli after removing the common double zero. Near an interior root solve for the positive ratio of physical and base displacements after removing the common power.

Translate the witness by $-\pi\beta$ relative to its two neighbors. Perturb $Z_*,H_*$ by rational functions of $r$ with polynomial coefficients in $\beta$ vanishing at zero. Move each interior node by a polynomial vanishing at zero. Keep the two valley charges at $1-O(\beta^2)$ and all other charges zero. Choose the linear coefficients of the nodes to make the physical gaps agree to first order with the prescribed lengths except at the valleys, by subtracting the velocity of $Z$ and dividing by $z_*'$ at each site. Add a polynomial of degree two times $1+r^2$ to $H$ to set both valley pressures to zero and make the two values of $D$ equal. This linear system is nonsingular on the interval, so its coefficients vanish at zero too.

**Stationarity supplies the double zero.** Apply the uncorrected comparison of the exact strip to the moving strip, with the latter playing the role of the actual configuration. Keep the length terms on the right, regardless of sign. At zero all ratios $R$ equal one, the two valley pressures vanish and the mixed pressures coincide. The first-order length contributions therefore sum to zero. Changing charges to the moving ones costs $O(\beta^2)$. For a strip matched to itself the uncorrected comparison is an identity and changing the two ends to the prescribed ones gives exactly $2D(\beta)$ as surplus. Thus $2D(\beta)\ge -O(\beta^2)$ on both sides of zero. It vanishes there and is differentiable, so $D'(0)=0$. All terms are analytic by the nondegenerate local coordinates and uniform exponential convergence at the top.

We can now divide $D$ by $\tau^2$ and $g,d,g_t,A_1$ by $\tau=\beta/.048$ in the check for $|\beta|\le .048$. The first test is only made stronger and the second is unchanged. No decimal approximation to a zero is used to infer its order.

## 8. Checking the inequalities

Run in this directory on 64-bit Linux with GCC and Python 3.11. The last argument is the worker count. A run on 44 workers took 3 h 28 min for 24,578 ordinary strips and the equality neighborhood across 8,239 cases.

```sh
python -m pip install python-flint==0.9.0 pybind11==3.1.0
mkdir -p .verification
g++ -O3 -std=c++20 -shared -fPIC $(python -m pybind11 --includes) dyadic.cc -o .verification/dyadic.so
PYTHONPATH=.verification python verify.py 44
```

**What to verify.** The 408 MB of trial data suggest nodes and coefficients. All bounds are recomputed. Binary64 numbers mean their exact values. Other decimal strings denote exact decimals. **verify.py** checks every strip and the union of its intervals against **cover.py**, with the interval $[7.865,7.91]$ supplied by Section 7. Each compressed record gives the case, range and dimensions in JSON followed by the real poles, auxiliary parameters and coefficient matrix in little-endian doubles. **jet.json.xz** supplies the five perturbation orders at equality.

In **lines.py**, put $r=\tan((n\pi/2-z_0)/(2L))$. For ordinary strips use $L>n$ and the basis
$$
 1,\quad r,\quad (r-p)^{-1},\quad a/(1+r^2+a),\quad ar/(1+r^2+a)
$$
with $|p|>\tan(n\pi/(4L)),\ a>0$. In Section 7 use $L=n$ and replace the first three groups by successive
$\sqrt{1-p_j^2}/(1-p_j r)\prod_{i<j}(r-p_i)/(1-p_i r)$, $|p_i|<1$. Multiply by $1+r^2$ for $H$. The columns in **cases.py** describe interior nodes, a positive reduction of the charges in a nonnegative direction, then $Z,H$, all in powers of a parameter on $[-1,1]$. **check.py** integrates $\Im G\,dt$ and $d\,ds$ down the sides, solves the calibration by determinants and applies (1). For the prices **labels_verified.py** returns $e^{-s}(F,B_0,F')$. To check derivatives use
$e^s\,\mathrm{term}(h,k)=\int_0^s e^{(k-h)t}\,dt$ and
$2\sinh(s)\tanh(s/4)=2\cosh s-4\cosh(s/2)+2$.

**Error bounds.** Use Arb balls and the sum of absolute Taylor coefficients in the parameter and local side coordinate $x$ on the unit bidisk. Truncation costs the discarded norm. Integration in $x$ from 1 costs at most twice the error. Removing powers known to divide a function does not increase the error. In **bounds.py** store $x^i\tau^j$ at $i+(2X-1)j$ for $i<X$, so products cannot overlap.

For inversion divide the residual bound by the modulus of the constant minus the remaining norm. Scalar implicit equations use contraction on the same algebra with a fixed approximate inverse, testing twice the step bound as radius and derivative norm below $.49$. For exponentials check a polynomial $q$ by its defect $q-q(0)-\int q\,df$, matching the constant. Multiply the defect by $\exp\|f-f(0)\|$. Indeed $q\mapsto\int q\,df$ iterated $k$ times costs at most $\|f-f(0)\|^k/k!$ by ordering $k$ integrals along radial dilation of the monomials according to their positive degrees. This works for either the stored or the total degree and also for the sine and cosine pair. For logs divide the integrated defect $f\,dq-df$ by the same lower bound as for inversion, since multiplying before integration by extra powers can only enlarge the integration denominators. Input errors use the derivative bounds along the joining segment.

In **fast.py** and **dyadic.cc** the same estimates use signed integers in units of $2^{e-100}$, normalized to norm below $2^{100}$. Split each integer at 50 bits. Dropping the low product and flooring the cross term costs below two units per pair. In the integral defect each pair has weight between zero and one. Charge a unit for each other rounded division or shift. With dimensions at most 64, even guesses below $2^{113}$ per entry have norm below $2^{125}$. Convolution sums fit signed 128 bits by the product of norms divided by $2^{100}$, even before division by total degree (factor at most 126). Floating guesses enter only via checked residuals. Reexpanding in Chebyshev polynomials for a real parameter costs at most $XY^2$ units from halving in dimensions $X,Y$. Use $|T_j|\le1$ and interval Horner in $x$.

Beyond $Y_0=42\max(L,55)$ give each decaying term the weight $\rho=\exp(-(y-Y_0)/\max(L,110))$. The same norm estimates hold with constants separate and decaying remainders divided by $\rho$, since $\rho^2\le\rho$. Each basic exponential admits this weight, using $s e^{-s}\le e^{-s/2}$. The constant parts of the two integrands, $g$ and $g_t$, vanish by the normalization at infinity. Thus their bounds decay with this weight. Integration costs at most $\max(L,110)$ and preserves the weight, as required for the last interval.
