# Why the sharp constant is transcendental

Use the notation of [Section 2 of the proof](../angle-proof/README.md#2-the-cell-that-determines-the-constant).
The isolated zero of $(F,F_1,F_2)$ is simple by the derivative bound there.
We show that $S_*$ is transcendental even though the coordinates $t$ are algebraic.

For the sites in the first cell write $\phi_j=\pi x_j/55$ with $x_j$ in units of $\pi$.
Put $k=\pi/55$.
For $j>0$ put
$$
 v_j=(1,\mathbf1_{9\le j\le19},j-1-27\mathbf1_{j\ge20}),
 \qquad v_0=(0,0,0).
$$
Then $e^{ikx_j}=(-1)^{\mathbf1_{j\ge20}}\prod_i U(t_i)^{v_{ji}}$,
where $U(t)=(1-t^2+2it)/(1+t^2)$. Negative powers use complex
conjugation. The real and imaginary parts of each phase times
the conjugate of another give cosine and sine of the difference.
For each pair the sum of absolute differences of the entries
of $v_j,v_l$ is at most 28. Thus the sine and cosine of the
difference have a common denominator and integer numerators of
total degrees at most 56, using the formula for $U$. Let
$N_{jl}$ be the sine numerator for $j<l$. Up to powers of two,
a common denominator for $F$ is
$\prod_{j<l}N_{jl}^3$, because each pair enters a reciprocal
product with exponent at most two and a cotangent at most
once. Each replacement of a denominator factor in a summand
uses another polynomial of degree at most 56. Thus $F=P_0/Q_0$
with integer polynomials of degrees at most
$3\cdot56\binom{28}{2}=63504$, and $Q_0$ nonzero at the root.
The system of polynomials
$$
                P_0,\quad \partial_1 P_0,\quad \partial_2 P_0
$$
has a simple zero there. Indeed passage between this system and
$(F,F_1,F_2)$ multiplies by a triangular matrix of functions with nonzero
diagonal there, by the product rule.

To see the degree bound without any assumption on zeros
elsewhere, call the three polynomials $P_i'$ for $i=1,2,3$,
and add $z t_i^d$ to equation $i$, where $d=63505$.
The simple zero continues for real $z$ near zero by the implicit
function theorem. Over $\mathbb Q(z)$ the quotient by the three
new polynomials is spanned by the $d^3$ monomials with each
exponent less than $d$. Replacing $t_i^d$ by $-P_i'/z$ lowers
total degree. Hence $1,t_j,\ldots,t_j^{d^3}$ are dependent in
that quotient for any $j$. Clear denominators in this ideal
membership and cancel any common power of $z$ in the resulting
relation coefficients. The relation holds along the continued
zero for small nonzero $z$. Passing to the limit gives a
nonzero polynomial over $\mathbb Q$ of degree at most $d^3$
annihilating the original $t_j$.

In particular $\zeta=U(t_3)=\exp(2\pi i S_*/55)$ has degree
at most $2d^3$. If $S_*/55$ were rational of reduced denominator
$n$, [cyclotomic irreducibility](https://people.reed.edu/~jerry/361/lectures/dirichletcyclo.pdf)
would give $\varphi(n)\le2d^3$. The ratio $\varphi(n)^2/n$
is at least $1/2$, by multiplying the factors
$p^{a-2}(p-1)^2$ for prime powers $p^a$ exactly dividing $n$.
Only the prime 2 can contribute a factor below one.
Hence $n\le8d^6$. The [interval check](../verification/check_score.py) gives
$$
 \frac{14932337509189219959800330632}{816845189616206158731373386577}
   <\frac{S_*}{55}<
 \frac{257320010621393104482857713}{14076202921259093450177356200}.
$$
The positive cross difference is one and the denominator sum
exceeds $8d^6$. For any reduced fraction inside this interval,
its denominator is a positive integer combination of the two
denominators by the determinant-one identity. This excludes
rationality. Finally if $S_*$ were algebraic irrational, the
[Gelfond–Schneider theorem](https://www.cambridge.org/core/books/abs/irrational-numbers/gelfondschneider-theorem/BEB195D155B5E21FC90467893CFBEE6E)
would make the value $\exp(i\pi\cdot 2 S_*/55)$ of
$(-1)^{2 S_*/55}$ transcendental, contradicting algebraicity
of $\zeta$.
