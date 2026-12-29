# Why 54 spikes set the threshold

The unknown is a finite complex measure on a circle of circumference one.
We observe only its Fourier coefficients at integers from $-m$ to $m$.
Many measures can have these data. The question is whether a given train
of spikes has strictly less total variation than every other one.
For spikes, total variation is the sum of their absolute amplitudes.

## One inequality decides recovery

First suppose that every assignment of signs to the spike positions can be
interpolated by a real trigonometric polynomial $q$ in the observed band
with $|q|\le 1$. Any difference between two measures with the same data
integrates to zero against $q$. For a real difference, choose the signs
of its masses at the original sites. Then the mass it could remove there
cannot exceed the mass it must add elsewhere. Equality forces the
difference onto the contact points of $q$, where the Fourier columns
are independent. Averaging over rotations gives the complex result.

If interpolation fails, take the smallest possible uniform norm with
the prescribed signs and zero derivatives at the original sites.
This norm exceeds one. Alternating extrema away from the sites give a
second set of points called witnesses. Form a sine product $P$ with
double zeros at the originals and simple zeros at the witnesses.
Each gap acquires a positive height $H$ by integrating the reciprocal
of $P$ on a vertical line and taking the absolute value.

By residues, failure would force

$$
  \sum_{\rm peaks} H > \sum_{\rm valleys} H .
$$

These labels come from successive sign changes between consecutive
witnesses. The first and last changes give valleys. The labels
alternate in between. [Section 1](../angle-proof/README.md#1-from-measures-to-heights)
gives the reduction, including the strict inequality for complex measures.

## Where the constant comes from

In the extremal example two copies of a cell each contain a witness
and 27 spikes. Each cell has one peak and two valleys. Write $D$ for
the excess of the peak over the two valleys, up to a positive factor.
The separation and two free displacements determine all the sites.
The [three equations](../angle-proof/README.md#2-the-cell-that-determines-the-constant)
set $D$ and both displacement derivatives to zero.

Decreasing the separation slightly makes $D$ positive. Splitting each
double zero into two simple zeros gives actual measures with identical
Fourier data. At $m=54$ the 56-atom competitor has strictly less
variation than the 54-atom original.

## Why no configuration does worse

The hard direction is to bound all possible sums of peak heights.
Cut the configuration into strips. Compare each strip to a trial by
matching the arguments of the two sine products at equal depth.
For the horizontal displacement $B$, the error in Stokes' theorem is

$$
 -R U k_1 |\nabla B|^2
$$

with all three factors positive. Thus the interior contributes with a
known sign. The comparisons assign boundary terms that cancel when the
strips are put back together. The checker verifies the local inequalities
and the coverage of the continuous parameters. Near equality, stationarity
makes the first-order error vanish, so the argument can reach the exact
threshold.

The [full proof](../angle-proof/README.md) supplies the boundary estimates,
the rules for cutting an arbitrary configuration, and the interval bounds.
This overview omits those steps.
