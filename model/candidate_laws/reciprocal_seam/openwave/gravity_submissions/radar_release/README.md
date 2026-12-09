# A clock and bearing test of the radial fall profile

The inner station of the spherical dust construction can test how the initial motion of a released marker varies across eight radial intervals. Two stationary beacons exchange marked signals both ways. At each outer station the inner observer also times a radial echo. The data used here are the archived local clock bins and the bearings; the source counts and mass parameters enter only in a subsequent comparison with the supplied dust coupling. [Original annular appointments and calibration](../../row_26/tagged_mass_response/annular_survey/README.md)

## What follows from the records

Let the inner observer set its time origin and use its own proper time for radar time \(T\) and half the elapsed round trip for range \(x\), in units with the signal speed equal to one. Assume a smooth static spherical region, reciprocal radial null propagation, fixed reflecting stations, and radial timelike geodesic release from rest. Then the radial metric in these coordinates is \(N(x)^2(-dT^2+dx^2)\), with \(N(0)=1\). The clock-transfer ratio is \(k_i=N(x_i)\). The geodesic equation gives the initial radar acceleration \(a(x)=-\partial_x\log N\), so
\[
 -\frac{1}{x_j-x_i}\int_{x_i}^{x_j} a(x)\,dx
 =\frac{\log(k_j/k_i)}{x_j-x_i}.
\]
This predicts a range average of many markers' initial accelerations in the inner observer's radar chart. No endpoint value of the acceleration is assumed. The radius for an outer station follows from the impact parameter of its reciprocal oblique ray: \(R_i=8k_i\sin\psi_{\rm inner}/\sin\psi_i\). The inner radius 8 is a separately supplied areal standard.

If \(R\) increases along the arm and \(-a=C/R^p\) with a constant positive \(C\) and \(p\ge0\), multiplying the measured inward mean by the range of \(R^p\) gives a necessary interval for \(C\). One value must belong to **all** the strips. The script intersects the two reciprocal clock comparisons and propagates two stamp bins per difference and \(10^{-8}\) radians per angle. The eight strips use stations 0, 2, 4, 6, 8, 10, 12, 14, 32. Station 0 here denotes the inner clock of this dust survey. No native Level 202 clock is identified with it.

On each nonempty source the intersections are empty for exponents 0, 1 and 3, even allowing an arbitrary gain for each exponent. The inverse-square coefficient intervals both contain the dust law's independent prediction \(C=\mu/\sqrt{1-2\mu/8}\) with \(\mu=1/12,19/132\) respectively. On the heavier source the interval is [0.13921736, 0.15445851]. On the blank every tested exponent admits zero. The exponent comparison is retrospective and finite. Other functions, including smooth redistributions with the same integrated acceleration on each strip, remain possible. The existing isolated-clock versus release control tests whether light and freely falling matter share the prescribed geometry. [Independent release records](../../row_26/tagged_mass_response/clock_monopole/README.md)

## Reproduction and scope

Run `python -B model/candidate_laws/reciprocal_seam/openwave/gravity_submissions/radar_release/experiment.py` from RER with mpmath. It verifies the archived input hash and compares the intervals against all four exponents. The native Reciprocal Seam exterior still needs its own calibrated source-dependent proper-clock transfer, radial null ranging and free-body identification. The dust gain is an input of that construction. The calculation supplies no native value of \(G\).
