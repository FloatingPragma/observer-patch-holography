# From two delayed reports to a test of the continuum volume

[Programmed realization of the five coefficients](rail_modes.md) · [Anonymous history inverse](rail_history.md) · [Independent optical clock test](rail_circle.md)

**On the eleven registered sites, two surface reports per receiver suffice to predict every position measurement.** We can also specify five complex comparisons of the effective free field which, if calibrated on this same charge, recover that entire distribution. The two statements have different evidence. The first uses newly simulated observer records. The second makes a prediction for an independent wave measurement.

[Material positions, clocks and identity](rail_motion.md) · [Aggregate records](rail_products.json) · [Predictions](rail_volume.json) · [Reader](rail_volume.py) · [Independent tests](test_rail_volume.py) · [N.273–274](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=512)

## 2a → 2b · Exactly what is encoded?

Use the [G launch and two receiving seams](rail_motion.md#2a--what-reaches-each-receiver) on `20261203-electric-seams-v1`, Level 202 r3000, seed 2026120202. The run manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. After each unmonitored material stop read signed blank differences \(X=162 E_2\) and \(Y=1458 E_3\). Both readings come from the same field history. The material stops are timed by the [separate modular comparison](rail_clock.md). Use the calibrated integer lattice of the field replies. The reverse pilot errors are below the rounding margin.

For each placement i make the row

\[
 d_i=(1,X_P,Y_P,X_P^2,X_PY_P,Y_P^2,X_Q,Y_Q,X_Q^2,X_QY_Q,Y_Q^2).
\]

With rows in GABCDEHJKLF order the determinant of D is 47999264005993130156096. On a common batch of stopped trials P and Q each keep only five sums. Prepend the number of trials. This gives \(r=pD\) for the unknown count row p. The predicted sum of any position observable f is \(rD^{-1}f\). In particular all eleven site indicators, three components of displacement, any region membership and any moment of the material range follow. Ten independent linear expectations in addition to normalization are necessary for arbitrary mixtures on eleven sites. The first two field writes together have rank ten including normalization and merge E with H.

| Which sums are available? | First order | Through second | Through third | Through fourth |
| --- | ---: | ---: | ---: | ---: |
| P alone | 3 | 6 | 10 | 11 |
| Q alone | 3 | 6 | 9 | 11 |

The ranks include the constant. Either team can work on separate copies if it keeps mixed moments through degree four. The positive and negative parts of `equal_cubics.signed_weights` in the receipt are two preparations with the same first three orders. Their probabilities of occupying a branch differ by .04038 at P and .04917 at Q. A single signed bin can label a sharp placement. The order bound concerns the sums retained after discarding event labels.

With \(2^{26}\) fresh simulated copies per stop and protocol all reconstructed counts are nonnegative integers. The largest frequency discrepancy from the independent [bin reports](rail_signals.json) is .000174 rounded up. The simultaneous allowance on the 363 new frequencies is .000326. This inference uses exact sums on common trials. The inverse can amplify independent errors in column-normalized means by a factor of 54,273. Splicing the two sets of quadratic totals from independent batches gives 110 noninteger counts and some negative estimates. Keep the two protocols separate.

The map determines every function on these sharp positions. It leaves internal polarization and relative phases between placements unconstrained. A [phase-flip control](rail_motion.md#1-and-2a--what-preserves-identity) demonstrates the first limitation. The unmarked position distributions at different stops do not define a joint trajectory.

## 2a · What must the continuum predict?

The [regular scalar reconstruction](RECONSTRUCTION.md#the-holographic-target) uses a calibrated surface square and a fourth power with the blank contractions removed. For a propagating tangential mode of energy E and momentum p, write \(q^2=E^2-|p|^2>0\). The plane value A and normal derivative B give the full scalar test at depth z,

\[
 \Phi_z=\cos(qz)A+\frac{\sin(qz)}qB .
\]

The two distinct signs of normal momentum are the missing degree of freedom of a single plane image. In the stated regular free sector [N.158](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=367) proves the inverse and its relation to the two AdS fields. A claim about the whole surface CFT would also have to handle the [extra observables of N.159](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=368).

Assume identical translated linear coupling of an occupied location to the two channels at a matched time. Set wave speed to one in the effective chart. In the [material survey](rail_motion.json) write \(c=1/\sqrt5,\ u=\sqrt{(1+c)/2},\ v=\sqrt{(1-c)/2}\). The axial indices are \(s=(0,1,2,3,4,5,6,1,2,4,5)\), the branch flag z is zero on the first seven and one on the final four, and \(e=s\bmod 2\). The coordinates are

\[
 \big(us,v[e+(2e-1)z(1+\sqrt5)/2],vz\big).
\]

At \(E=4\lambda,\ \lambda=2\pi/(7u)\), take planar momenta \((n\lambda,0)\) and \(q_n=\sqrt{E^2-n^2\lambda^2}\). For weights p the predicted complex comparisons are

\[
 A_n=\sum_i p_i e^{2\pi i n s_i/7}\cos(q_n v z_i),\qquad
 B_n=\sum_i p_i e^{2\pi i n s_i/7}\sin(q_n v z_i)/q_n.
\]

1. Read \(B_1,B_2\). Only the four branches contribute. The real and imaginary parts give an invertible four by four Fourier system on indices 1,2,4,5.
2. Subtract the four predicted contributions from \(A_1,A_2,A_3\) and normalization. The seven-point Fourier inverse recovers the central weights.
3. Keep a transverse direction out of the inversion. The receipt gives `held_azimuth` for momentum \((0,\pi/(2v))\) with positive normal momentum at the same E.

`free.rows` gives the constant followed by real and imaginary parts in order \(A_1,A_2,A_3,B_1,B_2\). The lower bound on the least singular value exceeds .122 by an interval estimate of the inverse Frobenius norm. Smooth apertures whose calibrated matrix perturbation is smaller in operator norm preserve invertibility. The determination concerns a specified finite list of locations. A smooth density extending away from them would require further measurements.

## A test that cancels two unknown detector gains

Two heights alone let arbitrary two-channel mixing absorb the normal wavenumber. To test the translation law, use a separately realizable tilted comparison, or declare this orientation as a hypothesis before reading the independent wave detector. Keep the longitudinal direction. Take the unit normal \((0,u,-v)\). The measured coordinates give four signed heights.

| Height | Sites |
| ---: | --- |
| 0 | G, B, D, H |
| \(c\) | A, C, E |
| \(2c\) | J, F |
| −1 | K, L |

Subtract the blank. Multiply a complex response at each location by \(e^{-2\pi i n s_i/7}\) and call the result \(R_i\). At a fixed momentum an arbitrary common nonsingular two-channel matrix may mix the plane and normal responses. Addition of angles gives

\[
 R_J+R_G=2\cos(q_n c)R_A,\qquad
 R_K=R_L=\frac{\sin(q_n(1+c))R_G-\sin(q_n)R_A}{\sin(q_n c)} .
\]

Use G and A for calibration. The J comparison tests the wavenumber on \(0<q_nc<\pi\). For the first mode the multiplier is −.5080619925. Withhold K and L. Each should read \(-.3727342153 R_G+.8380704363 R_A\). If every reading has error at most \(\delta\) in norm, allow \((2+2|\cos(q_n c)|)\delta\) in the first comparison and \((1+|\alpha|+|\beta|)\delta\) in the second with \(\alpha,\beta\) its two predicted coefficients. Use the interval coefficients in `free.tilted.tests`. The rotated inversion uses \(A_1,A_2,A_3,B_2,B_3\) and has certified minimum singular value above .123.

**A negative check on the same law.** On the stopped tree every exterior linear response is harmonic at C by the [gradient identity](eleven_chart.md). The signed input difference of the two incident transfers at C is a pure gradient. Any affine filter of these histories therefore satisfies \(2r_C=r_B+r_D\). The tilted comparison would force \(R_C=\cos(2\pi n/7)R_G\), contradicting independence of the two calibrated columns at 0 and c. Thus a linear filter of this exterior setup alone cannot perform the proposed two-channel measurement. Nonlinear products, other sources and other instruments remain possible.

## Can a detector distinguish depth at the same projected position?

B → K and D → L are each a displacement by minus one tilted normal. The two projected coordinates within either pair are equal. On the proposed scalar mode, before removing the known axial phase, the second response difference must equal the first times \(\exp(4\pi i n/7)\). This cancels any common linear mixing. The three field differences at Q are (0,9,31) and (0,−9,−31) in units of 1/1458. Their sign reversal excludes the required nonzero response from any common linear temporal filter of these samples.

The same sign test extends to the five pairs GH, AE, BD, JF, KL. In Q's lattice units (18,162,1458) every pair sums to (4,74,684), twice C. Centre the last two readings at C. Reflection negates them both. The even and odd ranks through degrees one to four are (1,2), (4,2), (4,5), (6,5). Adding the first reading gives (6,3) through second order and (6,5) through third. These are exact ranks on the eleven labelled positions.

With the axial origin shifted to C the same reflection preserves each height and conjugates each predicted mode. The real parts and normalization span the six even functions. The imaginary parts span the five odd ones. Any collection of even products of the centred signals misses all five distinctions. A shifted reference can retain them. See the `reflection` table in the [receipt](rail_volume.json).

## What would close the physical identification?

The [face replay](../../openwave/row_27/rail_match.md) independently checks the electric transfer. The [relative gain test](../../openwave/row_27/rail_gain.md) asks whether a Gaussian comparison can represent particular stopped products. For the continuum implication the missing reading is an independently normalized plane and normal response on the same material preparations, with the same time and length scale. Feeding the inverted counts into the mode table gives forecasts. Agreement after applying the inverse to those forecasts checks algebra only.

The next test is the two-channel measurement of G, A, J followed by K and L, with fixed apertures, blank, clock conversion and the above errors. Use a different control coupling to check sensitivity to reversal of the signed height. A successful calibration would identify the specified local scalar comparisons. Extending the result to a continuum requires compatible measurements on overlapping charts and error bounds under refinement. The [four-route test](rail_light.md) separately excludes a simple identification of field onset with light range. Neither the effective expansion history nor gravitational response is determined by the volume of this survey.
