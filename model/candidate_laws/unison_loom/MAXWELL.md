# Does the observer need three spatial directions?

**2a · Measurements.** With one specific reading of angles, all four
320-home Loom histories resolve variation in three spatial directions.
Even a change of inertial frame fails to remove a direction in this
Maxwell description. The four 80-home histories leave that test open.
The result depends on which electric reports we identify with angular
moments of radiation. The original screen calculation still predicts
the same reports.

**2b · Whose world?** A receiver can replay a growing ball centred on
their own clock. The two receivers recover identical inputs after
delivery. We have no range between their centres in this construction.
A flat chart and a slowly expanding de Sitter chart fit. A change in
the interpolation between measurements changes the interior while
preserving every measured average.

**A quantum description exists for a finite menu.** A supplied
[coherent Maxwell field](MAXWELL_WINDOWS.md) gives probabilities
within 0.00811 of the calibrated classical process for every event
on 13,440 projected electric reports conditional on the drive.
This reading needs no intermediate 2+1D continuum. It leaves the
quantum origin of the signals, physical expansion and gravity open.

[Plan and follow-ups](MAXWELL_PLAN.md) · [Receiver calculation](maxwell_sky.py)
· [Results](maxwell_sky.json) · [Cone](maxwell_cone.py)
· [Samples](maxwell_cone.json) · [Algebra in Lean](MaxwellSky.lean)
· [Independent checks](test_maxwell_sky.py)

## Replay a history

From the repository root, with the model dependencies installed, run

~~~sh
python -B -m model.candidate_laws.unison_loom.maxwell_cone loom-maxwell.html
~~~

Open the file locally. Select a receiver, a field component and a
section through the centre. Click either map. Play advances by
origin write. Compare the two transitions near the centre and
switch geometry at a fixed write. The [display](maxwell_template.html)
uses closing readings alone on the left, transfers and loop reports
on the right, and a common colour scale. One standard deviation
includes the accumulated error of earlier loop readings.

**1 · Preparation.** Use the [eight complete deliveries](manifest.json)
from randomly initialized Loom, unchanged. Each pair of receipts is
checked. There are 58 active writes on L1 and 362 on L2. Receivers
0 and 79 or 319 count each shared event once. The inputs are matched
by active write at the home of origin. On L2-7093, home 0 has the
last packet at version 110 and seals at 111. Home 319 has it at 108
and seals at 109. Both can then replay the 87 writes. Hashes in
an active journal alone cannot run this reader. This is a retrospective
test on records previously used for other comparisons.

## Step 1 · Predict a second instrument

Use the [electric balance](BALANCE.md). Let D sum oriented contacts
at each home. Let C be the coherently oriented corner circulation
matrix. Then \(DC=0\). Both graphs are connected. Their incidence
ranks sum to the number of contacts by Euler's formula for the
sphere. The two parts of a contact reading are a home gradient and
a circulation. They exhaust the space.

Take the first three and next five nonconstant eigenvectors U of
\(DD^T\), with eigenvalues \(k_h^2\). Take the same two bands V
of the [corner problem](SURFACE.md) with mass matrix M. Use the
orthonormal columns
\[
 W=[D^TU/k_h,\ \pm CV/k].
\]
Align each multiplet with the real harmonics on home centres or
corners using only the received triangles and the supplied
[round chart](../../archived_laws/unison/round_screen/geometry.py). Fix the common
circulation sign by comparing the tangent vector along each dual
edge with the vector harmonics below. The absolute normalized
overlaps exceed 0.993 on both meshes. No electric outcome chooses
a sign, scale or direction. The [rank-three slow band](CARRIER.md)
enters the circulation dipole. The home gradient contributes a
separate dipole.

Write f for the lower home's gain on each contact, z for the measured
combination of imaginary loop reports, and B for the local ring
matrix including the inverse mass and orientation, before the step
\(h=1/3\). Starting with zero electric signal, predict the projection
at closing i by
\[
 \widehat y_i=\sum_{j\le i} W^T(f_j-hBz_j).
\]
The gradient part equals the end load minus initial load projected
by \(U^T/k_h\), checked independently. Reserve the closing readings
and the next opening averages. No link replay enters this test.

Use the [conditional Gaussian meter calibration](BALANCE.md).
The contrasts that drive later repairs cancel the mean electric
readings. Given these contrasts and transactions, stopping does
not select on the retained meter errors. Average the two reports of
one signal, keeping the last closing alone. Their variances are
\(s_i^2=3/2\) and 3 respectively. In each column w the residual
covariance is
\[
 \operatorname{diag}(s_i^2)+(39/25)h^2\|B^T w\|^2 LL^T,
 \qquad L_{ij}=1_{j\le i}.
\]
Cross terms between columns vanish on these layouts. The difference
of the paired readings and the first opening provide independent
noise controls. The null with zero loop force has no loop error.

| All histories | Scalar comparisons | Squared whitened error | Upper tail | Tail with this signal absent |
|---|---:|---:|---:|---:|
| Gradient dipole | 1,260 | 1,216.19 | 0.808 | below \(10^{-170}\) |
| Gradient quadrupole | 2,100 | 2,230.91 | 0.0233 | below \(10^{-100}\) |
| Circulation dipole | 1,260 | 1,267.60 | 0.435 | below \(10^{-75}\) |
| Circulation quadrupole | 2,100 | 2,117.17 | 0.392 | below \(10^{-70}\) |
| Paired estimates | 6,720 | 6,831.86 | 0.167 | |
| Meter differences | 6,592 | 6,547.93 | 0.648 | |
| First openings | 128 | 122.63 | 0.617 | |
| All electric readings | 13,440 | 13,502.42 | 0.350 | |

**Check the discrepancy.** On L2 alone the gradient quadrupole
gives 1,958.73 on 1,810 comparisons, upper tail 0.00780. The paired
L2 estimates together give 0.0437. This excess is in a component
whose prediction comes directly from loads. No loop uncertainty or
clock adjustment can remove it. The individual L2 quadrupole tails
are 0.0184, 0.410, 0.444 and 0.0091. Treat the noise model as a
calibration with a visible tension. Keep the declared variance.
Removing just the loop force gives upper tails below \(10^{-75}\)
on both circulation bands across the archive.

## Step 2 · Which two readings can an observer resolve?

For unit bearing n let \(Y_1=\sqrt3 n\) and let the five
\(Y_2=n^TA_j n\) be the [real quadrupoles](surface.py). Use
\(P=\nabla_S Y_\ell/\sqrt{\ell(\ell+1)}\) and \(R=n\times P\).
Interpret the sixteen coefficients of y as the low angular moments
of a transverse profile \(e(n,T)\) in this basis, in the order
\((p,q,b,s)\) for the two P and two R bands. The inner product
uses the angular mean. These are distributed apertures. An address
on the screen has no assigned spatial location in the ball.

Test the low-band profile at each of the twelve original bearings.
Could the mean at that bearing always lie along one line in the
tangent plane? Allow an arbitrary fixed line per bearing and history.
The vector harmonics have pointwise Gram matrix \(8(I-nn^T)\).
Divide the electric estimates by \(\sqrt8 s_i\) and project time
onto the span of the two predicted tangent traces with the same
scaling. These templates use transfers and noisy loops. They are
independent of the electric errors. If a line suffices, the squared
smaller tangent singular value is at most the squared response
normal to that line, chi-squared with the time rank degrees of
freedom. This bounds the tail without fitting a direction on the
test outcomes.

Use 0.05/96 per comparison. Eight of 96 exclude a line, all on L2.
The original corner indices by booking are 0, 6, 8 on 6093, 8 on
7093, 4, 6, 7 on 8093, and 0 on 9093. Without templates seven
exclude a line. Three agree in both checks. Using closings as
templates for next openings alone gives zero. Most directions
remain unresolved. Time-dependent polarization, correlated drives
and a common scalar input with different responses remain possible.
The two independent quiet currents in **lem:two-currents** require
additional evidence.

## Step 3 · A field about the observer

Use the plane waves of **thm:sky-maxwell** in the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1554).
Absorb the detector normalization into the angular profiles. With
brackets denoting the sky mean, take
\[
 (E,B)(T,X)=\left\langle(e,n\times e)(n,T-n\cdot X)\right\rangle .
\]
Each ray obeys both divergence and both curl equations because
\(n\cdot e=0\) and \(-n\times(n\times e)=e\). This holds in the
weak sense at corners of a continuous ramp. It gives an ordinary
source-free 3+1D Maxwell solution. The repair supplies the incoming
profiles. There is no derivation here of a charged source at X.

Let F stack the six central values and G their spatial derivatives
integrated from the opening to T. For the zero opening,
\[
 F=\sqrt{2/3}(p,-b),\qquad
 G=-\langle(e,n\times e)\,n^T\rangle .
\]
The symmetric traceless parts of its two blocks are
\(-2\sum q_j A_j/(5\sqrt6)\) and \(+2\sum s_j A_j/(5\sqrt6)\).
The skew terms in column j are \(-\hat e_j\times b/\sqrt6\)
and \(-\hat e_j\times p/\sqrt6\) respectively. These follow from
the second and fourth moments of a unit direction. Since
\(\operatorname{tr}(A_i A_j)=15\delta_{ij}/2\), these six values
and two symmetric traceless tensors recover all sixteen inputs.
The twelve original directions reproduce the required moments
exactly for the retained bands. A [separate calculation](test_maxwell_sky.py)
checks both directions of the map.

**Higher radiation modes.** The formulas for F and G depend only
on these moments. For example, testing \(e_i n_j\) projects a
constant vector times \(n_j\) onto the tangent plane. Its symmetric
part is an angular gradient of a quadratic and its antisymmetric
part a rotated dipole. Higher modes are orthogonal. Consequently
the next exclusion holds for any completion with these same
moments. Finite samples of arbitrary unknown sky pixels could
alias higher modes into the inferred moments. The identification
of W with moments is an assumption.

## Step 4 · Could one dimension disappear?

If the field is constant along v, then \(Gv=0\) at every write.
For a field constant in one spatial direction in another inertial
frame, the necessary condition in our chart is
\[
                 u F+Gv=0
\]
for a fixed nonzero four-vector. This follows by integrating
\(u\partial_T+v\cdot\nabla\) applied to the field. A constant
invertible tensor transformation preserves this condition. Allow
every four-vector, even beyond the spacelike ones. A failure
excludes translation symmetry in every inertial frame of this
flat description. It also applies to the conformal field before
the conversion to physical components in the expanding chart.
It does not test all possible lower-dimensional encodings.

Scale the paired electric observations by \(1/s_i\). Project
time on the span of all sixteen similarly scaled forecast series
(rank r). This keeps any null direction. For a spatial unit axis
the largest error variance of \(Gv\) is \(4/15\). The least
squared response divided by that value therefore has upper tail
bounded by a chi-square with 6r degrees of freedom under the null.
The four L2 upper bounds are \(6.0\times10^{-46}\),
\(1.5\times10^{-12}\), \(9.7\times10^{-9}\) and 0.00114.
Electric readings alone resolve L2-6093. The split between
closing and next opening confirms this case.

**Follow-up with motion.** Minimize the squared response divided
by \(m=2u^2/3+2|v|^2/9\) over nonzero directions. This is a smallest
singular value squared after scaling the four columns. For a fixed
true null direction, rotate v onto the third axis. The six noise
eigenvalues are each of the following twice, with \(l=|v|\)
\[
 2u^2/3+4l^2/15\ \pm\ 2ul/3,\qquad 2u^2/3+2l^2/15 .
\]
Substitution of the central formulas gives the covariance. The
[algebra](MaxwellSky.lean) checks the sum and bounds. Divided by m
the three weights lie in [0,2] and sum to three. They are a convex
combination of permutations of (2,1,0). For any convex upper
test, Jensen therefore bounds the expectation by that for
\(Y=2\chi^2_{2r}+\tilde\chi^2_{2r}\) with independent terms.
At observed minimum z use \(E[(Y-h)_+]/(z-h)\) with
\(h=\max(0,z-8)\), capped at one. The implementation mixes gamma
laws with a bounded remainder. Independent integration checks it.

| History | Minimum z | Upper bound | Transfer templates only | Free initial offset |
|---|---:|---:|---:|---:|
| L2-6093 | 482.86 | \(1.63\times10^{-29}\) | \(4.14\times10^{-25}\) | \(2.78\times10^{-18}\) |
| L2-7093 | 180.89 | 0.000197 | 0.000412 | 0.000153 |
| L2-8093 | 231.87 | \(6.42\times10^{-8}\) | \(1.66\times10^{-8}\) | 0.155 |
| L2-9093 | 170.67 | 0.000820 | 0.00273 | 0.571 |

Use 0.05/8 separately for each method, with r = 16 on L2.
The main calculation survives 10% extra common electric variance
with the weakest bound 0.00617. That sensitivity check assumes
isotropic independent errors throughout. Removing an unknown
constant before testing leaves two exclusions. The L1 main bounds
are 0.0397, 1, 0.173 and 1. A synthetic circle of rays with
\(n_z=0.61\) recovers the missing direction exactly. These
statistical bounds assume the native meters. The quantum
description below is a separate comparison.

## Step 5 · Play the past light cone

Use the [common phase calibration](CLOCK_FIT.md)
\(\delta=0.5253441/\log 3=0.478189\) modular units per active
write on the [supplied hand reference](MODULAR_CLOCK.md).
Phase is measured between resets. Accumulating these units across
resets and matching origin periods to the receiver are assumptions.
No proper SI duration follows from the write label.

For log growth g per period define
\(T_i=\delta(1-e^{-gi})/g\), with flat limit \(i\delta\).
For \(H=g/\delta\) take
\(ds^2=(1-HT)^{-2}(-dT^2+dX^2)\). The factor in the four-dimensional
volume cancels the two inverse metrics in Maxwell's divergence
equation. Physical orthonormal components multiply the conformal
fields by \((1-HT)^2\). See
[Giovannini, section 5.2](https://ned.ipac.caltech.edu/level5/Sept03/Giovannini/Giovan5_2.html).
The field meter here reads conformal profiles. Use g = 0 or 0.0001,
two cases left by the [electric timing test](PHASE_STEP.md).
Identifying the hand modular parameter directly with the limiting
optical current gives a different rate that fails that test under
its fixed gauge conversion.

Place the observer at the chart origin at \(T_i\). In direction d
and at radius r the past cone uses \((T_i-r,rd)\). All required
delays lie in \([T_i-2r,T_i]\). Thus the complete ball
\(0\le r\le T_i/2\) can be drawn with no later reports. This is
a survey of the past. The radius measures neither a growing
separation of fixed objects nor the de Sitter horizon.

For the display retain the sixteen moments for the mean. Within
a write ramp from the preceding value to the closing value between
3/8 and 5/8 of the optical interval. The early variant finishes
at 1/2. Both keep the [probe windows](MAXWELL_WINDOWS.md) fixed.
Azimuthal integration gives moments through degree three. Three
Gauss nodes per linear piece suffice. The independent sum over
bearings in the tests checks this integral.

For L2-7093 at write 87 on the flat chart the survey radius
is 20.8012 in units with light speed one. Halfway out along
the first original direction, the electric reconstruction gives
\(E_x=0.4217\), the transfer and loop prediction 0.5449.
The difference is \(-0.1232\pm0.3074\) with one detector standard
deviation. One quarter of the last interval out, changing the ramp
moves the six-component electric reconstruction by norm 0.455.
This illustrates the remaining freedom. Neither map is an
independent detector in the interior.

## What would decide the geometry?

The [quantum calculation](MAXWELL_WINDOWS.md) bounds the power of
this measurement to distinguish the two charts. An independent
comparison would match a particular outgoing signal to a return
from a freely moving reference and repeat it on a second hand
clock. Compare the range and redshift of that same reference with
the two charts. The [journal order](PHASE_COPIES.md) cannot by
itself time this signal. The [paired clock theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
also needs the optical clock identification and rate or free fall
hypotheses. No measured relation ties this field's stress to the
change of area of a region ranged by these observers. A gravity
or particle claim would require further comparisons.
