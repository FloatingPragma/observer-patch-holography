# What a Loom observer can predict with a relativistic field

**2a · Measurements.** A receiver can use a driven quantum
Klein–Gordon field in two spatial dimensions to predict eight smooth
electric and loop coefficients. The two lowest angular bands admit
an exact change of variables to the sampled continuum model. The
comparison with Loom's detector probabilities has a finite error.
The identification of the time step, the nonlinear drive and the
angular extent of the detector matter.

**1 · Preparation and 2b · Agreement.** The evidence is the
[eight settled deliveries](manifest.json). Home 0 and home 79 or 319
receive the same active records. Count a repeated corner once.
Pair contacts by origin, slot and version. Use the origin's active
write index in each history. A common field duration per write
is a calibration to test. No clocks are joined across histories.
These are retrospective predictions on previously studied archives.

[Plan](RELATIVITY_PLAN.md) · [Derivation checked in Lean](Relativistic.lean)
· [Reader](relativity.py) · [Numbers](relativity.json)
· [Tests](test_relativity.py) · [Clock comparison](STEP.md)
· [Signal timing](CONE.md) · [Moving clock requirements](RELATIVISTIC_CLOCK.md)

## The comparison a receiver can make

1. Withhold all closing readings, opening **averages**, loop reports
   and hand outcomes. Retain the first comparison **differences**,
   contact records and calibrated mesh. The difference is independent
   of the average under the stated Gaussian instrument. No random
   seed or stored field trajectory enters.
2. Predict three reports per mode per write. These are the projected
   opening average, oriented magnetic loop combination and closing
   electric reading of [the surface test](SURFACE.md). Use the
   existing window of 24 active writes or earlier stop. The magnetic
   mean at a write needs only the earlier currents. For the closing
   reading include the current transfer. This predicts withheld
   channels after delivery. It does not predict which transfers occur.
3. To compare angular shapes use the whole multiplet, including
   the [carrier's rank-three dipole](CARRIER.md). Compare its
   weighted subspace with the kernel of the Legendre polynomial
   on the supplied round chart. The addition theorem gives the
   sampled harmonics. The least principal cosine exceeds 0.999
   in both low bands on both layouts. The basis within a multiplet
   can be aligned by an orthogonal transformation.

The main limitation is the **polarization**. For loop force f
calculated from the two block traces and the unwrapped edge
determinant phase α, supply
\(m=V^T(f-C^T\alpha)\). The initial phase is the measured first
contrast. Accumulate the subsequent determinant turns using
[the conditional Loom update](READER.md), including its calibrated
coupling. This calculation uses the full network. It removes the
linear part of the modeled force and keeps the nonlinear remainder.
On the calibrated bands the resulting mean is algebraically the
Loom mean. No later loop value has been used to set a source.
A small autonomous field replacing that network would be a stronger
result. The [reduced forecast](SHORT_WAVE.md) shows what happens
when the receiver discards the network after the opening.

## The two-band implication

Let k denote each mesh singular value and h the common step 1/3.
On a unit two-sphere take a real local scalar q with conjugate
momentum π and equal-time commutator \(6i\kappa\) times the spatial
delta function. Between impulses use
\[
 \partial_t^2q-c^2\Delta q+\mu^2q=0,\qquad
 \omega_\ell^2=\mu^2+c^2\ell(\ell+1).
\]
Set \(u=2\arcsin(hk_1/2)/h\) and \(v=2\arcsin(hk_2/2)/h\).
Then \(c^2=(v^2-u^2)/4\) and \(\mu^2=(3u^2-v^2)/2\).
This fixes the principal branch from the mesh alone. Both signs
are positive. The gap is a frequency parameter of the reading.

| Layout | c² | μ² | Predicted angular frequency at degree 3 |
|---|---:|---:|---:|
| 80 homes | 0.459137 | 0.111736 | 2.37094 |
| 320 homes | 0.130117 | 0.008234 | 1.25285 |

For one measured harmonic put
\[
 \theta=h\omega,\quad k=2\sin(\theta/2)/h,\quad
 A=\sqrt{\theta/\sin\theta},\quad
 X=Aq,\qquad P=\pi/A+hk^2X/2 .
\]
The transformation has determinant one. Immediately before the
free rotation give π the impulse \(A(J-hkm)\). Sample the opening P,
the combination \(kX+m\) and the final P with the
[independent quantum pointers](QUANTUM_SURFACE.md), in that order.
In the absence of probe kicks the exact rotation through θ gives
\[
 P'=P+J-hk(kX+m),\qquad X'=X+hP'.
\]
The same matrix acts on each pointer disturbance. An impulse on
P changes π by A times the impulse. A kick b on X at fixed P
changes q by \(b/A\) and π by \(-Ahk^2 b/2\).
The closing P probe can be taken after the drift since the drift
preserves P. The vacuum covariance \(3\kappa\operatorname{diag}
(1/\omega,\omega)\) transforms to the earlier invariant covariance.
Displace it to the contrast-derived initial X and zero P. The
[Lean proof](Relativistic.lean) checks these algebraic identities.
The mode assignment, inputs, statistics and physical clock are
separate from that proof.

### What is relativistic about this construction?

Use **all** harmonics for the parent equation. Its free commutator
solves the wave equation with local initial data. For smooth data
the energy density is
\((\dot q^2+c^2|\nabla q|^2+\mu^2q^2)/2\).
The outward flux has magnitude at most c times that density.
Integrating on a shrinking ball proves dependence only on the
backward cone. Smearing the commutator gives zero at spacelike
separation. Prescribed classical forces shift the means and
preserve the commutator. See [Fewster and Rejzner on locality](https://arxiv.org/pdf/1904.04051#page=15).
The field is locally relativistic on the indicated static geometry.
The sphere and the chosen preparation give a preferred survey frame.

One may even interpolate each coefficient multiplying q or π in
the two readout bands by a linear polynomial in \(-\Delta\) at
2 and 6. Such differential operators preserve local support.
Their harmonic projections are **global**. A detector measuring
a whole harmonic with a single pointer has not been demonstrated
as a localized experiment. Projecting away the high harmonics in
the commutator would destroy the local support argument. Also,
the prescribed polarization could itself carry a signal. Applying
the cone to a chosen microscopic input requires an independent
[test of that input and its recorded arrivals](CONE.md).

### Accuracy and independence

At \(\kappa=0.000109\) the [previous joint probability bound](QUANTUM_SURFACE.md)
transfers unchanged by the canonical equivalence. For any statistic
of the 10,080 low-band reports over all eight observed durations,
the conditional event probabilities differ from the ideal Loom
instrument by at most 0.04977. This uses the same external drive,
initial preparation and independent pointer model. It does not
extend to arbitrary local detectors. In the numerically stable
window, 3,672 withheld reports give \(\chi^2=3649.80\), upper
tail 0.599. Zero action gives 3650.32 and improves the log score
by 0.0014 nats. The records admit a quantum description at the
selected tolerance. They give no evidence for quantization over
this classical alternative.

## A check beyond the two calibration bands

The next band tests \(\omega_3^2=(5v^2-3u^2)/2\).
Hold the external polarization fixed for every tested dispersion.
Compare the actual three reports on each of the seven modes.
Use the full probe covariance Σ. For observed Y, proposed mean a
and discrete conditional mean b, compute
\[
 Z=\frac{(Y-a)^T\Sigma^{-1}(b-a)}
         {\sqrt{(b-a)^T\Sigma^{-1}(b-a)}}.
\]
Under that proposal Z is standard normal, conditional on the
inputs. The total discrepancy can miss a small, systematic
error in this direction. The matched contrast was specified
[before calculating the third-band scores](RELATIVITY_PLAN.md).
This tests the field, source and detector together.

| History and angular band | Reports | Round χ² | Round Z | Polyhedral Z |
|---|---:|---:|---:|---:|
| L1 third | 1,197 | 1,212.27 | 4.93 | 5.24 |
| L2 third | 2,016 | 2,007.15 | 3.19 | 0.97 |
| L2 third without 6093 | 1,512 | 1,500.86 | 2.09 | 0.95 |
| L1 fourth | 1,539 | 1,966.28 | 18.86 | 18.71 |
| L2 fourth | 2,592 | 2,506.12 | 6.41 | 4.58 |
| L2 fourth without 6093 | 1,944 | 1,870.25 | 5.29 | 3.70 |

On the L2 third band, the overall round upper tail is 0.551 but
the two-sided Z tail is **0.00143**. Relative to the classical
mesh the round model loses 4.98 nats. A massless law anchored to
the dipole loses 7.74, extrapolating ω linearly in
\(\ell(\ell+1)\) loses 159.33, dropping the polarization loses
798.08 and retaining just the dipole frequency loses 1,683.78.
The fourth-band loop noise can correlate with the second band.
The panels overlap and give no independent combined significance.

## What changes on the OPH icosahedron?

[Follow-up plan](FACETS_PLAN.md) · [Reader](facets.py)
· [Predictions](facets.json) · [Screen paper](../../../paper/screen_microphysics_and_observer_synchronization.tex)

The paper's **thm:refinement** uses the intrinsic faces of an
edge-one regular icosahedron. Use the same lumped angular operator
at subdivisions 4 and 5 to estimate its continuum eigenvalues.
These are numerical calculations on a chart. All reports still
come from the 80- and 320-home settlements. Match sectors by
spectral order and multiplicity 3, 5, 3, 4, 5, 4. On L2 the least
principal cosine with the restricted subdivision-5 spaces exceeds
0.99996. Replace the round eigenvalues by these estimates, solving
again for c² and μ² from the first two frequencies. On L2 the
values are 0.090237 and 0.006901 in the new spatial convention.
Use the finite-energy extension at the vertices. No independent
numerical bound on the continuum eigenvalue error is asserted.

The seven third-band directions now split into three and four.
On L2 the predictions for sampled k are 1.19976 and 1.28023.
The mesh gives 1.19075 and 1.26228, while the round prediction
is 1.24377 for all seven. The subdivision-5 proposal loses only
0.34 nats on 2,016 reports. The matched Z changes from 0.89 to
0.97 between numerical subdivisions. The expected separation
from the mesh in that direction is only 1.45 standard deviations.
This follow-up is compatible at the achieved precision, with
limited power. The failure on L1 and at degree four persists.

One reason to expect finite errors is the symbol of a flat
six-neighbour triangular patch. Expanding the six cosines with
\(d=3\Delta^2|\xi|^2/2\) gives \(k^2=d-d^2/24+O(d^3)\).
Sampling adds \(h^2d^2/12\) to the squared frequency to this
order. A single speed and gap cannot remove that curvature over
many modes. This illustration ignores vertices and supplies no
correction to the scored forecasts.

The [ground-state convergence theorem](../../../paper/screen_microphysics_and_observer_synchronization.tex)
**cor:regular-gaussian** concerns the fully enrolled free problem.
It gives no convergence theorem here for the driven, non-Abelian,
randomly stopped experiments. The two calibrated bands, a forecast
of the next band, and a law for every measurement an observer
might make are distinct claims.
