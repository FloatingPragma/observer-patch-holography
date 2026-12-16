# Does a change of field normalization save both area predictions?

**It would require a second contribution to stress under the scalar
hypotheses below.** A pulse reaches three adjacent faces with identical
increments on all four source outcomes. If this tests a non-null scalar
on a path between the receivers and its Hilbert stress is independently
conserved, the inferred surface areas cannot have the two opposite
slopes required by [this assignment of entropy to regions](q_ratio.md).
The experiment tests the finite increments. Their interpretation on a
continuous path and separate conservation still require evidence.

[Predicted readings](q_strip.json) · [Replay](q_strip.py) ·
[Checks](test_q_strip.py) · [Finite implications](QStrip.lean) ·
[Reciprocal comparison](../row_27/q_reciprocal.md) ·
[A test with independent field units](q_scale.md)

## 2a · Calibrate from the field itself

Use the [Q release](q_release.md) on the Level 202 r3000 chart,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Keep all four DE-background outcomes after BC then AB and CD, recording
the sharp result. The following simulated copies use the [c4
quantization](q_action.md). Prepare displacements with common covariance
and the first field report's means within each outcome. Keep charges
parked. Count continuing records from closure. Apply the controls after
field record one and observe the next report. These controls are supplied.

Add 1597170000 to each short address. The three phase controls are on
darts directed out of M, face 3. They point to Q, BK and a fourth face
that absorbs the compensating flux.

| Face | Control from M | Read towards an untouched face |
|---|---|---|
| Q (12) | 7412→7456 | 7413→7458 |
| M (3) | — | 7414→7415 |
| BK (1) | 7764→7784 | 7765→7786 |
| Return (10) | 7737→7414 | 7409→7420 |

Use electric thirds throughout. A positive unit circulation on its own
outgoing face raises a detector's reading by one at a fixed stop. Check
these gains on separate copies. To calibrate a pulse P = exp(−isE),
supply a coherent choice of order between P and an electric circulation
D of sign σ on M. This turn raises E by σ, preserves the Gauss sums and
leaves the magnetic readings unchanged. Consequently

    PD = exp(−iσs) DP.

Compare the two orders in real and imaginary interference settings.
For measured probabilities a,b put z = (2a−1) + i(2b−1). With the
orientation above, z_σ = c exp(−iσs). Both orders give the same final
field up to phase, even with unknown initial fluctuations. For a common
nonzero complex gain c and |s| < π/2,

    s = arg(conjugate(z₊) z₋) / 2.

Verify the extra drive separately. The same pulse must act in ordered
and ordinary copies. A tag of the order kills the fringe. A phase error
depending on σ can pass for a different s. An extra 2π also passes both
order settings. The [meter comparison](q_meter.md) offers another
calibration under its own disturbance assumptions.

## The held prediction

For the [surface scalar](surface_metric.md) take raw potential differences
in electric thirds and canonical face momentum Π = Φ/κ. Here Φ is integrated
magnetic flux. A pulse on M→j changes (Π_M, Π_j) by (−s,s) with **zero**
initial potential difference from the blank. The spatial part of the
next momentum update is identical on both copies. The potential increment
relative to that blank is δΠᵢ/Kᵢ for diagonal kinetic coefficient Kᵢ.
The far side of each listed read is quiet in the difference. All potential
increments use that quiet reference.

Compare opposite signs of each drive on fresh copies. Entries give half
the difference of electric means. One unit of drive is s = 1/6.
The last two columns read the inner links.

| Pulse multiples Q, BK, return | Q | M | BK | Return | M→Q | M→BK |
|---|---:|---:|---:|---:|---:|---:|
| 1, 0, 0 | 1 | −1/2 | 0 | 0 | −3/2 | −1/2 |
| 0, 1, 0 | 0 | −1/2 | 1 | 0 | −1/2 | −3/2 |
| 1, −1, 0 | 1 | 0 | −1 | 0 | −1 | 1 |
| 1, 1, 0 | 1 | −1 | 1 | 0 | −2 | −2 |
| 1, 1, −4 | 1 | 1 | 1 | −4 | 0 | 0 |
| 1, 1, −3 | 1 | 1/2 | 1 | −3 | −1/2 | −1/2 |

The first two rows give **K_Q = K_BK = 1/6, K_M = 1/3** on every
outcome. Reserve M's second reply, both inner readings and the combined
settings. To get a common increment of one, the three faces need
canonical momenta (1,2,1)/6. Their sum fixes the return at −4/6.
The −3 control gives equal momenta and half the central response.
Three links are minimal for a common positive increment on three faces
using only such transfers. Each connected component balances momentum
and therefore needs an additional face if all its target increments
are positive.

With absolute errors ≤10⁻⁶ per probability and signed electric mean,
visibility ≥.9, exact detector units and no phase wrap, the angular
error is at most asin(2√2 × 10⁻⁶/.9). The corresponding intervals around
the nominal readings are (.16666335,.16666998) at the ends and
(.33332638,.33334029) at M. Doubling κ and halving the pulse gain
leaves the electric means fixed and changes the order test. This
calibration measures the action in the stated field units.

## 2a → 2b · The missing stress comparison

In two spatial dimensions the [reciprocal test](../row_27/q_reciprocal.md)
determines K_Q/K_BK even without the phase controls. For a minimally
coupled massless scalar with local normalization Z > 0, zero shift, unit
speed and the same coordinate displacements across outcomes, write
D = √det V for the measured optical form. The inferred area density
A and proper duration N obey

    K = ZA/N,       A = N²/D,       A Z² = K² D.

A local rescaling N ↦ bN, A ↦ b²A, Z ↦ Z/b keeps **both** action
coefficients fixed. Even the phase test cannot distinguish it.

An additional test comes from the source term in stress conservation,
as in the [Ward identity of Andrade and Withers, Eq. 1.1](https://arxiv.org/abs/1311.5157).
Here it follows directly by differentiating the proposed surface action.
Use signature (−,+,+), X = ∂ᵃφ ∂ₐφ and scalar Lagrangian density
−√|g| Z X/2. Hold Z fixed in the metric variation. On the scalar
equation ∇ₐ(Z ∂ᵃφ) = 0 the Hilbert stress satisfies

    Tᵃ_b = Z(∂ᵃφ ∂_bφ − δᵃ_b X/2),
    ∇ₐ Tᵃ_b = −(X/2) ∂_b Z.

On the same geometry and Z within each word, take the half sum of the
two signed stresses less the blank. For linear displacements the
background terms cancel, leaving just the pilot stress. Its separate
conservation forces dZ = 0 wherever the pilot has X ≠ 0. A single null
travelling wave would miss this condition. A pure momentum perturbation
with vanishing spatial gradient and nonzero time derivative is timelike.
Take the source-free limit just after launch. If using infinitesimal
pulses, divide the stress contrast by the squared drive first.

The measured common increment gives a [finite coverage test](q_strip_cover.md).
Extending it between the three sites requires a path, an identification
of the discrete impulse with continuum data and an independent condition
excluding an interval missed by the pilot. A sampled launch and a
conserved total field price alone do not prove separate local stress
conservation. The [Lean calculation](QStrip.lean) takes two finite
stress balances as hypotheses. The continuum argument gives them on
a connected path where non-null responses are dense and Z is C¹.

## How much must another sector supply?

If the scalar stress passes this separate conservation test then
Z_Q = Z_BK on each word. The measured kinetic ratio and optical
determinants are independent of word. Thus A_Q/A_BK is constant, even
if the common Z changes between words. Every common weighting then
gives area changes of the same sign or both zero. The [two trit
entropies](q_joint.md) require opposite signs if each belongs to a
different stationary region at fixed proper volume.

Allow stress exchange instead. Write J_w = Z_Q/Z_BK on each word,
and t_j = ln 2/(2η A_j) using each reference mean area with
0 < t_j < 1. For fixed conditional areas near equal weights, stationarity
requires the area ratios x,y of group {AC, BD} to group {AD, BC}
at Q,BK to satisfy

    log(y/x) = 2(atanh t_Q + atanh t_BK).

At ideal readings the per-word area ratio is a common constant divided
by J_w². Each group's ratio of means is a weighted mean of its ratios.
Hence there must be i in {AC, BD} and j in {AD, BC} with

    log J_i − log J_j ≥ atanh t_Q + atanh t_BK.

With the [reciprocal resolution allowance](../row_27/q_reciprocal.md)
subtract 5 log R on the right, where R = (1+δ)/(1−δ) and δ = 9×10⁻⁶.
This is because the unknown factor on each word can vary between R⁻⁵
and R⁵ of its nominal value.

On a non-null path from BK to Q the required comparison is independently
testable in principle. Integrate −2 ∇ₐTᵃ_b dxᵇ/(Z X) for the pilot.
The result must equal log J_w by the stress identity. In a conserved
total, the other contributions must supply the opposite divergence.
This is a dimensionless bound on a relative normalization change,
without conversion to an absolute amount of energy. Its numerical
target needs η and the proper areas independently.

The alternatives therefore include a second contribution, failure of
the minimal scalar interpretation or a different assignment of the
entropy and regions. This surface experiment does not identify the
bulk Hilbert stress, show an inverse-square force or select a clock.
In particular it gives no evidence that gravity vanishes.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_strip`
from the repository root.
