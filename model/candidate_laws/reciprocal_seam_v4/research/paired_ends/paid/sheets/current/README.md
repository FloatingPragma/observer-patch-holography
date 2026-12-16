# How far apart are two sheets, according to one standing charge?

**2a · Each bank finds a period of 124, a return shift of
(51, −34) and a separation of 47 from its charged fringes.**
The independently timed [colour survey](../README.md) agrees.
Neither receiver needs the paid amount or the normal wave
number to register the other sheet. Each uses a calibrated
surface speed to read a rest price.

[Design](PLAN.md) · [Detector](source.py) · [Inference](read.py) ·
[Independent calculations](test_current.py) · [Scalar identities in Lean](Standing.lean)

## What do L and R read?

Use the supplied [paid array](../README.md#which-charge-travels-on-that-geometry)
at depth eight. L adds one lower from its stock with sign s = +1.
On separate copies R removes one with s = −1. The occupied negative
bands, common fee, aligned spin axes and coherent surface ports
are supplied. Two equal-energy arms on the injecting sheet use
opposite pitches ±q along x, then along y, with q = π/(4T)
and T = 256 local counts including waits. The cut is untwisted.
The [work switch](../store.py) signals a pass on a signed transfer
costing between zero and one radian per T. The store translates
equally on the two arms. They remain coherent and stationary.
All other attempts count as refusals.

Interfere the two surface pitches on a chosen sheet. Draw a seat j
uniformly among 32 and a fair sign t. In the two pitch blocks, in
negative then positive order, read the occupation n of

    (|j⟩, t conjugate(f) O|j⟩)/√2.

Score t(2n−1). The filled reference has zero mean because it has
no coherence between opposite surface pitches. One delivered
particle adds its occupation. One vacancy subtracts it. A common
translation of the analyser origin requires a corresponding change
of the arm phases.

| Tap | Prepared spin | O | f at source |
| --- | --- | --- | --- |
| d | +z | identity | s |
| a | +z | transverse link | i |
| b | positive along the pitch axis | transverse link | −i |

The distant analyser multiplies f by −i. Its location relative
to the source is sh, with h positive in the L to R direction.
Use a fresh release for each tap. The transverse direction is
+y at x pitch and −x at y pitch. O has Pauli blocks σ and −σ
in that direction, one per internal seat. A phase on each
transverse hop differentiates the generator to vO at zero
transverse pitch, since the other transverse term is even.
Here v is the spatial coefficient per local count. This
identifies the measured harmonic of the link current under
this coupling. Its spatial mean vanishes. A localized magnetic
dipole, its field and a spin precession law require further
measurements.

## Why does the current give the depth?

Write D for the period, j₀ for the shift along the selected
axis and p = qj₀/D. Only the lowest doublet of the zero winding
passes the gate. The [line bounds](../README.md#resolution)
apply here. The detector also checks every normal block and
both edges of the pointer support. With the internal eigenvalue
m at this pitch write

    x = Tv sin q,    z = Tv sin p,    e² = m²+x²+z².

Project parity s on the sign-s band. In parity order s, −s
the normalized spinor at either pitch is

    u± = (√((e+m)/(2e)) χ, ±s (x σ_axis + z σ_z)χ / √(2e(e+m))).

Both arms have the same internal profile after projection.
Thus u−†u+ = m/e. The Pauli commutator gives
u−†O u+ = −is(x⟨σ_z⟩−z⟨σ_axis⟩)/e. Including the
occupancy sign s and averaging the analyser choices gives

    (d, a, b) = (m, x, z)/(32 D e).
    distant taps = sin(2sph) (d, a, b).

The first factor 1/D comes from the probability on a sheet.
The contrast length fixes D. Use b sin q = a sin(qj₀/D)
on each axis to recover the shifts. Use only the distant x
density for h. Require one allowed integer at every step.
The other five remote answers per bank were reserved.

These identities assume unit detection efficiency and one
resolved doublet. An unknown common loss can imitate a larger
period. A plane storing D pairs per address with the
[same return wiring](../README.md#how-much-information-must-a-plane-carry)
still reproduces all the readings. The data test a shared
registration within this family. They leave the preference
for a three-dimensional description open.

## Does the geometry test also weigh the charge?

After registration take v from the two surface colour contrasts
alone. Use m = Tv sin(q) d/a on both axes. Widen by 6 × 10⁻⁸
for the [internal link change](../README.md#resolution).
The stationary debit includes the stock fee. It cancels in
the average of the direct readings with opposite signs.
This check uses an absolute store, since [sweep phase and
work can differ](../../../../../openwave/row_23/action_gaps.md).

| Simulated reading | L | R |
| --- | ---: | ---: |
| Five reserved comparisons inside bounds | 5 | 5 |
| Largest discrepancy as fraction of allowance | .333 | .176 |
| Rest price from the two local ratios, radians per T | .29423 to .29485 | .29423 to .29485 |
| Direct stationary debit, radians per T | .38453 to .38457 | .20453 to .20457 |

The mean debit lies between .29453 and .29457. Reversing the
normal spin coupling preserves each energy and the local price.
The inferred shifts reverse while the measured distant density
keeps its sign. No positive separation fits. Suppressing the
shift for charges leaves every separation tied. Reversing one
reserved distant answer fails just that comparison. On a
second array with three quarters of the internal coupling the
price falls near .221 and both banks recover 132, (−57, 33)
and 92. No measured electron mass or calibration in seconds
enters either construction.

### Precision

These are synthetic binomial counts. At 2⁵⁹ attempts per tap
about .69% pass. No archive contains that many observations.
Conditional on N passes bound each signed mean by
√(2 log(2·65536/.01)/N) plus 10⁻¹² for arithmetic.
At zero passes decline the comparison. The stated 99% joint
budget includes the [colour and store margins](../reader.py).
Bound the norm error by the norm of the widths. In a check
b = ra allow the two widths added with weight |r| on a.
Use interval endpoints for positive ratios. Double precision
is checked against the scalar reduction, a filled occupation
calculation and finite differences of transverse phases.

## What does the registered tree allow?

On the [zero-bias pair](../../../../../openwave/row_23/pair_kick.md)
take the twelve listed holders, the same fixed exterior, two
lowers initially at 3028 and 2989, Level 4, seed 2026120113,
release `20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
This is a calculated follow-up on the registered v4 path.
Each holder counts two continuing records per full sweep.

Across any bridge, the change in the right-hand stock equals
the change of outward flux divided by three. Compare the
mean before and after n sweeps on separate copies. The mean
net transfer per sweep is bounded by 2/n and vanishes on a
sweep-stationary preparation. Independently, a static phase
θ per crossing conjugates the whole sweep by exp(iθ N_right).
It leaves the eigenphases fixed. The [matrix check](test_cut.py)
verifies both statements on all eleven bridges and checks that
transient transfers occur. The restriction concerns net transfer
on a tree with no external drive. The transverse harmonic on
the periodic guide uses additional links and spin operations.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.research.paired_ends.paid.sheets.current
python -B -m "$p" --raw
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p"
~~~
