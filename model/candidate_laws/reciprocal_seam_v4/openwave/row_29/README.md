# OW-29 · A transverse wake after both charges return

**2a · Three listening teams receive the pulse at the first possible
writes on this face chart.** Four electric differences and one magnetic
difference recover the two curl coefficients and the second-order wave
recurrence in the comparison below. Erasing the magnetic record preserves
all three leading signals but misses the later electric and magnetic replies.

[Exact readings and hexagons](released_wave.json) · [Replay](released_wave.py) ·
[Source, controls and error bounds](test_released_wave.py)

## Release and follow the same signal

Use the [BK and DL launches](../row_26/free_return.md) on the
[registered chart](../row_26/rail_flux.json) at Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot zero,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Both lower charges move and return
with certainty in two [v4 visits](../../SPEC.md#the-local-comparison)
per leg, with one free field write between legs. Keep every trial.
On matched copies park the stocks during the same pauses. Subtract
parked from active. The tests repeat the material releases with the first positive
[pilot](../row_27/return_pilot.md) at t = −1, all three amplitudes on
the second route at t = 0, and no pilot at t = 1. Each pilot setting
applies to **both** copies.

At the return each observer sets its local count n to zero, resumes the
field alone and counts three continuing field writes. The alignment and
one-step calendar are supplied. Read the signed electric flux E in thirds
on each named dart, and magnetic flux b integrated on its oriented face.
Use fresh copies for separate questions. There is no later injection.
The only difference between the initial programmes is the first jump
j = (+4,−4) on BK,DL and its exact inverse. Linearity between the jumps
therefore permits direct replay of the difference, even outside the
part of the chart where absolute background histories are known.

Write C for face-by-link incidence and A for face weights. With
[the inherited conventions](../../../reciprocal_seam/SPEC.md#electric-seams),

    b′ = b − u CE,     E′ = E + v Cᵀ A⁻¹ b′.

The step between jumps leaves b₀ = −u Cj and E₀ = v Cᵀ A⁻¹ b₀ after
the inverse. Just three unit faces have b₀ nonzero. The opposite currents
fix their relative weights 1,−2,1. The launch scale is read on the first
dart below. No sign of the **background work** can be inferred from
this wake alone.

## Direction, transverse component and first hits

Add 1597170000 to both numbers in each dart. The first four darts
are the exits of consecutive unmerged hexagons. On each, the incoming
side is exactly opposite the exit, starting with BK. The table gives
the first nonzero pair at the exit and the next E when available.

| Exit | Face distance from launch support | n | E | b | Next E |
|---|---:|---:|---:|---:|---:|
| 7767→7765 | 0 | 0 | 4/9 | 4/3 | 4/9 |
| 7772→7775 | 1 | 1 | 4/81 | 4/27 | 92/729 |
| 7763→7762 | 2 | 2 | 4/729 | 4/243 | 442/19683 |
| 7808→7811 | 3 | 3 | 4/6561 | 4/2187 | |
| 7457→7434 | 2 | 3 | −56/32805 | −4/729 | |

* Each pulse has zero net outward electric sum at **every holder**
  because every field increment is a sum of closed circulations and
  the jumps cancel. At each straight listener d = 1,2,3, one write before
  the exit responds, the six consecutive electric differences starting
  at the exit are (0,0,0,−4/9ᵈ,0,0). Their nonzero circulation excludes
  a pure potential gradient. On a regular unit hexagon use the six
  oriented unit edge tangents tᵢ. The linear vector readout Σ Eᵢ tᵢ/3
  returns a constant projected vector exactly, since Σ tᵢtᵢᵀ = 3I.
  Here it gives (4/9ᵈ)t₀/3, perpendicular to the centre-to-centre ray.
  This orientation uses the supplied regular stencil. The first
  [outward flux](../row_26/face_balance.md) through that exit in the
  difference field is positive, E²/2 in units of χ, since the face
  ahead is dark and the exit was blank.
* Each free step can advance the support by at most one adjacent
  face. Apply [`support_pow_le`](../../../../../Lean/Screen/FaceStepCone.lean)
  to the two consecutive face vectors in the recurrence below. The
  replay includes every face through distance three, in rings of
  3, 9, 13 and 27. The three straight listeners attain this support
  bound. The last row has two equal opposite leading inputs and
  responds a write later. The opposing inputs at n = 1 are ±4/81.
  A zero need not identify a longer range.

## What the receivers can infer

Allow a common recurrence with unknown k,a,c and the measured source
shape above. With L = A⁻¹CCᵀ and one real face vector w per stop,

    w₋₁ = 0,    w₀ = −x A⁻¹ Cj/4,   Eₙ = Cᵀ wₙ,
    wₙ₊₁ = (aI − kL) wₙ + c wₙ₋₁.

Here x is the first dart's launch E. The two curl laws predict
k = uv, a = 2, c = −1 and bₙ = A(wₙ − wₙ₋₁)/v. Indeed E increments
are the curl of this difference and substituting it into the magnetic
update gives the recurrence. Erasing b before every subsequent write
instead gives a = 1, c = 0 with unchanged k.

At the near exit 7772→7775 the entries of Cᵀ Lʲ w₀/x for j=0…3
are 0, −1, −13, −253/2 from the chart. For its first three electric
answers y,z,w and first magnetic answer m,

    y/x = k,   z/x = 2ak − 13k²,
    w/x = (3a² + 2c)k − 39ak² + 253k³/2,   v = y/m,   u = k/v.

Thus the measured nonzero x,y,m fix the coefficients uniquely in
this family. We recover k = 1/9, a = 2, c = −1 and u = v = 1/3.
A common electric gain cancels in k,a,c. Separating u and v requires
the relative magnetic calibration. These are declared coefficients
of the law, recovered without giving their values to the decoder.

**Hold out all other listeners.** At distance two the third E is
x(3ak² − 103k³/6) and the far third E is xk³. The first predicts
442/19683 versus 118/19683 after erasure. The corresponding magnetic
prediction at distance two is the sum of both third electric
replies minus xk², all divided by v. It gives 346/6561.
The replay checks the entire curl forecast separately against the
two-stage writes. With absolute errors ≤10⁻⁶ per input difference,
128-bit interval tests bound errors in k,a,c by .000003, .0001, .0012
and these held electric, electric and magnetic forecasts by .000004,
.00000005, .00002 respectively. Add the held detectors' own errors.
An absolute threshold of .0003 distinguishes the three straight exit fronts under
this precision. These are resolution requirements.

**2b · Scope.** The exact front speed is one face per agreed write on
the strip. The screen has a single magnetic scalar per face. The test
does not identify two independent polarizations in three spatial
directions or equate front speed, long-wave velocity and a physical
limiting speed measured with independent clocks and rulers.

**Local Partial, expected 🚧.** The [wave test](../../../../evaluation/EVIDENCE.md#ow-29) has a resolved transverse signal. The field coefficients and calendar are declared. Comparing with the [optical rulers](../row_21/fringes.md) still requires a shared clock and range calibration.

Reproduce from the repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_29
.venv/bin/python -B -m "$m.released_wave"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_released_wave"
~~~
