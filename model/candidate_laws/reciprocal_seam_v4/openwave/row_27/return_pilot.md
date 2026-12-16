# A pilot in the field of the returning charges

**2a · The two observers resolve both signals.** At P the pilot and the
free transfers give a mixed signal of 56/19683 on squaring the electric
report. The signed pilot response is unchanged on every write. A second
launch face produces a resolvable change in the ratio of two replies.

[Exact readings](return_pilot.json) · [Replay](return_pilot.py) ·
[Independent pullback checks](test_return_pilot.py)

## Six trials on each launch face

Use the [sharp BK and DL return](../row_26/free_return.md), t=1, on
Level 202 r3000, release `20261203-electric-seams-v1`, shot zero, seed
2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Add +1 or −1 around one oriented
launch face in the same electric field. Keep a third copy without
that added circulation. Start with zero magnetic readings. Use either the active programme or a control with stocks parked.

* After the first free field write, give BK and DL two [isolated
  material visits](../../SPEC.md) each with faces parked. Repeat after
  field write two. Resume the field after each handoff. Retain the
  same pauses on parked copies. No intermediate stock is read and
  no full exchange is booked. Compare by field-write count.
* P (1597177765→1597177786) and Q (1597177412→1597177456) compare
  signed electric readings in thirds at launch and writes 1…4.
  Neither launch face touches either receiver or a transfer endpoint.
  Match appointments and retain every attempt. The receipt lists
  third-write pairs in minus, plus order.

For both darts below the electric response at BK and DL to the pilot
alone is exactly (0,0,0) through field write two, checked by pulling
both tap rows back to the launch. The first release still sees (−2,2).
Its resonant jumps (+4,−4) therefore agree on both signs. By linearity
the second release still sees (2,−2) and exactly reverses them.
The [exterior decoder](../row_26/hidden_face.md) recovers (4,−4,1,0)
on either sign, hence the same +1/27 change of field energy. The
pilot may change the absolute incident energy.

## What the two answers discriminate

Let h be half the plus-minus difference. P first sees the pilot at
field write three. Q sees −1/9 at write one on either route.

| Face dart | Weight | P₃ pilot | P₄ pilot | P₄/P₃ |
|---|---:|---:|---:|---:|
| 1597177428→1597177431 | 5 | 14/2187 | 9409/295245 | 9409/1890 |
| 1597177413→1597177421 | 1 | 1/486 | 8137/787320 | 8137/1620 |

The ratio cancels any nonzero fixed gain after differencing. A constant
offset also drops out. The held second face changes the ratio by
**101/2268**. With ε = 10⁻⁶ absolute error per raw reading in thirds,
the two error bounds (1+|ratio|)ε/(|h₃|−ε) sum to less than .004.
A one-write delay would change the pair from (h₃,h₄) to (0,h₃),
giving determinant h₃². Changing faces also changes the aperture.

At either receiver write E = B + aS + σh, where a=1 on active
trials and 0 on parked ones, and σ=±1. At write three the active
change S is 4/9 at P and −4/81 at Q. The active-minus-parked change
of (E₊²−E₋²)/4 is Sh, already nonzero on the first P route.
This square uses the same raw readings. The change in h itself is
zero by superposition. The replay checks both routes again on t=0,−1.
The three launch settings, two routes, two source choices and three
pilot amplitudes give 36 deterministic comparisons.

**What the finite theorem adds.** The [signed optical theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AdaptiveOpticalReadout.lean)
uses the unperturbed copy as a blank. On each active or parked trial
the two readings are E₊−E₀=h and (E₊²+E₋²−2E₀²)/4=h²/2. The replay
checks both at every stop. The signed beat above is the other parity
in `energy_parity`. The linear face maps and the sharp transfers
independent of pilot sign supply the common drive in `advance_paired`.
Thus equality persists through any further free writes. By
`adaptive_probe_transcript` even choosing future comparisons from these
two records cannot separate sources **if** every choice retains the
same additive propagation and a common drive across the three pilot
amplitudes at each source. An intervention that changes a transfer
with pilot sign would need a new test.

**2b · Scope.** This tests a change in the transmission of a pilot
on the actual source programme. It separates a nonlinear detector
response from a change of propagation. A common transfer gain can
escape the ratio. The fixed chart and local field-write appointments
supply neither physical travel time nor a proper bearing. A prediction
of gravitational focusing or a delay would need an independently
calibrated correspondence to these same signals and clocks.
