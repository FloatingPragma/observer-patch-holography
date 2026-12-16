# A visitor and an end holder can weigh a moving signal

**Either half predicts the later odd rate on 34.** The two launches give
15/64 and 39/64 despite equal initial pressure sums and identical first
two active sign distributions. Adding the two half readings yields the
conserved exchange Q for any launch on the twenty words. Second-visit
overlaps alone can miss it even with arbitrarily many choices of
unprobed prefix. [Longer charged runs](steady_filter.md) can recover Q
without end measurements.

[Raw home rates and predictions](visitor_clock.json) ·
[Replay](visitor_clock.py) · [Operator checks](test_visitor_clock.py)

## 2a · A home clock and three calibration launches

Use the [charged visitor](../row_26/visitor_echo.md) on each of the
[neutral lines](../row_26/offset_balls.md) of Level 202 r13952, entries
1235, 1544 and 21352. Release `20261203-electric-seams-v1`, seed
2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups. Each visitor records whether its own
label remains home just after its second spoke visit. Count all trials,
without an intervening measurement. Run the +1 and −3 charges in thirds
separately. Use fresh copies at every slot, prefix and end appointment.

On the neutral guide write Bₙ for count 2n before (23,45) and Aₙ for
count 2n+1 before (12,34,56). These count continuing local records
including waits from a matched B release. The charged run has its own
three-layer schedule. The [two-path identity](../row_26/ProbeBalance.lean)
puts its overlap O on a specific *neutral* cut. Here are the offsets
in neutral counts from the start of the charged comparison.

| Entry | Site 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|
| 1235 | 1 | 1 | 3 | 1 |
| 1544 | 2 | 2 | 1 | 1 |
| 21352 | 2 | 3 | 3 | 1 |

A desired cut t with offset d uses (t−d)/2 unprobed neutral sweeps
before attaching the visitor. Only nonnegative integers occur below.
The equivalence concerns probability effects. It does not identify
elapsed time on the two schedules.

Use W=1+Im O−Re O=3q/2−H with the [site energy and pressure](neutral_stress.md).
Calibrate W directly as an affine function of the two return rates.
At the effective cut use local triples 000, 004 and 040, filling the
other sites to three 4s. Supply the inverse neutral prefix on the
calibration inputs, using the cubed native turns in reverse order up to
common phase. For these product words the retained versus skipped overlap
has values 1, (1+i)/2 and i/2 by the two binary swaps. Thus W has values
0, 1 and 3/2. Three home rate pairs fix the three coefficients without
using either test word. The calculation verifies the resulting effect
on all twenty columns at all twelve placements.

## How to recover the total and predict the next comparison

On the left call the end odd rate on 12 at Bₙ Lₙ. It equals the active
rate at the preceding A. Let Mₙ be the 23 odd rate at Bₙ. On the right
use 56 and 45. Let Xₙ be W at 2 or 5 respectively. It is the same
at Bₙ and Aₙ. Let Y be W at 3 or 4, using Aₙ if available and Bₙ₊₁
otherwise. In the latter case **reverse** the lists of X and L on the
right sides of both formulas.

Write Qₛ for the corresponding half of Q at Aₙ and P for the odd rate
on 34 there. Both persist to Bₙ₊₁ because 34 is active. Then

    9Qₛ = 6Y + 2Xₙ + 4Xₙ₊₁ + 16Lₙ + 6Lₙ₊₁ + 8Lₙ₊₂
    9P  = 6Y − 4Xₙ − 2Xₙ₊₁ +  4Lₙ + 9Lₙ₊₁ − 4Lₙ₊₂.

To see this, apply the [local transfer](../row_26/source_transport.md).
At the wing the two q readings in order Bₙ,Aₙ are Mₙ+2Lₙ₊₁ and Mₙ+2Lₙ.
Subtracting incident prices gives H and hence
Xₙ=3Mₙ/2+Lₙ+Lₙ₊₁. At the inner site on Aₙ the pressure is
Mₙ₊₁+2Lₙ₊₂−Mₙ−Lₙ₊₁, by subtracting the outgoing wing current from
the wing pressure. The inner energy is 2(Y+H)/3 and P is that energy
minus H and Mₙ. Add the end energy 2Lₙ₊₁ and the wing energy to obtain
Qₛ. At Bₙ₊₁ the inner pressure is Mₙ+2Lₙ−Mₙ₊₁−Lₙ₊₁, giving the
reversal. The tests check both identities as operators.

Use n=1. Thus end signs come from counts 1, 3 and 5. Hold out the
centre sign at 3 on another release. This is a prediction across
experiments, not a forecast made before count 3.

| Word at B₀ | First sweep G | Initial ΣH | Q left | Q right | Predicted from either side and held P |
|---|---:|---:|---:|---:|---:|
| 004044 | 7/4 | 1 | 2 | 2 | 15/64 |
| 040404 | 7/4 | 1 | 3 | 3 | 39/64 |

Even the complete simultaneous active sign histograms at B₀ and A₀
agree separately. Any common conversion from their [price G](neutral_balance.md)
and initial pressure sum must miss one launch. This comparison uses
the same calendar on both.

## Controls and resolution

* On the full sweep-stationary space the common pressure equals the end
  odd rate L. Hence 3Q=2Σ W+20L, summing over the **four interior**
  sites. The exact rank of normalization and both parts of all eight
  overlaps on the 22 stationary directions is 5, becoming 6 with Q.
  More unprobed sweeps before those same second-visit readings add no
  information here. A trace-zero direction
  annihilating the reports but changing Q gives physical alternatives
  by small opposite displacements about the uniform mixture.
* On general launches, use one overlap per site within a single sweep
  (A,A,A,A or B,B,A,A or B,A,A,A), the two end rates at the adjacent B
  cuts and normalization. Their rank is 13, rising to 14 with Q.
  The same argument excludes even nonlinear inversion from those rates.
  These exclusions concern specified terminal means on separate copies.
* With exact pilots, errors ε per home or end probability cost at most
  31ε per W. Even allowing ε on pilot rates, check the fitted absolute
  slope sum is at most 31. In coordinates (x,y)=(Re O,Im O) the three
  affine weights are 1−2y, 2(x−1+2y), 2−2x−2y. Since |O|≤1 their
  absolute sum is at most 17. Each true pilot's inferred W errs by
  at most 31ε, so any measured W errs by at most 558ε including the
  new home readings. One P prediction then costs (12×558+17)ε/9.
  Even allowing the held rate errors, ε≤1/5000 keeps the two-arm
  discrepancy allowance below the 3/8 split. This requires stable
  calibration and exact preparations. No trial budget is assumed.

**2b.** The reading discriminates conserved exchange from a sweep price.
It supplies no common proper rate, storage zero, gravitational conversion
or coupling change with physical scale.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.visitor_clock` from RER.
