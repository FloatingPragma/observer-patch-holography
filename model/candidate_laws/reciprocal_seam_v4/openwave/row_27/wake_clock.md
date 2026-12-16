# A second clock at B checks the remote pulse

**2a · Held reading.** B can resolve a change of about 139 parts per
million in the BK beat. On two active launches with zero source work,
treating that ratio as a uniform change of elapsed time predicts a
colour transfer to A with probability **.1078–.1114**. Correcting
for electric detuning predicts **.4198–.5788**. A separate AB release
gives **.5000**. Both clocks start after the remote return.

[Calculation](wake_clock.py) · [Simulated rates](wake_clock.json) ·
[Precision and controls](test_wake_clock.py)

## Same observer, two comparisons

Use the [remote release](passive_wake.md) on Level 202 r3000, shot 0,
seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Assign positive colour 2 at B rather than 1. Its charge is unchanged.
No source visit touches B. After the three field writes and return,
park the faces and all other contacts. Count continuing visits from
each new release. Use fresh copies without interim observations.

* On B (1597177784) to K (1597177787), K records occupancy after
  1, 129 or 4097 visits. Another copy supplies the one-visit odd rate
  including the electric swap. Keep all attempts.
* On A (1597177764) to B read whether the colours exchanged. The two
  positive stocks give zero detuning. Calibrate at launch on separate
  copies and withhold the post-return comparison at 4097 visits.
  After an active return AB has electric reading 0. On parked copies
  it is 380/729, outside the integer material interface. Thus this is
  a launch standard and a held active check. No post-parked AB rate
  was measured.

## Resolve the phase without fitting the timing contrast

Use the [two-order contact comparison](../row_26/contact_transfer.md).
Let g be the exchange angle, d the signed half price difference,
ω² = g²+d² and r = d/g. For measured hops pₙ and odd rate o,

    r = (1/2−o)/p₁,    sin²(nω) = pₙ(1+r²),    g = ω/√(1+r²).

Grant a stationary isolated generator, g positive and 0 < ω < π/2.
With absolute rate allowance .0005 about the calculated values, bound
|r| by dividing the extreme absolute numerators by opposite denominators.
At each appointment n the preceding interval for nω lies entirely
between kπ and kπ+π/2 with k = 0, 32, 1024 respectively. Intersect with
the inverse sine interval on that branch. The code checks containment
before inversion. A .01 allowance already loses the branch. These
are design tolerances on probabilities, assuming coherence through
4097 visits and matched detectors. No observed shot precision is claimed.

| BK programme | p₄₀₉₇ | o | ω per visit | g per visit |
|---|---:|---:|---:|---:|
| Active | .555767 | .497053 | .78541168–.78541194 | .78539297–.78540255 |
| Parked | .922110 | .508841 | .78552071–.78552121 | .78538336–.78541212 |

The active/parked ratios are [.9998605,.9998616] for ω and
[.9999756,1.0000245] for g. For this original test evaluate
sin²(4097 times the test angle). Use the AB launch angle times the
first ratio for the common timing hypothesis (.1078–.1114), or the independently
decoded active BK exchange angle for the same-exchange hypothesis
(.4787–.5180). The AB answer is .5000 at either sign of the source work.
The latter requires equal exchange calibration across contacts.
A drift between launch and the parked date weakens the first test.

## Compare both clocks after the return

Use two [balanced launches](../row_26/balanced_signal.py) with supplied
initial face turns at (t,u) = (0,0) and (2,0). Keep B's distinct
positive colour. Both programmes release GA, CD and EH, count three
field writes and return all three exchanges. The six separate changes
in field work are exactly zero on each programme. This excludes the
preparation and meter costs. These are different launches. Neither is
the original parked programme.

| t | Initial AB and BK | Returned AB and BK | BK occupation at 4097 | AB transfer at 4097 |
|---|---:|---:|---:|---:|
| 0 | −2 | 0 | .555767 | .500000 |
| 2 | −4 | 2 | .922110 | .500000 |

On fresh post-return copies use the three hop rates and first odd rate
at each contact. First withhold AB at t=0. Take the AB exchange
angle at t=2 and multiply by either BK ratio (t=0 over t=2).
The raw beat and corrected exchange ratios coincide with the original
active/parked ratios above. Applying sin² at 4097 visits gives the
two ranges at the top. This comparison allows a different fixed
exchange calibration per contact. It tests whether the **fractional**
change transfers. No reference needs to remain stable from launch.

Opening the full AB record at t=0 gives the AB exchange ratio in
[.99999918,1.00000082] under the same .0005 allowance. The BK beat
ratio lies outside it. The BK exchange interval contains it. The AB
transfer has zero detuning since the colours carry the same charge.
The test still needs reproducible appointments across copies, including
the same relation of the two contact standards across the two launches.

**Why the odd reading matters.** Rescale the entire parked generator
to the active beat. Its predicted position probabilities differ from
the active ones by at most .000278 at **every** appointment, since only
the prefactors 1/(1+r²) differ. Its first odd rate misses by over .011.
More sharply, the registered BK jump is −1, giving d = (1−2E)/216.
Reflecting E to 1−E leaves every position rate fixed and sends o to
1−o. The isolated handoffs E=1 and −1 therefore predict .502947 and
.491159, with the same positions as E=0 and 2 respectively. These
terminal controls require outward spectator sums (1−E,E) at B,K.
The [balanced launches](../row_26/balanced_signal.py) supply those
handoffs on distinct copies.

## Hold out a two-link journey

After both active returns use fresh copies and enrol just BK then AB
(priorities 41 and 42), repeated three times. K starts vacant, B holds
colour 2 and A colour 1. A asks whether it is vacant at its chosen
continuing write. Keep all trials with no intervening marks. The
earliest vacancy at A needs two transfers, so the first rate is zero
and the second is the square of the isolated BK hop rate. The first
possible arrival date stays fixed.

| t | A at write 2 | A at write 4 | Predicted A at write 6 | Direct A at write 6 |
|---|---:|---:|---:|---:|
| 0 | .249996 | .812251 | .57663–.57844 | .577545 |
| 2 | .249966 | .810259 | .57252–.57330 | .572920 |

For this prediction assume the same exchange angle on both links and
transfer of the isolated electric price to both vacancy hops. Use the
AB exchange angle g and infer |d| = √(ω_BK²−g²) from the isolated
meters, with sign from the BK odd rate. Both links start at t.
Each step of the vacancy towards A subtracts 1 from the traversed
link. Thus relative to vacancy at B the diagonal prices at K,B,A are
−2d,0,2d. Add −g times the active swap on the six colour arrangements,
dropping common phases. Use interval midpoints. For full interval
widths Δg, Δd each generator error is at most Δg/2 + Δd. Integrating
the unitary difference and telescoping bounds the probability error
by six times that quantity. The two predictions stay distinct with
an additional .0005 error per terminal rate.

If instead only the elapsed duration changed, scale both t=2 generators
by the common factor from AB. Their spectral half-widths are at most
π/4 + 3/108 since the electric squares sum to 8, 5 or 2. After dropping
a common phase the same bound gives a maximum probability change
6(π/4 + 3/108) × .82 × 10⁻⁶ < **.0000041**, against **.004625**
in the replay. This test assumes the stated width and unchanged contact
order. The field readings already distinguish the launches.

Recording every intermediate placement and colour, even unread, gives
.328124 and .328119 at six. Reflecting t to 1−t instead preserves every
position rate. All three labels differ, so every swap reverses permutation
parity. Conjugating the amplitudes and changing the sign on odd permutations
implements d → −d up to common phases. The BK odd test distinguishes
these two alternatives.

**2b · Scope.** This checks a clock comparison in material visits.
The same local answers survive the reversal of source work. The
detectors share the registered interaction and supplied appointments.
There is no independent conversion to proper duration, light delay or
bent bearing. A change of duration compensated by inverse rescaling of
both generator coefficients preserves every integrated reading here.

Replay from RER with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.wake_clock`.
