# OW-27 · One signal, its direction and a clock

[Compare opposite light returns](opposite_light.md). Under the proposed
central calibration, delay and bending predict the same limiting X/Y
ratio. Physical light, a matched beam area and a free clock remain open.

[One pulse at both ends](end_range.md). Two holders recover arrivals
at visits five and seven. Three consecutive colour readings fix the
relative visit count. Equal time per contact and a common distance
rule fail the mirror comparison in all 28 views.

[One clock and a moving mirror](../row_26/RADAR.md) · [Three observers on one light ray](../row_26/OPTICAL_RAY.md) · [A second azimuth gap held back](../row_26/THREE_ARC.md)

U can [predict what T records](../row_26/SHORT_CLOCK.md). Its [probe signs](../row_26/RAY_TRANSPORT.md) fail a light-direction test. A matched light path and calibrated durations remain open.

[Measure a local exchange phase](visit_phase.md). Four links keep a quarter turn per visit as the source changes. Two detectors agree at HY. The comparison counts active exchange and leaves idle duration open.

[Three clocks and a fourth prediction](three_clocks.md). A pair can miss a nonzero mass. Within the static exterior hypothesis T, H and Y separate that mass from a uniform term.

[Where the seven receivers place H and Y](probe_geometry.md). The 28 views agree on the ratio of the distances from C. Equal displacements elsewhere can take different numbers of contacts.

[Where a classical comparison fails](blind_wait.md) · [Two indistinguishable starts](early_alias.md) · [Four measurements predict the later waits](../row_26/HELD_PHASE.md) · [Which comparisons the waiting curves contain](wait_operator.md)

[Two arrivals recover relative bearing](paired_axes.md) · [A direct interaction changes the waiting curve](material_rate.md) · [Two angular clocks](angular_ticks.md) · [When a clock repeats the ruler](../row_26/RECORD_CLOCK.md)

[Which clock reading would a static vacuum require?](relay_lapse.md) · [Compare ordered signs at neighbouring stations](tally_gradient.md)

[Which end saw the return?](TWO_PORT.md) · [One early route record](first_arm.md) · [Clock and bearing predictions from an exterior total](exterior_clocks.md)

[Published test, revision 54a6e479](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#simplest-test-per-criterion) · [World](../world/README.md) · [Assessment](../assessments.json) · [Plan](PLAN.md) · [Experiment](compare.py) · [Receipts](readings.json) · [Checks](test_compare.py)

**2a · What observers record.** At Level 202 fork 204, A and C send a signed signal to D and B. Changing one measured return on A's side turns the receiving sky direction by −16.26° and slows a local record clock by 4%. The incoming sign is recoverable on 98% of arrivals. Reversing the affected side reverses the turn and keeps the same clock rate. The unmarked phase still repeats every four comparisons.

**2b · The observation to establish.** OW-27 asks for *light bending* together with *gravitational time dilation or Shapiro delay*. Here a local filter accounts for both readings. A weak-field test below separates this pair from the proposed gravitational interpretation. The sky axes need calibration against incoming light directions and the rate against proper clock comparisons. The experiment establishes neither a gravitational deflection nor a Shapiro delay.

**[Independent exterior clock check](../row_26/CLOCK.md).** Holding admission fixed gives a second distinction. Continuing the spherical clock law beyond a proposed rim gives zero excess mass in the matched static vacuum. This would leave no localized mass to produce the claimed exterior bending. The two prepared radii have no independent identification as exterior stations.

**[Independent angle and timing test](../../research/holography/common/settled/scopes/OVERLAP.md).** Three prepared apertures admit a shared de Sitter calibration. The same angular observations with a different timing reference fail the overlap comparison. The [delay control](../../research/holography/common/settled/skyframe/DELAY.md) isolates the contribution from retries. Bending and delay of a freely propagating signal from the same independently identified source remain open.

## The chain

The [World source](../world/FORK.md) supplies a recorded neutral and the sharp arm flag. The [angular analyzer](../../research/holography/common/settled/sky/directions.md), [coherent return](../../research/holography/common/settled/echoport/README.md) and [paired clock](../../research/holography/common/settled/skytime/README.md) predict the joint reading below. [Pair.lean](Pair.lean) verifies the direction identity and quadratic bound. Independent [marker oscillations](../../research/holography/common/settled/redshift/README.md) also illustrate why an exchange duration needs a proper-time calibration.

For a physical inference, [the exterior capacity implication](../../research/holography/common/settled/relay/CAPACITY.md) requires a tight proper area budget. A common stress and geometry, null propagation and a clock law must connect that implication to these receivers. [SourceClockRateAlongWorldlines](../../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean) distinguishes index and proper-length accrual. The [orbit_light implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/HolographicShellScaling.lean) explicitly requires a common light coupling on its spherical branch. The [World metric control](../world/METRIC.md) leaves more than one geometry admissible.

## Premises and experiment

* **Archived.** Job `20261216-v5-r13952-02`, seed 2026120202, shot 0, [Level 202 manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1600534000 to D,B,A,C,H,J = 782,777,730,731,728,776. All six names are distinct in each of 28 World views. The [reader](../../research/holography/common/settled/sky/sky.py) verifies all seven opening records, registrations and oriented fields, including +1 on HJ. The archived neutral ended at D.
* **Supplied follow-up.** Use fresh matched blank-guard trials on the isolated six homes. AC is eligible half the time. On BD skip the source operation and use only the common routing permutation, giving a miss. On AC restore the known stock to A by a whole transfer if needed. One or three AC comparisons prepare $(A\pm iC)/\sqrt2$. Use the positive input for direction and the negative input to check identity. Retain the primary records and count every failure.
* **Measured source comparison.** On separate copies apply a word V on the triple A,B,D, where 0 visits AB and 1 visits BD. Measure the signed nearest exchange S with the third seat scored positive. Its mean is $h=\langle A|V^\dagger S V|A\rangle$. Use C,H,J for the opposite side. In the delivery trial implement that return before the fixed AC to DB transfer. A selected arm retains amplitude h. An untouched arm retains one. This is a local change of the response on the route. Its identity with a gravitational source is open.
* **Detector.** On accepted copies record Z by D versus B, or Y by three DB visits followed by position. The sky turn is $\beta=\operatorname{atan2}(Z,Y)$ from the positive Y launch. A reversed launch must reverse Y while leaving Z unchanged. With no signed transmission the experiment withholds the bearing. On the Z copies ask position once more after one DB visit. Pair successive admitted trials. Write a tick when the first signs disagree or the two running tallies of the second signs coincide, then clear the tallies. Report ticks per pair relative to the central rate $1/\sqrt2$ and separately per attempted primary.

If a,b are the two retained amplitudes, the received signal is proportional to $(a,\pm i b)$. The independently calibrated predictions for the positive launch are
$$
 P(\text{arrival})=(a^2+b^2)/4,\quad Y=2ab/(a^2+b^2),\quad
 Z=(a^2-b^2)/(a^2+b^2),\quad R=\sqrt{1-Z^2}.
$$
The clock follows from the first return of the running tally difference interrupted by a disagreement. With positive amplitudes $R=Y=\cos\beta$. Neither angle nor clock rate enters the receiver program.

| Setting | Arrival per primary | Turn predicted / simulated | R predicted / simulated |
|---|---:|---:|---:|
| 01 on A | .390625 | −16.26° / −16.22° | .9600 / .9602 |
| 01 on C | .390625 | +16.26° / +16.19° | .9600 / .9603 |
| 01 on both | .281250 | 0° / +.10° | 1 / .9969 |
| 0101001 on A, held | .338135 | −28.60° / −28.58° | .8780 / .8793 |
| 0001011 on A, held | .441406 | −7.63° / −7.65° | .9912 / .9928 |

The 01 calibration on A gave 458,810 positive signs in 524,288 accepted copies. Using only that measured mean 0.750221 predicts -16.244° and rate 0.960079 before looking at the received data. The table uses the exact source probabilities.

Each bank uses $2^{19}$ admitted signals. A simultaneous Hoeffding bound of .008 on the two signed means across eleven settings fails with probability below $3\,10^{-6}$. This gives at most .66° angular uncertainty on the signed settings. The [renewal bound](../../research/holography/common/settled/skytime/README.md) gives a rate standard deviation below .0018 here. Sampling tests the predicted counts. The algebra uses exact probabilities.

## The distinguishing comparison

**[One independent clock target](../../research/holography/common/settled/raytensor/COMPLETION.md#a-clock-comparison-that-separates-them).** Two oppositely directed clocks crossing the displaced event would differ in their normalized rate changes by +.13545 for the accepted-action completion and by zero for the conformal statistical ruler. Matching those paths to physical clocks remains open. The angular family preserves null paths up to coordinate change at first order, so it supplies no independent bending measurement.

**Order and coherence.** Words 0011 and 1010 use the same numbers of both contacts. The first gives no turn and unit relative rate. The second gives the full 01 effect. Reading position immediately after V destroys signed transmission, but the clock still slows. Keeping both arms equal changes the number of arrivals without changing the predicted conditional clock.

**Weak source.** Expose A to the same source on an independently selected fraction t of trials. Write $w=1-t(1-h^2)/2$. Then
$$
 Z=-t(1-h^2)/(2w),\quad Y=(1-t+th)/w,\quad 1-R=Z^2/(1+R).
$$
The turn starts linearly and the clock drop quadratically. At quarter exposure the predicted turn is −3.34° and R is .99833. The simulated clock alone cannot reliably resolve that small drop. The finite identity fixes the different leading orders.

For a conditional comparison suppose a stationary weak source has strength m, fixed impact b and a stationary clock at finite radius d relative to a distant one. Take the usual linearized spherical metric with lapse $1-m/d$ and optical index $1+2m/r$, in light-speed units. Its transverse integral $\int_{-\infty}^{\infty}2mb(b^2+s^2)^{-3/2}ds=4m/b$ and its fractional clock drop $m/d$ have a finite nonzero ratio. The measured pair fails that joint law at weak exposure for any fixed positive b,d. The result excludes this identification of the two readers. It leaves the physical v5 light and gravity question open. A decisive comparison would preserve the source while varying the incident ray and independently calibrating a clock that does not count the received polarization.

## Replay from RER

```sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/row_27
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.openwave.row_27.compare
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Pair.lean")
```
