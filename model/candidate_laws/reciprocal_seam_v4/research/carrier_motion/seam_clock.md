# Can a field response predict the elapsed time on a material clock?

**2a · Observer measurements.** On the registered contact between 1549354128 and 1549486176, a booked positive making a lap and an electric phase pulse at the receiver give independent ways to read a field interval. The inferred phase predicts fourteen passive bridge advances. On a changed comparison one interval is twice as long.

**2b · Shared calibration.** Both observers recover the corresponding stops in two separately shuffled histories before opening either clock. Their common interval lies in [.0084268,.0084293] passive modular units. Through the third stop both directions give .0252828 to .0252856. This tests the clock pairing used for the [local material ruler](seam_ruler.md) and [irregular response](seam_return.md) on the measured window. It leaves the regular continuation and any conversion to a bulk observer's clock conditional.

[Proposition N.149](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=356) · [New signs](seam_clock_signs.json) · [Independent reader](seam_clock.py) · [Receipt](seam_clock.json) · [Checks](seam_clock_test.py) · [Finite identities](SeamClock.lean) · [Split action](../../openwave/joint_field/ACTION.md)

## What is measured

Take the same Level 202 radius 3000 contacts in release **20261203-electric-seams-v1**, seed 2026120202. The mounted run manifest has SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The [outer registration](outer_chart.json) has SHA-256
`8d413b97cb24d774d0cdda00883ffb0134475c03c71730f48b72cb15ca95d0b3`.
The archive supplies contacts and areas to the generator. The count comparisons are simulated follow-ups on matched copies, sampling seed 20261216787. They reuse the [original circuit counts](seam_ruler_signs.json) and [six-lap pilot](seam_return_signs.json).

Call the outward seam \(\delta\). In the first series a positive single from 1549354209 takes a booked route, loops around a tour and retraces its route. Its signed electric shift is a column of \(V\). Each receiver measures the change \(y_j\) on \(\delta\) after free release with the material held. The two incident tours and nulls on the two training tours identify the initial calibration among the shuffled records. No clock phase enters.

In the second series apply \(U=\exp(i t E_\delta)\) at the same contact and read changes of electric signs on the surrounding edges. Measure the strength \(t\) by closing the same control against a reference after a unit lap. On separate copies compare opposite pulses and a blank. The calibrated half-difference of their phases gives the shift on each edge. Every outcome counts. Sum with the tour orientations to get \(R_j\). The local pulse, stable phase controls, reversal, matched stops across copies and choice of the unwrapped branch are supplied apparatus. The two pulse strengths, measured independently, are near .0625 and .046875.

Four complete tours have full backward support for all stops. They use 21 contacts. The rest of the reverse measurements would need a larger registration. The reader uses the measured tours, local gains from unit laps and contact signs. It reads no surrounding area data, generator coefficients, action unit, elapsed time or schedule.

## One identity gives the phase and ordering

Write \(D=CA^{-1}C^\top\) for signed face incidence \(C\) and area diagonal \(A\), and \(S=h^2D\). The [split action](../../openwave/joint_field/ACTION.md) gives the recurrence \(X_{j+1}=(2I-S)X_j-X_{j-1}\). Use solutions \(P_0=I,P_1=I-S\) and \(Q_0=0,Q_1=I\). All are symmetric polynomials in \(S\). The two initial controls give

\[
 y_j=V^\top P_j\delta,\qquad
 R_j=th\kappa V^\top DQ_j\delta .
\]

Indeed \(U^\dagger\Phi U=\Phi+t\kappa C^\top\delta\), leaving the initial electric reading unchanged. Since \(P_j=Q_{j+1}-Q_j\), the two readings obey

\[
 t(y_{j-1}-y_j)=2\chi R_j,\qquad \chi=h/(2\kappa).
\]

The same \(\chi\) is the phase per passive advance on a zero-incidence bridge whose two electric prices differ by one squared unit. [SeamClock.lean](SeamClock.lean) checks the transfer for every nonnegative index in one spectral direction, along with the coefficient, inversion and delayed pulse. The theorem is **Reciprocal field calibration** in the spacetime paper.

For each nonzero reverse response, try every ordered pair of earlier-series records. Infer a positive \(\chi\) from zero-based tour 0. Tour 6 rejects every wrong candidate by more than .01208 after allowances. At each home the three identified pairs make one chain starting from the unit calibration. The null reverse control matches the initial stop. This inversion assumes coverage of the initial point and the next three field stops in both series. It requires neither an ordering of their labels nor an advance count on the passive clocks. It cannot exclude unrecorded excursions outside the short branch. Dropping a record breaks the comparison.

## What was held out

The two remaining complete tour sums, 7 and 8, check twelve response differences within their propagated intervals. The largest difference of interval centres is below \(1.76\,10^{-6}\). There is also a prediction requiring neither late series on tour 8. Its six detector contacts start at 1549354128 and follow the ordered addresses 1549354208, 1549354211, 1549354210, 1549354129 and 1549354131 before returning. Let \(K=V^\top V,\ u=V^\top\delta\). The integer tests give \(u_8=(Ku)_8=(K^2u)_8=0\). The [inner coefficient result](seam_return.md) fixes the corresponding early responses. Their first two changes vanish. On the six-lap launch \(q=Ku-7u\), using the sign of the home, call the measured first tour sum \(Z\). The [earlier prediction](SeamReturn.lean) reduces to \(y_{3,8}=Z/81\), hence

\[
 R_{3,8}=-t Z/(162\chi).
\]

The following predictions use the field phase alone, the measured strength and the early composite. They exclude the late readings from both series.

| Receiver | Predicted reverse sum | Measured reverse sum |
| --- | --- | --- |
| 1549354128 | .0030792 to .0030937 | .0029675 to .0032076 |
| 1549486176 | −.0023205 to −.0023091 | −.0024355 to −.0021954 |

This signed detector includes a home vertex. Individual edge effects can cancel in it. These times therefore measure a delayed change under reciprocal interventions. They supply neither a distinct distant receiver nor a material round trip.

## Compare the clocks last

The bridges 1549354134–1549354217 and 1549486109–1549486106 have zero face incidence. Their return counts give a passive phase difference by the [four-turn comparison](clock_triangle.md). Each new series has a separate starting phase. Dividing the inferred offset by the field price puts it within .02 advances of 13 and 23 respectively, under a common local phase convention for the two preparations at each home. No common absolute origin is needed.

The field-only phase intervals are [.0092528,.0092658] and [.0092518,.0092668]. Dividing the three original, three reverse and one composite passive phase intervals per home by the field estimate gives fourteen ratios in [.99902,1.00097]. Each contains one. An extra passive wait on a changed calibration copy moves the middle comparison to [1.9982,2.0018]. Dividing the phase by \(2\operatorname{atanh}r\) with the reference polarization \(r\) from the earlier mixture converts it to the bridge's passive modular units. Equal elapsed times refer to these calibrated comparisons, with stable two-position references.

The earlier count bounds apply with \(2^{48}\) simulated trials per setting. Fewer than 20,000 scalar entries across all three inputs give a simultaneous sampling failure bound below \(2.1\,10^{-11}\) for probability allowance \(2.5\,10^{-7}\), including \(10^{-12}\) rounding. Visibility above .8 permits phase radius \(9\,10^{-7}\). Gain above .105 and normalized magnitude below 1.1 give \(2\,10^{-5}\) per calibrated response and \(1.2\,10^{-4}\) per six-edge sum. The code uses rational interval operations after phase evaluation. The independent tests push the pulse forward through the full registered shears. Changing the pulse calibration or adding a passive wait fails the clock test. A flipped late sign breaks the delayed prediction while leaving the field phase inference intact.

## Replay from the research checkout

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/seam_clock_signs.py --rer . --verify
.venv/bin/python -B -m "$m.seam_clock" | cmp - "$d/seam_clock.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/seam_clock_test.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/SeamClock.lean")
~~~
