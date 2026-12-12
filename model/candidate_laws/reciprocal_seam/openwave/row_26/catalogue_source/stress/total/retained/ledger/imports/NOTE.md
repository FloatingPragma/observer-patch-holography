# A measured delivery through 1544 to 1592

**The outside owners lose 17 material units. Inside, the same 17 appear.** One booked crossing accounts for the entire transfer on these meters. A second crossing restores the inventory of each side at zero net price. Reversing the programme pays the outside owners back. On a control with one missing vacancy the receiver gets exactly the same 17, while the outside owners lose nothing. This is why a supplier receipt matters.

[Calculation](read.py) · [All strokes](readings.json) · [Independent checks](test_bridge.py) · [Finite identities](Bridge.lean) · [Original enclosure](../NOTE.md) · [Comparison with OW-02](../../../../../../../row_02/thermal_reference/current/boundary/README.md)

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Add 1360240000 to the addresses below. The archive supplies wiring and enrollment, including one extra reciprocal check at 1598. These are calculated follow-ups on new preparations. Each energy comparison uses fresh copies with the indicated prefix of the same bookings. The [material price](../../../../../../material_equivalence/MATERIAL.md) is per unit exchange action. There is no conversion to the field price in this experiment.

## What the two ends can measure

Use the [retained](../../NOTE.md) L or H preparation. Replace four neutral upper singles by vacancies, at 1234 and 1246 inside and 1544 and 1593 outside. Keep the same charges, stationary electric field and c5 noise. The added vacancies have no direct contact with 1572 or 1575. Either hold the strict service or complete it and copy its order before the delivery. The replay checks both preparations and all four service branches. There is no selection by the outgoing order. The original middle placement uses 1234 for a colour and is excluded here.

For a sharp stock word the material bond reads 8 times the squared load difference plus half the indicator of unequal labels, in expectation. For an upper facing a vacancy this gives 17/2. The 15-owner cut has one crossing. The bridge itself and all interior and exterior bonds are priced separately. The field is parked during the bookings.

* **Inside**, 1595 changes from upper to vacant while 1592 and 1594 finish upper. Its two bonds gain 17. At 1246 a vacancy becomes upper. Its neighbours are vacant 1234 and upper 1241, so the two changes cancel.
* **Outside**, 1593 changes from vacant to upper. Its neighbours 1546 and 1598 finish upper, so its two bonds lose 17. At 1547 an upper becomes vacant. Its neighbours are vacant 1544 and upper 1546, so those two changes cancel.
* **Across the cut**, 1592 finishes upper and 1544 vacant as they began. Every owner label elsewhere is restored. Both sides conserve the full inventory separately, eliminating arbitrary prices per stock label. The two changing pairs and the bridge can be measured without a remote calibration from one side to the other.

## How the work crosses

1. Stage 1572 with 1240 so that 1572 holds an upper. Exchange 1592 and 1544. Both flanks of each endpoint are upper. Bringing in the vacancy creates two mismatches inside and removes two outside. The bridge is still mismatched.
2. Send the vacancy from 1592 to 1595. Exchange the labels at 1246 and 1592 along 1246–1241–1574–1575–1572–1592. Walk forward, then reverse all but the last swap. Every intermediate stock is restored.
3. Outside, send the vacancy from 1593 through 1546 to 1547. Exchange 1592 and 1544 again. Each end now sees one vacancy and one upper on its two flanks. Neither pair changes its sum. Undo the first staging swap.

The 16 steps in the receipt include every bond touching a moved stock. The two bridge strokes give inside, outside and bridge changes $(17,-17,0)$ and $(0,0,0)$. All remaining strokes together give $(0,0,0)$. Individual strokes need work. On the held pre-service arm, summing just the positive changes of total material price per stroke gives **91** on either placement. The corresponding positive changes of field price sum to **11/102** on L and **1/17** on H. These are separate sums in their own units. The negative changes balance each sum exactly. A controller dissipating the returns could therefore have a substantial bill despite the zero net changes. Every electric write cancels on its own seam by the end. The four charge-neutral endpoint changes leave the electric readings unchanged even under later free propagation. Running the inverse word at launch gives the negative prices in reverse order. After a free wait the intermediate electric prices depend on the [mixed quadrature](../../../../../../../row_02/work_front/README.md), but the parked inverse still has zero total write.

For an intermediate exposure of the first crossing let $p$ be the probability of the swapped order. The two orders are distinguished at the other endpoint for every flank measurement. Each flank sum is thus its initial value plus the classical change times $p$. The bridge generator commutes with its own evolution. The [interpolation identity](Bridge.lean) gives changes $+17p$ and $-17p$. A half swap gives $+8.5$ and $-8.5$. The second crossing has zero changes at every exposure. Even the full energy distribution on the isolated five bonds agrees before and after either complete crossing. Reflect the six neutral sites by exchanging the ends and the corresponding pairs of neighbours. The initial and final words are mirror images. The test checks the reflection against all 64 columns of twice the local generator. This argument covers the five bonds in isolation. It does not assume that the full assembly or its switching controller shares that symmetry.

## Controls and the source budget

**Empty supplier.** Leave 1593 upper in the same bookings. The first crossing is unchanged, but the return creates two exterior mismatches. The supplier's net loss is zero, the receiver gains the same 17 and the named meters together require 17 from elsewhere. A source estimate based on the receiver alone would miss this difference.

**Charged return.** On the unmodified pre-service assembly, carry the double from 1572 through 1592 to 1544 and back. The outward bridge readings after the four strokes are $0,3,0,0$ in electric thirds. The bridge stores $1/4$ field unit and refunds it. For any sequence restoring the cut charge the signed bridge field work sums to zero. Every closed face has zero incidence on a graph bridge, so free waits leave its reading fixed. The [telescoping price](Bridge.lean) applies even with intervening waits. Other seams, the shared faces and the apparatus have separate accounts.

**What the new comparison establishes.** Use matched copies of one fixed opening and compare delivery against no delivery. This supplies a reversible material increment with a separately measured donor, zero electric change and no fitted amount. The electrical observers have zero gain to this increment, including the [six-contact reader](../../../../joint/NOTE.md). Its old work relation concerns a different variation. Running the supply in reverse with the receiver restores both sides. Replenishing the outside pair alone while keeping the increment inside requires its own payment.

The original $25/1224$ field slope still requires a source of field work. The bridge's electric price cannot provide it on a charge-restoring cycle. The material delivery produces a separate 17-unit increment that remains visible inside. Assigning a conversion or mixing probability to make the two amounts coincide would give no evidence of conversion. The measured balance concerns mean bond and field readings. A complete gravitational source also requires the switch and support budget, a calibrated stress and the exterior response. The [supply variance control](../../../../../../../row_02/light_balance/support/fringe/WORK.md) explains the distinction between mean balance and conservation on every outcome.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.imports
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Bridge.lean")
~~~
