# One local return reads a charge transfer through the open neighbourhood

**Observer 1553752664 alone can read the predicted one-radian phase after 27 free counts.** The comparison works even when the sender is vacant on the delivered branch. Half exchanges and local charge signs replace the coherent timing switch for the [whole transfer](../quiet/README.md). Three independent probes determine the electric phase contribution at the sender. The comparison would also detect a change in the charge's own rate at one station. The registered free counts give no independent elapsed-time difference for that inference.

[All eight comparisons](readings.json) · [Pulse sequence](measure.py) · [Calibration](pilot.py) · [Independent replay](test_relay.py) · [Charge sum and conditional inverse](Relay.lean)

## Preparation and apparatus

Use the 224 authenticated sharp records of [footprint 79044661257994](../../../../catalogue_balance/TERMINAL.md), release `20261203-electric-seams-v1`, run `level202-r7904`, blocks 1485 and 1486, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each short address. Only the initial contacts, loads and sharp readings come from the archive. These are calculations on copies with the balanced Gauss reference and the c2–c6 conventions. The sharp preparation and the archived terminal weak-sign comparison are separate.

Use the four [preparations](../quiet/README.md#prepare-the-measured-source). In the upper version a neutral upper returns to 664 on delivery. For the vacancy version first exchange the upper at 645 with the vacancy at 667 along 667, 664, 688, 644, 647, 645. Retrace all but the last exchange. This restores every intermediate tag and writes zero on every link because the endpoints have equal charge. No adjacent double and vacancy can split at either resting placement. After routing, require every participant to keep its stock through the wait.

Only neighbouring pairs need to act. Supply the following tools on fresh copies.

* X exchanges two stocks including the electric write. S = (I−iX)/√2 is the [coherent half exchange](../../../../../row_28/record_ball/capacitor/tick/README.md). S† reverses it.
* Z gives sign −1 to a charge of −3 thirds at the first end of a specified ordered pair. It gives +1 otherwise. Use the same charge flag for the final quarter phase. Each sign must be applied and its control cleared coherently. The [ordinary booking](../../../../../../SPEC.md#material-repair-and-booked-measurements) supplies neither these coherent settings nor this itinerary.
* Park propagation within the routing pulses. Compare matched continuing records during the wait. Keep the signed links and all order information coherent. Measure the route itself on separate copies only.

## A split at one contact

Number the links 0 through 8 in this order.

    645–690  664–667  664–688  664–996  666–667
    688–691  689–691  689–700  690–691

Apply the following from left to right.

    0 8 5 2* 4 1 2* 5 8 0 2* 1 4 3 2* 2 5 7 6* 5 2 3 6* 7

A plain index means X. The first star means S. Each later star means Z, S†, Z, S. On a pair with one negative charge, Z anticommutes with X because X exchanges the orders. The four pulses give S² = −iX. On a pair with no negative charge they give identity. This argument includes the shift on the link and does not require identifying which of the three colour labels a positive stock carries.

The first split is on 664–688. On the idle branch every later star sees no negative charge. On the moving branch each sees exactly one. Both histories restore the three intermediate stocks. One keeps the original seven tags, the other shifts the tags one place to the left in this list.

    664, 645, 666, 688, 996, 700, 691

That is the permutation of the 16 full exchanges. The nine links form a tree, so the final change of outward sums fixes every signed write on it. The calculation also tracks all writes pulse by pulse. There are 18 full and 11 half exchanges plus ten local signs on the way out. No relative phase is attributed to a booking count.

## Wait and undo

The difference g in electric readings is a gradient and the change in magnetic readings is zero. Every one of the 100 incident face columns annihilates g. The two branches therefore keep identical transverse evolution including any common incident wave. The [stationary work identity](../quiet/Quiet.lean) gives the phase z = exp(−in ΔW/3) on the moving branch after n counts. This uses the specified c4 phase with no additional sector or support action. The return cancels the displacement. At 691 set the phase of its negative charge to 1 or −i, then undo the entire routing with the exact adjoint. Count negative returns at 664, including every failed return in the denominator. The return probabilities give (1+Re z)/2 and (1+Im z)/2.

| Setting | Field work ΔW | In-phase return at 27 | Quarter-phase return at 27 |
|---|---:|---:|---:|
| 00 | 0 | 1 | 0.5 |
| 10 | −1/18 | 0.938791 | 0.739713 |
| 01 | −1/18 | 0.938791 | 0.739713 |
| 11 | −1/9 | 0.770151 | 0.920735 |

The two references give the same table. The first three entries predict the fourth through z₁₁ = z₁₀ z₀₁ / z₀₀. This is a consistency check on the field action using a new local apparatus. The work values were known in advance. An unread copy of the route at 691 changes every pair to (½,½). A supplied extra price of 1/12 for a lower **at 691 alone** changes the last angle from 1 to 1/4. A common price of the lower at both ends cancels.

## Is a change of phase a change in elapsed time?

Use the three contacts from 664 to 667, 688 and 996. Each outward change on delivery is +1. At every count the original readings sum to −3. Thus the change of the three squared readings is 2(−3)+3 = −3 for any incident field. Counting the three whole links gives −1/12 of field work at this station. A different allocation of energy across the boundary needs its own calibration.

On separate copies of 00 use the [opposite circulation method](../../../../../row_27/catalogue_link/geometry/transfer/gain/NOTE.md). The pilot exchanges a colour and a neutral neighbour and returns them by the long way, restoring all tags. Use one orientation, then the other on fresh copies. At each calibrated link split the local exchange against idle for one count. Its positive write q is 3, 3 or 4. If the two complex returns for opposite pilots are z₊, z₋, the phase of z₊/z₋ is −4qγ, where the electric phase on the link is −γE². This cancels any phase common to the two pilot signs, including a receiver-specific material rate. Use the principal branch and require nonzero visibility. The stored numerical probabilities use the 61-face Gaussian covariance with the three means at −1, a calibration example. The ratio holds on a common displaced background without that covariance. The registered variance bound 9√18 gives visibility above 0.89 here. At probability error e per quadrature, each recovered gain has error at most arcsin(2√2 e/0.89)/(2q) on this branch.

All three independent estimates give 1/108 to within 10⁻⁹. Halving the three electric coefficients alone on control copies gives 1/216. This is a deliberate change of the instrument. The three-spoke part of g is itself a gradient. The changed factors therefore give a relative phase change of −1/72 per count, exactly −3/8 after 27. There is no additional difference in the propagated field. On 00 the predicted return pair becomes (0.965254, 0.316864). Leaving any one of the three coefficients uncalibrated could make the correction depend on the incident field.

Let δ be a separately measured change in matter proper time at 664 in the same action units. Suppose all other exposures are fixed, the lower obeys the [proper-time action](../../../../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366), and all interaction and support effects are removed. After subtracting the electrical angle, the change in relative phase is then

    vacancy version       δ ℓ
    upper version         δ (ℓ − u).

Here ℓ and u are local prices above vacancy. The positive sign arises because the lower occupies 664 in the idle branch. A measured nonzero δ would give ℓ directly on the vacancy version, with angular error divided by |δ| and any uncertainty in δ propagated separately. For the planted example δ = −9/2 and ℓ = 1/12, u = 0, both angles move a further −3/8. This changes the 00 returns to (0.865844, 0.159181). In the receipt `half_gain` changes the electric factor alone, `half_plus_clock` adds that planted material action, and `selective` changes only the receiving price at the original electric gain. Those last two cases agree on the final detector. The independent electric pilots distinguish them.

These controls establish sensitivity. The registered exposure gives 27 counts on each branch. The electric probes determine the product of a coefficient and duration. They do not establish a change of proper time for a resting stock. Neither the charge's absolute price nor a 511 keV scale follows.

From RER, omit the Collider argument for the deposited inputs.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.relay
d=model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer/relay
python3 -B -W error -m "$m.measure" --collider ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Relay.lean")
~~~
