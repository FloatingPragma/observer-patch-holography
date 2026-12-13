# What can a stationary placement cost?

On three hexagons the first stationary field gap is **1/12** if the negative lower can trade places only with two neutral uppers. The other gap is **2/21**. Moving the lower from H to A gives A an excess charge of −e and H a deficit of the same charge. Both ends contribute to this comparison. It leaves the single's rest energy above vacancy open.

[Predicted counts per preparation](readings.json) · [Collider replay](acquire.mjs) · [Calculation](measure.py) · [Independent checks](test_medium.py) · [Aperture](../receipts.json)

## Which copies qualify?

Use Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to the addresses below. The archive supplies contacts, service order, loads and signed readings. All field preparations, pulse sequences and counting rates below are calculated on fresh copies.

A (664) starts double. Both H (688) and B (667) start vacant. At A the strict contact with H has rank 4, before the quiet contact with B at rank 5. The shot recorded zero transfer and the lower stayed at A. On replicas the Collider gives amplitude +½ for transfer to H and −½ for retention at A for each of two distinct coin records. Serving B first as a control leaves H vacant in every term. After either split all fifteen ordinary comparisons are quiet.

Supply the stationary gradient for the initial charges, zero magnetic mean and [c5 fluctuations](../../../../../SPEC.md#declared-construction). Select a lower at H **and** a nondestructive zero-occupation reading on all three radiation modes. The joint chance is 0.48518404. Lower at A with zero occupation gives 0.5. The remaining 0.01481596 has radiation. This ideal projection is supplied. No joint sharp electric and magnetic reading is assumed.

## How to resolve the two lines

Fix the lower at 999, six colours and all vacancies. Among the three occupied weak sites H, A and 968, the stationary costs in that order are 271/1008, 355/1008 and 367/1008. They follow from outward sums equal to the measured charges in thirds, zero loop sums and work ‖E‖²/36. Cold means the least of these costs and the radiative vacuum.

Offer [two balanced coherent exchanges](../../../dressed_charge/ECHO.md#a-charge-reading-that-cancels-a-static-bias) with the field step parked during each booking. To exchange H and 968, use H–644, 644–968, H–644. The three writes +4, +3 and −1 restore the colour at 644. H and the receiver count the same interval of n continuing records under c3 and c6. Set the late forward phase to 1 or −i and the reverse to its conjugate. Count receiver arrivals with zero final occupation per accepted launch, retaining all failures.

For a sharp write let r be its remainder after subtracting the change of stationary gradient. Its squared projections onto stiffness 4 and 7 are (0, 18/7) toward A and (3, 24/7) toward 968. The second entry sums both degenerate directions. The [vacuum overlap](../../../dressed_charge/ECHO.md#from-return-counts-to-one-crossing) squared is
$$
p_0=\exp\left(-\sum_{k=4,7}\frac{\|r_k\|^2}{36\sqrt{k-k^2/36}}\right).
$$
The transfer at formation reverses the H–A write and gives the same overlap. For gap Δ the declared c4 electric factors give relative phase $z=\exp(-inΔ/3)$ in the vacuum channel, with no additional sector phase. The two arrival probabilities are $X=p_0|z+1|^2/4$ and $Y=p_0|z-i|^2/4$. Copying which opportunity succeeded and keeping **both** records gives $R=p_0/2$ for either setting.

| Receiver | X at 0 | X at 1 | Y at 1 | R | X at 99 | X at 113 |
|---|---:|---:|---:|---:|---:|---:|
| A | 0.97036808 | 0.97018091 | 0.49865964 | 0.48518404 | 0.03672728 | 0.00000177 |
| 968 | 0.91915492 | 0.91892336 | 0.47416477 | 0.45957746 | 0.00000037 | 0.04489829 |

At one record $3\operatorname{atan2}(Y-R,X-R)$ recovers Δ modulo 6π. The stationary costs select the small branch. Absolute errors of at most 0.0001 per rate give gap errors at most $3\arcsin(2\sqrt2\,10^{-4}/R)<1/168$, separating the lines. The long waits illustrate calculated minima selected after inspecting the frequencies. No finite sample was collected.

At zero delay, selecting H alone gives A a joint rate X of 1 because the returning write cancels the split. Ignoring only the final light also gives 1. At one record those controls separate at 0.98840037 and 0.99352779. The tests check both by exponentiating the three oscillator translations in a truncated number basis.

Long waits amplify rounding in a product of link phases. The rate calculation forms the exact difference of the two stationary prices before exponentiation. It uses 45 decimal digits for the phases and oscillator overlaps and rounds the joint probabilities to 14 places.

Opening the vacancies to exchange inserts 689 at 49/144 between H and A. Adding the complete hexagon across H–691 with new sites vacant and keeping the original three choices puts 968 below A. The ordering depends on the medium and aperture. No free propagation, intrinsic single price or electron identification follows.

From RER with the [mounted release](../../../../../RUNS.md#local-data-and-collider) and adjacent Collider, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.medium
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -m pytest -q -W error -p no:cacheprovider --pyargs "$m.test_medium"
~~~

Only the first command needs the archive.
