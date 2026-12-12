# Does the release double for two copies?

**Yes for the field energy released when the lower changes places.** Two local readers give 1/24 for either move and 1/12 for both. Open two return paths and the quiet reader's response to the first move predicts why the joint reading falls short of twice the single reading. Every outcome has the same number of negative singles.

[Exact records](readings.json) · [Replay](measure.py) · [Independent projection](test_copies.py) · [Charging the rings](../README.md) · [Opening work distribution](../../light_balance/support/fringe/WORK.md)

## Make the same two comparisons on both layouts

Use footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address. The archive supplies enrolled contacts and the original 664–688 opening with zero transfer. All results below are predictions on prepared copies. The second opening, labels, boundary, field preparation and clock schedule are supplied.

| Ring | Double | Vacancy | Upper | Three colours in order |
|---|---:|---:|---:|---|
| Left | 664 | 688 | 667 | 691, 689, 666 |
| Right | 996 | 999 | 1016 | 1019, 1018, 997 |

1. Start with just the two [outer rings](../../light_balance/support/receipts.json) and the link 664–996. For the coupled control include all four faces of chart 3, adding 688–644–968–1016 and 667–665–998–999 with uppers on the four added sites. Keep each layout fixed across the four outcomes.
2. Prepare the zero-circulation gradient with these outward sums, zero magnetic mean and c5 fluctuations. Each double reads −3/2 thirds towards its vacancy. These are the only two active ordinary repairs. Each gives two equally likely positions of the lower. The upper takes the other position. A movement adds three thirds to the local reading. It reverses the sign without changing its square. There is no subsequent booking. Ordinary comparisons of the products are quiet.
3. Sort the four outcomes by the two movements. At 664 and 996 compare the mean towards the original vacancy against its starting value at release and after one through four more local records. Use separate trials per setting and c2 through c6 of the [specification](../../../../SPEC.md#declared-construction). These are exact conditional means. No claim about sample size or a sharp total on individual trials follows.

## Predict both moves from one move

| Quantity in field units | One connecting link | Two extra paths |
|---|---:|---:|
| Stationary work with neither move | 19/36 | 19/36 |
| With just one move | 35/72 | 373/819 |
| Mean radiation for one move | 1/24 | 79/1092 |
| Twice that mean | 1/12 | 79/546 |
| Correction from the other reader | 0 | −11/1092 |
| Joint prediction and direct mean | 1/12 | 7/52 |
| Stationary work after both moves | 4/9 | 46/117 |

Let z be the immediate changes, supported on the moving contacts only. Let P project orthogonally onto gradients. The starting gradient is orthogonal to every circulation. The stationary change is Pz. The rest carries mean work

    R = ||z − Pz||²/36 = z·(z − Pz)/36.

The c5 contribution is common. Each change of sign preserves the initial sum of squared readings, so R is also the loss of stationary work. For a left move alone, call the two measured stationary changes a and b. The single release is (3−a)/12. Reflection gives the right value. Symmetry of P gives the two-move prediction 2R−b/6 before using any joint record. The independent check projects the contact writes directly onto the circulating face columns.

With one connection the remote trace is zero and a is 5/2. With the extra paths the remote observer reports 0, 0, 1/27, 31/243 and 160/729. The stationary changes are 194/91 and 11/182. Form the weighted sum of the five differences with weights (10816, −23439, 20277, −9477, 2187)/364. For face boundary C, each eigenvalue x of CCᵀ starts with factors 1 and 1−x/9 and continues with recurrence coefficient 2−x/9. The sum is (1−x/6)(1−x/7)(x²−11x+26)/26, one on gradients and zero on all face modes of both layouts. Zero magnetic mean at release matters. Absolute errors below 0.00016 thirds on each difference keep the two inferred remote readings distinguishable. The first nonzero remote sample alone distinguishes the layouts with errors below 1/54.

## What was counted?

A ring holds one lower, two uppers and three colours after either outcome. Its enclosed charge is zero throughout. The change has opposite signs at adjacent sites. A booked exchange carrying the original double across the vacancy gives the identical electric change and free field trace with material service parked. One additional ordinary comparison opens that double while leaving the two singles alone.

Keeping the six colours and allowing the two lowers anywhere else gives four minima among 15 placements on the first layout. The coupled layout has two minima among 45 placements, at (667,1016) and (688,999). The next stationary work is 4/9, a gap of 2/39. This is below the 17/273 excess with one lower at the entrance and the other at its receiver. These are possible stationary preparations. Ordinary service alone does not minimize the work.

Even a unique empty ground would leave this comparison unchanged under adding a positive constant per conserved load to the energy. The ground stays at zero, while a single above vacancy changes price. [Conservation proof](../../coherent_reference/README.md) · [Phase comparison](../../coherent_reference/split/README.md) · [Recoil check](../../charge_echo/README.md). Assigning 511 keV to the release would make the first joint answer 1,022 keV for a relocation. It cannot calibrate the rest energy of one charged particle.

From RER with the adjacent Collider and [mounted archive](../../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.ring_reference.copies
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_copies"
~~~
