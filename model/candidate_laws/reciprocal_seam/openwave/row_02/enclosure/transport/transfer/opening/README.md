# Does the two-contact transfer stay quiet when another face opens?

**Opening any one of the six neighbouring faces prevents an exact stationary finish.** The same obstruction holds for all 63 nonempty subsets on this apparatus. It covers arbitrarily many finite waits and integer transfers with the same final charges. The original one-face comparison still finishes quietly.

[Calculated readings](readings.json) · [Archive replay](measure.py) · [Independent checks](test_opening.py) · [One-face experiment](../README.md)

## Compare the next two magnetic records

Use the [twelve contacts](../../README.md) of the Level 202 circuit, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Prefix each short address with 155377. Move the lower from 7120 through 7123 to 7122, keeping the three positive suppliers on leaves 0, 2 and 4. All other sites start vacant. Repeat with uppers instead. On each closed aperture supply its own stationary gradient and zero magnetic mean. The archive supplies contacts and enrollment. The preparations and bookings are new calculations.

Take the same three forward, four backward and three forward exchanges with one free record between blocks. Then include the hexagon across 7120–7123 and repeat. Read the original face in ring order and the neighbour in order 6928, 6931, 6930, 7121, 7123, 7120.

| Aperture | Magnetic means at release | One count later | Remaining quadratic field work |
|---|---|---|---:|
| One face | 0 | 0 | 0 |
| Two faces | (1/9, 0) | (4/27, 1/81) | 1/1890 |

Both arrival records give −3 thirds at 7122. Measuring only the new face at release would miss the oscillation. An absolute error below 1/18 on the original face separates the two release means. The last column uses the [conserved quadratic](../../../../../../SPEC.md#electric-seams) of the deviation from the final stationary field, above the common ground. It gives neither an emitted quantum count nor a lower bound on the residual of other programmes.

## Why extra waits cannot restore exact cancellation

Let C contain the oriented face boundaries. Let D take outward sums. The two direct +3 writes give w, with Dw equal to the required change in charges. Every listed connected aperture has as many independent face columns as independent cycles. The only stationary electric change with these outward sums is

    g = w − C (CᵀC)⁻¹ Cᵀw.

Indeed D annihilates every face column and stationarity requires Cᵀg = 0. For the two hexagons, Cᵀw = (6,−3). The Gram matrix has diagonal 6 and off-diagonal −1. The subtracted coefficients are (33,−12)/35. A link belonging only to the second face therefore needs a change with denominator 35.

Start the changes in both fields at zero. Each sharp transfer adds integer thirds. Each free record changes B by −A⁻¹CᵀE/3 and then E by CB/3 using the new B, with A the diagonal of face areas. The initial stationary field drops out. Thus the only possible denominator primes are 3 and those dividing the denominators of the inverse areas. No number of finite operations can produce the required factor 5 or 7 on the two hexagons.

For the other apertures, bit k of the mask opens the neighbour across ring edge k. The abstention at 1553777042–1553777054 joins two hexagons, giving the neighbour at bit 3 ten boundary links and twelve corners, hence area two. The other five have area one. Each receipt row gives mask, common denominator of g and denominator left after removing the allowed primes. Single additions give 35, 35, 35, 59, 35, 35. All six together give **144631**. An independent grounded potential solve checks every mask.

The denominator test is necessary. Passing it alone gives no schedule. Other boundaries, changed supplier charges or drives outside the integer menu need separate tests. The result concerns exact displacement of a sharp history from a stationary start. It does not exclude approximate returns, cancellation in a mixture's mean, or a distinct coherent measurement. Resolving the residual refines the field bill. Adding a common price to the same lower at both ends still leaves the relocation cost unchanged.

From RER with the adjacent Collider and [mounted archive](../../../../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.opening
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_opening"
~~~
