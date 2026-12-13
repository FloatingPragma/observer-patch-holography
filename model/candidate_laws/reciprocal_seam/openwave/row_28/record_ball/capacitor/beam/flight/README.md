# Does changing the pulse change the arrival time?

On [the 38077 preparation](../README.md), **every nonzero combination of the two closed turns reaches observer 1360103636 on its second comparison**. A reply reaches the sender on its fourth, or fifth if the listener waits one comparison. Each turn restores every stock. The electric differences travel freely between bookings. These are exact first readings for that apparatus. The [four-station check](#can-these-delays-be-static-light-distances) below shows why equating a first response with a continuous light time needs a separate test.

[Archived rows](rows.json) · [Addresses, signed readings and local hands](record.json) · [Chart](cavity.py) · [Experiment](read.py) · [Tests](test_read.py)

## What each observer measures

All short names below omit the common prefix 136010. Prepare the same [second charged cut](../../cuts/README.md) on every copy. Observer **3643** books signed counts u and v of the two [launch turns](../read.py). A negative count reverses a word. During bookings the field is parked. At release and each subsequent free comparison, take the difference from an otherwise identical blank. Use outward electric readings in ascending peer order on all three contacts. Every listener below reads zero difference at release.

Write X = (v − 2u)/9 and Y = v/3. With the calibrated c2, c3 and c6 rules the exact comparisons are

| Observer | Count | Three outward differences |
| --- | ---: | --- |
| 3669 | 1 | (0, X, −X) |
| 3644 | 1 | (Y, −Y, 0) |
| 3510 | 1 | (3X/13, −Y/4, Y/4 − 3X/13) |
| 3636 | 1 | (0, 0, 0) |
| 3636 | 2 | (Y/9 − X/18, 2X/9, −X/6 − Y/9) |

The two unit launches determine every integer combination by linearity. The second component at 3636 recovers X and the first then recovers Y. A nonzero pair changes at least one component by at least 2/81. With (1,2), **3669** sees no change in transit. With (1,0), **3644** sees none. Both cannot be silent together. The original **3510** sees either pulse. This is a choice of which observer sees the signal at that count. It gives no general invisibility or transverse polarization theorem.

For a control choose (−3,3), so X = Y = 1. After the first comparison apply a closed reverse turn on local face 2 or 3. Neither writes a contact of 3636. They remove respectively X and Y from the second reading there. Applying both cancels all three readings, and reversing both signs doubles all three. This control tests the first arrival. Later field differences can survive.

On a resolved change at 3636, book a closed reply on local face 12 or 13. Compare against the same launch with reply withheld. The three readings at **3643** remain unchanged through count three. At four the two possible differences are (4, −5, 1)/243 and (0, −3, 3)/243. They are independent. A one-comparison wait translates the first difference to five. The reply can therefore identify either of two tags without an earlier change on a home contact. A threshold of 1/486 on the largest absolute matched difference separates these replies from silence. The sharp trigger and parked turnaround are supplied. This is a response of paired means, with no single-shot noise estimate.

## Can these delays be static light distances?

Use a separate pulse at each of four disjoint contacts on the same preparation. A full exchange, one free comparison and the inverse exchange restore the stocks. The electric differences left by the inverse are included. This test allows temporary charge movement. It does not rely on the two closed launches having a bearing. The contact choice was retrospective.

| Index | Host | Ascending contact | Launch shift | Prompt returns to 0, 1, 2, 3 |
| ---: | ---: | --- | ---: | --- |
| 0 | 3643 | 3641–3643 | −4 | —, 2, 2, 4 |
| 1 | 4236 | 4230–4236 | −4 | 2, —, 2, 2 |
| 2 | 3514 | 3514–3515 | −4 | 2, 2, —, 2 |
| 3 | 3518 | 3513–3518 | +4 | 4, 2, 2, — |

For each ordered pair, the receiver uses its selected contact and replies immediately on the first absolute matched change above 11/1053. Repeat with that reply withheld or delayed by one comparison. Signed samples in the receipt use the ascending contact orientation. The weakest first change is 22/1053. The long link shows no change on any receiving contact at count one. The six first gains after division by launch shift, in order 01, 02, 03, 12, 13, 23, are 1/117, 1/117, −11/2106, −1/117, 1/36, −1/9. The reverse links give the same gains. Every live-minus-withheld trace is the independently propagated reverse pulse translated to its trigger. This follows from disjoint stocks and linear field evolution. All delayed traces shift by exactly one.

Suppose the half-returns are unobstructed optical distances up to a separate positive constant gain at each home. Let D be distance 03, L distance 12, and x the longest of the other four sides. In flat space or the hyperbolic optical space of a static de Sitter patch,

    D² + L² ≤ 4x².

Indeed, take the midpoint M of 03. In hyperbolic radius R the cosine rule at M, averaged over the opposite directions to 0 and 3, gives cosh(d(M,i)/R) cosh(D/(2R)) ≤ cosh(x/R) for i = 1,2. The product cosh(p) cosh(q) is at least cosh(√(p²+q²)) by averaging the even powers of p+q and p−q. Thus each d(M,i)² ≤ x² − D²/4. Apply the triangle inequality to 12. The flat proof uses the Euclidean midpoint identity. See the [related complete-sphere test](../../../../clock_invariant/README.md).

One endpoint of the longest side also measures D and the other measures L. Their own ratios give D = 2x and L = x, **5x² > 4x²** for every gain. Even additive errors up to δ = 0.07 local comparisons on each half-return give D/x ≥ (2−δ)/(1+δ) and L/x ≥ (1−δ)/(1+δ), still inconsistent.

**Coarse sampling can hide the difference.** A positive control uses four static stations along perpendicular optical axes in radius 10. Put 0 and 3 at opposite distances 0.8 from the origin, and 1 and 2 at opposite distances 0.4 on the other axis. The side is 10 acosh(cosh(0.08) cosh(0.04)). Convert full echoes to local times with lapse 1/cosh(r/10) at optical radius r. Rounding each full return up to the next count reproduces the table. The contradiction applies to exact first-count distances. It gives no exclusion of a continuous metric observed at finite resolution, of a matter-filled or moving chart, or of the cosmological constant. The preparation has a charged cut. Neither vacuum transport nor an expansion history follows from it.

## How the clocks and propagation were checked

For each reporting home, use paired copies with opposite, charge-restoring hand turns before launch. The same pulse and any reply are booked on both. Since the field differences add, the half-sum reads the signal and the half-difference isolates the calibrated hand. Use paired means for the relay and a fresh pair for each home. The [receipt](record.json) gives each hand word, outward contact, calibration values and minimum separation. It distinguishes every relevant count with hand error up to 1/1000, through five at 3643 and 3518 and through three at the others. The marks label the declared free comparisons on each local record. They supply no duration in seconds, no synchronization between stations, and no bound on the error of identifying a continuous arrival with a mark.

The [reader](read.py) uses the [two-variable free update](../../../../light_area/collective/pilot.py). For zero initial magnetic difference and launch z, let K = −C diag(2/(3n)) Cᵀ, with signed incidence C and corner counts n. The first two electric differences are (I+K)z and (I+3K+K²)z. Both sides of every launch and receiving contact are included. Thus no exterior face contributes to those matrix elements. The later local hand values are polynomials of degree at most the count t in K. Symmetry lets the reader check full coverage for ⌊t/2⌋ multiplications from the hand and ⌈t/2⌉ from the tap. The calculation requires neither a reflecting boundary nor a completed exterior.

The 191 addressed rows come from release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The chart reconstructs 40 local faces, joining across declined contacts and checking reverse slots, signs and masks. Face numbers in this folder are local. The source labels, opening rows and contact geometry are archived. All launches, clocks, relays and controls are simulated follow-ups.

Run from RER. Add `--full` to recheck the mounted material and manifest.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.beam.flight.read
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/beam/flight
~~~
