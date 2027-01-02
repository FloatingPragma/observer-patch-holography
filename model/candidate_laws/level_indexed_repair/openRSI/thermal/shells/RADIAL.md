# A radial response measured before any fit to gravity

**2a and 2b · OW-26 and OW-27.** On a bounded Level 202 patch we changed where a pulse was admitted and separately changed where it was read. Both changes give an inverse-square **shear of signed payments** in the unit contact chart. At the higher dose every annular mean came within 1% of the forecast coefficient. A separate direction reading pointed toward a single source in all 3,570 comparisons. **It pointed the wrong way with two sources.** A [linear reconstruction](HARMONIC.md) passes that control under an extra hypothesis.

[Single pulses](radial.json.gz) · [Two sources](two_wells.json.gz) · [Exact counts and tests](radial.py) · [Contact chart](contact_chart.py) · [Native runs](acquire_radial.py)

## Preparation and units

Use the ordinary [service](../../../SPEC.md#opening-and-service) with placement 0, seed 1477, one unit at every worker, and a fresh copy for each purchase. The patch has 3,226 homes. The working component of 1338 contains 6,426 registers. The centre is one of two registers farthest by contacts from collection. Use the local receipt clocks from the quiet cut through clearance. Match each payment at both ends by directed contact and ordinal. Each observer keeps six counts, issues and receipts with each neighbour. Intake order and traversal were reversed together as a control. The six counts agreed throughout.

For a local ruler give every reciprocal contact length one and take the three outgoing directions 120 degrees apart. Follow the six-sided faces from 1338. The chart checks every internal direction and distinct position through 19 contacts on 571 registers. Repeating around each displaced donor gives the same local construction. This is a chosen two-dimensional ruler based on observed contacts. Physical lengths and the dimension of a late observer's world need separate evidence.

Admit Q = 1,024 or 16,384 at 1338 or at one of its six second neighbours. The source can independently read Q as its excess of issues over receipts. All other stations balance. At u let $N_{uv}$ count issues to v and e be the unit vector from u to v. Read

$$
 F(u)=\frac{2}{3Q}\sum_v e\,(N_{uv}-N_{vu}).
$$

The factor inverts $\sum ee^\top=3I/2$. An alternative reader uses only receipt totals at u and v, replacing the net count by $(C_u-C_v)/3$ away from the donor. Indeed turns through all three doors give equal outgoing counts. Incomplete turns contribute less than one unit per directed count. The readers share the same records. In either case also test half the local vector plus half the mean at the three neighbours.

## Forecast from conservation

In a smooth comparison let H be total issues divided by three. At complete turns $3H_u-\sum H_v$ equals the grant at u. The first derivative cancels and the second gives $-3\Delta H/4$ in this chart. The area per site is $3\sqrt3/4$. A single normalized injection thus has continuum flux $\sqrt3$ for $-\nabla H/Q$. For a circular response this predicts

$$
 F(x)\simeq c\,x/r^2,\qquad
 \partial_{\rm source} F\simeq-\partial_{\rm receiver}F\simeq
 \frac{c}{r^2}(2nn^\top-I),\qquad
 c=\frac{\sqrt3}{2\pi},\quad n=x/r.
$$

These are comparison formulas. Finite doors, nearby collectors and irregular histories can spoil them. There is no fitted normalization. The placement, chart, two doses, two derivative tests, four annuli and 10% target were chosen before the radial comparison. A 1,024-unit pilot checked costs and book format. The receipt-only version was added during acquisition.

Use the six second-neighbour displacements t of length $\sqrt3$. Estimate a derivative by $\sum_t F(t)t^\top/9$ since $\sum tt^\top=9I$. First move the source and hold the receiver fixed. Then hold the source fixed and move the receiver, reversing the sign. Take half the difference of radial and tangential diagonal entries. The table gives the mean of this reading times $r^2/c$, with target one. It uses raw signed transfers at the higher dose.

| Radius in contact units | Receivers | Move source | Move receiver |
|---|---:|---:|---:|
| 4 to below 6 | 42 | 1.00031 | 1.00093 |
| 6 to below 8 | 81 | 1.00022 | 1.00095 |
| 8 to below 10 | 81 | 1.00146 | 0.99550 |
| 10 to below 11 | 51 | 0.99624 | 1.00865 |

Including the receipt and neighbour controls, the worst absolute deviation of an annular mean is below 0.010 at 16,384 and 0.021 at 1,024. The individual rings at radii 4, 6, 8 and 10 have 3, 6, 3 and 3 receivers. Their means deviate by up to 0.07. These are finite deterministic comparisons, with no claim of independent samples or convergence on the whole sphere.

## Find a source without aiming the detector

The shear has two axes. For a directed reading use $\sum_t t\,|QF(u+t)|/9$. This uses local magnitudes and relative directions. Only the scoring asks where the source was. It tests an increase of current magnitude toward the source. For either dose, each of seven donors and 255 placements gave a positive projection toward the donor. The reader certifies signs by integer bounds on square roots. With neighbour averaging the median relative length error against $Qc/r^2$ was 4.66% and 4.56% in increasing dose order. The worst errors were 58.89% and 53.54%.

**Actual releases.** On a separate continuation at each of the 15 exact-ring stations admit one extra unit after clearance. Match its first issue with the next recipient's intake. The contact radius decreased on 8 of 15 after the low central dose and 10 of 15 after the high one. It decreased on 6 of 15 on the blank. A single step follows the next door. It gives no calibrated acceleration from rest.

## The two-source control

After seeing the single-source results we reserved a new comparison. Admit 8,192 units each at 732 and 2124 at $(0,\pm3\sqrt3)$ in the chart centred at 1338. Test each alone, both together and both orders with an intervening clearance. The final totals and first release recipients agree for all three ways of combining the sources.

Along the positive x axis the target for the sum of two inward inverse-square readings has x component $-B$, where $B=2(8192)c x/(x^2+27)^{3/2}$. But the combined current magnitude in the smooth description grows as $x/(x^2+27)$ until $x=\sqrt{27}$. We forecast a reversal at the first two receivers. Here are the measured x components divided by B, using neighbour averaging.

| Receiver | x | Sum of separate readings | Read together |
|---|---:|---:|---:|
| 1122 | 3 | −1.016 | **+0.840** |
| 1037 | 4 | −0.993 | **+0.351** |
| 1136 | 6 | −1.022 | −0.247 |
| 1348 | 9 | −1.067 | −0.686 |
| 1465 | 10 | −1.082 | −0.771 |

Both reader choices, with or without averaging, give these signs. The magnitude gradient fails as an additive attraction. A separate release from 1122 went to 1231 or 1019 on the singles and to 1037 on both the blank and the joint purchase. Holding the opening hand fixed, equal signed counts force equal next directions by the issue count modulo three. The converse fails here.

## Audit

Run **python3 -IBS radial.py**. The archive stores the working contacts and initial hands, local counts and release endpoints with both posting offsets. At every station verify the outgoing rotation, the opposite receipts, and the balance. The last used doors of active payers form a forest toward collection. These checks suffice for the totals. A legal schedule cannot be the first to exceed a proposed total since it has no extra receipts yet. If clearance stopped short, the remaining rotation tails would balance at every site. No remaining payment could go to collection or a finished site. Their last doors would contain a cycle, contradicting the forest.

For fresh signed books use the simulator environment and run **python -B acquire_radial.py** and **python -B acquire_radial.py --pair**. Only the native replay checks ordering during service. No service step was used as elapsed time.
