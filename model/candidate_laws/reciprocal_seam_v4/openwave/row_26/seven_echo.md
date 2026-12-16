# Can A time the two candidate ranges?

**A confirms a return after five writes on either link.** The rates
differ by a factor of about four. The timing resolves neither proposed
range if the measurements give only arrival bins.

[Seven-holder extract and predictions](seven_echo.json) ·
[Replay](seven_echo.py) · [Controls](test_seven_echo.py)

## 2a · Which clock starts when?

Use Level 202 r3000, seed 2026120202, release
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The extract retains the enrolled links of XABCDEY in path order,
their priorities 32,42,40,43,44,46, two panels' four signed pilot
bins in millionths and their simulated first-return counts. The
archive supplies the neighbourhood. These follow-ups supply the
isolated path, preparations, aligned continuing records including
waits, sufficient horizon and terminal instruments.

The [priority rule](../../SPEC.md#which-clock-and-which-order)
gives XA with BC, AB with CD, DE, EY. Put one colour 1 at X and
vacancies elsewhere, initial path fluxes zero. Both A and B have
support already at the first complete return. The predicted rates
are .250000 and .249996. Both panels' frequencies from 2²⁵ simulated
trials each agree within .00044. Switching to a face readout at that
stop gives no separate date of arrival.

**New marked comparisons.** On fresh releases start at A with the
same exterior, so the XA writing is −1 in thirds and the others
zero. Keep all electric writes and the faces parked. A (1597177764)
compares its local count with X (1597177767) or B (1597177784)
afterwards. Use one terminal home stop per copy.

* For X, A is ready at release. X asks for the colour at write 1.
* For B, A first verifies it still has the colour at write 1.
  That is the readiness mark. B asks at write 2.

Count only joint hits, dividing by **all** original attempts.
Without a far hit, presence at home can already occur at write 2.
With a far hit, A first sees it again at write 5 or 6 respectively.

On either link the electric difference has magnitude 1/108.
For g=π/4, w²=g²+(1/216)² the hop rate is p=(g sin(w)/w)²=.49999627.
The far hit fixes the only colour there. Each edge next acts four
writes later. X has no further neighbour. At B the colour must stay
on BC before returning. Thus the joint first home rates are p² via
X (.24999627) and p²(1−p)² via B (.06250000), including A's initial
stay. Conditional on that stay the B rate is .12499907. With 4096
independent copies per arm, the probability either joint rate misses
by more than .04 is at most 4 exp(−2·4096·.04²) < .000009.
That accuracy separates the rates without improving the timing.

## 2b · What would decide the range?

For each panel multiply the four signed pilots by 18 and round to
the calibrated integer grid. Difference successive placements.
Weight each squared channel by the reciprocal maximum absolute step
on AB, BC, DE. For XA/AB the norm projected onto these three steps
gives √(8/15)=.73030. The full norm gives √(2/3)=.81650. Both
panels agree. An independent ratio error below .043 separates them.

Treating the five readiness-to-home counts as exact propagation
durations at a common speed gives **1**, excluding both rulers on
that convention. Measuring between the two shared contact stamps
gives four writes, all of which disappear if one deducts the entire
interval between the far arrival and the next return contact. See
the [endpoint convention check](priority_echo.md).

**Finite timing control.** Suppose instead only the arrival bins are
known. Even grant a common speed, exact launch at zero and a known
remote wait of four writes. Take the one-way AB time as .45 writes
and AX time as .45 times either candidate ratio. For each leg time d
the far arrival d, departure 4+d and home arrival 4+2d fall in bins
1,5,5 in all cases, using the next integer stamp. This is a supplied
interpretation of the stamps. No continuous sub-write motion follows
from the calculation. In this example correcting both round trips
to within .02 writes each would suffice. The ratio error is at most
.02(1+.817)/(.9−.02) < .043. A physical common-speed signal and
that independent calibration remain open.

Run `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.seven_echo`
from the repository root. The extract is sufficient. Passing the original
`strand_seven.json` as an optional argument checks its digest and
repeats the extraction.
