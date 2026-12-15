# Can the three colour pairs stay intact through every free visit?

**No on this finite path.** Every interval of 6,314 visits includes
a stop with a nonzero chance of losing the fixed three-pair signal,
even for a stationary sweep mode. The general bound is extremely small.
On the tagged launches used for the [credit test](credit_sector.md)
the second visit alone loses the signal on at least **18.74%** of
accepted starts. Recording a sign at launch also changes the result on
the original unselected inputs.

[Rates](rank_meeting.json) · [Calculation](rank_meeting.py) · [Checks](test_rank_meeting.py)

## 2a · What to keep on the clock

Use the [457 named holders](front_gap.json) of Level 202, radius 7,904,
release `20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park companion 1557807087, faces and exterior as in the credit test.
Number the other holders 0…455. The simulated N and P trials start at
446…455 before A. Count all continuing records including waits. Use the
seven registered matchings, every electric write, and no intervening
action after release. Stop fresh copies at chosen counts.

Locate the six positives in path order. Call E the joint even answer on
pairs 12, 34, 56, using the [supplied sign comparison](collective.md).
These ranks follow current positions. The singlet restriction is the
one in the two launch lines. On separate copies one can ask whether a
visit serves a **cross pair** 23 or 45 by reading the positive locations.
It makes no difference to this event whether one stops immediately
before or after the visit.

## 1 · Why a meeting matters

Inside the six-positive singlet E is a single ray. Its swap means on
23 and 45 are both −1/2, with product mean 1/4, checked on the 90 colour
words. Transferring a positive past a different stock preserves positive
order. Only the turns on adjacent positives act on the ordered colours.
Each gives `(I+i Swap)/(1+i)`. An internal swap is even on E. Thus
the squared overlap of E with its image through one or both cross turns
is 5/8 or 25/64. On the crossing subspace the pre- and post-visit
success projectors have sum at most 1+√(5/8) times identity, by the
two-ray Gram matrix. Other simultaneous operations preserve the crossing
pattern and commute with these turns. Hence

    Pr(fail before) + Pr(fail after) ≥ (1−√(5/8)) Pr(cross).

This uses ordinary frequencies on separate unmonitored launches.
No joint value of the two signs in time has been assigned.

## A sharp loss after A and B

Prepare the [tagged idle answers](idle_gap.md) with prices 12 or 16 on
N, 30 on P. The denominators here are accepted starts. On all trials
multiply by the initial pass probability. The bound allows arbitrary
coherence on the 24 N or six P layouts with E.

On these ten places A serves links starting at 448,452 and B at
447,451,453. The first contact with the vacant extension is later.
If A serves a cross pair, that pair cannot meet again at B. Only the
other cross pair could contribute. At the final E test the internal
turns at B drop out, as those at A did on input. Resolve the positive
positions *between* A and B in the calculation alone. Each B orbit has
the same B cross pattern, so its positional unitary cancels in the
terminal probability. The A cross pattern is also fixed by these
intermediate positions. The loss is therefore 3/8 or 39/64 on every
alternative with at least one crossing.

With C positive, U upper and L lower, every A orbit of admitted
starts has one of the following fixed patterns. The last
column specifies a sufficient transfer.

| Side | Already cross at A | First four CCLC or CCUC | Last four CLCC | Transfer at A |
|---|---:|---:|---:|---|
| N | 14 | 6 CCLC | 4 | exchange LC at 448, else CL at 452 |
| P | 2 | 4 CCUC | 0 | exchange UC at 448 |

The counts are layouts, taking the first applicable column. The reversed
order of that link is absent from all admitted inputs in its orbit.
So no interference can cancel this transfer. Either outcome on the
other link preserves the resulting B meeting. The absolute electric
price difference d on the selected link is 8 on N or 1 on P in units
of 1/108. With g=π/4 and h=√(g²+(d/216)²), the minimum loss is

    (3/8)(g sin(h)/h)² = .187410536626 N or .187498601874 P.

On N the layout `.CCL CUC LCC` attains it. On P take `CCUC UCL CC.`
and undo only the A turn at 452 on that template before launch.
Both alternatives still have price 30. Then only the stated crossing
is possible. A control withholding this required transfer on these
witnesses keeps E with certainty. At A alone some starts also keep
E exactly under the registered law.

**Unselected launch control.** Use either [original pair](free_pair_gap.md)
directly. Compare the B2 pass rate to the rate with a single unread
binary E record at launch, retaining coherence within each answer.
Use no charge-layout or price selection. The free rate is higher by
**over .0969 N or .0982 P** on every mixture and superposition. Thus a
high terminal pass rate can draw on interference between initial pass
and fail alternatives. Keeping three separate bits could change the
comparison again. The receipt lists the two columns and normalized
sums with relative coefficients 1 and i. Allow 10⁻⁸ per rate including
rounding, costing at most 12 times this on the difference by
polarization, and the [launch allowance](free_pair_gap.md#numerical-scope)
of 10⁻⁵ in norm per arm. No experimental precision is claimed.

## 1 · No perfectly separated sector on the finite guide

Use either the six positive ranks or all nine occupied ranks. Fix a cut
j in the chosen list of k ranks. Write p(x) for the probability that
rank j occupies x, with maximum possible site b=455−k+j. In a window
let c bound the probability of a served contact between j and j+1 at
any visit. For any stop at least seven records from the window ends,

    p(x) ≤ c + 6 max p(x+1),

where the maximum ranges over stops within seven records. Indeed, take
the preceding or following service of link x with no intervening service
of the other link at x. Such a choice exists since each link serves
once per cycle. Use the nearer side of this service in time with no
intervening change at x. If the neighbour is another counted rank,
this is a contact. Otherwise the two orders are coupled with squared
transfer at least .49. For positives crossing a lower, upper or vacancy,
or an occupied rank moving into a vacancy, the absolute cut-price change
is at most 32 by the possible charge prefixes. The transfer formula
above and sin(h) ≥ h−h³/6 suffice. On these two-order blocks the amplitude
norm at x is bounded by the sum of the opposite-order norms before and
after, weighted by 1 and √.51 and divided by √.49. This follows by
solving the transfer row forward or backward. Squaring costs less than
6 times the larger opposite probability. This permits arbitrary phases
and spectator correlations.

If the central stop has probability p of finding that rank in the last
W possible places, iterate from p(b+1)=0 on a window extending 7W visits
each way. Then

    c ≥ p / Σᵢ₌₁…ᵂ (6ⁱ−1)/5.

For W=5 the denominator is 1865. For the full range W=457−k, p=1.
Thus neither occupied cut 3 or 6 can avoid all meetings (W=448).
For positive cut 4, W=451 and the sign inequality gives the headline.
The denominator has 351 digits. A cyclic stationary mode cannot hide
all failures, though this number is far below usable sampling precision.
Withholding two links to isolate the three pairs can preserve all
three signs forever. Moving the walls out removes the
uniform bound. Nothing here rules out a long-lived or spatially bound
body with changing partners. It gives no charge identification
throughout motion, intrinsic breakup price, mass ordering or absolute
rest energy. The [equal-charge persistence result](../row_04/SCOPE.md)
tests a different signal.

Run from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.rank_meeting"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_rank_meeting"
~~~
