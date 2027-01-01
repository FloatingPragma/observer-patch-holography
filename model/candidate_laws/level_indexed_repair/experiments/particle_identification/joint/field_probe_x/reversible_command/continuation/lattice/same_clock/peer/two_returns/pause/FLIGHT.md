# Can a finer clock hide one flight per grant?

**2a and 2b · Level-indexed repair v0.1.** Yes. On the [same
34 releases](GRID.md) two clocks fit every payment at an identical
duration within each account. Both let a grant advance P's answers
by exactly one flight. Both have the smallest possible grid for
these tests. One assigns **three times** the flight duration of
the other in units of the contact period. Even the least energy
of a sharp predictor agrees between them. With free phases, [every
open interval of flights](#exactly-which-flights-survive-without-a-grid-restriction)
inside the travel bounds remains possible. The final law remains open.

## What changes in the comparison

Use the [two placements](../CLOCK.md) and their free and repeated
grant records. Keep the six query dates at P per contact, including
the answer for an absent receipt. Require every matched delivery
through settlement to take exactly d, including away from P and H.
Impose strictly positive local steps. Fix the six phases at P and H
through contact 192, with the same period T and phases across
releases and placements. The origins differ as required by their
direct payments. No other reader has to follow these phases.
The grant schedule is supplied. No duration is imposed on the act
of granting and no additional leaf dates are prescribed.

On an N-position grid write the phases as \(0,u,v,r,s,t\) in
units of \(T/N\). The [two direct trips](../CLOCK.md#what-the-books-require)
and the [five-payment comparison](../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/EQUAL.md)
give necessary conditions

\[
 a=2Nd/T=2s-u-N>0,\quad b=v-u=t-s>u,\quad r-v>a .
\]

Here \(b>u\) uses equal delivery on the five links. The last
inequality uses the positive turnaround at S. They imply
\(0<d<T/2\) since \(s<N\). The smallest grid for those travel
conditions alone has ten positions. On all 34 releases the
ten-position proposal fits, but its queries have the same lag
test as the [three smaller grids](GRID.md). One flight per grant
would be half a position and fails that test.

Now require one response for P on each placement. For a query in
contact j at position p after k grants, the proposed elapsed time
relative to the common start of the test is

\[
 jT + pT/N + kd,\quad 0\le k\le16.
\]

Give no other information to the response. It must return the
correct code or absence with certainty. We use contacts 57 to 192
as in the [lag comparison](GRID.md). This is a question about
predicting P. We do not require a grant to translate H or the
entire set of payment histories.

## Why the first possible grid has 59 positions

All **102 residues** \(2p+ka\bmod 2N\) must be different.
Suppose two coincide. The corresponding positions align after
shifting by a whole number of contacts, at most eight in absolute
value since \(16d<8T\). The measured window allows comparison of
at least eight consecutive contacts at that shift.

* Different positions have different codes whenever present.
  Each occurs at least once in every eight contacts. Absence
  also differs from a present code. Thus two different positions
  cannot coincide.
* At the same position, the offset between two distinct grant
  counts would be a nonzero whole number of contacts smaller
  than eight. It would align **all** six positions. The slow
  branch has least period eight for every grant count and the
  same phase across counts. This too gives incompatible answers.

Conversely, distinct residues let a periodic reader give every
requested answer. Each residue identifies one position and grant
count. The quotient modulo eight contacts then fixes the answer.

The nine even k alone require 54 distinct even residues. Hence
\(N\ge54\). The [checker](flight.py) enumerates 54 through 59.
Choose u, then s with \(2s>N+u\), then \(u<b<N-s\). Put
\(v=u+b,\ t=s+b\) and try each \(v+a<r<s\).
Reject a collision, including any return to the same position
in one through sixteen grants. Exactly two settings survive.

| N | Positions in one contact | a | Flight / T | Second issue interval / first |
| ---: | --- | ---: | ---: | ---: |
| 59 | 0, 2, 27, 31, 32, 57 | 3 | 3/118 | 25/2 |
| 59 | 0, 6, 22, 34, 37, 53 | 9 | 9/118 | 8/3 |

For each row the [equal delivery algorithm](../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/equal_flights.py) assigns
the receipt date exactly d after the issue and verifies all
664,975 internal payments, the fixed dates and every local
inequality. This proves sufficiency on these records. The ratios
in the last column suggest an independent comparison at H.
The received order by itself does not give that interval ratio.

## Same minimum energy

Assume the [closed sharp predictor](LEVELS.md#an-exact-price-in-distinct-energies)
with the shifted queries above. Use units of \(T/118\). Over
eight contacts the 816 queried residues among 944 positions
give consistent answers. The checker uses pairs within four
recorded periods to find two different answers separated by
each integer lag 1 through 943. No query at an unused position
enters that check. Thus the relative overlaps at all those
lags vanish. The first 944 powers of the one-step phase are
orthogonal in the energy distribution. At least 944 distinct
energies must be occupied, and the [uniform moment bound](../../../../../../../../../../collective_current/phase_transport/paired_clock/return_phase/ENERGY.md)
gives \(ET/h\ge943/16\).

For either clock take the equal coherent superposition of 944
levels with spacing \(h/(8T)\) starting at the ground. Each
\(T/118\) advances one orthogonal Fourier position. Use the
observed code at each queried position and any answer at the
rest. This gives equality in both bounds. The measurement may
differ between the two proposals. E prices a predictor of the
operations and omissions at P. It does not weigh a particle.

These are finite fits. For instance, if P still issues all three
codes in successive contacts after an eighteenth grant, both
fits fail. At the first placement or the second, issue 0 after
18 grants coincides with free issue 2 in the same contact on the
first grid and in the next contact on the second. This follows
from \(18\cdot3=54\) and \(18\cdot9=118+44\).
No such extra trial enters the 34 records here.

## Exactly which flights survive without a grid restriction?

Allow real phases. For the stated records and timing requirements,
**every ratio \(0<d/T<1/2\) works except the 39 fractions with
reduced denominator at most 16**. This remains true if the response
must come from a finite sharp quantum predictor with no prescribed
energy bound. The predictor may be chosen separately for each
proposed flight. Thus the records exclude particular values yet
leave every open subinterval possible.

**Necessity.** Normalize T to one and write \(D=d/T\).
If \(D=a'/b'\) in lowest terms with \(b'\le16\), compare k = 0
and \(k=b'\). The offset is a positive whole number of contacts
less than eight. All six positions would coincide across that
shift. This contradicts the slow branch as above. Counting the
coprime numerators \(0<a'<b'/2\) for each denominator from 3 to
16 gives 39.

**Room to vary the phases.** The checker verifies two limiting
assignments on every release. At D = 0 use phases
\((0,0,0,1/2,1/2,1/2)\). At D = 1/2 use \((0,0,0,1,1,1)\).
Local dates may tie at these endpoints. Interpolate the complete
date lists between the ten-position solution and the limit on
the desired side. All delivery equalities are affine. All local
gaps and phase gaps are strictly positive in the interior since
the ten-position solution contributes positive weight.

Hold D fixed. The phases now have the form

\[
 0,\ u,\ u+b,\ r,\ (1+u)/2+D,\ (1+u)/2+D+b .
\]

Small changes of \(u,b,r\) are feasible together. Indeed P keeps
origin zero and H takes origin \(u+D-s\) or \(u+b+D-s\)
as appropriate. For each of the 13,056 payments with **both**
dates prescribed, the checker verifies that the issue and
receipt change equally in each of the three variables. For a
payment with only one prescribed date, translate its other end by
the same amount. Each operation belongs to at most one payment.
Leave other free dates fixed. The finitely many strict local
inequalities therefore persist on a common open neighbourhood.

**Choose dates with no conflicting questions.** The six phases
have pairwise distinct gradients in \(u,b,r\). For two different
phases, coincidence modulo one after the grant shifts therefore
cuts out a plane for each possible integer difference. Only
finitely many planes occur. They cannot cover the open neighbourhood.
For the same phase, distinct grant counts cannot coincide modulo
one by the denominator condition. Choose a point outside the planes.
As with the 59-position examples, each queried time now specifies
a consistent answer. For rational D one can choose rational phases,
so some finite regular grid works as well.

**A closed predictor even for irrational D.** Take the distinct
positive time differences between actual queries requiring
different answers on one placement. For each such difference
\(\tau\) use a two-level system with gap \(h/(2\tau)\), initially
in an equal coherent superposition. Use the tensor product of
these states and the sum of their independent Hamiltonians.
At difference \(\tau\) its corresponding factor has zero overlap,
so the whole overlap vanishes. The spans for different answers
are mutually orthogonal. One fixed measurement projects onto
these spans, assigning the unused complement arbitrarily.
The construction is finite and can be very expensive. It explains
why the mere existence of a closed predictor cannot calibrate T.
It makes no claim that the repair supplies such an apparatus.

## Do these clocks transfer to the source measurement?

Both minimal grids **fail** a further comparison. On paid copies
of three source preparations, [observers 16 and 7](../../../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/README.md)
record two opposite enclosures. Give those observers the same
phase proportions but allow different flight times. Their
comparison requires \(r-v>v+(N-t)\). The left and right sides
are 4 and 29 on the first 59-position grid and 12 and 28 on the
second. This exclusion uses a separate apparatus.

Impose that inequality on the enumeration. The first solution
is unique at **61 positions**, with phases \(0,2,15,45,46,59\)
and \(a=29\). The two sides are 30 and 17. On the 34 releases
every delivery can last \(29T/122\). The lag calculation above
now covers 1 through 975 in units of \(T/122\). Thus the sharp
predictor requires 976 occupied energies and \(ET/h\ge975/16\),
both attained by the same construction with 976 positions.

On the [source records](../../../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/read.py) use period 122, twice
the listed phases and origins 0 at 16 and −49 at 7. Each of the
three measured links takes **13** units. All other local steps
and payments can take positive time. Only the shape transfers.
Keeping 29 as a minimum delivery here would fail. These are
comparisons after detection on funded copies. They do not measure
the flight or the gravitational response of the free signal.

The free-phase conclusion survives this extra test. Interpolate
from the 61-position solution in place of the ten-position one.
The source checker also verifies the same weak endpoint phases
with origin −1/2 for 7 and deliveries zero and 1/2 respectively,
in periods. Throughout the interior the inequalities on the
source books are strict. Small changes of the pinned phases
therefore remain possible there too.

## Does the smallest predictor select one flight?

No. In fact **816 occupied energies are necessary and sufficient**
on each placement for the sharp predictor, even if the six phases
can take arbitrary real values. Two predictors attaining that minimum
give different flight times. Both phase assignments pass the test at
16 and 7 with the same delivery time on those three links.

**Lower bound.** Take any phase p in contact units. In the
[energy distribution proof](LEVELS.md#an-exact-price-in-distinct-energies)
multiply the functions \(z^j w^k\) by \(\exp(2\pi i p X)\),
for \(0\le j<40,\ 0\le k<17\), using \(X=(E-E_0)T/h\).
Each phase gives a space of dimension at least 136. Indeed the
six answers include the slow and fast bits. A different bit yields
a different answer at its own phase. The common phase cancels in
the relative translation, so the same zero overlap holds at **every**
p. The rank proof for the two bits applies unchanged.

For two different phases, advance both starts by the same number
of whole contacts from zero to seven so the first code is present.
Every code occurs within eight contacts on every trial. The other
phase now gives a different code or an absence. Both queries are
inside contacts 57 to 104. Thus all functions for one phase are
orthogonal to all those for the other. The six spaces require at
least \(6\cdot136=816\) distinct energies in total.

**A bound without a grid.** Place the 102 distinct numbers
\(p+kD\) modulo one on the circle, where \(D=d/T\). Two have
circular separation \(0<g\le1/102\). Align them to that gap by
a whole contact shift of at most nine. Different phases give
different answers somewhere in the next eight contacts. For
equal phases and a shift of one to seven contacts, use the slow
answer at whichever phase detects the shift. Moving both queries
to that phase leaves their separation unchanged.

Two cases remain for equal phases. For zero shift, \(D\le g\).
Compare zero grants with one at the same contact. The fast
sequence detects that change. For a shift of eight the grant
difference must be 16 since \(D<1/2\). Then \(1-2D=g/8\).
Compare two grants with none one contact later. The slow sequence
detects the shift. Thus in every case an overlap vanishes at a
positive lag at most \(T/102\). The two-state case of the
[moment bound](../../../../../../../../../../collective_current/phase_transport/paired_clock/return_phase/ENERGY.md) gives **\(ET/h>51/2\)** for mean
energy above ground. Equality would require only two occupied
energies, contradicting the rank bound. This estimate need not
be sharp.

**Attainment.** Measure phase positions in units of \(T/102\).

| Positions | Flight / T | Source offset at 7 in source slots | Source delivery in source slots |
| --- | ---: | ---: | ---: |
| 0, 2, 5, 57, 58, 61 | 1/17 | −50 | 3 |
| 0, 2, 5, 51, 64, 67 | 2/17 | −56 | 3 |

In each row the six phases occupy all residues modulo six. Each
grant advances six or twelve positions, so 17 grant counts fill
the 102 positions exactly once. Eight contacts fill all 816.
The same Fourier construction attains the bound. The checker
verifies every lag from 1 to 815, so both clocks also attain
the same **within-row** minimum \(ET/h=815/16\). We have no
lower bound of that size on mean energy for arbitrary phases.

On either grid, even before minimizing mean energy, exactly
816 occupied levels force equal weights and the same spacing
modulo \(102h/T\), up to a common shift. Indeed the powers zero
through 815 of \(y=\exp(2\pi i X/102)\) form an orthonormal basis.
Multiplication by y is unitary, so its last image \(y^{816}\)
is a constant of modulus one. All 816 roots occur with equal
weight by Fourier inversion. The absolute energies may still
differ by full multiples of \(102h/T\). At the least mean energy
the moment bound fixes the same ladder on both grids.

[The payment check](flight.py) verifies both dates through
settlement. On the [diagnostic copies](../../../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/read.py) use 102
slots per source period, origin zero at 16 and the offsets above
at 7. The phases coincide through issue 2. At H, the interval
from issue 2 to receipt 3 when present would be 52 slots on
the first clock and 46 on the second. An independent measurement
of that interval as a fraction of a contact would separate them.
[One more grant](NARROW.md) tests this prediction. At k = 17
the proposed time advances by one or two whole contacts. The
slow pattern stays fixed. The same test excludes every clock
minimizing first the number of energies and then their width
on the original seventeen preparations.

## What does the larger paid network add?

On the [larger copies](../../../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/README.md), contact 1 to 2
and back separates the last two clocks. One end issues at code 0,
the other at code 2 and both record at code 3. Thus the sum of
the two delivery times on the second clock, in slots, would be
\(2\cdot51-5-102=-5\). Positive travel excludes it.

Keep its flight at 2/17 on P's apparatus and change only phase 3
from 51 to 57. All 816 positions are still filled since this adds
six slots. The [checks on P](flight.py) still pass with the same
minimum cost. At 7 use offset −53 and at 16 zero. Both deliveries
now take six source slots. The [network check](../../../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/read.py)
fits every measured directed contact with positive recurring delays
on all three larger copies, preserving those two deliveries. The
first clock in the table and the 61-position clock also pass.

On the [opening copy](../../../../../../../../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/opening/README.md) before the purchase,
both ends use their third issue and first receipt. If a complete
word takes one turn and the same proportions apply, the two nested
spans require twice the gap from code 2 to code 3 to exceed one
period. The 61-position assignment fails since twice 30 is 60.
Both surviving 102-position assignments give twice 52, or 104.
The [transfer test](../../../../../../../../../../../test_grant_clocks.py) checks both
against the opening records, allowing free gaps at the other sites.

Thus on k = 0 through 16 this comparison allows two flights at
the least predictor size. At H compare the interval between receipt
codes 3 and 4 when both are present. The two 102-position
clocks assign one and seven slots respectively. This test needs a
calibrated interval reading on the same book. The continuous range
argument above concerns the smaller copies only.

Run `python -IBS flight.py` here and `python -m pytest -q test_grant_clocks.py`
in the law directory for the transfer checks.
