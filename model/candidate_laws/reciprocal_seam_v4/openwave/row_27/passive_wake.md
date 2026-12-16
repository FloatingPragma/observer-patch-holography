# A remote release reaches an untouched material pair

**2a · Signal.** Three disjoint pairs exchange and return. B and K make
no material visit until all stocks are back. Their first visit gives
exchange-odd probability **.497053** with the remote release and **.508841**
with the sources parked. With a longer coherent appointment K can instead
ask one position question, with probabilities **.030194 and .999686**.

**2b · Limit.** A change confined at launch to faces away from B and K
reverses the work of the sources. All incident electric and magnetic
readings at B and K through the return stay fixed for each programme.
This material detector identifies activation. It cannot infer the sign
of that work, a light travel time or a gravitational clock shift.

[Two clock lines](shared_lapse.md) · [Record](passive_wake.json) · [Launch and replay](passive_wake.py) ·
[Checks](test_passive_wake.py) · [Participating receiver](integer_wake.md)

## Three field writes between sharp transfers

Use the [eleven registered homes](../row_26/settled_bc.md) at Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups with a fresh inventory. Add 1597170000
to the short IDs. Place lower singles at G,D,E, a vacancy at K and
positive singles at the seven other homes. Hold two more positives at
[X = 7765 and Y = 7786](../row_26/tap_stock.md). Start with the balanced
tree flux, including −2 on GX and −1 on XY. Set magnetic flux to zero.
Add the 15 integer face turns in `LAUNCH`, each specified by an oriented
dart and signed multiplicity. For the work control add `CONTROL` as well.

1. Park the faces. Release GA, CD and EH separately in that order for two
   visits apiece with no interim observation. The directed inputs are
   (−2,2,−2) in thirds. The jumps (+4,−4,+4) are certain by the
   [equal-price operation](../row_26/free_return.md).
2. All teams count three free field writes with charges held. Repeat
   the same material visits at inputs (2,−2,2), exactly reversing the
   three exchanges. The parked copy skips both rounds with matched pauses.
   Keep every attempt. The experiment supplies the matched appointments.
3. B = 7784 and K = 7787 now release BK alone with faces held. Neither
   was a member of any source pair. Read a terminal outcome at the
   specified visit on fresh copies. Do not monitor the intervening visits.

The BK values from launch through each field write are
(−3,−19/9,−145/162,0) active and (−3,−11/9,155/162,2) parked.
Reversing the source exchanges makes no instantaneous change on BK.
The final contact is integer in both cases. The other outward sums
at B,K are (1,0) active and (−1,2) parked, as required by the charge
balance. The meter uses the true frozen exterior in each case.

With \(d=(1-2E)/216\), \(g=\pi/4\), \(w^2=g^2+d^2\), the probability
that K is occupied after n isolated visits is \((g\sin(nw)/w)^2\).
Writing p for the first probability, the odd rate is \(1/2-pd/g\).
Errors below .005 per odd rate resolve the contrast with a coherent
exchange analyser. For position alone the quoted rates use 12800
visits, conditional on coherent repetition with the registered gate.
These are predictions at a detector setting, without a finite sample
claim. The interval on BK is part of the measurement after arrival.

## What changed and what stayed fixed

Use the [field recurrence and 52-face chart](../row_29/README.md).
Every face at an endpoint of the four contacts belongs to ring 0 or 1.
The first magnetic write uses known launch links. Two more updates
reach back at most two neighbouring faces, within ring 3. The replay
uses no boundary condition to predict the local histories.

For face incidence C and areas A let \(L=C^\top A^{-1} C/9\).
After three field writes and the inverse, the difference from parked is
\((-6L+5L^2-L^3)j\) for jump vector j. BK receives contributions
−760/729, −824/729 and +14/81, summing to −2. These are linear terms,
not assertions that the individual sources could return alone.

For an immediate BK-like test, require a nonempty matching on the ten
guide links, a common gap between rounds, resonant nonzero integer
transfers, the inverse on those links and a disjoint receiving link.
Among vacancies and singles only jumps ±4 can qualify. Grant every
sign choice even without proving a matching launch. Up to overall
reversal there are 472 choices of matching, signs and receiver.
Replacing the polynomial by −L or −3L+L² gives **no** nonzero
integer difference for gaps one or two. At three only the example
above and GA,DL,EF with signs +,−,− and receiver BK qualify.
The latter is a candidate from the difference test alone.
This minimum concerns the common-gap protocol, not general schedules.

Finally write \(z=b/(3A)\) componentwise. In the
[local field balance](../row_26/face_balance.md) the electric square
is unchanged by every resonant jump. The first mixed contribution
vanishes because b starts at zero. The inverse contributes
\(W=j^\top C^\top z_3/108=j^\top(E_3-E_2)/108\) with E measured before
the inverse. The two launches give **−335/4374 and +227/13122**.
This counts work on the field during the source exchanges and excludes
preparation and detection costs. The 17 extra control faces touch
neither B nor K. Exact replay compares all outward E and incident z
there at launch and each write. For each fixed programme those histories
are identical across the work reversal. Even a noiseless estimate from
these records alone must err by at least half the work difference,
308/6561, on one active trial.

Replay with
`python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.passive_wake`.
