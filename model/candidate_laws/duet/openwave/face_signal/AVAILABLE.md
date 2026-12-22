# Can a returning probe recover trapped work?

**On a stable seven-edge trail, observer 6 can collect exactly four
units if a probe is already present.** It receives eight half-unit
payments from 0 and the ninth request comes up empty. Returning the
payments and reversing the trip restores all balances, writing,
loads and the probe's upper ray. The histories of the participants
remain distinguishable.

With only single loads after the source cancels, the same trail stays
locked indefinitely. A different seven-edge trail with the same ends
pays all four units by face repairs alone. This distinction between
stored and available work can be tested on the unchanged [Duet
instrument](../../candidate.py).

[Executable protocol](available.py) · [28 whole runs](available.json.gz)
· [Receiver checks](test_available.py) · [Earlier minimum work
comparison](../radar/OFFSET.md) · [A second move after a refund](../free_age/RETURNED.md)

## 2a · What 6 can count

Use the L0 sphere. One unit is two reserve halves. Every address
below is supplied and each request repeats to joint approval.
Count each participant's own replies including all waits. Neither the
number of simulator calls nor the order of disjoint actions measures
elapsed time.

Start with a signed load $s=\pm1$ relative to a single at 4 and its
opposite at 5. All edges are blank. Give every home six reserve halves,
seven **additional** halves to 4 and one more to each of the six
interior homes of the chosen path. Use upper hands, with the ray at
0 proportional to $e_3+2i e_4$ and $e_4$ elsewhere. Follow the path,
moving the sign and finally cancelling at 5.

| Named route | Contacts in order | Face releases after cancellation |
|---|---|---|
| A | 4–7–17–8–18–9–19–5 | 10, 7, 1, 0 |
| B | 4–7–17–12–13–14–19–5 | None |

Three spare halves start in different locations. At cancellation the
prices agree everywhere. Home 5 has two spare halves and 19 one. Both
writings cost seven units. The source has disappeared.

Run each route first with all other loads single, then with an
additional pair present **from opening**, $-s$ at 0 and $s$ at 6.
That pair costs two units initially and remains intact during the
comparison. It brings no added reserve. Keep it idle on A.

* On A each release is the only available one at its stage. Name
  4, 3, 1 and 0 as recipients respectively. Forward the first three
  units to 0 via 4–0, 3–4–0 and 1–0.
* On B with all singles, approved load actions are quiet, all faces
  are stable and payments conserve total reserve. There is no way to
  start a new probe on this continuation. With the extra pair use the
  trip below.
* Ask 0 to pay 6 nine times, each time recording every attempt through
  the decision. This edge has never carried any writing. Read one for
  a transfer and zero for an empty payment. Return every half collected.

| Preparation | Decided payments at 6 | Additional work at 0 before collection |
|---|---|---:|
| A, either preparation | 111111110 | 4 |
| B, only singles | 000000000 | 0 |
| B, returning probe | 111111110 | 4 |
| B, reverse only the probe pair | 000000000 | 0 |

These predictions are exact for the named requests. Readiness has a
strictly positive lower bound at fixed finite total work, so every
requested step reaches a decision almost surely. The stochastic work
and phase labels affect later waiting probabilities in general. They
cannot select the ledger branch after joint approval.

## 1 · Financing and reversing the trip

On B send one half along each route 19–5–1–0–4, 5–1–0 and 5–1. This
uses all three available halves. Now 4, 0 and 1 each have one spare.

1. Carry the probe from 0 to 4. The blank edge costs one unit. Move
   4→7, cancelling the first writing and refunding a unit. Pay one
   half from 4 to 0 to fund the final return.
2. Continue 7→17→12→13→14→19→5. Each move refunds one unit. Take
   5→1→0, spending one per move. Seven refunds less three expenses
   leave four units.
3. Send one half along each route 13–14–19–5, 14–19–5, 7–4–0, 17–7–4–0
   and 12–17–7–4–0. Every price is now back at its post-cancellation
   value except that 0 has eight extra halves. The remaining writing
   agrees with the end of A, on 4–0–1–5.

Before each probe move issue a **hold** on the same link. Both settings
share the same affordability test. The two port turns on the probe
are inverses. Ready and wait filters as well as the link phase act
by scalars on its upper block. Only the displaced single is measured.
Every move therefore delivers the original probe ray up to a common
phase, even with retries. The other sign at 6 also retains its ray.
After collection at 6 the price at 0 has returned to the opening
floor. The other sign then holds the four units.

Reverse just the probe polarity at fixed source and funding. The trip
to 4 still succeeds. Now 4→7 would increase the magnitude of the
old writing to two, costing three units. At the floor the request
is refused. Undo the first move and the funding. This changes the
payment reading despite the identical available reserve at launch.

**Repayment control.** After 6 gives back the eight halves, reverse
every routing transaction and every move in reverse order. Precede
each reverse move with its own hold. The earlier legal balances
establish affordability at each step. The checker verifies the exact
return to B and the probe ray. This returns the work to storage.
There is no repeating profit on a closed ledger. Projective readings
of displaced singles and journal entries generally persist.

**Upper bound.** For an integer writing $E$ with divergence operator
$D$, let $u$ be graph distance to 5. Adjacent values of $u$ differ
by at most one. Returning the probe and restoring all other loads
fixes $DE$ to the displacement of the source alone. Thus

$$
 \sum_e E_e^2 \ \ge\ \sum_e |E_e|
 \ \ge\ |u^\mathsf{T}DE|=\operatorname{dist}(4,5)=3 .
$$

The initial cost seven leaves at most four recoverable units. The
bound uses the contact graph. A linear potential between identified
colour charges at calibrated physical separations remains open (OW-22).

**Closing the preparation.** Only after the comparison, cancel the
extra pair at 0–6. With the short residual this makes a further unit
available on face 5. With B restored or the reversed pair blocked,
face 5 stays stable. This later reading consumes the probe. It is
excluded from the four. After the final service every load is single
and every face stable. Five neighbourhood unions deliver the incident
records to all twenty homes.

## An outside collector

**2a · Observer 19.** In a separate preparation, 19 participates
in none of the three test faces. It sees only four payment requests
from 5. An initial release at face 10 leads to three paid halves
for either source sign. A release of the same size at face 6 leads
to one. All collection edges remain blank throughout.

Start with vacancies at 0 and 4 and doubles at 1 and 6. In addition
prepare opposite signs at the ends of one of the disjoint source
paths below. All other loads are single. Start all hands at $e_4$,
edges blank and prices at the floor with one additional half at 6,
two at the source start and one at each interior source home. Cancel
1–0, move 6→0 and cancel 0–4. This puts the oriented sums on faces
0 and 11 at $+2,-2$ respectively. Both are stable.

| Route | Signed source journey | First release | Next available face | Decisions at 19 |
|---|---|---|---|---|
| C | 3–8–17–7 | 10 | 11 for positive, 0 for negative | 1110 |
| D | 8–17–12–13 | 6 | None | 1000 |

Both paths leave six units of writing before release. On C the
first repair takes the two sums to $(2-s,-2-s)$. Exactly one reaches
magnitude three. Its repair also changes their shared edge and leaves
both stable. On D the sums stay unchanged. At each stage with a
possible release there is only one such face. With all loads single,
other offers cannot change a writing. The order of actual releases
therefore also follows under ordinary free service, almost surely.
Each payee is then uniform among five. The following **collection**
uses specified payees and requests.

Pay the first unit to 17. Address faces 0 and 11 in either order,
naming 1 and 6 respectively. Request three halves from 1 to 5, two
from 6 to 15 and two from 15 to 5. Keep all empty answers. Request
four halves from 5 to 19. Without the initial loading of faces 0 and
11, send the spare half from 6 via 0 to 1 first to equalize the
collectors' opening balances. C now yields 1000. With D, supplying
one extra ordinary unit at 15 yields 1110 and matches the law of
all 19's replies. These last two controls change the opening budget.

## 2b · What the clocks distinguish

In each collection both hands are upper. At prices $Q_a,Q_b$ in
whole units the ready probabilities are
$\exp[(\gamma-Q_i)/16]$, with $\gamma=(3+\sqrt5)/2$. Between the
same two collectors the probability of a joint approval is

$$
 \exp[(2\gamma-Q_a-Q_b)/16].
$$

It stays fixed as they move the halves between them. Relative to
two empty hands it is $e^{-4/16}$ during the four-unit collection
at 6. The two individual rates change after each transfer. The
prices, empty test and these rates determine the complete distribution
of waits and payments in the collection window. Thus 6 alone with
these records cannot tell face recovery from probe recovery. Likewise
19 cannot distinguish an extra ordinary unit from the triggered
one. Earlier contacts can distinguish the preparations.

The comparison detects work carried along a specified route. A
sequence of local bills and payments accounts for the signal. Neither
transverse propagation at a calibrated speed (OW-29) nor gravity
follows from this timing.

## Reproduce

The [archive](available.json.gz) has 28 seeded histories with 1,070
attempts including 144 joint waits. Each attempt stores kind, address,
setting, outcome and ordered triples of home, meter and answer.
The collection bounds are zero-based indices with the end excluded.
Use the named participants' subsequences for their clocks. The
[reader](test_available.py) counts the transfers independently of
the predicted words. These are implementation checks of the finite
implication. The trials do not estimate the incidence of these
preparations in an unsteered run.

~~~sh
python -m model.candidate_laws.duet.openwave.face_signal.available
python -m pytest -q model/candidate_laws/duet/openwave/face_signal/test_available.py
~~~
