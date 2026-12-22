# Can an observer read the writing without seeing the route?

**2a · Yes, in a supplied interval before face repair.** Two probes
measured all 30 contacts on each of 154 completed histories. The
[reader](reader.py) recovered the two ordered source endpoints on 152
and an empty writing on both blanks. It also recovered every signed
crossing. The detector uses only the contacts, choices and joint bills
of successful outward probe moves. The recorded answers include all
719,039 waits. All twenty homes receive the records.

[Protocol](survey.py) · [Compressed records](packed.json.gz) · [Results](survey.json) · [Exact path law and settling control](README.md)

## How the settings were chosen

Match payments in the [four 96-payment histories](../HOLDER_RATE.md)
by local receipt and departure stamps. Erase loops in order of arrival.
At each first visit to a new home take the current simple path as a
setting. This gave 75 paths. Add a 19-edge path visiting all 20 homes
and the same apparatus without a writer. Run each with both probe signs.
The settings are correlated within each pulse and censored by the
96-payment stop. **Their frequencies cannot estimate the infinite
deadline path weights.** These histories test the detector on the
realized paths. The separate finite sum uses every possible path.

## What a home records

Prepare upper hands at level 4, prices 19, blank edges, a double at
the start and vacancy at the destination. On a blank omit that pair.
Place another double and vacancy at two nonadjacent homes. Exchange
their signs for the second test. Book the writer's moves, repeating
each question through waits. The last move cancels the writer.
Send a reserve half from the final home along a chain to the first
probe, then between probe tours. These acknowledgements establish
precedence through shared records. Each home counts its own ready
answers, including a tick when a partner waits.

One probe visits a tree excluding the second probe and tests each
extra edge with an immediate reversal. Undo tree moves on the return.
The second probe tests its three incident edges. Each tested contact
is fresh on this tour. Its undo restores the original price pair
and signed writing. At an odd transfer the lower-numbered home gains
$g=2s-1$ for winning setting $s$ in $\{0,1\}$. The two partners
together record a loss $\Delta$ in half units. The [local account](../../candidate.py)
gives

$$\Delta=2[(e+g)^2-e^2]=2+4ge,\qquad e=g(\Delta-2)/4.$$

Thus reversing the probe sends the bill to $4-\Delta$. Undoing
the same move on the altered contact sends it to $-\Delta$.
All 2,310 sign pairs and 4,620 undos pass. The reconstructed signs
give 408 negative, 3,832 zero and 380 positive readings. Sum them
with the lower home positive and the other negative. The only nonzero
sums are −1 at the start and +1 at the destination. The blank returns
zero throughout. These are exact integer tests. Their uncertainty
concerns transfer to other preparations and times.

## 1 · Access and limits

On long routes a probe may occupy a future writer site. Park it
across an unused chord at an already vacated site, then reverse the
move after cancellation. Reserve acknowledgements link these steps.
[Exhaustive coverage](coverage.py) finds two off-path starts for
226,188 paths, one temporary move for 21,312 and two for 3,240.
The two temporary moves use disjoint contacts. A simple writer uses
at most 19 crossings costing at most half a unit per hand each.
A probe uses at most six outstanding crossings at cost at most 1.5
each. Even allowing half a unit for parking and five half-unit
acknowledgement debits, a probe starting with 19 stays above the
floor of 3. Unused singles passed by the writer retain at least
18.5 before acknowledgements. The low-price final writer hand at
the destination encounters only one outstanding probe visit at a
time. Every scheduled comparison has positive approval probability.
At fixed bounded prices repeated attempts succeed almost surely.

Close the auxiliary signs after the survey and offer faces until
one whole pass is quiet. The follow-ups include 264 releases.
Closing the probes changes the divergence. The [fixed-divergence
exclusion](README.md#why-the-measurement-window-matters) is a separate
calculation on the original writing. One cannot use these closure
histories as samples of that calculation. Booking the writer, holding
face repair and providing the probes are all interventions.

## Replay

From the repository root run the following modules.

```sh
python -m model.candidate_laws.duet.openwave.writer.reader
python -m model.candidate_laws.duet.openwave.writer.coverage
python -m model.candidate_laws.duet.openwave.writer.survey --generate
```

The last command regenerates all native comparisons including delivery
checks. The [encoding](packing.py) stores repeated questions once with
a sequence of readiness masks, retaining the terminal replies, outcome
and bill. Expansion recovers every local version and tick exactly.
The uncompressed record digest is in the result. The reader reverses
the file order before reading the probe panel.
