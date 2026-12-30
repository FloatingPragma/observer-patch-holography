# A gap returns to 32658, followed by a payment

**Observer 32658 counted five receipts between two sightings of
a gap. Two receipts later it received the payment following that
gap.** The same six readings follow on each complete
sphere from Level 7 through 202 with the specified local opening.
Here and below addresses are twice the physical home number plus
the lane. There are four distinct registers on this six-stop route.

The experiment uses level-indexed repair v0.1. The final law
remains open. [Plan](LEVELS_PLAN.md) · [Locality check](gap_region.py) ·
[Reader](gap_transfer.py) · [Books](windows.json.gz) ·
[Additional receipts](promises.json.gz)

## 2a · What the receivers can check

Use seed 83205. The table gives the credit at the end of each
short intake and the actual credit of the later payment from
the preceding register. Payer numbers in parentheses count
issues to that particular recipient, starting at one.

| Receiver | Gap credit | Payers on that intake | Following payment credit |
| --- | ---: | --- | ---: |
| 32658 | 37 | 32301 (14), 32669 (14) | starts here |
| 32669 | 41 | 32644 (15), 32670 (13) | 42 |
| 32644 | 44 | 32291 (15), 32647 (15) | 47 |
| 32669 | 43 | 32658 (14), 32670 (14) | 44 |
| 32658 | 42 | 32301 (16), 32663 (11) | 44 |
| 32301 | 49 | 32302 (17), 32312 (17) | 52 |

At credit 37, 32658 has two incoming payments and no prior
reserve. Its previous last payment went to 32669. It will next
pay 32663 and 32301. Without reading 32669, the
[appointment search](GAPS.md) identifies both tickets on the
second line. Their joint prediction is that 32658 will be
absent from that intake. The two tickets and the omission agree.
The other four steps also have two witnesses apiece.

A real return through 32301 makes 32658 pay 32669 first on
its next dispatch. The same argument continues along the route.
32669 receives that payment at credit 42 and closes that intake
at 43. The station can be receiving a payment for the preceding
gap while it records a new gap from another payer. At 32301
two units in reserve absorb the final gap. A shared sequence of
payments leaves open which incoming unit funds which outgoing job.

## 2b · Changing the size of the sphere

Start with four units per working station, placement one and
ascending receiving priority. Match the opening hands by physical
address using the same array draw as the [opening](../../../opening.py).
The local hand choices are preparation data. The detector uses
only the books. Consider all homes within the stated number of
side crossings from collector home 16330 before removing drains.

| Levels | Common radius | Radius read | Half-services retained | Starts | Followed | Later confirmation needed | Longest |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 to 202 | 18 | 7 | 10 | 33 | 14 | 14 | 1 |
| 6 to 202 | 39 | 10 | 28 | 376 | 215 | 47 | 4 |
| 7 to 202 | 56 | 15 | 40 | 859 | 545 | 78 | 5 |

These are nested windows on the same eight preparations. Never
add their counts. Seeds are 83201 through 83208. Begin within
three crossings of 16330 at any working register with three
working neighbours, two incoming payments and zero reserve.
A located intake at the next station must have an issue closing
it in the retained book. The panel bore out every following
payment predicted by the [return argument](GAPS.md). For each
followed path the original records contain an immediate return
from at least one actual payee at its start. We tested the
following payments after selecting the routes. For the column
of later confirmations we needed records beyond the first window.
We retained two more half-services within a radius smaller by two,
without changing any selected route. This preserves the locality
bound below.

**Why the records transfer.** At Levels 5 and 6 compare each
interior contact and reciprocal side with Level 202 directly.
Throughout the radius-56 region every interior side lookup
terminates within seven subdivision levels, without consulting
a root face. The same recurrence therefore gives that contact
at every larger level. The [placement-one check](../../particle_identification/levels.py)
excludes all protected and source homes from each claimed region
at every listed level. This fixes the collector pattern, ordered
doors, priority, initial stocks and local labels. The hands
match by construction.

In a half-service any difference can cross at most one contact.
Induction fixes the entire booked prefix wherever distance to the
outside exceeds the retained half-services. Later repairs only
append. The complete finite sphere settles by the
[collector argument](../../../SPEC.md). From every worker a path
in the connected home graph to the first drain reaches an
absorber regardless of the initial lane. Thus the prefix belongs
to the settled history. The calculation does not simulate the
whole Level 202 sphere. Half-services certify locality only.

We ran the native law through settlement on radii 56 and 60 in
opposite work orders, using absorbing exteriors. All retained
words agreed. We also settled eight **whole Level 5** spheres
including the five sources. Each matched every word claimed
there. Corresponding local records alone cannot identify the
sphere level on these preparations. Late readings, larger regions,
other openings or an independent physical calibration can differ.

## Two gaps at once

An intake of one with zero reserve sends one payment and misses
two sides. Locate each missed appointment separately. Follow
two single gaps if each destination reports two receipts.
If the two predictions identify one destination and intake, it
must report only one receipt. Continue from that shared intake
without assigning a branch name across it. Stop at a further gap,
a reserve, a panel edge or an unlocated appointment.

In the largest window, 42 such starts yielded three observed
splits. Seven tracks stopped at a third gap and 35 lacked a
locating ticket. No reunion was confirmed. The two smaller
windows had zero and seven starts respectively and no resolved
split. This detector cannot establish how long a pair stays
together.

## How long was a return?

Look at 32669 on the same route. Its issues 15 and 16 to 32670
receive immediate replies 14 and 15 on the reverse contact.
Each reply closes its intake at 32669.

| Leave 32669 | Intake ends at 32670 | Back at 32669 | Receipt difference |
| ---: | ---: | ---: | ---: |
| 41 | 41 | 43 | 2 |
| 43 | 43 | 46 | 3 |

If the elapsed interval between intake completions is fixed for
each directed contact used immediately, the two round trips have
equal duration. A constant positive duration per receipt at 32669
then fails. This comparison concerns the exact return tickets on
the selected route.

**A competing calibration.** Give an intake an offset f of two
at 32669 except when its payers are exactly 32658 and 32670.
Set f to zero in that case and everywhere else. Give an immediate
payment from intake a to intake b duration
$5 + f(b) - f(a)$. Every duration is positive. Along any chain
the offsets telescope. The signed link count agrees between
matched paths by the service rule, so these assignments agree too.
The same round trips now take eight and twelve units. This
example was chosen to reproduce the ratio at 32669. It makes
no claim about a uniform receipt rate at other events.
The books still need an independent comparison that distinguishes
those duration rules. Neither rule yields an established proper
time or a rest mass.

## Replay

Run `python -IBS gap_transfer.py` with Python 3.11 or later.
With NumPy and a C compiler, `python -IB gap_cones.py --full`
replays both neighbourhoods and the eight complete Level 5 spheres.
[Acquisition](gap_cones.py) checks the prefix and additional
records separately. The complete-sphere result concerns this
paid route. The bounded chart's ternary weights have a different
collector condition and do not enter this calculation.
