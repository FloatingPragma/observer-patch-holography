# Does reversible separating work grow linearly with a neutral return time?

**2a · A new same-pair clock test.** Follow the same signed traveller
away from its opposite through one to four paid moves. The traveller
then supplies a single free reserve half and counts its own ready load
marks until that half visits the opposite and returns, or until the
traveller moves again. The separating work is recovered on a retrace.
The independent neutral return time increases across these preparations,
but the answer depends strongly on the signed history that may end the
trial. Neither of the two tested readings gives an exact linear
work law after calibration on two separations.

[Executable](separation_work.py) · [Receipt](separation_work.json).
Run `python -m model.candidate_laws.duet.openwave.separation_work`
from the repository root. These are finite predictions of the native
law, including the misses. No trajectories were sampled. The work unit
and the range reading are those of the native comparisons.

## Same signs, paid displacement and a return probe

Use the [outward and backward route](FIELD.md) with a signed deviation
at 0 and the opposite at 6. Reverse both signs in the second preparation.
All hands start in upper ray $e_4$ and all edge readings start blank.
Put $k+1$ spare halves at 0, one at each of the next $k$ homes on the
route 0–1–2–9–18, and all other reserves at the floor. Use $k=0$ through
4. Thus the supplied total spare work depends on the chosen endpoint.
Neither hand nor load species is changed across this comparison.

Match the outward sign transfers as the next touching questions of
its current and still-unused route homes. Retain both ready answers,
the work tag 3 and the phase tag 4 at the single left behind. The
address matching sums proposals omitting the remaining route homes.
Other homes cannot spend the earmarked reserves without touching
those homes; the partial route has stable faces. The receipt keeps
the positive full launch-match probability. All other matches count
as misses. The travelling sign's initial excess price is carried on
its successive transfers. Each new link costs one work unit, half
from each participant; after the kth move all other homes are at the
floor and the traveller has exactly one spare half. The signed link
cost is now $k$. The new holder starts counting its own ready load
marks after this shared arrival event. For $k=0$ begin at the opening.

The neutral half then moves under the ordinary lottery. The receiver
marks success when the half has visited 6 and subsequently returned
to its original traveller. Stop on that return or the first comparison
moving or cancelling the traveller, whichever occurs first. No probe
path is requested or turned around by an observer. Before a failure
there is only one free half, so the matched reserve messages recover
its path; visits to 6 can be verified from the linked receipts. Both
terminal events touch the traveller, hence their order is its own
order of questions. No simultaneous remote time is needed. Success
may include earlier returns to the traveller before the visit to 6.

The executable exhausts all 60 load settings at each possible location
of the spare half. Every face is stable. At $k=0$ only cancellation
with 6 can change the loads. At the other four separations only one
oriented setting reversing the last sign move changes the loads.
A blank-edge move needs two halves. Each of these interruptions touches
the traveller. Thus any earlier failure would terminate the local
comparison before its own later receipt of the half. After a successful
neutral return a matched sequence retracing the signed path refunds
one work unit per link. The witness checks the sign, empty links and
restored reserves on both sign orientations. Its neutral echo and
refund words have positive probabilities under the native lottery.
The refund refers to the matched paid continuation, not to every
unrestricted trajectory after a hit.

## Compute the neutral reading independently of the work debit

Let $x$ be the address of the unique half. At every upper hand the
empty and occupied ready probabilities are $p=e^{-(3-\gamma)/16}$
and $q=p e^{-1/32}$. The half walks on the contact graph with directed
rate $m=pq/600$ per proposal. In the absence of sign motion its
motion rate has no dependence on the recorded link integers. Write
$L=mDD^T$ for the weighted Laplacian, where $D$ is the contact
incidence from the records.

For the live preparation define $b(x)$ as the probability per proposal
of the first sign movement. Its allowed settings come from the guard
check above. For $k>0$ it is $(.65/60)r_a(x)r_c(x)$ on the returning
edge between the current traveller c and its predecessor a. For $k=0$
there are two strict settings on 0–6, so the corresponding rate is
twice as large. Here $r_i(x)=q$ when $x=i$ and $p$ otherwise. The
traveller can measure its own ready load marks. Their probability per
proposal before any interruption is $h(x)=.065r_c(x)$. A failure
itself would also be a mark, so the mark rate on nonfailure events
is $h-b$.

For a leg to destination y the function $v(x)$ is the probability
of arrival before failure, with $v(y)=1$. Let $w(x)$ be the mean
number of traveller marks on successful legs, scoring zero on every
miss. Then on the other 19 addresses the first-step equations are

$$[(L+\mathrm{diag}(b))v]_x=0,$$

$$[(L+\mathrm{diag}(b))w]_x=(h(x)-b(x))v(x),\qquad w(y)=0.$$

A nonfailure load mark leaves the half in place. Neutral transfers
are reserve offers and add no load mark. These equations sum every
ordinary proposal and assign no elapsed time to the proposal index.
Apply them first from c to 6 and then from 6 to c. Success probabilities
multiply and conditional mean marks add. Future upper orientations
do not alter the placement or interruption rates. A pure neutral
word along the shortest route and back gives a strictly positive
lower bound on success. It can also be completed before a single
load mark at c, for every tested endpoint. The fastest supported
receiver clock count alone therefore cannot supply a flight distance.

## A separate work-free calibration and the held predictions

At the same two addresses prepare two signs with blank links and the
same one spare half at the traveller. Use like signs, or use opposite
signs at each nonadjacent separation. Every load setting is now
blocked or keeps the loads unchanged. The same neutral probe returns
almost surely; its mean marks follow the two leg equations with
$b=0$. On this preparation the graph resistance $R_{c6}$ gives the
commute occupation per home $R_{c6}/m$: the start and the final home
coincide, expected net traffic has zero divergence, and the connected
symmetric kernel makes expected occupation constant. Normalizing by
the killed first-passage Green function gives that constant. Thus
one clock reading in this control predicts

$$T_{\rm blank}=.065(q+19p)R_{c6}/m.$$

The receipt separately checks the clock-resolvent and graph-resistance
answers. This connects the earlier [neutral Green comparison](GREEN.md)
to a direct observer count. The probe is distinct from the signed
traveller and the range calibration does not use its paid work.

| Contact separation | Outward work | Live echo hit given launch | Live ticks given hit | Blank mean ticks |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0 | .00397057 | 3.50505 | 521.19220 |
| 2 | 1 | .00016073 | 15.77973 | 740.64154 |
| 3 | 2 | .00000223 | 24.09217 | 877.79738 |
| 4 | 3 | .00000009913 | 31.59916 | 932.65972 |
| 5 | 4 | .00000000940 | 38.67915 | 960.09089 |

Reversing both signs preserves every prediction. The receipt retains
the conditional zero-on-misses mean and, separately, the product with
the full outward launch-match probability. The farthest positive
history has launch probability about $1.78\times10^{-7}$, followed
by echo probability $9.40\times10^{-9}$, giving a very small joint
rate per release. These are finite matrix predictions; an ordinary
sample would require extensive data to resolve the farthest hit
conditioned this way.

Using only separations two and three, calibrate an affine conversion
between measured ticks and work on each reader. The held work at
separations four and five would be 2.40000 and 2.60000 from the
blank reader, or 2.90310 and 3.75484 from the live reader. The actual
reversible costs are 3 and 4. Both affine relations therefore fail
the held exact comparison. The live response has a different clock
selection on every path: a returning sign removes trials before
the independent half's echo. Keeping only echoes makes the mean
hundreds of ticks smaller even at unchanged endpoint addresses.
This effect does not require a force on the neutral probe.

**Scope of OW-22 and OW-20.** The new result adds a timed independent
probe on the same paid signs and the same recorded separation. The
contact-distance minimum of FIELD continues to hold. The two tested
clock ranges cannot simultaneously be interpreted as the usual
physical distance with the same linear separating work. Effective
resistance measures the walk and the calibrated local clock here.
A physical ruler or common limiting signal speed and a colour charge
identification remain open, as do the physical Cornell slope and
screening tests. A Coulomb interpretation still needs an independent
electric unit and a radial potential comparison. These finite
exclusions concern the proposed range readers on the unchanged law;
other distance and field reconstructions remain possible.
