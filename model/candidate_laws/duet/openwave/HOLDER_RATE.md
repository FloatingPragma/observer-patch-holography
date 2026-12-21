# How many ticks does a moving half take?

**2a · Observer measurements.** In two series the carrier takes longer
than predicted. Most of the excess is attributable to which direction
the proposals point. A fresh series with a different stopping rule
does not reproduce that imbalance. We keep the model scale and report
the discrepancies alongside the [reunion prediction](SPLIT_EXIT.md).

## Clock and calibration

Start on the complete 20-home sphere with single loads, upper hands,
blank contacts and reserve 3 at each home. Give one extra half to the
starting observer. Use the unrestricted [Duet proposals](../SPEC.md).
At each home count every locally ready answer while holding the half.
The next holder starts at the arrival stamp, excluding that tick.
The sender includes its departing tick. Partners may wait while the
holder ticks. Match donations to receipts on each local tape, then
sum the intervals. A second reader sums ready answers at incoming
price 7 in half-units and must get the same total. All homes receive
the records after the run. Delivery versions carry no time units.

With $p=\exp[(\gamma-3)/16]$ at an empty home, the holder answers
with probability $q=p\exp(-1/32)$. A [proposal](../candidate.py)
touches any given home with probability $0.75(2/20)+0.25(5/20)=11/80$.
Each oriented reserve contact has probability $0.10/60=1/600$.
Per holder tick the payment chance to each neighbour is therefore
$\kappa=(pq/600)/(11q/80)=2p/165=0.0118353$. A separate question
type on the same original pulse gives, at homes without the half,
32,837 ready of 33,671, or 0.0118210 in these units.

The holder's three neighbours are equally likely given a payment.
Their identity is independent of the number of ticks required.
For $m$ payments the failures before success number $m$ follow
the negative binomial law with success chance $3\kappa$.
This also applies conditional on the stopping path of the
[earlier pulse](row_04/pulse.py), which visited 19 and returned to 0.

| Preparation | Payments | Ticks | Predicted mean | Upper tail | Outward / inward |
| --- | ---: | ---: | ---: | ---: | ---: |
| Earlier pulse | 103 | 3,507 | 2,900.93 | .02003 | 104 / 133 |
| Four new starts, 96 payments each | 384 | 12,059 | 10,815.13 | .01298 | 388 / 468 |
| Four further starts, 400 ready reserve contacts each | 769 | 21,969 | — | — | 788 / 812 |

## Did direction explain the slow runs?

Let $O,I$ count outward and inward reserve offers answered ready
by the holder. The mean interval between such offers is $H=55/4$
holder ticks. The excess in the first two panels splits exactly as

$$T-2Hm/p=[T-H(O+I)]+H(I-O)+2H(O-m/p).$$

The three terms measure offer spacing, direction and receiver waits.
They are +248.25, +398.75, −40.93 in the original and +289, +1,100,
−145.13 on replication. Conditional on $O$, the inward count before
the last outward offer has negative binomial upper tails .02942
and .00309 under fair directions. This breakdown is exploratory.

For a fresh test stop at 400 ready reserve offers per run, retaining
the possibly unfinished last stay. A fair binomial has lower tail
.28265 at 788 of 1,600. A fixed outward probability of 492/1,093
estimated from the earlier panels gives upper tail .00037.
That comparison treats the estimate as a point forecast. It rules
against carrying that particular bias forward. A new physical scale
cannot be inferred from the earlier discrepancies.

## Reproduce

[Code](holder_rate.py) · [Results](holder_rate.json) · [Payment stop](holder_rate.json.gz) · [Offer stop](holder_direction.json.gz).
Start at 0, 13, 5 and 19 with consecutive seeds beginning at
202612212343 and 202612212351 respectively. Each compressed row
keeps kind, setting index, orientation, homes, local versions, local
ticks, ready mask, incoming prices and outcome. The default check
reads the rows in reverse storage order. To regenerate all eight
histories, check balance and replay dissemination, run
`python -m model.candidate_laws.duet.openwave.holder_rate --replay`
from the repository root.
