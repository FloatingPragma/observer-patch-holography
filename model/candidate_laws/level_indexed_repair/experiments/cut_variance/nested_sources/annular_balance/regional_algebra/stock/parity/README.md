# Can observers distinguish two ways of preparing the same entropy response?

On bounded Level 202 opening **1508**, two changes to the preparation give exactly the same entropy in each of three nested interiors. Yet they move the distribution of eight local clock spans in opposite directions. At the smallest boundary the entropy increases under either change. The eight spans alone cannot measure that increase with one fixed calibration.

## What changes in the preparation?

Start at equal odds for 16 distinct cleared histories. The movable unit is funded at observer 0 or 3. Each of 9, 4 and 6 may receive one extra unit. Local journals record the grants through paid issues minus receipts. Keep every journal fixed and vary only how often its preparation occurs. A setting with sign σ receives weight $(1+tσ)/16$, with $-1\le t\le1$.

- In the **donor** comparison, donor 3 has sign +1, donor 0 has sign −1.
- In the **parity** comparison, count the yes answers to “donor 3?”, “9 funded?”, “4 funded?” and “6 funded?”. An even count has sign +1, an odd count −1.

For parity, summing over either value of any one answer leaves each pattern of the other three with probability 1/8. Even the full distribution of total grant count stays fixed. Any fixed sum of readings that separately depend on at most three grant choices has zero change in mean under this reweighting. The protocol supplies the odds. [Finite identities](Parity.lean)

## What the interiors distinguish

Pool all original journals inside a cut. Let $d$ be the number of distinct complete exterior histories compatible with one interior record. The whole joint histories are distinct. At $t=0$ each interior record therefore has probability $d/16$. Its openness contribution is that probability times $\ln d$. For either sign assignment, the entropy slope is $-\sum_i σ_i\ln d_i/16$, summed over the 16 histories. The openness slope has the opposite sign.

| Opening | Depth 3, donor slope | Depth 3, parity slope | Depths 4 and 5, both slopes |
|---|---:|---:|---:|
| 1500 | 0 | 0 | 0 |
| 1502 | $\ln2/2$ | 0 | 0 |
| 1507 | $-\ln2/8$ | 0 | 0 |
| 1508 | $+\ln2/8$ | $+\ln2/8$ | 0 |

The rates are nats per unit $t$. The original [counted stock comparison](../README.md) instead varies donor probability $p$, where $p=(1+t)/2$ along the donor path.

On 1508 the sole merged pair at depth 3 is donor 0 with only 4 funded and donor 0 with only 6 funded. Both signs are negative in both histories. Write $q_\pm=(1\pm t)/16$. Either comparison therefore yields eight records of weight $q_+$, six of weight $q_-$, and one of weight $2q_-$. The openness is $2q_-\ln2$. At depths 4 and 5 all 16 records remain distinct. The entire entropy and openness curves agree across the two preparations on this opening, even though the probabilities of individual histories can differ. [Measured partitions and slopes](readings.json)

## What observers 57 and 34 time

After the original clearance, 57 and 34 each receive 24 units. Compare one immediate grant with eight instalments of three. In each drive take the first eight matched direct payments in each direction. For each payer, take the first-to-eighth span on **each endpoint's own receipt clock**. This gives eight numbers per original history: drive (burst, instalments), payer (34, 57), endpoint (57, 34), in that order. No cross-clock subtraction is made. [Paid tickets, native source match and controls](../../../shell_transits/clock_trains/README.md)

| Opening | Distinct eight-span tuples | Tuples changing weight under either comparison | Relation between their signed changes |
|---|---:|---:|---|
| 1500 | 8 | 0 | Both zero |
| 1502 | 7 | 5 | Neither equal nor opposite |
| 1507 | 6 | 2 | Equal for every tuple |
| 1508 | 7 | 4 | Opposite for every tuple |

For example, on 1508 the tuple $(12,13,12,13,16,18,15,16)$ gains probability $t/16$ under the donor tilt and loses $t/16$ under parity. This opposition holds for the whole eight-span distribution. Any fixed scalar reading of those tuples therefore gives slopes $x$ and $-x$. Matching the two positive entropy slopes would incur error at least $\ln2/8$ on one path, in entropy units. On 1507 the same distributions coincide under both tilts while the two entropy slopes differ, giving a minimum common error of $\ln2/16$. If the observer retains **all eight relative ticket dates** at each endpoint, the 1507 and 1508 relations both break. The exclusions concern the specified span summaries. [Verifier](read.py)

## What this tests about gravity

On 1508 a common weak spherical reference, matched proper volume and an independently checked entropy-to-area calibration would require the same nonzero corrected inner-shell response under both variations. The outer-shell response would vanish at first order. If $J_{ab}$ is one fixed survey reading per history, the even-minus-odd sum of those readings must then be $-a\ln2/\eta_a$ at zero residual. This prediction also requires fixed independently surveyed radii, the same conversion on both paths at each boundary, or measured conversion variations, and control of the entropy mismatch. The registered payment clocks alone do not establish a shell volume, a free tracer or a gravitational strength. [Physical shell comparison](../../../shell_survey/WINDOWS.md)

These two reweightings were examined after the four original banks were available, including 1507 and 1508 which had been held for the earlier clock experiment. A separate transfer enrolled 16 fresh openings before inspecting their records. [Fresh cohort and controls](fresh/README.md)

On fresh opening 1525, two matched transfers and a distinct-record tie yield a further [shell prediction and a one-observer detector](TRANSFERS.md). Observer 0 can read the correlation from who pays it first.

Run `python3 -ISB read.py` to verify the 64 original source histories, 12 complete interior partitions and both drives for each preparation. The compact JSON records exact exponentials of 16 times the entropy slope, and for each span tuple its count and its donor and parity signed counts.
