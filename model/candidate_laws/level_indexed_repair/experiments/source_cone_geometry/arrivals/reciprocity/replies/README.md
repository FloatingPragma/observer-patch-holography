# Can a distant observer recover a wait?

**Yes, on a prepared stretch of ordinary payments.** On a complete Level 3 sphere of level-indexed repair v0.1, two listeners each recover the gaps between four replies in all 24 calls after we redistribute the opening stock. With four units at each working register, only 10 of the 48 readings recover the gaps. A payment can bring two replies together even while three local counters agree.

Seven observers then launch calls after local readings. They recover reciprocal round trips. These measure the routes of the reports. Treating them as direct ranges in a flat space fails even with a full tick of error. The final law and the conversion to proper time remain open.

The [two-payer clock](pulses/README.md) goes further. It keeps the order of just two payers at 527, drops the dates and predicts which payments two other observers will miss while a third payer changes traffic.

[Observer 408](crossing/README.md) can test two clocks on the same pair of events. Distant changes in funding move their counts in opposite directions. A separate [outlet count](crossing/OUTLETS.md) can be reconstructed to within five ticks on ordinary stock four, from surrounding records that include later ones.

## 2a · What the listeners see

Use placement one, seeds 1477 and 31091, each with ordinary and reversed receiving priority. In the [first test](PLAN.md) we rotate the roles of caller, responder and witness among 492, 1838 and 1026. Each call uses a separate settlement. The caller opens with a mark. At the responder a supplied writer adds a fresh mark on the first marked receipt and after 3, 9 and 21 further receipts, before the next payment. Every mark travels in the ordinary reports. The writer neither buys nor holds a payment.

Each listener dates the four first receipts. Count each payment received as one credit. Also count intakes, consecutive receipts closed by an issue. The predicted gaps from the first reply are 3, 9 and 21 credits or 1, 3 and 7 intakes. For a second test take the positive gap between the first two arrivals at the listener as one unit. Predict the last two gaps as three and seven times that unit. Keep ties as failures.

| Opening | Listeners per call | Unit | Readings | Predicted gaps | Last two from first two | Any tie |
|---|---|---|---:|---:|---:|---:|
| Four each | Caller and witness | Credits | 48 | 10 | 10 | 10 |
| Four each | Caller and witness | Intakes | 48 | 10 | 10 | 16 |
| Four each | Other 2,547 | Credits | 61,128 | 48,417 | 48,452 | 1,408 |
| Four each | Other 2,547 | Intakes | 61,128 | 54,438 | 54,438 | 1,990 |
| Redistributed | Caller and witness | Either | 48 | 48 | 48 | 0 |
| Redistributed | Other 2,547 | Credits | 61,128 | 60,408 | 61,128 | 0 |
| Redistributed | Other 2,547 | Intakes | 61,128 | 61,128 | 61,128 | 0 |

One reading is a listener's four dates on one call. The other listeners exclude the writer and both named receivers. The table excludes the one-unit control below. The counts exhaust the specified trials. Observers share traffic, so these counts cannot serve as independent samples of other openings.

For a separate check, match each outgoing payment to its receipt by its ordinal on that directed contact. Require a payment after a full intake, a full intake at the neighbour including that payment and a payment back to the next full intake at home. Here full means receipts from all three working sides. At the three instruments all three neighbours separately cover every gap between the first and last readings, including when two replies arrive together. This counts local returns. The instruments all use the same repair traffic.

### Where two replies meet

With seed 1477 and ordinary priority, 1838 hears 492 at credit 42. The first two replies start at credits 42 and 45, in intakes 14 and 15. The first four reply credits at 492 are **86, 86, 92, 104**. At 1026 they are **83, 89, 92, 104**. Changing the date of receipt 86 cannot separate two marks on that receipt.

Follow the second reply back through the books. At 1310 the first two reach entries 83 and 87 in intakes 24 and 25. Payments to 1305 bracket them at entries 81 and 88. Entry 88 carries both. At 1305 a different payer has already delivered the first mark at credit 62. The second arrives at 64 in the same intake. At 467 the firsts again use different payers, at credits 77 and 78. The next payment to 470 carries both. From there the firsts stay together through 465, 488, 495 and 492. The route is reconstructed from the contact books and checked against the actual first credits at every station.

## 1 · How long can the same stock keep every side paying?

The [opening calculation](BALANCE_PLAN.md) specifies the least stock for every working register to pay all three sides at its first \(r\) opportunities. A register with \(c\) collector sides can receive at most \(3-c\) between payments. It must keep one unit after paying. Lane zero pays first and needs \(4+(r-1)c\). Lane one can receive first and needs \(1+rc\). These individual bounds suffice together. While each preceding visit pays all sides, every working side supplies its unit before the next visit.

Each lane has 1,275 working registers and 15 collector sides. The cost is \(6375+15(2r-1)\). The original 10,200 units buy exactly **128** full turns at all 2,550 registers. Another turn would cost 30 more. This bound concerns full service everywhere. A particular pair might need less.

All four openings attain 128. Move one unit from 1310 to 492 in the ordinary 1477 opening. On turn 128, 1310 misses a payment and 1305 misses the corresponding receipt. The earlier replies still pass. The separate control adds 2 named and 2,547 other readings. Only the 30 listeners with two working neighbours miss the fixed three-credit prediction. Each gets two credits per intake.

### Predicting the credit before reading the mark

Let a lane-zero register write after intake \(k\), with \(k=0\) at opening. Let \(d\) count working contacts on a shortest path to the listener. For the writer's first incoming echo use \(d=2\). The first delivery is in intake \(k+\lceil d/2\rceil\). Along a shortest route each successive payment carries the report at its next opportunity. No route needs fewer contacts. This induction uses service order to predict what each book will contain. It assigns no duration to that order.

With \(b\) working neighbours the first credit is
\[
 b\bigl(k+\lceil d/2\rceil-1\bigr)+j,
\]
where \(j\) is the first position in incoming priority among neighbours one contact nearer the writer. Use all working neighbours for its own echo. The formula applies within the full exchanges needed for each delivery. For the three instruments \(d=28\) between stations. The responder writes after intakes 14, 15, 17 and 21. Both receivers read intakes 28, 29, 31 and 35. All **306,000** first credits agree, counting the question and four replies at 2,550 sites in 24 calls. The control adds 12,750 matches. At 1310 the first two marks now reach entries 120 and 125, with separate payments to 1305 at 123 and 128.

## 2b · What distances do the echoes measure?

The [second test](RADAR_PLAN.md) selects nine pairs by connectivity. Call in both directions. Each caller marks after its own credit 15 for ordinary priority with seed 1477, or 87 for reversed priority with seed 31091. Subtract the caller's intake number at launch from its intake numbers on receiving the four replies. No comparison of clock origins enters. On the redistributed openings each of the three incoming contacts gives the same count between closed intakes. At least two full return paths cover every measured interval. One neighbour of 368, register 273, has only two working inputs and cannot certify a three-input return.

| Opening | Calls | Launch at expected intake | Prompt at \(d\) | All four at \(d,d+1,d+3,d+7\) | At least two full return paths at caller |
|---|---:|---:|---:|---:|---:|
| Four each, credit 15 | 18 | 14 | 15 | 12 | 14 |
| Redistributed, credit 15 | 18 | 18 | 18 | 18 | 18 |
| Redistributed, credit 87 | 18 | 18 | 18 | 18 | 18 |

With four each, 14 responders show the expected intake gaps. The prompt from 492 to 368 and back costs 15 intakes, the reverse 14. With redistributed stock, all 36 responders show the prescribed gaps. Each caller can take the first two reply dates and predict the other two without the map.

On each redistributed opening the prompt round trips are 14 from 492 to each of 368, 826 and 2174, and 28 between any two of those three. Each also measures 2 to its close partner, respectively 334, 814 and 2146. These numbers hold in both directions.

### Can fixed end delays explain this in a flat space?

Consider stationary observers with positive affine clocks and identical handling and transit delays for successive replies on each directed link. Use closed intakes as the events. One extra responder intake then costs one caller intake. Thus the rates match on this connected set **under the stated delay assumption**. Hold those exact increments fixed. Allow an error \(\epsilon\) on every prompt round trip in the common unit.

In a direct Euclidean model absorb the common speed and round-trip factor into the lengths. Average both directions. Even with separate fixed call and answer costs at each site, the averaged prediction is a distance plus two nonnegative endpoint costs. Let \(a_i\) be the cost at outer site \(i\). Its short pair implies \(a_i\le 2+\epsilon\). Its radius from 492 is at most \(14+\epsilon-a_i\).

Among three unit directions some pair has dot product at least \(-1/2\), since the squared length of their sum is nonnegative. Assign any direction to a zero radius. For that pair, put \(u_i=14+\epsilon-a_i\). Then
\[
 28-\epsilon\le a_i+a_j+\sqrt{u_i^2+u_i u_j+u_j^2}
 \le 2(2+\epsilon)+12\sqrt{3}.
\]
The middle expression increases weakly with either cost. Shrinking a radius by one can reduce the distance at 120 degrees by at most one. Set both costs to their maximum for the upper bound. Hence
\[
 \epsilon\ge 4(2-\sqrt{3})=1.07179\ldots
\]
in any dimension. The bound is sharp in the plane if coincident sites are allowed. Use three radii of 12 at 120 degrees, give each outer site cost \(2+\epsilon\), put its short partner there and set all other costs to zero.

This rules out a direct flat ruler with those delays even at one tick of error. The measured relay paths already explain the readings. Neither curvature nor a physical duration per tick follows. A clock based on a different physical process would have to predict intervals between the same events under changes in traffic.

## Replay

Run from this directory. The reader needs only Python. The three acquisitions use the [native law](../../../../../README.md) with NumPy and a C compiler.

```text
python -IBS read.py
python -IB acquire.py
python -IB balance.py
python -IB radar.py
```

The [reader](read.py) checks the three compressed archives against their SHA-256 digests in `PINS`. Each contains contact prefixes, marked instrument prefixes and full run fingerprints. The first two also retain every first credit. The reader routes the bits independently on the unmarked contact books and compares the predictions with recorded arrivals. The acquisitions settle every opening again and compare the uncompressed data. Reversing independent service must preserve the fingerprint. The writer-off comparison in the first two acquisitions checks silence. All three compare unmarked traffic throughout settlement. The marks, choice of links and opening stock are supplied parts of the experiment.
