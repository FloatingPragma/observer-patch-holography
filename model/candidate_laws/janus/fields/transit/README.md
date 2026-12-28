# Can a reader tell a different route from a clock change?

A [second detector](ERASURE.md) asks how many homes can withhold their relative signs while the others can still recover every comparison.

**Janus v1 · 2a and 2b.** Yes, when the two copies reach different collections. Observer 79 can get the same signed report inside the author's seal and inside a neighbour's receipt. Which comes first can change with the route. No increasing change of clock labels can turn a tie into that ordering. The signs also predict arrivals at observers outside the calibration panel. The duration of a delivery remains open. This comparison uses the signed pages of Janus v1.

[Plan](PLAN.md) · [Detector](experiment.py) · [Reconstruction](reader.py) · [Forecast](trial.py) · [Counts and digests](results.jsonl) · [Clock theorem](CLOCK.md)

## 2a · What the listeners need

Each author answers three questions. The first questioner receives one page, the second two and the third three. Keep the last page of each receipt. This counts each signed answer exactly once in a recipient's seal. The author also includes its three answers in its own seal.

A listener reports two sums for each addition to the journal. One counts the three answers in each arriving seal. The other counts the three terminal pages that the sealing home received. In calibration each listener gives its additions arbitrary labels, fixed across releases. Neither the order nor the origin lists go to the reader. A separate list gives the signs each author sent, in slot order. All listeners have this list at settlement. It contains no destinations. Even a pair of zero sums occupies a bin. Keeping these bins distinct across releases is a detector assumption.

Write $X$ for the matrix of sent signs, with one row per opening and one column per author and slot. Let $Y$ hold the two sums in each bin. Under the copy rule $Y=XC$ for a zero or one incidence matrix $C$. A sign contributes exactly once in each channel at each listener. The three signs from an author have the same bin in the first channel.

The [reader](reader.py) uses a numerical inverse only to propose the answer. It checks $XC=Y$ with integers. To certify uniqueness it also finds an integer matrix $P$ with $PX$ strictly diagonally dominant. A nonzero vector in the kernel would contradict the row for its largest absolute entry. This check needs no statistical assumptions about the signs.

The list of bins in which an author's seal arrives is its address for this comparison. When these lists are distinct, the second channel gives the name of the recipient of each sign. Match its list to the first channel. Require three distinct reciprocal contacts per home. A single order of contacts must work in both calibrations. From this chart alone advance the [copy rule](../../SPEC.md) one contact at a time to predict the order at every receiver.

## 2b · Who can predict the arrivals?

In the calibration releases the two signs use disjoint openings and separate bin permutations. Listeners enter in numerical order until all addresses differ. A separate exhaustive check on the recovered chart asks how few listeners could distinguish the names by those lists alone.

| Homes | First seed | Releases per sign | Listeners used | Distinguishing triples | One example |
| ---: | ---: | ---: | --- | ---: | --- |
| 20 | 50800000 | 76 | 0 through 2 | 960 of 1140 | 0, 1, 2 |
| 80 | 50900000 | 256 | 0 through 8 | 35760 of 82160 | 0, 1, 13 |

No pair distinguishes all names by this method. The smaller panels found by the exhaustive check are retrospective. Both sign calibrations give the same ordered chart on each screen.

On the next 32 openings per screen, supply only the sources' signed triples for the forecast. Compare the ordered sums at each home, including both signs and their product. Check the recipient of each slot independently by matching the terminal page across the reserved openings. All terminal signatures are distinct within each screen. All predicted recipients and additions agree.

| Homes | Sums checked | At the last two homes alone | Misses | Misses if copies always arrive together, by first sign, second sign and product |
| ---: | ---: | ---: | ---: | --- |
| 20 | 23040 | 2304 | 0 | 2962, 3050, 2998 |
| 80 | 184320 | 4608 | 0 | 26006, 25690, 25918 |

The rival uses the authored sum for the terminal sum. Across the 80 receivers and 240 answer slots, the terminal copy arrives one collection earlier in 8640 comparisons, together in 1920 and one later in 8640. The counts at 20 homes are 480, 240 and 480. These are counts on fixed charts. Repeating the opening changes the signs and gives no extra chart samples. The prediction tests transfer of an existing record. No new response at a distant home follows from copying a page.

## Can the contacts predict straight ranges?

The [optimal straight ranges](RANGES.md) use three coordinates even if the readers allow more. The points lie on a sphere. On 80 homes no Euclidean placement can represent every contact distance to within 31 percent. This is a calculation on the recovered routes. A physical range requires a separate calibration.

## Can fixed travel times also explain the three earlier answers?

[Six missing comparisons](PREFIX.md) on 80 homes exclude fixed one-way travel times if every possible signal appears. One change of speeds suffices for the full order with free event times. Two changes suffice and are necessary with equal synchronized marks in the tested class. A restriction on what each home may forward also fits.

## Could a faster signal reach the farthest home?

On 80 homes the recorded answer is eleven collections. [Arbitrary local timing](COMOVING.md) still gives a signal to some farthest partner by collection six on a flat chart or nine on a round or hyperbolic chart if the homes follow the expansion. If the collections are [simultaneous in a flat frame](SIMULTANEOUS.md), even arbitrary motion requires at least fourteen additional comparisons. Neither timing hypothesis is an observer reading.

## Can one observer convert the other's marks with a constant gain?

Count from the local seal as mark zero. The [comparison](trial.py) considers triples of distinct origins whose seals arrive in strictly increasing order at both readers. There are 208 triples at homes 18 and 19 and 39740 at homes 78 and 79. The following triples maximize the minimum error for a straight line through the paired readings.

| Observers | Origins | Left marks | Right marks |
| --- | --- | --- | --- |
| 18 and 19 | 18, 10, 0 | 0, 3, 4 | 1, 2, 5 |
| 78 and 79 | 78, 65, 46 | 0, 3, 4 | 1, 2, 5 |

At left mark three, interpolation between the outside readings predicts four on the right. The right reader sees two. With the left marks exact, a uniform error bound on the right stamps must be at least one mark. Moving both outside readings down by one and the middle one up by one attains that bound. The two readers saw the same *origins* at different deliveries. Different routes suffice to give the mismatch even with equal clock rates. These triples were selected for the discrepancy.

The [timing calculation](CLOCK.md) separates immediate forwarding from the wait for all neighbours. It gives the extra comparisons that would establish a common interval under fixed transmission delays.

## Replay

Use the [pinned kernel](../../pinned.mjs) from the Large Defect Collider. The [driver](journal.mjs) checks complete delivery on each sphere. Each line in the results includes separate SHA-256 digests of the calibration and test outputs. The independent Python settlement chooses ascending, descending or random ready work by seed modulo three. It checks the full journal digest, signs, receipt prefixes and additions before analysis. Replacing the numbers with other preparations requires fresh rank and address checks.

~~~sh
set -o pipefail
d=model/candidate_laws/janus/fields/transit
python -B -m model.candidate_laws.janus.fields.transit.trial "$OPH_REPLAY_KERNEL" | diff "$d/results.jsonl" -
python -B -m pytest -q -W error --confcutdir="$d" "$d"
~~~
