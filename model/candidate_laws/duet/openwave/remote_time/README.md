# Can separate senders predict one another's clocks?

**Yes, with memory.** In [Duet](../../SPEC.md) a travelling reserve half carries evidence about a hand that stays at home 13. A single set of payment probabilities and two timing comparisons identifies a rule for all 16 exterior senders. It predicts the return direction, the sender's ticks and each relay's mean time holding the half. Forgetting the preceding payments gives a measurable contradiction at probability resolution, even if each relay gets its own waiting law.

These are finite implications on the settled twenty-home sphere. The smallest probability in the reconstruction is about $1.78\times10^{-20}$. The check uses inputs rounded to **60 decimal places**. This resolution is sufficient. There is no claim a short simulation could achieve it. The [archive](#what-the-archive-can-check) tests a control with a different opening. The final law remains open.

[First comparison](PLAN.md) · [Payment sequences](WORDS.md) · [Location and static control](LOCATION.md) · [One rule from returned payments](INVERSE.md) · [Independent check](audit.py)

## 1 · Substrate

All loads are single and the links are blank. Each home has reserve three. Give sender $A$ one more half. Keep the lower hand at $b=13$ with initial weights proportional to $(1,e^{-1/16},e^{-1/16})$ in score order. Set the other hands to the first upper vector. The preparation and the offer lottery are supplied. The face and load repairs have already settled. No load or writing changes. Every allowed payment moves the only spare half. The hand stays at 13 and can still turn on an approved load contact.

The three partners of 13 are 12, 14 and 18. Use each of the other 16 homes as sender in turn. Start afresh for each trip. Keep all offers through the first payment out of the sender and the first payment back, however many times each home waits. No intervening route is scheduled. After conditioning on the name of the first recipient the source still has its initial mixture. Until launch, all three partners of the source are empty. No launch question involves 13. Summing the other replies preserves the mixture because its ready part is proportional to the identity and the quiet turns preserve that part.

## 2a · Observer measurements and effective fields

Each payment appears on both local lists. Follow it from the receiver to its next payment out. The unique spare makes the match unambiguous. For each launch name, retain three readings.

* The sender records the **return name**.
* The sender counts **ready answers** after launch through receipt. Include answers with a waiting partner.
* Each relay counts **personal questions** after each receipt through the payment out. Add all its stays. A missed relay contributes zero.

No question outside a holding interval enters the third count. No time ordering of disjoint events is needed. The [reader](reader.py) can infer the third mean from the first two readings and the contact and rate calibrations. In the other direction, the [inverse](INVERSE.md) learns one set of updates around home 9 and predicts **all three**. The first-return tables never enter that fit.

### A clock gap without an input clock rate

The [design](WORDS.md) allowed independent upper calibration. As a further test remove it. In addition to ordinary payment sequences retain two probabilities at 13. One requires immediate repayment, the other an approved face question first. The reader receives neither hand operators nor angles, scores, prices or initial mixture weights. It uses the contact map, the specified classes of hand, uniform offer weights and the multiplicative price rule. These are probabilities of complete patterns given a launch, with misses counted as zero.

| Recovered reading | From the probabilities |
| --- | ---: |
| Upper approval when empty | 0.9764098272813 |
| Upper approval when carrying the half | 0.9463688550704 |
| Two lower approval rates while holding | 0.8035225736891 and 0.8553453273074 |
| Relative angle per approval, principal branch | 0.0625000000000 |
| Log ratio of the two lower rates | 0.0625000000000 |
| Twice the log ratio of empty to holding upper rates | 0.0625000000000 |

Within the exponential rule, the last two readings give a gap of **one work unit**. Relating the angle to energy also uses the phase convention and choice of branch. These are consequences of the same law. The common response is a hand transition. A shift in the absolute energy assigned to opposite signs can preserve the [payment comparisons](../radar/PARTITION.md). There is no measured rest mass of the travelling half or electron identification here.

## 2b · Observer comparison

### One source, different journeys

With independent openings, compare a trip launched from 6 to 16 with a trip launched from 16 to 6. Sum the mean holding questions for each listener over the two trips. The [five listeners](LOCATION.md#five-readings-locate-the-source) 2, 7, 15, 0 and 1 locate 13 among all twenty homes, allowing absolute error $3\times10^{-9}$ per sum. No listener shares a question with 13. With the source fixed, three of those listeners predict the sums at all other homes except 13. This agreement uses a harmonic equation on the contact graph. It gives no physical radius by itself.

The static comparison gives a different prediction. Allow any fixed linear response at the three source contacts, including a directional response, with a separate residence coefficient for each. Fit sender 0 alone. The following rows withhold the other senders. The column headed memory uses the payment inverse. The last column comes from the direct Duet calculation.

| Launch | Reading | Static | Memory | Direct |
| --- | --- | ---: | ---: | ---: |
| 2 → 9 | Return via 9 | 0.633941720630 | 0.633941717352 | 0.633941717352 |
| 2 → 9 | Sender ticks | 550.872793069 | 550.872801417 | 550.872801417 |
| 2 → 9 | Questions at 13 with the half | 35.649220243 | 35.649221799 | 35.649221799 |
| 9 → 18 | Return via 18 | 0.639890377823 | 0.639890139387 | 0.639890139387 |
| 9 → 18 | Sender ticks | 546.040593919 | 546.040932575 | 546.040932575 |
| 9 → 18 | Questions at 13 with the half | 39.865844664 | 39.865886377 | 39.865886377 |

Across 48 launches the [interval check](certificate.py) and [inverse check](audit.py) agree to within $10^{-14}$ on all 144 return probabilities, $10^{-11}$ on 48 sender means and $10^{-12}$ on the 912 other-home question means and 48 source tick means. These are absolute bounds on the calculation. The comparisons use different observables of a known law. They do not test against independent measurements of our universe.

### Can 13 tell the launch directions apart at one price?

Home 9 separates trips by first recipient. Home 13 sums its approvals and questions **only while holding** the half, so every retained question has the same price. Compare the ratio of totals in each group. Trips missing 13 add zero to both sums.

| First recipient | Mean holding questions at 13 | Mean ticks at 13 | Ratio of means |
| ---: | ---: | ---: | ---: |
| 2 | 20.9500191335 | 17.5423518287 | 0.83734299796720 |
| 18 | 39.8658863769 | 33.3815171787 | 0.83734541515193 |
| 19 | 28.4655717389 | 23.8354383472 | 0.83734268771782 |

The last two ratios differ by more than $2.72\times10^{-6}$. The pooled ratio over the equally likely first names is 0.83734397836973 at **every** sender. The [occupation identity](../radar/REVERSAL.md#why-the-means-agree) gives the initial thermal mixture during the pooled stays. It does not give that mixture separately for each launch. The changed ratio therefore tests memory at fixed price. Assigning a single rate to the occupied source misses the direction dependence.

### What the archive can check

The [four earlier streams](../radar/PAIRED.md) start with upper hands **everywhere**. Each keeps 128 complete trips. The half pays any one neighbour with equal probability on departure. Write $d,q$ for the empty and holding upper rates. One stay has mean $153/(6dq)$ load or face questions, since those offers have total weight 153 and payments have weight $6dq$. Each such question at the empty sender gives a tick with probability $d$. A trip has 19 stays in expectation. The opposite home, five contacts away, has one expected visit for every launch name by the [grounded inverse](LOCATION.md). These counts omit reserve questions. Only this table uses that restriction.

| Mean per return | Predicted | Recorded | Sample standard error |
| --- | ---: | ---: | ---: |
| Return through launch partner | 0.63333 | 0.64648 | 0.02115 |
| Visits to opposite home | 1 | 1.14063 | 0.11038 |
| Sender ready count | 511.96 | 529.15 | 31.15 |
| Opposite home holding questions | 27.60 | 31.77 | 3.42 |

Errors use the sample deviation across the 512 complete returns divided by $\sqrt{512}$. In this upper preparation a return restores the rates and future trials use fresh offers. The [archive reader](audit.py) uses the original summaries, with decompressed SHA-256 `d6d3fb730e7c8d556a09268a633e49fd5b560f7a0927aa807229afd62873a9e5`. The sample provides no test of the small remote contrast at the lower preparation.

### Does the result require gravity?

A local memory coupled to the ordinary offers predicts the full comparison. Even an observer with the precision to see the static prediction fail could still explain the clocks by that mechanism. The residence of a spare in a receiver, the ticking of a stationary hand and the elapsed proper time of a freely moving body are different claims. Gravity needs an independent scale, source calibration, trajectory and clock relation on those same records. The result changes no OpenWave standing.

A [separate bound on phase loss](LINE.md) covers every finite reserve total on these settled clocks. It tests a fresh reading after a delay, with all intermediate answers omitted. The payment inverse above keeps those answers. On a [different preparation](../radar/FLIGHT_LEGS.md), the interpretation of individual payments as flights of positive duration fails for clocks with uniformly bounded positive periods on indefinite continuation.

With the [full intervening record](RECOVERY.md), the upper doublet admits exact inverse transport. A universal clock step that survives the same inverse on every route must be scalar on that doublet. The lower hands have a separate limit even for a decoder that uses the whole record.

A [calibration on direct trips](POLARIZATION.md) uses repeated upper preparations to predict the response on detours. The endpoint detector can read an orientation even when approvals contribute only a common phase.

### Reproduce

Run from the root with the pinned dependencies. The last command checks the earlier four streams and replays the first circuit of each on the original instrument.

~~~sh
python -m model.candidate_laws.duet.openwave.remote_time.audit
python -m pytest -q model/candidate_laws/duet/openwave/remote_time
python -m model.candidate_laws.duet.openwave.radar.paired --replay
~~~
