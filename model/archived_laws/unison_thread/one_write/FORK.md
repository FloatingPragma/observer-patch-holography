# One return, two different routes

**Observer 397 has exactly the same version at close 55 after a journey of four transfers and after one of eight. Its next version distinguishes them.** This is a finite ambiguity for a particular observer at a particular time. The two histories can be told apart when more records arrive. A decoder that assigns a unique path on the strength of the earlier return alone will be wrong in at least one preparation.

[Plan](FORK_PLAN.md) · [Runs](fork.json) · [Reader](past.py) · [Records and probabilities](past.json) · [Lean](Fork.lean) · [Replay](REPLAY.md)

## 1 · Change one earlier reading

Start from the [free L3 history](LARGE.md). On write 54, change just the closing measurement error on 394–441. The [instrument control](fork.py) takes an independent standard normal conditioned above five before the ordinary noise scaling. The original stream advances. This deliberately rare fluctuation replaces the reported −0.10626 by 9.08052. Through 54 the loads, ballots, all contacts, hand signs, opening pairs and loop reports agree. Only versions at 394 and 441 change at 54. The [version rule](../../unison/versions.py) imports the previous versions of the neighbours. Hence 397, a neighbour of 394, still has the original version at 54.

On 55 the aperture for the test is 397's second contact, with 394. The changed meter lets 394 meet 441 first. Keep all offers in one repeat. In another reverse only 394–441 on 55. In a third reverse both 394–441 and 440–392 on 55. All three execute Thread from initialization until consent. The meter-only repeat takes 850 active writes. Both short routes take 1,179.

## 2a · A finite forecast and its information requirements

The delivered records through **54** at the eleven relevant homes identify the complete input to this question. The [reader](past.py) calculates the ranking from prior loads, closing readings and ballot, traces the input contacts backwards, then checks the predicted appointment lists against the recorded lists on 55. The only non-single in that input is a vacancy at 441. For a new ordinary opening of 55, each independent pair has equal chances of its two orders. With a single vacancy, a contact replaces the two probabilities of holding it by their mean. This follows by conditioning on which endpoint holds the vacancy. It needs no independence between endpoint loads.

| Prior records | How 397 could receive the vacancy in the second slot | Chance of word 28 with fresh offer orders |
|---|---|---:|
| Original | 441 to 443 to 440 to 392 to 395 to 394 to 397 | 1/64 |
| Changed meter | Short passage, or the long passage after missing the shortcut | 17/128 |

On the short path the vacancy goes from 441 to 394, stays there against 395, and goes to 397. This requires three independent directions. If the first transfer fails, the six original directions can still succeed. Thus the chance is $2^{-3}+2^{-7}$. [Lean](Fork.lean) checks both logical conditions from the contact rule and the arithmetic. These are conditional predictions under fresh offers after the two identified priors. The selected repeats do not estimate these probabilities.

At close 54, 397 has the same local record in both cases. Any one number computed from that record differs from at least one of the two complete-information probabilities by at least $15/256$. If the observer knows a laboratory mixture with probability $q$ for the changed prior, its own forecast is $(2+15q)/128$. The experiment supplies no natural value of $q$. This result concerns missing information. It allows a probabilistic effective description with a correctly specified preparation.

## 2b · What arrives, and when?

In the three repeats 397 launches on 54 through 394 to 441. With the changed meter alone the original long route succeeds. With either short setting the vacancy comes straight back via 394. Those four-transfer journeys bypass 440. At 397 the partners on 55 are 389, 394 and 399, the words are 40, 28 and 10, and there is no hand sign. The two opening columns, three loop readings with four components each, three electrical closes and consent flag are identical.

| Comparison | Through 54 at 397 | Version at 55 | Version at 56 |
|---|---|---|---|
| Original vs changed meter alone | Same | Different, via 394's version at 54 | Different |
| Changed meter alone vs short | Same | Same, including imported versions | Different |
| Short vs short with remote reversal | Same | Same | Same |

The **middle** comparison is the route ambiguity. All inputs to 397's append at 55 agree. At 56 it imports 394's version from 55. That neighbour's words are **30, 28, 12** on the long route and **28, 10, 12** on the short route. The first says 394 kept its single when meeting the vacancy at 441. The second says 394 took the vacancy then. With the two prepared alternatives known, this comparison decides the path exactly. The arrived version reference distinguishes the cases against their commitments. Reading the contents requires the referenced record, available in the final delivery.

### How informative are 397's own meters on 56?

The [local comparison](distinguish.py) uses [fifteen readings](distinguish.json) in the middle pair. The contact words, partners, offers, sign and flag at 397 agree again. Its loop and closing reports now differ. The two full runs share every detector draw on 56, so subtraction gives the difference between means conditional on the two preparations and the same further inputs. The mean difference divided by the noise standard deviation has norm 0.29518 for the loop readings and 0.07000 for the closes.

For a new reading of these **two meter families only**, hold those inputs fixed, give the two templates equal prior weight and grant an ideal reader knowledge of both means. The calibrated independent Gaussian errors have variance three. Projection on the mean difference then gives a separation of 0.30336 standard deviations. Optimal single-trial accuracy is $\Phi(0.30336/2)$, about **56.03%**. This is a calculated limit for that instrument and preparation. It is neither an empirical success rate nor a bound on all future measurements. The neighbour comparison supplies different information.

The lesson for a physical interpretation is precise. Return time, carrier identity under repair and even the full receiving version on return can agree across histories with different itineraries. Test a range or directional prediction against a later, independently identifying record. Keep both possible routes until that comparison arrives.

## Can the same receiving version imply opposite timing verdicts?

Yes, for the [transfer-only placement test](location.py). This is a retrospective consequence of the two measured itineraries. The meter control changes nothing in the two early writes that set the ruler. The long route still runs through 440, so its required travel exceeds 3.789 periods throughout the retained radius range. The entire budget is two.

The four transfers on the shorter route use only homes 397, 394 and 441. Their triangles share chart vertex 153. The [explicit construction](location.json) puts each transfer on the common edge of its two endpoints, one thousandth of the way from that vertex to the next before radial normalization. Put both ends of the interval at the corner and allow a pause there between the two pairs of transfers. Even at the largest retained radius the chords cost less than 0.010 in each of the two periods. Positive waiting time can fill the rest. This construction only places transfer events. It does not locate every other contact, require stationary point detectors, give a lower bound on actual travel or furnish a spacetime for the whole history.

Thus with the same ruler and the same receiving version at 55, one itinerary violates this travel constraint and the other admits a placement. Any proposed deterministic verdict using only that version must return the same answer for both. **Deferring the verdict and retaining both routes works.** In this two-route class one binary distinction suffices once 394's record is available, namely whether its first contact on 55 took the vacancy. No extra dynamical memory rule was needed to obtain it.
