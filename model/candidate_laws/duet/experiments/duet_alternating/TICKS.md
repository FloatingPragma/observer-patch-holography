# Can an observer calibrate its partner without counting the offers?

**Yes, under independent endpoint replies.** This [secondary analysis](TICKS_PLAN.md) of [Duet Alternating](README.md) uses the paid [return records](returns.json.gz). Only ticks through completed payments enter the fit. Two homes need no common scheduler count. The final law remains open.

## 1 · Substrate

On each trip from 17 to 5 the holder takes one additional half to a chosen neighbour. It retries the same contact until paid. On each refund the holder takes the same half back by five prescribed hops. At either background the payer always has one extra half and the recipient has the ordinary price. A refusal changes neither the prices nor the upper rays. The choices use a separate stream from all the gate answers. Thus we can condition on the complete list of contacts without selecting for the speed of payment.

## 2a · Observer measurements and effective fields

Call the payer's ready probability $p$ and its partner's $q$. On the payer's own list keep one mark whenever it is ready, through the shared payment. Each retained mark completes the payment with probability $q$, independently of past marks. Consequently the payer sees a geometric number of ticks with mean $1/q$. The partner sees mean $1/p$. This recovers each probability from **the other clock**. It does not infer a rate per second.

Through $n$ payments let the opposite clock count $t$ ticks. The estimate is $n/t$. Bound the rate by inverting the negative binomial distribution. The probability of completing by tick $t$ equals the probability of at least $n$ successes in $t$ trials. The other tail requires fewer than $n$ successes through tick $t-1$. [The reader](ticks.py) uses the corresponding two beta quantiles. The two tick totals can be dependent. Use a union bound with two tails at $0.01/(2\cdot24)$ each. The 24 comparisons comprise sixteen rate intervals, four refund forecasts, two joint wait forecasts and two equal-rate tests.

| Extra halves per home | Outward payments | Payer ticks | Recipient ticks | Inferred payer rate | Inferred recipient rate |
| --- | ---: | ---: | ---: | --- | --- |
| 0 | 41,890 | 42,865 | 43,549 | 0.9585–0.9651 | 0.9746–0.9798 |
| 16 | 29,815 | 39,319 | 39,888 | 0.7397–0.7551 | 0.7505–0.7659 |

The table rounds outwards. The [full results](ticks.json) also give intervals for the first hop and last hop separately, with disjoint endpoints, and for the refunds. The ordinary face calibration lies in the corresponding outward intervals. Taking ratios across backgrounds and intersecting the two allowed sets for a common factor gives 0.7665–0.7859. Each of the five informative signal comparisons admits this whole range. This is a consistency check with the earlier experiment, whose separate error budget still applies.

The ordered counts with only the payer ready and only the recipient ready are 975 and 1,659 at the lower background and 9,504 and 10,073 at the higher. Conditional on the number of such replies, equal rates would make each direction equally likely. The exact two-sided probabilities are below $8\,10^{-41}$ and $5\,10^{-5}$ respectively. The second rejection uses the paired outcomes. The separate intervals there overlap. Dropping every refusal instead gives equal apparent rates of one.

## 2b · Observer comparison

For each refund use only its prescribed length and the rates fitted before opening the refund marks. The five contacts run in the opposite direction to the overall trip. Bound the total ticks by the negative binomial quantiles at the two allowed rate limits. No rate per return path is fitted.

| Background | Refund transfers | Payer prediction | Observed | Recipient prediction | Observed |
| --- | ---: | --- | ---: | --- | ---: |
| 0 | 6,115 | 6,204–6,321 | 6,275 | 6,285–6,440 | 6,353 |
| 16 | 4,315 | 5,491–5,906 | 5,691 | 5,566–5,996 | 5,726 |

There is an exact ambiguity. Multiply the probability of every answer with at least one tick by the same $c$ between zero and one, excluding zero, and give the rest to a joint wait. Every sequence with the silent attempts erased has the same distribution as before. Both actual ready rates per attempt scale by $c$. The endpoint independence premise is essential for their separate identification.

A further record can break this ambiguity. Let $u=p+q-pq$. Conditional on the number of nonsilent attempts, the number of joint waits follows the failures before that many successes at probability $u$. This follows by generating the presence of a tick first and then its direction independently. The final success in a payment is always nonsilent. Use the same outward intervals, since the fitted rates require only the nonsilent sequence. The predicted joint waits are 14–73 and 2,807–3,645. Opening the replies with no tick gives 40 and 3,247. At $c=1/2$ the corresponding predictions start above 43,000 and 54,000.

The comparison constrains missed questions. Inserting a variable interval with no question and no other registered change still leaves every record used here identical. No free travelling hand, independent range or proper duration between matched events follows from this calibration.

Run `python -m model.candidate_laws.duet.experiments.duet_alternating.ticks` and `python -m pytest -q model/candidate_laws/duet/experiments/duet_alternating/test_ticks.py` from the repository root.
