# Can a home see a signal that misses it?

**Janus Scatter · alternating control · 2a and 2b.** Homes 19 and 20 can each measure a correlation which the law predicts will change with a distant launch. Neither resolved it in these releases. Other homes can check the routing mechanism. One of eight forecasts for that check failed. A separate repeat agreed with the original prediction. The final law remains open.

[Plan](PASSAGE_PLAN.md) · [Reader](passage.py) · [Results](passage.json) · [Repeat plan](REPEAT_PLAN.md) · [Repeat](repeat.json) · [Tests](test_passage.py) · [Limits for any local reader](VISIBILITY.md)

## 2a · A measurement at one home

The [Universes experiment](https://universes.floatingpragma.ai/) starts with an astronomer's observations and asks which additional assumptions turn them into a distance. Start here with the strength of a return. Hold the contact chart fixed. Change the launch at home 4 by selecting the opposite first pulse on the same negative opening contact 14. The other second signs stay positive. Neither sign path ever reaches 19, 20 or any of their neighbours. Both observers set aside forwarded openings, which would disclose the answer.

Take a path $a,b,c,d,e$ from the table, or its reverse. Both ends are neighbours of the reader.

| Reader | Path | Direct words used |
| ---: | --- | --- |
| 19 | 17, 10, 11, 8, 16 | Receipts 3 and 7 |
| 20 | 1, 3, 2, 22, 23 | Receipts 3 and 7 |

On receipt 3 read the second signed direction sent from $a$ towards $b$ at entry 2. On receipt 7 read the first signed reply made by $e$ on the input from $d$ at entry 6. The detector returns their dot product. It never uses the intervening authors' decisions. The supplied contact chart tells it which slots to read. A reverse reading uses the opposite order of homes on the same dates.

Independently, let the three intervening authors check whether their turns at entries 3, 4 and 5 carried the direction along this path. This event is about the route of comparison inputs. It does not require the signed directions to remain unchanged.

## Predictions before opening the records

Given the isolated launch, each intervening author takes the positive turn with probability $3/4$ if its preceding receipt included the negative and $1/4$ otherwise. The [mask argument](DIRECTIONS.md#what-reaches-the-reader) also gives independence under ideal draws. The three required turns fix a path probability $p$. Exhausting the eight continuations shows that just this path connects the specified slots.

There are two directional comparisons per intervening author and one at the end. Each has conditional mean equal to its input divided by three. Conditional on the routes, any other departure slot has an independent uniform direction. Hence the predicted mean dot product is $p/3^7$. The [joint record bound](VISIBILITY.md) derives this result for arbitrary return lengths.

In units of $1/64$, the forward and reverse probabilities for home 19 are $(9,27)$ with the negative tag and $(27,1)$ with the positive tag. At 20 they are $(27,1)$ and $(1,3)$. The ratio of forward to reverse means thus changes by a factor $1/81$ at 19 and $81$ at 20, taking the negative preparation over the positive one. These predictions disagree with any common multiplicative gain for both directions at a home, even with separate fixed gains for the two directions. Offsets and preparation-dependent directional calibration are outside that comparison.

## What the two readers and the three authors found

Each line uses 1,024 bookings. The local column is the mean dot product. The counts come from the separate authors' control. The log lead compares the predicted probability with that for the opposite tag, using natural logarithms. A positive lead can coexist with a failed test of the predicted rate.

| Reader and path | Tag | Local mean | Expected count | Observed | Two-sided probability | Log lead |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 19 forward | − | 0.023947 | 144 | 130 | 0.22281 | 211.58 |
| 19 reverse | − | 0.008304 | 432 | 435 | 0.87305 | 1120.21 |
| 20 forward | − | −0.003366 | 432 | **382** | **0.00164** | 917.33 |
| 20 reverse | − | −0.014624 | 16 | 15 | 0.93193 | 16.07 |
| 19 forward | + | 0.004810 | 432 | 418 | 0.39323 | 218.99 |
| 19 reverse | + | 0.011306 | 16 | 20 | 0.37219 | 468.43 |
| 20 forward | + | 0.011130 | 16 | 17 | 0.86807 | 479.91 |
| 20 reverse | + | −0.007479 | 48 | 56 | 0.26924 | 30.29 |

For independent ideal releases, Hoeffding's inequality for readings in $[-1,1]$ and a union bound give simultaneous 95% half-width $\sqrt{2\ln(320)/1024}<0.106143$. Every local interval includes zero and the prediction. The largest predicted mean is below 0.000193. Dividing the noisy means would not measure the predicted ratios.

For each count use twice the smaller inclusive binomial tail, capped at one. With the planned cutoff $0.05/8$, **the eight-count check failed**. The first 1,024 negative books gave the same digest on reopening. Counting the previous mask majorities independently recovered the same 382. All three individual turns occurred less often than expected in that batch, with counts 738, 747 and 762 against 768 each.

## Independent repeat of the failed comparison

The [repeat](repeat.py) checked only home 20's forward route for the negative tag, with 4,096 disjoint bookings. A, B and C denote the required turns by 3, 2 and 22 respectively. Every turn was recovered from the masks preceding it and compared with its published route.

| Required | Expected | Found | Two-sided probability |
| --- | ---: | ---: | ---: |
| A | 3072 | 3083 | 0.70669 |
| B | 3072 | 3032 | 0.15494 |
| C | 3072 | 3104 | 0.25530 |
| AB | 2304 | 2266 | 0.23765 |
| AC | 2304 | 2340 | 0.26343 |
| BC | 2304 | 2289 | 0.64751 |
| ABC | 1728 | 1717 | 0.74029 |

None crossed $0.05/7$. The triple count gives a log lead of 18.306 for $27/64$ over $382/1024$. These releases favour the original rate over a sustained shift to the first frequency. They do not establish the cause of the miss. The two samples remain separate. The probability statements concern ideal draws. Seeded replays test implementation and reproducibility.

## 2b · What could the observers infer?

The same chart and the same number of intervening comparisons suffice for different predicted return strengths. The other authors' records give a specific explanation through their turns. A change of distance, a clock delay or curvature cannot be inferred from this contrast. There is no independent ranging instrument here. These are repeated preparations, with no assumption that one observer experiences all bookings on one clock.

## Replay

Use the [Collider checkout and extensions](README.md) with its kernel path in `KERNEL`. The [seed definitions](PASSAGE_PLAN.md) and [repeat selection](REPEAT_PLAN.md) fix the bookings. Both programs verify every full book against independent Python settlement, including first deliveries and final receipts. The digests cover the ordered canonical records with one line feed per booking.

```sh
m=model.candidate_laws.janus_scatter.alternating
python -B -m "$m.passage" "$KERNEL"
python -B -m "$m.repeat" "$KERNEL"
python -B -m "$m.analysis"
python -B -m "$m.visibility"
```

Compare the first two outputs with the two result files above. In each tag group the four rows are 19 forward, 19 reverse, 20 forward and 20 reverse. The angular bins are $-1,-1/\sqrt5,1/\sqrt5,1$. In the repeat the index is a three-bit mask of successes, with A in the lowest bit. The [analysis](analysis.py) uses the stored counts for its exact tails.
