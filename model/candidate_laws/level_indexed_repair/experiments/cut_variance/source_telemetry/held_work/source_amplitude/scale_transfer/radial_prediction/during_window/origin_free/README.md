# Can the receivers move the zero on their clocks?

Yes. On bounded Level 202 openings 1500 and 1504, each of observers 13 and 41 sends a separately funded probe. Each recipient reports the type of entry immediately before the probe arrived in its own book. Pair these two reports with the callers’ selected doors. Across all 32 calibrated source profiles this suffices to recover the variance of the summed source readings from the distribution of the paired reports. Relabelling each observer’s clock independently, even on each run, preserves all four reported labels. Every one of the 1,024 copies shared by caller and recipient carries the same five-bit payload, 31. [Source profiles and original measurements](../README.md#which-probe-records-measure-an-intermediate-source-amount)

| What the two callers and recipients report | Source variance from arbitrary mixtures of the 32 profiles |
|---|---|
| Current ticket identities and payloads | Identical detector distributions at variances 4 and 3 |
| Selected doors and both endpoints’ credit counts since their previous shared ticket on that contact | Identical detector distributions at 17/9 and 11/6 |
| Immediately preceding recipient entries alone | Identical detector distributions at 5/3 and 2 |
| Selected doors and preceding recipient entries | Recovered, rational score range 2268/37 |
| Selected doors and number of receipts on each incoming slot since the preceding shared ticket | Recovered, rational score range 76/3 |

The preceding entry records an issue through a local door or a receipt through a local incoming slot. On opening 1500, placement 2, observer 13 sent the same consecutive tickets, 638 and 639, through door 1 in both preparations. It counted two local credits between them in each. Observer 4 counted two or three. Immediately before receiving 639, it issued through its own door 0 or door 1. At the level of populations, two explicit mixtures agree on the whole joint distribution of both probes’ doors and both endpoints’ credit intervals. Their distributions of doors and preceding entries differ by 1/8 in total variation. Ordinary recorded traffic therefore explains a source distinction that the two counted intervals alone lose. [Matched comparison and exact certificates](results.json)

Calibration uses sixteen equally weighted donor placements per profile. The verifier selects independent detector histograms without their source amounts, calibrates one rational score per outcome on those rows, then predicts the withheld rows. The preceding-entry reader withholds 1504/11. The slot-count reader withholds 1500/13, 1504/7 and 1504/11. Every withheld source variance is one. These are internal checks on archived profiles. Linearity extends the score to any mixture because each component has zero mean on the independently measured signed source. A total-variation error ε in the measured histogram changes the mean score by at most ε times the stated score range. Individual shots provide statistical evidence.

The detector uses matched payments and locally recorded order. Connecting this source variance to physical mass, elapsed proper time, ranges, or light bending still requires an independently calibrated implication. Replay with standard Python using `python3 -ISB read.py`. [Verifier](read.py)
