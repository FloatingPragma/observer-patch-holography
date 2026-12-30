# Two reports 512 openings apart

**Calibration check.** [Purchases on the actual long apparatus](WORK.md) change the two contact prices. With those readings the count leaves the optical comparison open.

**1945 counts 1,024 pilot marks between the reports.** With a uniform pilot and up to three periods of relative reporting delay this puts the mean source interval at most 2.0078125 pilot periods, including endpoint uncertainty. The [four fresh messages](../FOUR.md) require more than 2.00785 periods at the exact optical price. Those assumptions cannot all hold if the two installations share the same calibration.

This is level-indexed repair v0.1 in a bounded Level 202 apparatus. The final law remains open. [Plan](MEAN.md) · [Native runs](long_run.py) · [Independent count](mean.py)

## 2a · Keeping the same opening in view

At 62737 take the issues to 62742 as the interval boundaries. Between successive boundaries the book repeats the same six entries. The payments to 63112 immediately precede the boundaries and cause reports through 63201. The four central books begin with N repetitions of these periods.

| Station | Period |
| --- | --- |
| 62737 | 450132 |
| 63112 | 123045 |
| 62742 | 134205 |
| 62832 | 045123 |

The first and last reports use the same local issues and receipts as on the [short line](README.md). The last repetitions at 62737 and 63112 include four more entries for the final reports. Five surrounding stations keep the traffic going. Each pays a neighbour, receives its answer and completes a turn with one extra grant. That neighbour uses two grants. These are supplied reflections with every issue and receipt recorded. No further grant goes to the four central stations. The controllers collect unused deliveries after recording them and limit the number of returns.

The splitter at 63201 answers every report. At 63206 forward only reports 1 and N+1 along the original line ending at 1932. The remaining reports stay recorded. The line uses paid repeaters. At 1945 count payments to 1950 between the two receipts from 1932. The original guided trips at 1950 still take 23 and 24 marks, and their original records agree through the end of those shots.

| Source intervals N | Prompt marks | First report delayed | Last report delayed |
| ---: | ---: | ---: | ---: |
| 8 | 16 | 15 | 17 |
| 256 | 512 | 511 | 513 |
| 512 | 1,024 | 1,023 | 1,025 |

Each row holds with either guide. Losing the last report leaves one timestamp. The reader matches every payment in both directions. An early development collar omitted an incoming door near 62731 and failed that check. The replay grows collars of two and three around the auxiliary stations too. Both give identical books under opposite enumeration.

## 2b · Separating endpoint error from rate error

Let the N source intervals have mean duration M. For report i denote the time from the corresponding boundary at 62737 to receipt at 1945 by Dᵢ. Include the offset between the two issues at 62737 in this difference. The two reports span NM + Dₙ₊₁ − D₁. Allow an unknown phase within each endpoint period. With a uniform period G and 2N intervening marks,

$$2N-1 \leq (NM+D_{N+1}-D_1)/G \leq 2N+1.$$

With N = 512 and $(D_1-D_{513})/G \leq 3$ this gives $M/G \leq 2+4/512=2.0078125$. The same bound follows for N = 256 with at most one period of reporting advantage for the last report. No equality of individual source intervals is needed for the mean.

For the [new-bit comparison](../FOUR.md) to apply, the mean in this installation must represent the priced opening, and the extended pilot must keep the guide's unit. If both transfer at the exact price and the pilot is uniform, the first report must take over $512(0.00785)-1=3.0192$ periods longer than the last. Equal reporting delays are incompatible with those hypotheses even with unknown endpoint phases.

The delay controls measure a change of one count. They provide no independent bound on common drift. The four signed word prefixes agree with the earlier opening, but timing could depend on the preparation or previous history. The exact optical price, the transfer of the source and pilot units, and the stability of report delays are distinct assumptions. The comparison does not fix a proper time, and the rounded optical comparison stays open.

Run `python -IBS mean.py` here. With native dependencies run `python -IB long_run.py` to reproduce the [24 records](long.json.xz) under both enumerations. SHA-256 `cd5b838ff47d8553744e011a30bebc90b281b1118491e84ffb110a98334e3fc8`.
