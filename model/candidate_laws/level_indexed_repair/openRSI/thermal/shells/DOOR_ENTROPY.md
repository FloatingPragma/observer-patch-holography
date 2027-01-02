# Which door sets a spending record?

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** Observer 3 can count new spending records without a grant log. The count recovers the [net fraction](CYCLES.md). Which door sets each record also depends on when the grants arrive. On five undelayed blocks the proposed stationary clocks exclude a mass change proportional to this door entropy.

[Exact replay](door_entropy.py) · [Complete blocks](cycles.json.gz) · [Delayed payments](reserve.json.gz) · [One-unit controls](phase.json.gz)

## The local reading

Use command, shift and route zero, thresholds 113 and 118. At clearance start a counter and its maximum at zero. Add one per issue at 3 and subtract one per receipt. On each issue write its door D and a bit B for a strict new maximum. Compare the two intake priorities separately. They give identical sequences of these pairs for each tested schedule.

The counter cannot exceed all grants to 3 on the interval, since one unit must remain in stock. At final clearance it equals those grants. Every new high adds exactly one. Thus among I issues the fraction with $B=1$ is exactly $f_3=(I-N_3)/I$. Assigning an identity to a particular grant in transit is unnecessary.

Sample the issues uniformly. Write $n_{bd}$ for the two-by-three counts and $n_b$ for their row sums. The proposed reading in bits per issue is

$$
H=H(D\mid B)=\frac{\sum_b n_b\log_2 n_b-\sum_{b,d}n_{bd}\log_2 n_{bd}}{I}.
$$

This is the uncertainty in the door given just the bit. Knowing the issue ordinal fixes the door. This statistic alone has no established interpretation as corrected matter entropy at fixed proper volume.

## Two controls with one more unit held back

Pay X at 3 and $1040-X$ at 10. Delay part of 3's grant until the first service boundary after its kth payment to 8. Use one purchase here. Columns are doors to 8, 10 and collection in that order.

| X | k | Held | New maximum | Other issues | H |
|---:|---:|---:|---|---|---:|
| 312 | 220 | 8 | 112, 196, 4 | 168, 84, 276 | 1.28662–1.28663 |
| 312 | 220 | 9 | 113, 195, 4 | 167, 85, 276 | 1.28874–1.28875 |
| 208 | 150 | 13 or 14 | 77, 125, 6 | 174, 126, 245 | identical |

* **[312](RESERVE.md).** The net fraction stays $312/840=13/35$. Only issue 588 loses its flag and 677 gains it. One uses the door to 10 and the other to 8. Each row transfers one count from a larger to a smaller bin, so strict concavity makes H rise. The first different raw marks at 19 and 40 occur at receipts 93 and 95 respectively.
* **[208](PHASE.md).** Only issue 377 loses its flag and 476 gains it. Both use the door to 8. The table stays fixed. Yet at 40's receipt 61 the raw mark changes from 180 to 177 and at 19's receipt 74 from 207 to 210. The entropy loses information that reaches both endpoints.

## The undelayed source test

Use [104 consecutive purchases](CYCLES.md#why-104-works) of each split without restarting the counter. Each door occurs $I/3$ times. The other row follows by subtraction.

| X | I | New maximum | H rounded to nine places |
|---:|---:|---|---:|
| 2 | 60,390 | 62, 62, 84 | 1.584908397 |
| 3 | 60,477 | 78, 114, 120 | 1.584837864 |
| 4 | 60,564 | 100, 152, 164 | 1.584751916 |

Apply the [stationary comparison](AMPLITUDE.md#the-interval-from-the-records) to these complete blocks and those at 317 and 723. The durations at 19 and 40 are assumed proportional to the square roots of their counts over matched intervals, with fixed station gains. At fixed radii and common $\lambda$ the squared durations have the form $D_X^2(1-2M_X/R_i-\lambda R_i^2)$. Their two independent affine count rows force both $D_X^2$ and $D_X^2 M_X$ affine in X. Here $D_X$ is a comparison normalization.

If $M_X$ were affine in H with any nonzero slope, differencing the ratio of these affine functions would give

$$
\frac{H_2-H_3}{H_3-H_4}=\frac{D_4^2}{D_2^2}>\frac{719}{721}.
$$

Indeed $721D_4^2=719D_2^2+2D_{723}^2$. The observed left side lies strictly between **0.82063 and 0.82064**. This rules out the proposed linear conversion on that clock branch. No assumption about the delayed trials enters the inequality.

The replay bounds each logarithm using rational arithmetic. Remove powers of two to leave $1\le y\le2$, put $z=(y-1)/(y+1)$ and sum $2z^j/j$ over odd j through 23. The omitted tail is between zero and $2z^{25}/[25(1-z^2)]$. Divide by the corresponding bounds for $\ln 2$. Run `python3 -IBS door_entropy.py` here.
