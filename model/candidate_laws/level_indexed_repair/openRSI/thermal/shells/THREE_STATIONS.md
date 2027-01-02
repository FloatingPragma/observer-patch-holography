# One free comparison among 3,414 gaps

**2a and 2b · OW-26 and OW-27.** On the [520 single payments](COMMON_RATES.md), compare consecutive new receipts at A = 5170, B = 4720 and W = 4300. Number the receipts from one on each release. Count the payments along the matched chain between them. With two timing assumptions, **all but 27 durations are proportional to that count**. The others all have the same subtraction. Choosing one time unit leaves one real parameter. [Adding observer 4097](EQUAL_STOPS.md) fixes all 3,414 durations in that unit.

[Exact check](three_stations.py) · [Measured chains](common_rates.json.gz) · [Order comparisons](NEIGHBOUR_CLOCKS.md) · [Why local prices alone leave much more freedom](REPEAT_LEGS.md)

## Which readings can settle the remaining choice?

Use bounded Level 202 opening 1477, stock one, placement zero. Clear the joint purchase of 8192 at 732 and at 2124. On each fresh copy admit one unit at the listed launcher. Keep the original preparations untouched. Use one common comparison unit. The assumptions are

* Each step from receipt at v to the resulting receipt at w has a positive duration fixed across the panel. Allow it to depend on the preceding payer u as well as v and w. Include waiting and handling. Add these durations down the chain.
* At each station independently, every gap gives the same duration by a nonzero nonnegative linear combination of its [contact ball counts](COMMON_RATES.md). Count the closing receipt and omit the opening one. Include the station's fixed conversion in its coefficients. Allow arbitrary time origins.

In units where an ordinary gap of n payments costs n, the exceptions cost $n-d$ for **one common $0\le d\le3$**. They run from new receipt three to four at all three stations on exactly nine releases

$$
3142,3321,3506,3697,4085,4089,4290,4501,4716.
$$

At B on 3142 the five gaps from credit 330 through 335 are $10,30,142-d,22,52$. Thus $139/74\le P/Q\le142/74$ and both limits are attained. For a single reading that determines d without knowing the time unit, compare P with Q, giving $d=142-74P/Q$. On the [split scan](SPLIT_SCAN.md) with U equal to P followed by T equal to Q, the fraction lies between $74/216$ and $74/213$. These are predictions for an added timing instrument.

At W the split scan at 371, 373, 374 predicts **53/55** on 3892 and **7/32** on 3894. Neither depends on d. The weaker order test gave only inequalities. No timing instrument has been demonstrated by these chains.

## Eliminate every payment price

For a station gap form two lists of coefficients. The first counts ordered triples $(u,v,w)$ along the steps in the gap, including the payer into its first station. The second counts arrivals in each ball centred on that station. Each list, applied to its own prices, gives the same elapsed duration.

The [37 signed multipliers](three_stations.py) in CERT add gaps so that **every triple cancels**. Applied to the other lists, the same sum is strictly positive on every ball below the first column and zero at every radius from that column on. The reader checks the integer sums. Radii at and beyond the last column include every arrival used by the corresponding station.

| Station | First possible radius | Full radius on these gaps | Missing payments by allowed radius in each exceptional gap |
|---|---:|---:|---|
| A | 18 | 21 | 14, 8, 3, 0 |
| B | 14 | 19 | 26, 20, 14, 8, 3, 0 |
| W | 16 | 17 | 3, 0 |

Nonnegative weights imply that all weights below the threshold vanish. On the surviving columns the reader checks 1,174 gaps at A, 1,182 at B and 1,058 at W. The grant at 4300 counts as no receipt. Every ordinary gap is full on each surviving column. The table gives all deficits on the others. Thus each station has a scale c equal to its sum of weights and a subtraction D equal to its weighted sum of deficits.

On 3892 take the intervals from new receipt three to six at A and B, and one to four at W. Their triple multisets agree exactly. All are ordinary and have 110 payments. Hence the three c values coincide. On 3321 the corresponding three multisets again agree. Each interval has 348 payments and includes exactly one exceptional gap, so the three D values coincide. The last row bounds $d=D/c$ by three.

**Attainment.** Use full radius with weight $1-d/3$ and one radius less with weight $d/3$ at every station. Price steps ending at 1489, 1493 or 1614 at $1-d/6$ and every other step at one. The reader verifies six such arrivals per exceptional gap and none elsewhere in the tested intervals. All prices remain positive. Even pricing by destination alone attains the entire range. The theorem fixes consecutive durations on this panel up to d and scale. Many profiles and unmeasured contact prices may give the same readings.

## A free sharp clock would fail

At B on 3142 the first two gaps have ratio 1 to 3. At A on 3892 they have ratio 3 to 1. In either case a [free sharp three-level sector clock](MISSED_TURNS.md) cannot advance by one sector at every receipt. Tripling a one-sector lag would return its ray. This excludes their joint realization with both timing assumptions even when the unobserved turn counts are unbounded.

There is a quantitative version. Use a fixed three-dimensional free unitary clock, a common initial preparation and a fixed detector on fresh copies stopped at the three receipts. At least one sector error probability is **at least $1/324$**. To see this, let V be the evolution over the shorter gap. Purify the state at the first stop if needed and write $m_j$ for the expectation of $V^j$ there, acting trivially on the purifying system. The three pairwise absolute overlaps are $|m_1|,|m_3|,|m_4|$. Write $z=\det V$, $s=\operatorname{tr}V$. Cayley–Hamilton gives

$$
m_3=s m_2-z\bar s m_1+z,\qquad
m_4=s m_3-z\bar s m_2+z m_1.
$$

For $\delta$ the largest overlap, the second equation gives $|s m_2|\le (2+|s|)\delta$. The first then gives $1\le(3+2|s|)\delta\le9\delta$. If each error is at most e, each pairwise overlap is at most $2\sqrt e$ by splitting the inner product using the effect for the first of the pair and its complement and applying Cauchy–Schwarz. This proves the bound. It assumes the exact timing ratio. A known error in the accumulated unitary would have to be added. The native receipt dial can still advance at every credit. The independent split scan only needs repeatable response with measurable contrast.

Run `python3 -IBS three_stations.py` in this directory.
