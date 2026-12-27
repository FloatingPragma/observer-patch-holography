# Can fresh directions alone locate the moving signal?

**Janus Scatter · alternating control and Routed · 2a and 2b.** A single release and a repeated preparation have different limits. Without the openings or the first comparison, even a reader given all later route choices in addition to the fresh directions cannot identify a uniformly unknown alternating launch with success above 0.661. With 256 repeated releases each group can test the location from the directions alone.

[Plan](DIRECTIONS_PLAN.md) · [Reader](directions.py) · [Releases](directions.json) · [Checks](test_directions.py)

This test concerns an effect on fresh answers beyond the [encoded sign products](README.md). The preparation, common chart and correlation between successive tags are supplied. The final law remains open.

## What reaches the reader

Use one negative incoming sign and no others. At home $h$ on entry $r=2,\ldots,11$ record the three incoming signed directions $p_i$ and the three fresh first signed replies $a_i$, in contact order. A signed direction is a request kept or reversed according to the verdict. The extractor uses the routing envelopes to locate the reports. The reader receives only these six directions. The opening, first comparison, individual pulses, tags, routes and forwarded copies are excluded.

Let $s=+1$ when the negative reached this home on receipt $r-1$, and $s=-1$ otherwise. Given its preparation the path is fixed. With at most one occupied output the [mask calculation](COST.md#how-to-encode-it) gives four equiprobable second-page sign triples with product $-s$. Their majority $\delta$, used for the next comparison route, has mean $s/2$. This also holds under Routed. Conditional on the preparation these route draws are independent across homes and entries from entry 2 on. The unoccupied masks are freshly fair and the occupied tag evolution does not depend on them.

Under ideal draws the opening signed directions are independently uniform even after the initial tag is chosen. Once the routes are fixed, each comparator applies the same doubly stochastic kernel to one incoming direction. The slots are permuted between entries. Thus the incoming triple at any one site remains independently uniform given all routes. This argument makes no assertion of independence of the directions **between** entries.

## A limit on a single release

Allow all 480 alternating launches, equally likely. Give an enlarged reader every route from entry 2 through 11. Even then the initial incoming directions at entry 2 are uniform given the routes. All later directional reports can be generated from those inputs and the disclosed routes using fresh comparison draws independent of the launch. The bound covers any reader of those directional reports. It does not cover individual pulse signs, opening records or the first entry's routes.

Compare with a common distribution $Q$ in which each route independently takes the positive sense with probability $1/4$. For each proposed launch precisely ten sites, one at each date, change this probability to $3/4$. The likelihood ratio is $3^{2k-10}$, where $k$ counts the positive routes on that path. Its distribution is the same for every launch, with $k$ binomial with ten trials and parameter $1/4$ under $Q$.

The reader can name at most one launch. Its average acceptance probability under $Q$ is at most $1/480$. For a fixed acceptance budget the largest success comes from accepting the largest likelihood ratios first and randomizing on the last tie. Moving budget from a smaller to a larger ratio cannot decrease the success. The resulting success bound is concave in the budget since the next likelihood ratio only decreases. Averaging over launches therefore gives at most the value at $1/480$, even when the budgets differ. The [exact sum](test_directions.py) gives $0.660662841796875$.

## How repetitions recover the path

Take a fair route as a reference for **one** home and date. The conditional density of the new answers relative to independent uniform directions for route $\delta$ is
$$
B_\delta=\prod_{k=0}^2(1+p_{k-\delta}\cdot a_k),\qquad
X=\frac{B_+-B_-}{B_++B_-}.
$$
Under the fair reference, $X$ is the conditional mean of $\delta$ given the directions. The two signal hypotheses multiply the reference probabilities by $1+sX/2$. Sum $\ln(1+X/2)-\ln(1-X/2)$ over bookings. A positive sum forecasts one arrival, a negative sum none.

The following second moment gives a bound without fitting any scores. Write
$$
Y=\sum_k (p_{k-1}-p_{k+1})\cdot a_k.
$$
The twelve directions have zero mean, second moment $I/3$ and vanishing third moment. Given the inputs and route, each answer has mean $p_{k-\delta}/3$ and second moment $I/3$. Thus $\mathbb E[XY]=\mathbb E[\delta Y]=1$. Each summand of $Y$ has second moment $2/3$. Two different summands have product mean $1/9$. Indeed their conditional means are $\delta(1-p_{k-1}\cdot p_{k+1})/3$ and the two distinct input dot products have zero product mean by conditioning on the shared direction. Hence $\mathbb E[Y^2]=8/3$ and Cauchy–Schwarz gives $\mathbb E[X^2]\ge3/8$.

The affinity of the two one-site distributions is at most
$$
\mathbb E\sqrt{1-X^2/4}\le\sqrt{1-\mathbb E[X^2]/4}\le\sqrt{29/32}.
$$
Under either hypothesis the chance of a wrong sign or an exact tie is at most the expectation of the square root of the rival likelihood ratio. For 256 independent releases this gives $(29/32)^{128}$. Including scores within $10^{-10}$ of zero multiplies the bound by at most $\exp(10^{-10}/2)$. A union bound over all 2,400 comparisons gives less than 0.0081 for any such event. This uses independence across ideal bookings. Shared homes, routes and readings at different dates within a booking may be correlated. The seeded trials are reproducible checks.

## What the two groups recovered

At outgoing address 14 prepare one negative, arriving at home 0 on slot 0. Use the [planned three batches](DIRECTIONS_PLAN.md). Each uses 256 new bookings, selecting the first opening verdict with the required initial tag in each reserved interval. Repetition means the same launch on distinct spheres. No home watches an extra 256 passes of its own sphere.

The [groups](../panels.py) of 40 homes take their own directional estimates of arrivals 1 through 6 from entries 2 through 7. The [path reader](reader.py) considers all 720 possibilities. Each group separately identifies the address at receipt 7 and predicts the five addresses at receipts 8 through 12. The sign readings at all six addresses are withheld. Entries 8 through 11 provide additional checks on arrival locations 7 through 10. The sign records at the addressees check all six addresses including receipts 11 and 12. Neither last receipt has a later directional response in this book.

| Turn | Opening tag | Homes predicted at receipts 7–12 | Smallest signed log lead | Receipt and home |
| --- | ---: | --- | ---: | --- |
| Alternating | $-1$ | 55, 54, 74, 77, 79, 76 | 24.84 | 9 at 40 |
| Alternating | $+1$ | 38, 62, 72, 75, 74, 77 | 27.46 | 6 at 76 |
| Routed | $-1$ | 0, 3, 1, 6, 7, 4 | 28.88 | 7 at 22 |

Both groups got the turn rule and every withheld address including its slot correct in each batch. The [archive](directions.json) gives the addresses as $3h+k$. The 80 sites and ten comparisons in each batch gave 2,400 correct signs with no ties. Reversing the relation between the two turn biases and occupancy reversed every answer. This checks the sign convention. It adds no independent samples.

Two limitations matter. The reader knows the address order and the list of allowed trajectories. Independent random turns remain a different hypothesis about future contacts. Also, each comparison tests the effect of the **previous** arrival on a fresh reply. Earlier commitments and delivered openings are excluded from the detector. A signal in the directional comparison survives repeated preparation even though an individual opening direction would be lost under the [Routed memory bound](../repair/MEMORY.md). The path is carried by the sign service. These experiments establish neither a free particle in a reconstructed field nor physical duration.

## Replay

Set `KERNEL` as in the [replay guide](../README.md#replay). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter.alternating
python -m "$m.directions" "$KERNEL"
python -m pytest -q model/candidate_laws/janus_scatter/alternating/test_directions.py
~~~

Compare counts, addresses and digests exactly and log scores to rounding. Each digest covers the complete Collider books in booking order, one newline per record. The [trial](directions.py) compares every settlement with Python in a ready order selected by seed. The two match flags refer to the two groups. Each location flag checks the set of occupied homes on one receipt. The weakest comparison gives signed log lead, receipt and home.
