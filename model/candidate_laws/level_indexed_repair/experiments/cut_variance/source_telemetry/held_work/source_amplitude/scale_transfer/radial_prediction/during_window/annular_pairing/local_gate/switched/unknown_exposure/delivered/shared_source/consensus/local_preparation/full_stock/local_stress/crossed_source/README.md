# Two independent entropy changes from locally funded releases

At bounded Level 202 opening 1500, observers 4 and 43 can change the entropy of their shared records on annular timing while the **distribution of the shared baseline register stays fixed**. Combining this intervention with the [earlier donor-2 experiment](../README.md) gives independent control of two shared entropy slopes. Their values can be predicted from payments reported to observer 43 across two boundaries on matched copies. The four individual grant distributions stay fixed in both experiments. [Boundary records and response theorem](../../source_quadrature/README.md)

## How the source is prepared

One gate is mounted per complete sweep of the same 16 equal placements. In three gates, donor 0 admits or defers one already funded payment according to its placement journal. With 15 entries, a particular fifth receipt chooses the **fifth-receipt** gate. Of the remaining 15-entry histories, a credit stamp of 1893 in the sixth entry chooses the **peer-stamp** gate. The remainder chooses the third gate. Donor 0 must read the stamp. On placements 2, 6, 8, 10 and 14 its complete word of payment directions and own final credit are identical. Its sixth entry carries 1893 only on placement 8, and 1892 on the other four. This is a credit in a received local record.

Four other gates use the [measured prior at donor 2](../../README.md) to admit or defer its already funded payment. For an early admission, 43 receives the full report in 526 local credits on baseline timing or 527 on annular timing. Observer 4 receives two acknowledgments from 13 and the closing signal from 15. Deferral reduces the report width by one, sends one fewer acknowledgment, and retains the deferred source unit for its later release. The receipt reader compares all 96 new continuations against the earlier donor-0 admit-all and defer-all trials. The earlier interrupted acknowledgment reached 4 only from 15. [Acquisition](acquire.py) · [Native receipts](receipts.json.gz)

A different funding donor could leave a mark that changes the shared records even when the payment counts agree. To test this, the two early donor programmes were run in turn from each of the 32 matched openings. At their science endpoints **each observer's complete local journal and its funding history are identical** between donors. Both acquisitions use the same pair of tables keyed by the actual journal and funding. This justifies pooling the admitted trials without adding a donor label to the science result. [64-run common-register replay](common_books.py) · [Identical endpoint classes](common-books.json)

## What changed in the books?

In the order peer-stamp, fifth-receipt, remainder, twelve, eleven-other, thirteen and eleven-first, use reference sweep counts $k(1,1,1,3,1,5,3)$ and add or subtract $(-4,4,0,0,1,0,-1)$. Each choice gives $64k$ early trials from $240k$ attempts for every $k\ge5$. The reference gives the same probability to each original placement as the earlier donor-2 full-stock preparation. Selecting the sweep counts is a laboratory choice. Admission on each trial uses a donor's own prior record.

| What the observers distinguish at $k=5$ | Minus | Reference | Plus |
|---|---:|---:|---:|
| Baseline, two shared outcomes | 80, 240 | 80, 240 | 80, 240 |
| Annulus, four shared outcomes in the registered order | 80, 36, 120, 84 | 80, 40, 120, 80 | 80, 44, 120, 76 |
| Grants received at the second home of each pair | 160, 120, 180, 180 | 160, 120, 180, 180 | 160, 120, 180, 180 |

For one signed exposure change $t=\pm1/(64k)$, observer 43's two regional net-payment variances change by **$-8t$ and zero**. The earlier experiment changed only the other variance. The four shared annular probabilities change by $(0,4t,0,-4t)$. At the reference probabilities $(1/4,1/8,3/8,1/4)$ the entropy slopes per unit $t$ are **zero on baseline and $+4\ln2$ on the annulus**. The probability and variance changes are exact at finite $k$. The entropy statements are derivatives at the reference. [Exact reader](read.py) · [Measured outcomes and weights](readings.json)

## A prediction reserved for an area instrument

Take one full block of the earlier intervention with 12 times its signed change, and one block of this intervention with seven times its change. For $k\ge29$ all seven earlier and seven current gate counts remain positive. The union has $96k$ early records from $416k$ attempts. The two regional net-payment variances change by $-56t$ and $-96t$, now with $t=\pm1/(96k)$. The exact shared entropy slopes per unit $t$ are $-48\ln3$ on baseline and $76\ln2-48\ln3$ on the annulus. Both have negative sign because $2^{19}<3^{12}$.

If these shared scores supply the entropy in the two fixed-proper-volume first laws with the same nonzero area coefficient, the **signed ratio of annular to baseline area slopes** must be $1-19\ln2/(12\ln3)\simeq0.00102789018$. A sufficiently sensitive area instrument should then see a large baseline response alongside an annular response just over one thousandth as large. An absolute area response needs the area coefficient. The measured records do not yet identify an instrument at fixed proper volume, or connect either boundary to a galaxy-scale acceleration or light deflection. The [tested tetrahedral area and volume](../README.md) fail that calibration.

To verify the 96 gate acquisitions, run `python3 -IB acquire.py`. Run `python3 -IB common_books.py` to remount the 64 full-prefix comparisons. Run `python3 -ISB read.py` to verify the receipt checks, exact source distributions, cut variances and combined intervention.

A [finite source change](entropy_bound/README.md) keeps a positive entropy increase under every deterministic refinement that preserves the four annular answers. The [boundary donor swap](boundary_swap/README.md) checks which experiments can subsequently distinguish the enrolled donors.
