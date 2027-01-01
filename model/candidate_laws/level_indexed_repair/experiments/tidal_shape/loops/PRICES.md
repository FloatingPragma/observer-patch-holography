# Can observer 5 use one clock for two senders?

**2a and 2b · Bounded Level 202, q97, seed 1477.** For repeated
pairs of payments from 12, the only fixed prices per incoming
peer that fit the comparisons count receipts from 12 alone.
For payments from 0 they count receipts from 0 alone. **Observer
5 receives both. No common nonzero table works.**

## One comparison

On [A](SOURCE.md), after credits 232 and 235, observer 12 has
three units, has just heard from 25 then 27 and pays 27 then 5.
The deliveries at 27 span receipts 183 to 186. At 5 they span
232 to 234. Assume the gap between these issues plus the second
flight time minus the first repeats. Then the two receivers must
price their intervals equally in comparable units. Writing
$p(v,u)$ for the price at $v$ of hearing $u$ gives

$$
p(27,44)+p(27,46)+p(27,12)=p(5,14)+p(5,12).
$$

Within each trial match successive occurrences with identical
starting stock, preceding intake, full outgoing group and adjacent
pair position. Skip runs longer than three issues. Match deliveries
by directed ordinal. Use physical peers throughout. No clock
origins or equal prices at different receivers are required.

## Exact ranks

Use [A and B](SOURCE.md) at observer 18’s credit 57 with the
twelve buyers. Each receiver has three receipt prices. The last
column adds three independent issue prices per receiver.

| Sender | Comparisons | Receipt rank | With issues |
|---|---:|---:|---:|
| 12 | 60 | 8/9 | 13/18 |
| 0 | 35 | 8/9 | 13/18 |
| Both | 95 | 15/15 | 24/30 |

Counting only the sender works because repeated identical launches
give both receivers the same change in directed ordinal. Rank eight
leaves only its multiples. Even with issues, the joint equations
force a positive weighted sum of all prices to vanish. Use weight
one except at 3, with weights two for hearing 0, five for paying
0 and four for hearing 8. The [exact replay](prices.py) reduces
this vector to zero against the rows. Hence every nonnegative
price vanishes. A alone suffices.

The [moved grant](HIDDEN.md) gives 83 comparisons and joint ranks
14/15 and 23/30. The same positive certificate works. Reversing
27’s priority changes 22 original and 16 moved comparisons and
preserves those ranks and certificates. These are retrospective
controls. History-dependent clocks or varying flight and handling
differences remain possible. Run **python3 -IBS prices.py**.
