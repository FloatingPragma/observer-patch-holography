# How many receipts guarantee both bits?

**2a and 2b · Bounded Level 202, opening 1522.** Use the two reserved bits and [three fixed reporters](post.py). Read at 226 and 389 from the supplied cut after the second adjustment. The report is the OR of the bits on each observer's own subsequent receipts. Each turn admits one unit for each collector door, then clears. The following guarantee includes the reference service, any receiver priority during reporting and even any order of individual funded issues with immediate delivery. Keep the preparation, code and local receipt order used by the senders fixed.

## What the cost buys

One turn admits 430 units. It gives exactly three issues per worker by the [full turn proof](../community/sphere/ORDER.md#why-the-two-orders-work), since all prior last doors lead to collection, checked from the paid books. Each of 226 and 389 receives three payments. A following single grant at 226 therefore faces the original next door everywhere. Induction along that single surplus preserves every issue door and receipt slot of the original trip. The earlier reports, masks and lifetime receipt numbers may have changed.

In fact 430 is the minimum number of added units in any nonempty settled purchase restoring **every** next door. Let worker $i$ have $c_i$ collector doors, $g_i$ new units and $3k_i$ issues. At settlement

$$g_i=3k_i-\sum_{j\sim i} k_j,$$

where the sum runs over working neighbours. If one $k_i$ vanishes, nonnegative funding forces its neighbours' counts to vanish, hence all counts by connectivity. Otherwise every $k_i$ is at least one. Thus $\sum_i g_i=\sum_i c_i k_i\ge430$. This does not minimize purchases preserving just the two endpoint readings. To preserve the original single-surplus path including door numbers, restoring each next door **on that path** is necessary by its first issue there, and sufficient by induction.

## Stopping at the informed observers

Treat one positive bit at a time. Let $M$ be the workers already certain to carry it. At the first cut these are its senders. Use the books to compute an auxiliary count $u$ for one turn. Route the 430 units one at a time along the cyclic doors, stopping a unit at collection or on entry to $M$. Stop grants made directly to $M$ there as well. Set $u_i$ to the issues by $i$ in this count. This calculation applies no stopping rule in the experiment.

No worker can issue an unmarked payment after its first $u_i$ issues. Otherwise consider the earliest violation in the payment dependencies. The worker is outside $M$. Every receipt funding this unmarked payment must itself be unmarked. All such receipts come from neighbours' first $u_j$ issues. Together with the grants this gives at most $u_i$ units, by balance in the stopped calculation. The same argument bounds the total unmarked receipts at a worker outside $M$ by $u_i-g_i$, including any that arrive after a marked one. It applies to a batch of simultaneous sender issues because only earlier receipts fund them.

Thus each observer with $u_i<3$ is guaranteed informed by clearance. An endpoint still outside $M$ with $u_i<3$ and no local grant sees the bit by receipt $u_i+1$ in that turn. Advance $M$ to all workers with $u_i<3$ and repeat from the original next doors. An absent bit remains absent throughout.

This guarantee is sharp in the wider class permitting individual funded issues in any order. Defer workers in $M$, perform the stopped calculation, then resume them. All other workers now have zero surplus. Every subsequent payment carries the bit. This realizes exactly the stated set of informed workers and the last permitted first receipt at each newly informed endpoint. Repeat the order each turn with the new set. Different bits can have different worst orders. The native half-service has a fixed rule for eligible workers, so its observed first receipts can be earlier.

## On the paid preparation books

Run `python3 -IBS bounds.py` beside [the post reader](post.py). The replay uses the preparation books only. It needs no trial delivery times, path choices or native post archive. Across 640 trials, 338 send no bits. Over every trial, the complete OR is guaranteed by **receipt 9 at 226 and 10 at 389**. The 226 bound of 9 is attained in the wider order class on 4/0, 4/3, 5/0 and 5/3 followed by 195. The 389 bound of 10 is attained on 6/0 or 6/3 followed by 193, 195 or 197. Among the 44 ambiguous trials the bounds are 6 and 10. No report is inferred from a missing payment. Each observer reads the OR through a fixed positive count of paid receipts.

Consequently four complete turns, 1,720 supplied units, suffice to deliver and restore all next doors on this menu, including the observed native order. Each reader can use its own twelfth receipt as the cutoff. The laboratory still supplies final clearance before launch. The lower bound of four turns is for this code and the wider class of service orders. It leaves open how few turns the native order requires. The 430-unit cost bound is for all-door restoration on a connected patch, irrespective of how many turns are needed to deliver a given code.
