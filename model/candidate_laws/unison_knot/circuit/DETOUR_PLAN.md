# Does a single read have a single price?

## 1 · Change one offer

Use two fresh [Knot](../law.py) settlements on L0, seed 202612657.
Put one unit at 0, vacancies on 1,2,3,4,6,7,8,16,17, a double at
12 and singles elsewhere. The descending ballot starts with
1,3,17,16,0,2,4,8,7,6 followed by the rest in ascending order.
On a path $v_0,\ldots,v_n=v_0$, comparing consecutive appointment
keys requires the ballot at $v_i$ to outrank $v_{i+2}$ for
$0\le i\le n-2$. The given ballot satisfies both routes.

* Short. 0 → 1 → 2 → 3 → 4 → 0.
* Long. 0 → 1 → 2 → 3 → 8 → 17 → 7 → 16 → 6 → 0.

Use full turns as in the [first circuit](PLAN.md). On either path
the destination wins. Only at 3–4 does the winner change. Home 4
wins for short and 3 for long. A site outside the union wins
against a site within it. Home 12 wins against all its neighbours.
Keep the sampled winner on remaining edges. Preserve the high
endpoint error. Use the ordinary detector and release the opening
after one write. Preserve both outcomes and all twenty deliveries.
Check replay under the opposite order.

## 2a · Same clock and active read

Each path takes one active write of $\pi/(6\ln3)$ at 0. Check
the whole delivered load path, equal final labelled loads at the
first close, one active measurement at 0, the same apparatus
and sign there, and no joint sign acting on that hand. Check
for every other meeting that the clock-energy projectors commute
with the joint sign. Explain which measurements would have the
same distribution even if their values are never read out.

## 2b · Work and circulation

Predict long minus short source work $4/12$ and the first closing
meter differences from the signed transfers. Use matched errors
also on the next ring readings. Check all predictions to $10^{-10}$.
Compare to any price on the endpoint loads, free clock energies,
active signs and resets of the first write. Charge words, the
joint sign graph, apparatus inputs and later writes may differ.
