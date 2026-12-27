# Can an exterior reader detect a trapped sign?

**Janus Scatter · Before the releases.** On the positive comparison hand a [pair of circuits](BLIND.md) can isolate a two-way contact. Even all its neighbours together then see exactly the same addressed signs under four preparations. Do their other readings separate those preparations? The final law remains open.

## 1 · Substrate

Use the 80-home chart. Put one negative second sign on every directed opening of the positive-turn face circuits that start with these ordered contacts. Set all other opening second signs positive initially.

~~~text
0→4    58→61   1→3     5→7    9→11   13→15
17→19  29→31   37→39  45→47  53→55  65→67
~~~

Continue each by taking the slot after the incoming one. The circuits have no common home. Choose eight contacts between them, with endpoints in the following left and right order. No endpoint is adjacent to another except its own partner. The two sets of exterior neighbours are disjoint.

~~~text
0→3    5→14   17→10   18→13   56→60   57→68   72→62   76→69
~~~

Prepare all eight alike. In the four arms add no negative sign, a negative sign from left to right, a negative sign from right to left, or both directions. The added negative signs should reverse direction at every active entry, including the last. Require exact agreement on all other addressed signs at every receipt. Record complete book digests, including copies. Compare every book to independent Python settlement.

## 2a · Observer measurements

Each side reads only the books of its own exterior neighbours. At a selected endpoint let $k$ address its partner. For active entry $r$ use the signed directions $p,q$ that the two exterior neighbours sent to this endpoint from their entries $r-1$, arriving at $k-1,k+1$ respectively. Read the endpoint’s fresh first reply $a$ directed along $k$ from the copy of the word received by an exterior neighbour one entry later. Check its other exterior neighbour’s copy. Give the detector only $p,q,a$. Hide the route, slot of origin, earlier votes, all individual pulse signs and every opening.

Use entries 2, 5, 8 and 11. Let $s$ be the predicted sign arriving along the trapped edge at **the preceding entry**, computed from the arm, side and parity only. As the two exterior signs have opposite values, the product then entering the endpoint is $-s$. Use the [predicted mean route](SIGNAL.md)
$$
m=M+\tfrac{32}{729}s .
$$
For each of the four forecasts, sum the conditional log score
$$
\log(1+m X),\qquad X=\frac{a\cdot(p-q)}{2+a\cdot(p+q)}.
$$
Stop on a zero denominator. Keep scores separately by side and entry. For each side in each arm require its generating forecast to beat each rival by $\ln480$ over all selected entries, eight contacts and bookings. Both oscillating phases must beat **both** stationary predictions. Do not select contacts or entries after the runs.

For a given side condition on the past through $r-2$ and the other authors’ choices at $r-1$. The compared endpoints on that side are nonadjacent, so $p,q$ are then fixed. Each hidden majority uses fresh independent draws. The probability of $a$ is proportional to $(2+a\cdot(p+q))(1+mX)$. Hence each conditional likelihood ratio against the generating rule has mean one. The entry pairs do not overlap. The probability that any rival wins by the threshold is at most $24/480$ under ideal draws. This compares the specified preparations. It makes no claim that the two sides’ observations or the matched arms are independent trials.

## 2b · Shared records

Use 2,048 ordinary sets of random questions and comparison draws starting at seed 44230000, consecutive and matched across the four arms. The second signs at the opening are prepared as above. The two sides use the same local receipt convention and the same cyclic chart. The target is a change of phase of a response in receipt order. Period two cannot count how many complete cycles elapsed across a gap. No unit of proper duration or rest energy is assumed.
