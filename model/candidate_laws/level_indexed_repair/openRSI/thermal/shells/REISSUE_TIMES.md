# Can one relay measure the spread of its waits from its postings?

**2b · OW-26 and OW-27 · complete Level 4, stock four.** At observer 25 on seed 1477, compare the waits from receiving a report from 2 to sending it to 30 at credits **2991 and 2994**. Each window consists of that receipt and that issue. Even after fixing every individual flight to one common positive duration, **any two strictly positive waits fit**. This includes equality and either ordering, with arbitrarily large differences in flight units.

There is also a joint prediction. With that same common flight f, the [eight-report comparisons](../../../experiments/particle_identification/echo_comparison/rounds/relay_waits/README.md) force *some* equal-count waits to differ by more than $21f/193$ on 1477 and $f/47$ on 20270131. The lower bounds on the spread across the group and the freedom of each chosen pair coexist. One cannot infer an upper bound on that spread from the postings, even with their order and all flights fixed.

[Replay](reissue_times.py) · [1477](../../../experiments/particle_identification/echo_comparison/rounds/1477.json.gz) · [20270131](../../../experiments/particle_identification/echo_comparison/rounds/20270131.json.gz) · [Service](../../../service.c) · [Contact priority](../../../opening.py)

## Two measured pairs

Use ordinary receiving priority and the same six groups as the [wait comparison](../../../experiments/particle_identification/echo_comparison/rounds/relay_waits/README.md). Match an intermediate relay in the first four transmissions P with one in the last four Q, requiring the same worker, payer, payee and number k of additional receipts before reissue, but different starting credits. Pool groups within a seed, once each before any multiplicity used in an inequality. There are 86 ordered pairs of occurrences on 1477 and 33 on 20270131.

| Seed and relay | Group | Incoming contact and ordinal | Receipt to issue credits | Outgoing contact and ordinal | Destination credit | Local words, decimal |
|---|---|---|---|---|---:|---|
| 1477 at 25 | First P | 2 to 25, 1006 | 2991 to 2991 | 25 to 30, 998 | 2970 | 251, 249 |
| 1477 at 25 | First Q | 2 to 25, 1007 | 2994 to 2994 | 25 to 30, 999 | 2973 | 251, 249 |
| 20270131 at 48 | First P | 97 to 48, 1009 | 2997 to 2998 | 48 to 55, 1000 | 2945 | 252, 253, 249 |
| 20270131 at 48 | Third Q | 97 to 48, 585 | 1754 to 1755 | 48 to 55, 586 | 1752 | 252, 253, 250, 248, 249 |

The control at 48 has $k=1$ both times. The second window includes two more issues. Counting intervening receipts loses an observable distinction. Even at 25 the absolute contact numbers distinguish the visits. The question is what durations the comparisons force.

## A way to preserve every prescribed flight

Consider finite ordinary service with the common payer priority used here. A ticket consists of a paid issue and the matching receipt by directed ordinal. Include an issue to collection as a ticket without a further worker receipt. Order the tickets first by the service pass creating them, then by payer in intake priority order, then by the payer's local issue order in that pass.

This extends each worker's ordering of its postings after identifying the two ends of each ticket. In a pass the issuing and receiving workers belong to opposite lanes. A payer visits each door at most once. Each receiver takes the paying neighbours in the specified priority order. An issue and its matching receipt have different owners. Changing traversal does not affect the argument. The pass proves that an ordering exists. No worker uses it as a clock.

Assign any finite positive flight to each ticket in advance. Place the tickets in that order, giving every ticket its prescribed duration and leaving a positive gap between tickets. This gives strictly increasing dates on every worker's book and exactly the prescribed flights. These are possible translations of the records. They leave the original service, payloads and journals unchanged. The test enforces the postings and matched payments. An independently measured elapsed time, simultaneous event or deadline would add a constraint.

**A single observer.** Choose any strictly increasing list of dates for all postings of one worker. Begin with the ticket construction. Multiply the chosen dates by a single positive factor large enough that each desired gap exceeds the corresponding gap in the construction. Insert each difference between tickets immediately before the later posting's ticket. These separate insertions set every requested gap, preserving all flights. Shift the origin freely. This strengthens the [single-book freedom for order alone](../../../experiments/particle_identification/echo_comparison/rounds/CALENDARS.md) to include prescribed flights. Specifying several books at once can impose genuine restrictions.

## No dilation needed for the two marked waits

Fix a common flight $f>0$. In each marked window the issue belongs to the next issuing pass after the initial receipt. To verify this, the balance just before the receipt is one at both visits to 25 and one then two in the table at 48, from initial stock plus earlier receipts minus earlier issues. After a receipt there is enough to issue on the next pass. Hence consecutive incoming postings in the window belong to one intake. The next pass pays up to three of the available excess units. The one, one, one and three recorded issues through the indicated payee fit respectively inside these batches. The two visits at each worker cross different pass boundaries.

Prescribe the two target waits $W_1,W_2>0$. Choose $\epsilon<\min(f,W_1,W_2)/3$. At each pass assign strictly increasing offsets in $[0,\epsilon]$ to its issues in the ticket order. Each flight ends exactly f later. Across a marked boundary let $\delta$ be the outgoing issue offset minus the incoming ticket's issue offset. Separate the bases of the two passes by

$$
 f+W_i-\delta .
$$

This exceeds $f+\epsilon$ and makes the receipt-to-issue gap exactly $W_i$. At other boundaries choose any separation greater than $f+\epsilon$. All posting orders hold. The construction applies to either pair on its own preparation. It does not force all equal-count waits to agree at once.

An additional independent reading spanning the **receipt to the matched issue** could restrict this freedom. Pricing those postings by an external clock formula would supply a calibration. The [two-station weighting test](RELATIVE_GAIN.md) assumes a common profile on a separate bounded Level 202 preparation. Its rate constraint has no established transfer to these Level 4 relays.

Run **python3 -IBS reissue_times.py** for the archives, pairing counts and arithmetic. Run **python3 -IB reissue_times.py --native** in the model environment to check both complete tape hashes, posting windows, balances and directed ordinals.
