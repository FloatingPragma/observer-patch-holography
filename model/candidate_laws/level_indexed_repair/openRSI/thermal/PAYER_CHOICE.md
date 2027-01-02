# Two receipt clocks after a shared decision point

**2b · OW-27 · bounded Level 202 opening 1486.** Observers 8 and 3 see the same ordered lists of payers on two continuations. Neither gets a grant. In one continuation 3's second new receipt causes 8's second new receipt. In the other, the order reverses. They can tell which receipt came first by checking one outgoing payment. The two last pre-choice events belong to a single common history. We need no assumption that two separately prepared clocks happened to start together.

[Native continuations](payer_choice.json.gz) · [Acquisition](acquire_choice.py) · [Independent replay](payer_choice.py) · [Shared prefixes](PAYMENTS.md)

## Let the two observers predict each other's records

After first clearance pay one unit at 10 and let it clear. Repeat for a total of 16 admissions in command 0 or 14 in command 1. These are the first starts with the next doors $19\to8$, $10\to3$, $8\to3$ and $3\to8$. The recorded cycle contains 17 such starts out of 1,040 in each command. We ran the first one. Reserve the same two grants before branching.

* **P.** Pay one at 19. At the service boundary after its first payment, give one at 10.
* **Q.** Pay one at 10. At the service boundary after its first payment, give one at 19.

Both continuations run to clearance. No service count is used as a clock. With reversed intake priority the complete new records are below. A plus means received from, a minus means issued to. Bold marks each observer's second new receipt.

| Observer | P | Q |
|---|---|---|
| 8 | +19, −3, **+3**, −19 | +19, **+3**, −3, −19 |
| 3 | +10, **+8**, −8, −10 | +10, −8, **+8**, −10 |

**The local test.** If 8's second entry is a payment to 3, then 3 must receive it before returning it to 8. So 3 gets its second receipt first. If 8's second entry is a receipt from 3, then 8 gets its second receipt first. Observer 3 can make the same comparison. Each directed payment between the pair occurs just once in the segment. All six other workers' complete new payment words match across the two arms.

The first grant activates one of the pair. The second donor pays the other observer in the same intake as the payment from its partner. This explains both the reversal and the control. At ordinary priority the partner's payment in that intake comes first. The causal reversal persists but the two payer lists now distinguish the arms. Both commands gave these readings. Reversing worker traversal changed no word. The branch choice and funding are laboratory inputs.

## What this forces about clocks

Keep the last receipt of each observer before the choice. For a comparison that preserves the common past, call the elapsed intervals from these starts to the bold receipts $D_8$ and $D_3$. The starts can be far apart. Subtracting within each book cancels both start dates. Let $g_P$ be the positive interval from 3's second receipt to 8's in P and $g_Q$ the reverse interval in Q. Each includes a local turnaround and one delivery. Then

$$
  D_8(P)-D_8(Q)+D_3(Q)-D_3(P)=g_P+g_Q>0.
$$

Thus 8 must take longer in P **or** 3 must take longer in Q, possibly both. No equality of flights, handling times or tick periods was used. If both intervals repeated, both final dates would repeat, contradicting the reversal. Even the sign alternative needs only a comparison preserving the order across the branches from their common starts. Changing the relative alignment of the shared past after seeing the choice would abandon this test.

This excludes clocks predicting dates from local payer lists alone with fixed initial data and conversions. For the **third entries**, both separate lists of receipts and issues through that entry agree across arms, and the third entries are the two ends of a single payment in each arm. The same subtraction now gives the sum of the two positive delivery durations alone. An additive price per signed contact also fails. At the earlier **second receipt**, the number of issues already made can distinguish the arms. A clock sensitive to interleaving remains possible. No conversion to seconds follows.

## Two controls at 10 and 23

* After 8 single admissions at 10 in command 0 or 9 in command 1, the two next doors face each other. Fund either station first and the other after clearance. Both observers' first two entries exchange order. The second entries are opposite ends of a payment, as above. In this control each station can see its own funding.
* In the [late choice experiment](../phase_marks/RELAY_DELAY.md) take reversed priority and command 0. Pay 66 at 10, then 35 at its entry 114. The last useful common stop on this continuation has entry counts 176 at 10 and 122 at 23. Paying one more at 10 there reproduces choice 36 on all eight books through the next clearance. Withholding it gives choice 35. Waiting one more service to 177 and 123 misses the reversal. Thus for the original endpoints 179 and 125 use **three** entries from the actual common stop. A two-entry comparison starting at 177 and 123 still needs relative timing of those later starts. The replay checks these placements by independent service from the same initial doors against the [recorded choices](../phase_marks/delay_trials.json.gz).

**Scope.** The measured fact is an order reversal at identifiable receipt ticks. The interval implication applies to causal reconstructions preserving the shared past. A flat comparison with variable handling remains possible. A gravitational interpretation requires a measured source, clock transfer and optical comparison.

Run **python3 -IBS payer_choice.py** here. Run **python3 -IB acquire_choice.py** in the reference environment for the native branches.
