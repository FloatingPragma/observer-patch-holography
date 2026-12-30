# Four clock contacts price twelve jobs · OW-03, OW-30

**A’s price depends on which transaction ends the observation.** At Level 202 observer 65180 counts four successive one-grant payments on its two off-orbit bonds. In ascending intake order the two single-source arms have identical prices immediately after the first three transactions. The price differs by one grant immediately after the fourth. This pattern rules out a single sinusoid of any frequency for this particular work contrast on a clock that counts these four events equally. [Original clocks and phase bits](../README.md) · [Paid price records](books.json.gz) · [Reader](read.py) · [Replay](replay.json)

### 2a · Price the exact word A has received or issued

Let **P** be 65157 and **S** be 65171. A registers P→A, A→S, S→A, A→P in that order, then repeats. Each payment has a paired issue and receipt. The operational clock advances once per such transaction and ignores the companion bond. Thus four paid advances make one primary cycle. This convention equates one **count** per payment. Equal elapsed physical durations require separate evidence.

Keep the original free preparations. At each specified word let A attempt twelve jobs, four complete turns of its three doors, while the other stations receive. Bid a grant only following a refusal. If A holds $n$ units on this cut, the price is $13-n$ on the enclosed range. Twelve units leave, one resident remains, and no other station pays A during the purchase. On the unperturbed run the bilateral journal fixes $n$ after each word by adding one per receipt and subtracting one per issue, including the source's early jobs. This implication gives **320 prices** on all 32 original exposures across the complete Level 5 and the two Level 202 collars and priorities. [Original work standard](../../../orbit_work/README.md)

On independent copies of the narrower 202 chart, physically buy the twelve jobs on each single-source arm under each intake priority, at each of the first eight marks. All **32 purchases** agree, as do the four starting bids. The ordinary kernel commits one full half-service at a time. At **24 marks**, A's named payment ends its group. Buy directly on the unchanged committed bank. At **eight interior marks** start instead from the preceding committed cut and open only the ordinary issue opportunities required for its original local prefix. The recipient and each payer independently record those transfers. A has its exact original journal through the named word and can then make the purchase. The whole-bank histories of the mounted and uninterrupted copies need not agree. [Native acquisition](acquire.py)

| Level and intake order | First cycle, opposite price minus first price | Next cycle |
| --- | --- | --- |
| 202, ascending | 0, 0, 0, −1 | 0, 0, 0, +1 |
| 202, descending | −1, 0, −1, −1 | +1, 0, +1, +1 |
| 5, ascending | −1, 0, 0, −1 | +1, 0, 0, +1 |
| 5, descending | 0, 0, −1, −1 | 0, 0, +1, +1 |

For example, ascending Level 202 gives first-arm prices **11, 12, 11, 12** and opposite-arm prices **11, 12, 11, 11** on the first cycle. The companion phase is a different observable. When the group containing P or S is closed by a later issue, the opposite-minus-first companion bit reads **+1, +1, −1, −1** on those four intakes. The immediate price contrast at P and S is zero throughout this ascending sample. Cohorting a later companion receipt with the clock mark changes the reading.

### What a single frequency can explain

For any single harmonic sampled in equal steps, allowing arbitrary amplitude, phase, frequency and constant offset, the first differences $y_j=x_{j+1}-x_j$ obey $y_{j+2}+y_j=2\cos(\theta)y_{j+1}$. All four rows violate that necessary relation in their first eight marks. In the ascending 202 row the first three equal values would force the next difference to vanish. The measured fourth value rules this out. In a period-eight discrete Fourier representation the first and third harmonics each have peak amplitude one half grant on this row. This decomposition describes the registered price sequence over its tested window. A nonlinear detector can transform a single underlying oscillation into multiple sampled harmonics.

The equal-count convention matters. Suppose fixed nonnegative durations $w_k$ are assigned to the six types of local word. For A’s ascending first-phase arm two successive P-to-P words, including the second P receipt, are **2503** and **41254013**. Types 0, 1, 2 are the outgoing P, companion and S doors. Types 3, 4, 5 are their receipts. For these two primary periods to agree requires $2(w_1+w_4)=0$. The companion must therefore contribute zero. The fraction of a period from P receipt to S receipt can still be $(w_2+w_5)/(w_2+w_5+w_0+w_3)$. Giving each of the four off-orbit word types one unit yields quarters and puts S halfway through.

There is a concrete alternative if the time intervals need not match the counted payments. Assign the four successive intervals $T/3,T/3,T/6,T/6$, giving mark times $0,T/3,2T/3,5T/6$. Over the **first eight marks on the ascending 202 arm contrast**, the work reading is reproduced exactly by $-\sin(3\pi t/T)$. Over the **four associated closed P/S intakes**, the companion-bit contrast is reproduced by $\cos(3\pi t/T)$ sampled at their P/S mark times. This is one frequency with two different readouts. It fits these two opposite-minus-first comparisons on the stated calendar. Extending it to either arm's complete sequence of prices, all whole-intake and whole-payout prices, other priorities or physical rest time would require further predictions. The [complete-group price on a single arm](../../spatial/local_price/INTERVAL.md) has four interior dips across two primary intervals, imposing a separate frequency bound. Neither clock convention independently calibrates a rest energy or action unit.

Run `python3 -IBS read.py` to check the receipts, spot purchases, harmonic relations and timing control. Run `python3 -IB acquire.py` in the reference NumPy/compiler environment for the native repeat.

[The same question on W’s optical command clock](command/README.md) gives a sharp bound from the gap between two markers that W already records.
