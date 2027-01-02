# The same pair adds on one contact and changes the gaps on another

**2a · OW-03 and OW-30.** On the [two-clock experiment](../README.md), observer 32 counts its own issues between receipts from 21. No clock mark or launch position is needed once repeating. The result changes only for the two different grants together on the original seven starts. **This excludes adding the two individual changes on every contact.** The prediction that the reading would follow the work to a second opening failed.

[Transfer plan](PLAN.md) · [Checker](read.py) · [Earlier releases](../../books.json.gz) · [Two-clock records](../records.json.gz) · [Prices](../../doors/README.md)

## The same trials

Clear A at 34, B at 37, either twice, both in either order, or neither. Load 1 first and 0 on the intake reaching its second receipt. On complete Level 0 opening 1744, stock four, placement 1, compare each sequence of gaps up to cyclic rotation.

| Start | Gaps at 32 from 21 | Reports at 18 from 11 that advance by one relative to blank |
|---|---|---|
| Blank | 2, 2, 2 | None |
| A | 2, 2, 2 | Fourth |
| B | 2, 2, 2 | First |
| AB or BA | 1, 2, 3 | First and fourth |
| AA or BB | 2, 2, 2 | Outside this addition test |

On 11 to 18 compare the five reports in a block using the [aligned issue counts](../README.md#what-18-measures) of the five primary starts. Two separate changes account exactly for the pair. On 21 to 32 the two individual gap changes vanish. Their sum would give three equal gaps. In fact the pair gives three unequal gaps with the same total. Equivalently subtract two from each gap and take the first harmonic over the three. Its squared magnitude is zero on the singles and three on the pair. This is a joint response of the routing. The sign of a quantum amplitude was never measured.

The first check uses the later 48 postings at 32 on all 42 earlier releases prepared before launch, then entries 121–168 on another 42 native releases. The two sets use the same opening, including both intake priorities. The change on this contact was found in the existing records before the transfer plan.

## Can it price the job?

At opening 519 use A at 33 and B at 34. The prices are unchanged on the five primary starts. All seven starts give **2, 1, 3** on both priorities, including the blank. This is the reverse order of the original pair up to rotation. Even the squared magnitude is now three on every start. No relabelling of this gap reading alone recovers the prices.

At 1744 try every single grant and every ordered pair with repeats, each grant clearing before the next. Use 240 at each source. Read the same 48 postings. A positive means 1, 2, 3 in cyclic order. A win means both 13 and 16 reach three receipts on the later probe from 26 without extra bids. The [return check](../domain/README.md) lets us price the probe after the same clearance.

| Starts | Positive, win | Positive, miss | Negative, win | Negative, miss |
|---|---:|---:|---:|---:|
| Native subset | 8 | 6 | 4 | 96 |
| All starts by finite replay, including that subset | 23 | 226 | 45 | 1,188 |

Both directions fail even within the native subset. Grant 1 then 37 gives the pattern and misses. Grant 7 then 37 wins with the reverse pattern. The detector at 18 is also selective. Of the other 36 singles beyond 34 and 37, ten save one bid. Six of those give a pulse every twelve issues at 18 and four give none. Seventeen of the other 26 give that pulse too, including six that raise the cost.

Run `python3 -IBS read.py`. The checker reconstructs the prefix independently and compares it with the original signed books. It counts each ordered start once. The native records verify the gap comparisons under both intake priorities. Changing the within-intake order cannot change the number of outgoing payments between receipts from one fixed payer.
