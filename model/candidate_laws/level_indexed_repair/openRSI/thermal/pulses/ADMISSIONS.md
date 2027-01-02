# How much must a work meter remember?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 38 counts p receipts from 21 and q from 23. Observer 21 counts p from 38 and q from 8. Give either observer the two clearance boundaries of an exposure. How accurately can that observer tell the laboratory the total number of units it admitted at 3 and 10?

| Information available to the observer | Smallest possible worst absolute error in units |
|---|---:|
| Count from the specified launch | 7 |
| Arbitrary interval, keep the entire earlier signed book | 14 |
| Arbitrary interval, keep a three-valued summary of the earlier book | 14 |
| Arbitrary interval, keep any one bit of the earlier book | 15 |
| Arbitrary interval, keep only the interval word | 15 |

The observer can attain each guarantee using just the two **interval counts** and the specified earlier information. Even retaining the whole ordered interval word cannot improve it. For the three-valued summary count all earlier receipts at this meter from launch, take the remainder modulo nine, and keep only whether it lies in **0–2, 3–5 or 6–8**. The summary size counts what crosses the start of the exposure. Computing it on a stream can require a larger counter.

[Exact replay](admissions.py) · [Earlier work meter and timing test](METER.md) · [Door order and launch settings](../standalone.py)

## What the observer receives

Use either of the two command preparations in the standalone comparison and either intake priority, fixed and known. At launch every worker holds one protected unit. Admit nonnegative integer amounts only at 3 and 10. Compare clearances with the same protected balances. The signed book reports the ordered local incoming and outgoing slots. An interval word starts afresh at its first boundary. Give no intermediate clearance notices, purchase counter, other worker's book, earlier contact ordinals or independent time signal. If earlier absolute counters remain readable, they are side information. A boundary can occur during a silence. It identifies a cut and contributes no payment. The guarantees concern deterministic observers and absolute error on every allowed exposure.

A single purchase travels until collection according to the next outgoing slot at each worker. The slot advances cyclically. This terminates since an infinitely visited worker would send infinitely often along every outgoing link and hence to collection. To count payments one can clear the purchases one at a time in any order.

Indeed, regard every later purchase as available in advance. The original list of individual payments is still legal. A delayed delivery in one service can only leave more available in its immediately delivered version. For two legal clearing lists with equal total admissions **at each donor**, suppose one first exceeds the other's final issue count at worker u. So far it has used no more issues at any other worker. Each payer uses the same initial segment of its cyclic doors, so u can have received no more than on the completed list. It has already issued exactly the completed number. It therefore has no surplus for that next payment. This contradiction and its reverse fix the totals on every link and all next doors. Order can still affect the word. For the lower bounds we actually specify the order and clear after every unit.

## Construct the estimate

At 38 write x for purchases at 3 and y for purchases at 10. At 21 interchange the donor names. For the proof, accumulate the two discrepancies of the [linear work comparison](METER.md) from launch, in ninths of a unit,

$$
 A=144p-42q-9x,\qquad B=-64p+62q-9y,\qquad E=A+B.
$$

1. Start at each declared tuple of eight outgoing slots with discrepancies zero. From every reached tuple try one purchase at each donor and update A and B by the formula on that payment book. Each of the four command and meter comparisons reaches 2,080 tuples. The [checker](admissions.py) checks all 4,160 transitions, including equality of both accumulated discrepancies on every return to a tuple. Thus these values hold for every finite sequence by induction. The observer need never infer the tuple.
2. Group endpoints by the two residues $(A,B)\bmod9$. The observable key is $K(p,q)=(3q,-p-q)\bmod9$. Keep the smallest and largest E at each of the 27 keys. The largest width from launch is 126 ninths.
3. For an interval with observed key K, pair each start key r with end key $r+K$ modulo nine. Subtract the start maximum from the end minimum and the start minimum from the end maximum. Take the outer bounds over the allowed start keys. With no earlier information the maximum width is 270 ninths. With the three-valued summary restrict the negative of the second start residue modulo nine to the reported group. The maximum width is then 252 ninths. These outer bounds may include endpoint pairs incompatible with a particular short exposure. This only enlarges the uncertainty.
4. For discrepancy limits L and H, put $N=80p+20q$. The true total lies between $(N-H)/9$ and $(N-L)/9$, both integers. Report the midpoint rounded down to an integer, clipping negative estimates to zero. Since all three worst widths in units are even, the guarantees are 7, 15 and 14 respectively.

## Why full records still have a limit

Use x and y here also as names for the two donors in the meter's convention. A power denotes that many unit purchases, each followed by clearance. Let c denote the command, zero or one.

* At 38 begin with $y^{21+c}x^{5-c}$.
* At 21 begin with $y^{53-c}x^{8+c}$.

The next 14 purchases at x produce **no entry** at the meter. An exposure from launch ending just before or just after this silence gives the same entire local book for totals 14 apart. This forces error at least seven.

Beginning at the silence, 1,040 consecutive x purchases return every next slot to its starting position. Thus after the 14 silent purchases and a further 1,026 the next 14 are silent again. Compare two intervals on the **same run**. One starts before the first silence and ends after the second. The other starts after the first silence and ends before the second. Even the full local prefixes agree at each boundary. The totals are **1,054 and 1,026**, forcing error at least 14. The word between the silences is nonempty.

## Why two symbols fail

The following is a second test of the information at the first cut. Prepare three different earlier local books numbered 0, 1 and 2. Each starts from launch and has the form $y^m x^n$. The entries in the table give $(m,n)$ for command zero. For command one add one to m and subtract one from n at 38. Do the reverse at 21.

| Meter | Book 0 | Book 1 | Book 2 |
|---|---|---|---|
| 38 | (21, 5) | (0, 20) | (0, 52) |
| 21 | (53, 8) | (12, 3) | (11, 38) |

For **every** book, appending 14 more purchases at x before the cut changes no local entry. The three books have different three-valued summaries. Any binary summary must identify two of them. For each possible pair the table gives continuations with exactly the same ordered local word. The first book uses the cut **before** its silent purchases, the second **after** them. Each list alternates run lengths at x, y, x, y and so on. A leading zero starts with y.

| Meter | First, second book | Continuation from first | Continuation from second |
|---|---|---|---|
| 38 | 0, 1 | 49, 19, 20 | 0, 1, 32, 19, 6 |
| 38 | 2, 0 | 0, 1, 14, 59, 28 | 0, 60, 2, 1, 9 |
| 38 | 2, 1 | 0, 1, 14, 18, 55 | 0, 20, 38 |
| 21 | 0, 1 | 0, 4, 25, 56, 17 | 0, 5, 8, 56, 3 |
| 21 | 0, 2 | 35, 19, 34 | 0, 1, 18, 18, 4, 1, 16 |
| 21 | 1, 2 | 35, 19, 34 | 0, 1, 18, 18, 4, 1, 16 |

For example, at 38 the first pair costs 88 or 58. Every row has a difference of 30. The checker compares every signed entry under both commands and priorities. Thus a binary summary forces worst error at least 15 even when it can depend on the full earlier book and the later calculation uses the full interval word. This proves the minimum of three summaries for error 14.

Run **python3 -IBS admissions.py** here. The witnesses are new deductions using the specified one-purchase rule. They require no random trial weights. The units are admissions to this process. Converting them to energy of a particular source, calibrating physical time and predicting a gravitational reading still require the [separate physical comparisons](../SOURCE_WINDOWS.md).
