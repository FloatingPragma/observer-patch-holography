# A single update lets two work meters agree on order

**2a and 2b · OW-27 · bounded Level 202 opening 1486.** At observers 21 and 38 identical payment books can require opposite orders for their first receipts. Give 21 one extra bit per block. Did the latest count it knows from 40 increase on this receipt? That bit lets the [two work meters](METER.md) put all receipts in order on any string of the two blocks below. The construction does not measure elapsed time.

[Replay](reversal.py) · [Mixed pulse records](records.json.gz) · [Carried counts](../../clock/returns/PACKETS.md)

## A constraint already in the archive

Use command 1, repeating the block 3, 10, 10, 10, 10. Each meter adds four for a receipt from the other and one otherwise. On both priorities the signed paths require

| Earlier receipt | Work reading | Later receipt | Work reading |
|---|---:|---|---:|
| 21 at 18 | 39 | 38 at 23 | 41 |
| 38 at 125 | 224 | 21 at 99 | 222 |

At each station the last **15** payers match across its two endpoints, including the current payer. So do the issue doors throughout that window. A fixed additive correction based on this window and local door phase cancels. Adding an offset to 21 would require the corrected relative offset to be both below two and above two. This tests equal work units and an arbitrary origin. It does not exclude a longer memory.

## Three grants test the entire history

The following is a **deduction** from the [starting doors and single-grant rule](../standalone.py). Start from first clearance. In command 0 give 20 singles at 3 then six at 10. In command 1 use 19 and seven instead. Clear every single before the next. In site order $(19,8,21,38,23,10,3,40)$ the next doors are now $(2,0,2,0,2,0,0,2)$.

From that common cut compare A = $(3,10,10)$ with B = $(10,10,3)$, still clearing between grants. All six unfunded workers get identical signed words across arms. At 21 and 38 respectively the ordinary-priority bytes are 03020400 and 04000401. Reversing priority preserves the equality. Keep the starting cut but hide grant boundaries, carried counts, donor books and schedules.

Match payments by directed ordinal and use local entry order. These paths join the **first new receipts** at the two meters.

* A gives $21\to8\to3\to10\to23\to38$.
* B gives $38\to23\to40\to23\to10\to3\to8\to19\to8\to21$.

In B, 10 receives from 23 at its second entry and sends to 3 at its fourth. The preceding path reaches that receipt and the next path leaves at that issue. Their order is recorded locally even without the boundary between purchases. The replay reconstructs the two paths' endpoint orders from the signed words alone.

Three is minimal for this reversal with equal donor totals and identical books at both meters. Among the [2,080 cleared reports](../../phase_marks/DOORS.md), swapping two singles at 3 and 10 leaves both books unchanged in 2,035 cases. In 441 of these both meters receive. No receipt pair reverses on signed order. Priority just renames the slots for single admissions.

## Repeating the test

Append 19 singles at 3 and 18 at 10 to either arm. This makes a 40-grant block. All doors return and both meters add 18 work units over nine receipts. In strings ABA and BAB the order reverses at receipts 1, 10 and 19. The six unfunded books still match.

Apply the [earlier Level 0 circulation test](../../../experiments/clock_crossing/common_source/circulation/README.md) to these two donors. Even separate positive affine conversions per meter and per run cannot date the pair from those books. The two affine order thresholds would have to cross twice at the three increasing readings. Here only 3 and 10 buy work, and the original meters remain unfunded.

## A correction that works on every block

The [apparatus](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/three_probes.py#L63) registers 40 and 19. Every worker retains the [maximum delivered counts](../../../service.c#L34-L58). The signed tape omits that mark. The [native follow-up](acquire_reversal.py) reads 21’s delivered copy of 40’s count after each new receipt on ABA and BAB, without adding a message. We use a comparison of successive copies. This requires local access to the retained count.

The [follow-up archive](reversal.json.gz) confirms the identical payment words at the six unfunded workers and all 216 count readings at 21 within the three blocks, across two strings, two commands and two priorities. Reversing worker traversal preserves the readings. The extension to arbitrary strings below is by induction. Run `python -B acquire_reversal.py` in the repository environment to reproduce the archive.

Subtract 40's count at first clearance from its reports. Earlier marks are at most zero. After the common purchases 40 is at three and everyone else knows one. Let $m$ be 21's latest count at a block start. Its nine updates relative to m are

| Arm | 1 | 2–7 | 8–9 |
|---|---:|---:|---:|
| A | 0 | 3 | 6 |
| B | 3 | 3 | 6 |

At the next boundary 21 knows $m+6$. Relative to that value the counts at 40 and 19 are $+2$ and $-3$, and all others are zero. The same table follows for either arm from this new boundary. Hence 21 needs just the first increase bit. Each meter can count nine receipts locally.

For $1/4<e<1/2$, give 21 a fixed offset $-1/2$. Apply these corrections to the cumulative readings at the indicated receipts only.

* At 21 add e at receipt 1 if the bit is set. Subtract e at 5 and 7.
* At 38 subtract e at receipt 1. Add e at 4 and 6.

All dates strictly increase even in the full serial order of the two meters' receipts. Intermediate events can be inserted between them. The replay checks each affine gap at both limiting values of e and checks that none vanishes at both. Each block ends exactly at 18 relative to its start. Flipping the bit at $e=3/8$ reverses the first comparison incorrectly.

This tolerance is sharp. With arbitrary offset d at 21 and errors at most e, B's first pair requires $d>-2e$. In either block receipt 7 at 21 precedes receipt 6 at 38 with raw readings 13 and 12, forcing $d<-1+2e$. Thus $e>1/4$.

Run **python3 -IBS reversal.py**. The correction is constructed for this family. No inference of constant flight times, proper clock rates or gravitational delay follows from order alone.
