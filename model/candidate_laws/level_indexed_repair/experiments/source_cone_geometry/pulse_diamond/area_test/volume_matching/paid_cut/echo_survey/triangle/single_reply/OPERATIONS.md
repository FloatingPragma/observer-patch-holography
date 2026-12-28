# Can a local clock charge a fixed duration for each paid operation?

Suppose each journal entry records the elapsed cost of the operation just completed. The six echoes exclude a stationary reciprocal ruler even when each observer chooses its own time cost for each outgoing door and incoming slot. The clock must use the same nonnegative costs throughout the matched trials and give positive elapsed time between successive receipts. The exclusion holds both for the complete round trips and after subtracting the measured turnaround at the responder.

**What enters a trip.** Start at the actual issue of the uniquely tagged request, one entry after enrollment, and stop at the caller’s incoming reply. Exclude the opening issue and include the final receipt. Digits 0–2 denote outgoing doors and 3–5 incoming slots. Each group below ends at one receipt. Both source placements give the same words. [Native tickets and dates](records.json)

| Caller | Five receipt intervals, from actual departure | Intervals through the shorter return |
|---|---|---|
| A (312) | 4 · 013 · 25 · 04 · 13 | First two, to B |
| B (444) | 04 · 13 · 25 · 04 · 13 | First four, to A |
| C (724) | 4 · 03 · 124 · 05 · 13 | Both returns occur on the same ticket |

Let $S_A,S_B$ be the A–B trip durations from the two callers. Write $T_A,T_B$ for their trips to C, and $T_C$ for C’s common trip duration. If each side is reciprocal then $S_A=S_B$ and $T_A=T_B=T_C$. Sum the six operation costs $a_k$ at A and $b_k$ at B over the measured words. Direct counting gives

$$
2S_A-T_A=-a_2-a_5\le 0,\qquad
2S_B-T_B=2b_0+b_2+2b_4+b_5>0.
$$

B’s third receipt interval has word 25, so its positive duration requires $b_2+b_5>0$. The two signs are incompatible with reciprocity. This argument includes arbitrary observer-specific constant clock scales. Positivity matters. With only the costs for A’s door 0, B’s incoming opcode 3 and C’s door 0 set to one, all other costs zero, the same words give reciprocal totals 1, 2 and 2, while B’s entire 25 interval takes zero time. The exclusion uses the stated event convention and positive time between B’s two receipts.

**Subtracting the observed turnaround.** In each trial the responder hears the request and then makes one paid issue. That operation can take time under this clock model. In both trials in which A responds it uses door 2. B and C each use door 1 in both of their trials. Their respective turnaround costs are $d_A=a_2$, $d_B=b_1$ and $d_C=c_1$. Writing $D_{ij}$ for caller $i$’s raw interval to $j$, reciprocity after subtraction asks for $D_{ij}-d_j=D_{ji}-d_i$. Equivalently the totals $D_{ij}+d_i$ must agree in opposite directions. The two contrasts above therefore acquire respectively $+d_A$ and $+d_B$. The first becomes $-a_5\le0$ and the second remains strictly positive. The conclusion uses the actual reply doors.

**Which operation fills the gap?** The same words admit reciprocal sides if the opcode at each entry sets the duration *until the following entry*. Use positive costs (9,1,1,1,1,1) at A, (1,5,1,1,1,1) at B and (1,1,1,1,1,9) at C, in opcode order 0 through 5. Count the opening issue and stop immediately before the return. Read the responder’s turnaround by the same convention. After subtraction the A–B total is 11 in both directions; the four trips involving C each give 17. This explicit example works on both source placements. The journals identify the events. To choose between these clock models, the observers need an independent duration measurement between those events.

**A prediction at 724.** With this preceding-entry convention, 724's turnaround costs $c_5$ when it answers 312 and $c_3$ when it answers 444. Write $R_{ij}$ for the trip after subtracting the responder's wait. Reciprocity makes $2(R_{BA}-R_{AB})+(R_{AC}-R_{CA})-(R_{BC}-R_{CB})$ zero. Substituting the six recorded words gives

$$c_5-c_3 = a_5+2b_0+2b_2+b_3+b_4+b_5.$$

At 444 the successive entries 4103, 4104 and 4105 have opcodes 3, 2 and 5. From receipt 4103 to receipt 4105 the preceding-entry convention charges $b_3+b_2$. If that inter-receipt interval has positive physical duration, the right-hand side is strictly positive for nonnegative costs. Thus every such reciprocal fit predicts that **724 waits longer replying to 312 than to 444**. The example gives waits of 9 and 1. An independent local phase reading at 724 across each arrival and reply can test the ordering on both source placements. Both replies can be marked together in [one native continuation](waits/README.md). The installed modular hand advances on neither turnaround.

**A clock outside this class.** A simple supplied example charges 1/100 per issue and allows the receipt cost to depend on its ordinal. Choose A’s five total increments to be 3/10, 3/10, 2/15, 2/15, 2/15; B’s to be 3/20 on its first four receipts and 2/5 on the last; C’s to be 1/5 on each. At each receipt assign its total increment less the issue costs already counted. All costs are positive. The A–B trip then measures 3/5 from either end, and each trip involving C measures 1. The same turnaround of 1/100 can be subtracted on every side. An independent measurement is needed to identify physical durations or correct for relay waiting and different routes. [Exact check against the native words](operations.py)

Run `python3 -I -S -B operations.py` here.
