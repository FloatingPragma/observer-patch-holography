# Four clearances force a change in the relative durations

**2b · OW-26/27 · bounded Level 202 opening 1486.** Within a single run 19 must spend **less** time than 40 in one comparison and **more** in another, under any stationary conversion respecting the clearance protocol. Each station sees identical counts of the door phases on its two intervals and identical counts of every advance of the received mark. Thus even separately chosen prices for the two stations fail if a gap costs the sum of a price for phase and a price for advance. The result uses no square-root law, signal speed or absolute clock gain. A single price depending on both readings restores consistency on this run.

[Full blocks](CYCLES.md) · [Native records](cycles.json.gz) · [Exact replay](opposite_cuts.py) · [A different test of two numerical tables](TRANSFER_EIGHT.md)

## The comparison that forces the sign

Use command, shift and route zero, thresholds 113 and 118. From first clearance give 3 units to station 3 and 1,037 to station 10 together at each of 104 purchases. Clear fully without resetting and repeat at the other priority. Number receipts continuously. The two stations compare the last receipt numbers at four identified clearances.

| Purchase completed | 19 | 40 |
|---:|---:|---:|
| 2 | 192 | 432 |
| 28 | 2698 | 6038 |
| 58 | 5589 | 12508 |
| 84 | 8093 | 18116 |

Under the complete-clearance protocol the last receipt at either station strictly precedes the first receipt of the next purchase at the other. **These four orders use the preparation protocol.** The directed payment paths alone need not enforce them. Dates below mean receipt numbers on the named observer's book.

| Interval | On 19 | On 40 | Which interval strictly contains the other after translation? |
|---|---:|---:|---|
| A | 193 to 2698 | 432 to 6039 | 40 contains 19 |
| B | 5589 to 8094 | 12509 to 18116 | 19 contains 40 |

Write $A_s,B_s$ for local durations at station s and x for the fixed positive conversion of 40's units to 19's. Whatever the origins,

```math
A_{19}<x A_{40},\qquad B_{19}>x B_{40},\qquad B_{19}-A_{19}>x(B_{40}-A_{40}).
```

Consequently **19 sees a longer second interval or 40 sees a shorter one**, possibly both. The strict sign is the prediction to test locally. Both stations seeing equal durations would reject the stationary comparison with these clearance orders. An actual test must resolve the differences with the errors of both observers.

## Which clock rules survive?

At each receipt after the first, take its ordinal modulo three as the phase j. The local alternating signed books identify the intervening issue. Take the increase in the opposite mark since the preceding receipt as the advance d. Count each gap by its ending receipt. On A and B the respective marginal counts agree exactly at each station.

| Station | Each phase | Advance 0 | Advance 3 | Advance 6 |
|---|---:|---:|---:|---:|
| 19 | 835 | 686 | 1769 | 50 |
| 40 | 1869 | 4772 | 835 | 0 |

Any rule $P_s(j,d)=a_s(j)+b_s(d)$ prices the two intervals equally at each station, contradicting the orders. This includes both proposed [linear mark clocks](CONTRAST_SWITCH.md) when extended unchanged across these cuts. An extra waiting time at clearance or a rate that changes within the run can escape. This is a different grant from [the seven](SEVEN_PLAN.md).

For an arbitrary joint price put $u_s(j,d)=P_s(j,d)-P_s(j,0)$. The differences of the joint counts give the exact comparisons

```math
B_{19}-A_{19}=3u_{19}(0,3)-u_{19}(1,6)-3u_{19}(2,3)+u_{19}(2,6),
```

```math
B_{40}-A_{40}=-2u_{40}(0,3)-u_{40}(1,3)+3u_{40}(2,3).
```

Thus at least one combination must have the required strict sign. No precision threshold follows from the sign alone.

## One price exception suffices on these books

Here is a fitted control in common arbitrary units. Start the first receipts at 7170 and zero respectively. Add the base price for the ending phase to the price for the advance. On 19 alone subtract 832 for phase zero and advance zero.

| Station | Phase 0 | Phase 1 | Phase 2 | Advance 0 | Advance 2 | Advance 3 | Advance 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 19 | 8054 | 6240 | 12551 | 0 | 0 | 2698 | 4252 |
| 40 | 235 | 3432 | 6858 | 0 | unused | 8880 | unused |

This gives $A_{19}=27083945$, $A_{40}=B_{40}=27086025$ and $B_{19}=27086441$. The [reader](opposite_cuts.py) checks every positive opposite count since the opening, every local gap and all 103 clearance comparisons in each direction. The narrowest cross-station margin is 208. Earlier reachable endpoint receipts are covered by propagation of the latest count and local order. The [remaining postings](TRANSFER_EIGHT.md) can be ordered between the assigned dates. Other preparations and independent elapsed-time measurements could refute these prices.

Run **python3 -IBS opposite_cuts.py**. The test reads the block archived before this comparison was chosen.
