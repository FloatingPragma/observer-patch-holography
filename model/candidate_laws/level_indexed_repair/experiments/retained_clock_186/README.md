# Two bits from one earlier clock report

**2a and 2b · Bounded Level 202, seed 1477, q97.** Observer 186 sees the same 29 ordinary entries in five purchases. Give it the latest credit from 131 delivered on each of its own receipts. **Four memory states are necessary and sufficient** for a deterministic reader of this stream to reproduce one consistent set of dates at 186. The lower bound allows different repeated contact delays in the five purchases. The example attaining it uses equal delays.

[Five purchases and interval proof](../../openRSI/switch/transit/intake/dial/returns/README.md) · [Reports](../../openRSI/switch/transit/intake/dial/returns/pairs.json) · [Exact replay](check.py) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-clock-bits) · OW-26 and OW-27 timing control

## What 186 retains

Use the unextended A, +0, +5, +14 and B purchases after 18’s lifetime receipt 57. On each run use only the 186–131 registration. At 186’s receipt 10 call the report $m$. Save one bit for $m\le56$ and one for $m=55$ or $59$. Read them as a two-bit number, first bit worth two. Keep it from receipt 11 onwards.

| Purchase | Report at 10 | Saved number | Live report at 13 | Required interval from 5 to 13 in units of 7 to 8 | Example date at 13 |
|---|---:|---:|---:|---:|---:|
| A | 55 | 3 | 67 | 70 | 56 |
| +0 | 58 | 0 | 65 | 57 | 43 |
| +5 | 57 | 0 | 67 | 58 | 44 |
| +14 | 59 | 1 | 67 | 61 | 47 |
| B | 56 | 2 | 67 | strictly between 65 and 68 | 53 |

The first two columns of reports come from the books under both priorities. The final column uses the fitted clock with 7 at zero and 8 at one. At 13 even two preparations with the same stored number give different dates because the live reports differ.

## Why two bits

Let the reader start identically at receipt 3. At each receipt it can use its own credit, the latest delivered credit of 131 and any retained internal state. Count any accessible earlier output as memory. Assume strictly ordered dates and a fixed delay between closes on each directed contact within each trial, as in the [signed interval calculation](../../openRSI/switch/transit/intake/dial/returns/check.py).

The reports at 3, 4 and 5 are 25, 25 and 33 in every purchase. A deterministic reader must assign identical dates at 4 and 5. The signed equations give $[4,5]=5R$ for $R=[7,8]$, fixing the same positive unit even if each purchase can choose its own origin and scale. Adding $[5,11]$ to $[11,13]$ gives the interval column above. At credit 13 four purchases have the same live report of 67 and disjoint allowed dates. Even a reader with an arbitrary update rule therefore needs at least four states.

## One attainable clock

The [replay](check.py) verifies the earlier strict solution and both priorities. Use the 65 equal-delay dates at credits 3 through 15 as calibration data. For each tuple $b$ of credit, live mark and saved number store $20T_b-b_1$ for the target date $T_b$, where $b_1$ is the credit. For a new tuple take the largest stored value whose three inputs are at most the new ones, or −1000 if none qualifies. Add the current credit and divide by 20. This reproduces every target. The inputs never decrease within a run, so the credit term makes the date strictly increasing.

Swapping the saved codes for A and +14 exchanges dates 56 and 47 at credit 13. Dropping either bit leaves only two codes for the four readings at 67. The comparison at receipt 10 can assign a smaller code to a larger report. This is why the [bound for monotone functions of consecutive snapshots](../../openRSI/switch/transit/intake/dial/returns/README.md#which-information-can-a-clock-use) still holds. Its reconstruction of 172 from three separate payer traces gives 29 at A[14] and 28 at +14[15]. This reader uses no report from 172.

The fitted table is shared calibration data. No date is withheld. The bound concerns the memory needed to express those interval constraints with this input, and leaves their physical calibration open.

Run `python3 -IBS check.py` here.
