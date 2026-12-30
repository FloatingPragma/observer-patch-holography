# Timing a distant train by the order of a round trip

Observer 1950 acknowledges its 370th pilot receipt. That event precedes a distant sequence of four-payment circuits at 62737. The last circuit precedes another receipt at 1950. The order bounds the average source interval by **2.000354 average pilot periods at 1950** on the finite family below. The elapsed delays on the two reporting paths can vary.

### Which clock supplies the bound?

Write F for 62737. Each F interval runs from an issue to 62742 to the next issue to 62742. Each report relay pays its predecessor as well as its successor on a whole turn. From a particular 1945 issue, a chain of 366 matched payments reaches F. A second chain with 366 transfers returns to 1945. [Four ordered transfers per source interval](../CLOCK.md)

After the line fills, one repeating block contains one F opening and two 1945 issues to 1950. Index the blocks from zero after F's 190th issue to 62742. Let g(k) be the first 1945 issue to 1950 in block k and f(k) the F opening in that block. The chains give

    g(k) precedes f(k + 273)
    f(k) precedes g(k + 93).

The reader checks directed ordinals in all 752 repeating books. Crossing the last local entry advances to the next block. Each block begins and ends after a complete service, so both sides of each payment belong to the same block. These cuts reconstruct local records. Only the identified observer events supply time comparisons. [Causal reader](read.py)

For N intervals starting at f(273), g(0) precedes their start and g(N + 366) follows their end. In the other direction, f(273) precedes g(366) and g(N) precedes f(N + 273). In units of a uniform **1945 issue period**, the mean is strictly between 2 − 732/N and 2 + 732/N.

### Use 1950's own received marks

In the original mature preparation 1950 only receives. In the new one its 370th pilot receipt triggers an acknowledgement. Three supplied grants pay for a full turn to 1949, 1945 and 1947. Each neighbour receives the payment before collection. Removing the three extra issues and matching receipts recovers the four original prefixes. The science guide has already returned at mark 23. [Four clock and neighbour records](early.json.gz)

At the cut 1945 has already heard the acknowledgement and paid 1950 379 times. Thus receipt 370 precedes g(0), whose payment reaches 1950 as receipt 380. The final issue g(N + 366) reaches 1950 as receipt 380 + 2(N + 366). At N = 2²¹ this gives

    mean F interval / mean duration per bounding receipt gap at 1950
        < (4,195,416 − 370) / 2,097,152
        = 2.00035381317138671875.

Both intervals use **a common dating of events that increases along the measured causal order**, such as 1950's reconstruction of the source events. The denominator uses the actual bounding interval divided by its ordinal difference. The inequality allows variable individual intervals and arbitrary endpoint phases. A comparison with the independently parametrized proper duration of 62737, or transfer of this average unit to an early optical measurement, requires a separate physical calibration.

### Why the finite extension works

Preparations of 256 and 640 openings were run with ordinary native service. In the 640 preparation with the acknowledgement, execution on two collars with opposite enumeration verifies **370 consecutive copies byte for byte**. Both paths fit on the actual books, for example with three F intervals inside the outer bound. [Native certificate](certificate.py) · [One copy of the 752 books](period.json.gz)

1. At successive cuts the ready doors, masks, all working holdings outside 1945, pending grants and service parity agree. The repeated block spans four native half-services. The guide has returned, the acknowledgement has finished and the dense arm has no delay gate. Each block depletes 1945's stock by six and increases the collector by 749 including 743 new grants. Each helper, feeder and report counter advances by one. Spending agrees at every station with its remaining grant capacity.
2. Increasing the finite budget parameter by K adds six pilot units and 743 units of grant capacity per added block. The reserve at each working station increases by exactly its measured expenditure. The two source and report caps each increase by K. Native service caps each eligible issue count at three while the large 1945 holding remains above three. The other two pilots have spent their supplies before the cut. During the prefix all source and report guards stay below their caps. Increasing these budgets preserves the entire prefix.
3. From the same hands, stocks and active control conditions, each service in the block chooses the same issues, deliveries, local grants and collections. After the block the extra available resources and the distance to each cap decrease by one block's allowance. Induction gives the additional signed records. The collector never funds an issue in this steady phase. The original masks are zero. The lab consults absolute counters only at the checked caps and the specific guide and pilot conditions.
4. From the 640-opening preparation take K = 2²¹ + 367. The reserved inventory with the acknowledgement is 1,571,525,369, within the signed 32-bit stock range. The repeating portion alone would produce over 4.78 billion signed entries. The native simulator caps a single tape allocation at one billion entries. The long record is proved by finite repetition, with 370 copies directly verified in the native implementation.

Run `python3 -IBS read.py` for the signed order checks and `python -IB certificate.py` in the simulation environment to replay the acquisitions and native recurrence.

### Timing both ends with the 1950 receiver

Two more controls acknowledged pilot marks 400 and 401. On a separate preparation the held 437th mark precedes F's 493rd issue to 62742, and that issue precedes 1950's 1,170th pilot receipt. The prediction uses the next even pilot issue at 1945 and the two signed paths above. The acquisition checks 420 native copies through the held window. Removing the acknowledgement payments and their three matched receipts recovers the complete unmodified books. The source and all other books agree throughout. A further reply at mark 637 in the same finite exposure preserves the same relations 100 source intervals later. [Held prediction](THIRD.md) · [Changed books](marks.json.gz) · [Independent reader](paired.py)

In the long program repeat the second acknowledgement at mark 437 + 2N. Both replies use fresh grants after their triggering receipts, and all three outgoing payments are collected. In the held two-reply preparation the working holdings, hands, pending funding, line counters and native service phase all agree with the control after each full turn. The only persistent changes are the extra signed entries, three more grants spent per reply and the counter that prevents paying twice for the same acknowledgement. Translating the second repair by whole blocks preserves its input slot, active conditions and those restoration checks. All intermediate original causal paths still exist. The second reply adds three units to the required grant budget.

Choose the N source intervals beginning with F issue 493. The two replies give nested **1950 receipt** intervals. At N = 2²¹, the source span contains the interval from receipt 1,170 to 4,194,741 and is contained in the interval from receipt 437 to 4,195,474. This uses just record order under a common monotone dating. Under a uniform received period at 1950 it gives

    1.999650478363037 < mean source interval / 1950 period < 2.000349521636963

The displayed decimals approximate the exact open interval (2 − 733/N, 2 + 733/N). With varying 1950 periods, the lower inequality uses the inner mean duration per gap and the upper uses the outer mean. The two means need a separate comparison to serve as one unit. Neither calculation fixes the separately parametrized proper time of F. Replay with `python -IB replies.py` and `python3 -IBS paired.py`.
