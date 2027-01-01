# Can one early bit resolve every two-unit ambiguity?

Follow the [first comparison](PLAN.md) on level-indexed repair v0.1. The final law remains open. The time readings below are positions on prepared clocks.

## 1 · Work backwards from the ambiguous readings

Use all 21 multisets of zero, one or two additional units on sites 275, 524, 537, 542 and 541. A repeated site is allowed. The weights in that order are 1, 3, 8, 21 and 55. Reduce their sums modulo 24. Three pairs of alternatives coincide.

| Residue | First preparation | Second preparation | Difference in weight |
|---|---|---|---:|
| 0 | No addition | 524 and 542 | 24 |
| 4 | 275 and 524 | 542 and 541 | 72 |
| 8 | 537 | 275 and 541 | 48 |

The first column of preparations never adds to the last two sites. The second always does. A detector for this property needs two possible readings. No function of the three positions alone can separate the pairs if every start modulo 144 is allowed. The test should establish both sides.

## 2a · Read one bit outside the path

Commission 542 to start toward 541 and 541 to pay 516 last in its first triple. Give 516 a single question. Did 541 pay it at the intake containing its first receipt from 519? The first possible payments from 516 and 530 give 541 two units to spend. It has a third exactly when it or 542 got at least one extra. The two fixed starting directions are preparation inputs. The other directions are the seed's own.

Compare the same three late readings with and without this bit. Recompute the zero phases with the commissioned first sides. The decoder gets no timestamp or other new records. Test whether all 21 preparations and the appointment modulo 144 are recovered. In a separate control turn the initial direction of 541 toward 516, leaving all else fixed. The early reading should then always be yes. Keep all ambiguity pairs. The reader must not use a positive bit as evidence of extra funding under this control.

## 2b · Compare with extra information about the appointment

Consider a report chosen in advance as a function only of the starting count k, the same function for every source. Among the six starts with a given residue modulo 24, every two differ by 24, 48 or 72 up to sign modulo 144. Each difference is realized in the table. A report that ever groups two such starts together fails on at least one source pair. Conversely the six values of the integer part of (k modulo 144) divided by 24 suffice, since all 21 weights are distinct modulo 144. Test the lower bound with actual coincidences and the upper bound with a coarse reading of the reference book. This is a separate instrument. It has access to its count from the start. The one-bit reader does not.

## 1 · Verification and exposures

Use the same 24 suppliers as before. Guarantee R = 366 turns. At supplier h with f supplier neighbours, start with one resident and add
\[
  3R-f(R-1)-\sum_{v\sim h,\ v\ \mathrm{on\ a\ device}}
     \lfloor a_v(R-2)/3\rfloor ,
\]
where \(a_v\) counts v's supplier neighbours. By the rth visit every supplier has heard r−1 times from every other supplying neighbour. Each device neighbour has had at least r−1 dispatch opportunities, of which at least r−2 follow complete external inputs. It pays at least \(a_v\) times on each of those visits, hence at least the indicated floor with r in place of R and negative arguments clipped at zero. The needed budget is nondecreasing in r since no more than three inputs are credited per opportunity. Induction therefore gives the guarantee. Check the stock total and all used payments.

Use complete Level 3, stock budget 10,200, placement one, fresh seeds 50311 and 51647, both priorities and independent traversal in both directions. Keep all five marks. Return unused supplies to 0. No grants after launch. Reuse the two routes and terminal calibrations. Enrol reference tickets 213 through 356 inclusive, a complete period of 144. The first long window starts at 73 or later. A transition table on all 243 starting hands and 21 purchases calculated before enrollment entered the long orbit by turn 62. Verify that bound independently of the records. Report repeated uses as dependent. A reading from the first intake has to be retained or communicated to the late reader.
