# Can A recognize the failures locally?

**A can predict from its 53rd return even with arbitrary starting doors, provided trips beyond A remain separate.** The first 52 directed intervals suffice. The local check below rejects all 100 false hits in the original experiment. It fails on new releases.

## The first usable return

Use [the same dictionary and crossing convention](README.md). Assume A to X payments launch separate trips on the eleven workers beyond A. Each clears before the next payment, including delivery back to A where a trip ends that way. Start with one resident each, no other downstream grants, and continue long enough to score the word. The orientation and first X door still supply the correspondence of crossing ordinals.

Just after X pays A, its last door is fixed. The ten other workers have at most $3^{10}=59,049$ possible lists of last doors, including mutually pointing pairs. For an unused door record, take the predecessor of the planned first issue. The [reader](safe.py) enumerates **every list on each layout**. Each new payment from A starts at X. Follow it until exit or payment back to A. Within three such trips X completes a turn, paying A once and Y once. Between successive returns the number of trips equals A’s own count of payments to X. Multiply it by three as before.

After 52 intervals the dictionary gives the exact next 216 payer and issue pairs at Y on every list, starting with the first X payment to Y after the last return. Two lists can agree on the last 51 intervals yet differ on that word. This proves a sharp length for this reader on separated trips. No preliminary discard is needed. This calculation makes no prediction about a stationary entropy table from an arbitrary start.

**[Gravity’s Level 2 pair](../START.md).** Take [seed 1492](../balance.json.gz) and [its control](../pair.json.gz). The first 156 receipt and issue pairs at X match. A counts identical first 51 intervals, then two outgoing payments to X in the original versus one in the control. A’s 53rd mark corresponds to X issue 158. The prediction starts at issue 159, which Y hears on receipt 70 or 72. Y pays 96 or 0 respectively. A correctly predicts the two different words. This leaves X’s ambiguity at issue 156 intact.

## What A can check

A begins with one resident and has two working neighbours. Each can pay at most once per intake and A can clear both payments on its next service. A run of consecutive receipts therefore identifies one intake. A continuously funded adjacent feeder pays on every intake, so one receipt from X arriving alone rules out such uninterrupted supply over the sample. It does not establish that X’s side cleared between payments.

Require at least one of the preceding two returns to arrive alone. The columns below give results **after** this check. Missing means the remaining 52 directed intervals have no dictionary entry. Rejected counts every window excluded before looking up a word. Each release contributes the 213 overlapping windows ending at returns 53 through 265.

| Releases | Right | Wrong | Missing | Rejected |
|---|---:|---:|---:|---:|
| Original 16 | 2,556 | 0 | 0 | 852 |
| New seeds, one station | 0 | 0 | 0 | 13,632 |
| New seeds, two stations, eleven books replay separately | 12,764 | 0 | 0 | 16 |
| New seeds, two stations, other four releases | 584 | 154 | 114 | 0 |
| Extra at 7, one station | 0 | 0 | 0 | 11,076 |
| Extra at 7, two stations | 10,468 | 298 | 296 | 14 |
| Extra at 12, two stations | 432 | 0 | 516 | 4,164 |

On all 60 new releases admitting the [eleven-book replay](../future.py), even the 16 rejected predictions were correct. Such a replay can fit an actual overlap. The [extra two door readings](CLEARANCE.md) test clearance on a two-station feed and locate the forecast without X’s first door. The failures on the four other releases and at position 7 rule out using these two earlier marks as a certificate. The extra grant at 7 is a source inside the eleven-worker region. Its tests probe a different preparation.

Run `python3 -IBS safe.py` for both enumerations and the archived releases. Run `python3 -IB safe.py --native` with NumPy and a C compiler to include the final three rows, checking both service traversals.

## Plan recorded before the extra grants

**2a and 2b · planned transfer after the 16 busy openings.** Keep the [52-interval test](README.md#when-two-trips-overlap), input dictionary, Y target, supplied starting door, two placements, both priorities and returns 53–265. Restrict the input to the directed counts. Before reading the current return, require that at least one of the previous two returns from X was the only receipt in its intake at A. A recognizes such a return by an issue on each side, allowing the beginning of the book. Compare requiring just the previous return to be alone.

On the earlier 16 openings the two-return check rejects all one-station windows and retains every longer-feeder forecast. The single-return check loses 142 correct forecasts. Use the same two-return check without changing it on the following fresh releases.

1. Repeat the one- and two-station trials with 1 through 13 extra units initially at position 7, as in the [phase test](../PHASES.md). Expect no accepted one-station windows and accurate two-station answers where accepted.
2. Repeat the two-station trials with 1,200 through 3,200 extra units in steps of 400 at position 12 instead. This can sustain a dense stream until that extra stock runs out. Test whether a change of pace can fool the check. No success expectation here.

Use native ordinary settlement, both traversals and the same A and Y charts. Keep missing words, incorrect predictions and rejections separate.
