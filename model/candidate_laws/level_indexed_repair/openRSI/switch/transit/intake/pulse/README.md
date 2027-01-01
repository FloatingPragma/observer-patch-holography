# Can the other observers recover what 110 heard?

**2a and 2b · bounded Level 202 · seed 1477 · [level-indexed repair](../../../../../SPEC.md).** Hide five complete local payment books. On 132 purchases the remaining readers recover **33,852 signed entries** and all **2,640 delivered marks** of 75 at 110. They need the ordering convention at the hidden receivers. They need no duration per payment. This is reconstruction after disclosure.

There is also a test one receipt **ahead**. [The next mark](NEXT.md) asks how many earlier reports 110 has to keep to predict what 75 will tell it next. [Two memories](../parts/README.md) asks which facts survive if separate observers keep different reports. [Price comparisons](RIGIDITY.md) give the additional hypotheses for interpreting payment counts as clock ratios.

## What to disclose

Start with the [q97 openings and grants](../CLOCK.md). Keep the cut prepared after 18's credit 57, the twelve grants of seven and the transfer from 46 to 14. After the [fourteen pilots](BRANCHES.md), add one unit to each of two distinct buyers, on either opening A or B. All 66 pairs are tested on each. Each buyer gets its entire purchase at the cut. Use the original priority at 27.

Withdraw **52, 79, 83, 108 and 110**. Supply their three doors, receiving priorities, ready hands and the fact that each holds one unit and receives no grant. The other observers disclose the ordered signs and peers in their post-cut books. We use the roster of occupied readers and their opening receipt counts to name events. No post-cut entry, length or delivered mark from a withdrawn book is given. No schedule dates are supplied. The grant vector is omitted from the decoder, though net payments at settlement reveal amounts at occupied buyers.

Start at observer 29's receipt 102. Repeat separately from 14[153] and 16[86]. Brackets count receipts from **that observer's own opening**. All three reconstructions give identical books. Moving the starting point from 29 to either of the others adds one to the path count of every recovered receipt.

## Why the reconstruction is unique

1. **Identify the payments.** A worker holding at least one unit must issue after receiving, before another opportunity to receive. A maximal consecutive run of receipts therefore identifies one intake. Use its final receipt to name its close. The first up to three issues following the close are its first service. Match issues and receipts by ordinal on each directed contact. Draw an arrow between closes for such a first-service payment.
2. **Order the arrivals.** Given one starting close, a path of $k$ arrows ends exactly $k$ alternating service transitions later. This follows by induction from the service rule. The receiving lane serves next, and each arrow uses that very service. Equal counts arriving at a given receiver identify one intake, and smaller counts precede larger ones. This uses the discrete update rule for order. It gives no elapsed time or physical clock common to the readers.
3. **Check coverage from the outside.** All neighbours of the five were occupied. Check that each exterior payment into the five comes from a first service. Its sending close must be reachable along exterior arrows either from the start or from a close in which an exterior reader hears from the five. The latter closes are visible even before the five books are recovered. Check coverage before processing any hidden receipt.
4. **Recover the replies.** At each count, process all arrivals at a hidden receiver in its disclosed priority order. At most one payment can come from each of its three neighbours. It started with one unit and no grant. It therefore issues exactly as many as it received and advances its cyclic hand by that many positions. Follow those issues to other hidden readers or to the next exterior receipt on the directed contact. Continue the exterior paths from there.
5. **Exclude an earlier undisclosed input.** Any arrival missed by this procedure would have a first missed predecessor. A boundary input reachable directly from the start is already scheduled. Every other boundary input has a path from an exterior receipt of a hidden issue. That issue required a strictly earlier hidden arrival. Internal arrivals do too. Thus a first missed arrival is impossible. This also excludes any arrivals before the start. Check each exterior exit ordinal is used exactly once, every input is recovered, and all paths to a close agree.

The argument assumes a valid settled run with this service and funding protocol. For the passive reading, follow each receipt's predecessors by local order and matched payments. Union of the two pasts on receipt gives exactly the credits whose copies have arrived. The number of new receipts of 75 in the past of a given receipt at 110, plus 75's opening 40, predicts its delivered mark whenever at least one new credit has arrived. All tested marks here satisfy this condition.

## A miss that changed the test

The [first design](PLAN.md) used only the 162 readers occupied at the cut. It recovered seven of the first eight preparations. **B with extra units at 14 and 29** failed coverage at 33[105] paying 52. All three starts failed at both priorities. The missing link was an observer who began empty.

At settlement an active working reader holds one unit. Exactly one more receipt than issue therefore identifies an initially empty reader after grants. Such a reader keeps its first incoming unit. Match that receipt by directed ordinal, omit its arrow, then use the rule above on all later receipts. This works even when the first two arrive together, since the excess then has to leave in the next service.

At 154 the book starts with two receipts from 117 followed by an issue back. The first receipt stays first in the matching. The **second** completes the path

$$29[102] \xrightarrow{172} 117[5] \to 154[2] \to 117[6] \xrightarrow{130} 33[105].$$

The labels count arrows. The [replay](forecast.py) checks all 304. On the remaining 124 new preparations the original method missed B with 0 and 29. The revised method recovered **124 of 124**. Its 132 reconstructions split into 105 books of 254 entries across the five readers and 27 of 266. Of the 59 or 63 boundary payments in each purchase, only 32 to 40 are reached directly from 29 without help from the hidden replies.

**Priority control.** On all eight first preparations reversing the inbound priority at 79 leaves every exterior word and every delivered mark of 75 at 110 unchanged. It changes the order of a pair of incoming payments at 79, twice on B with 0 and 5. Using the original priority on the reversed cases therefore gets at least one hidden comparison wrong on every trial. The same disclosed records can fix what 110 heard while leaving 79's receipt order unresolved.

## Reproduce the comparison

Run `python3 -IBS forecast.py` from this directory. [Decoder](blind.py) · [First exterior](outside.json.gz) · [Withheld books and marks](withheld.json.gz) · [Remaining exterior](more-outside.json.gz) · [Remaining targets](more-withheld.json.gz). The reconstruction runs on the outside files before the check reads the targets. The check also replays settlement with the actual grants. The three starting points and the reversed trials add no independent purchases to the totals.

With the native dependencies installed run `python3 -IB acquire.py`. [Acquisition](acquire.py) compares both service traversals, the passive placements for the next-mark study and the stored records. The dates of service in the implementation are never readings on the observer clocks.
