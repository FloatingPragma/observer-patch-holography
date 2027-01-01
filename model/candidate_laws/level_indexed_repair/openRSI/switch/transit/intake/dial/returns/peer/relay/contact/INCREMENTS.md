# A sharp 20% discrepancy on one purchase

**2a and 2b · bounded Level 202 · q97 · seed 1477.** On the [F base purchase](ROUTE.md#first-forecast-from-170-alone), both 69 and 96 have a small test of the proposed calibration. Use a separate timer at each. Allow it to read every local payment and the increases in every available peer report. If a larger gain can only increase the time charged to that receipt, **at least one interval at each observer misses its required duration by 20% or more**. A simple price list attains that bound on the selected intervals.

[Direct reports](increments.json.gz) · [Reconstruction and proof](increments.py) · [Signed records](addition.json.gz) · [Earlier timer at 131](../../drift/pulses/GAINS.md)

## What the readings would have to be

Keep the [sixteen books, retained delays and withheld directions](ROUTE.md#second-forecast-without-timing-the-forward-payments). The timing assumption is independent of the counters tested below. Use one fourth of the interval from lifetime credit 59 to 62 at 69 as its own unit. At 96 use one fourth of the interval from credit 53 to 58 there. Both units are positive. Subtracting the delays within each retained class and eliminating over the rationals gives the following durations. The replay checks the identities directly. No absolute origin or shared scale enters the comparison.

| Observer | Local intervals on the left | Required sum | Local intervals on the right | Required sum |
|---|---|---:|---|---:|
| 69 | $2[46,48]+[84,85]$ | $2(2)+2=6$ | $[70,73]+[82,84]$ | $2+2=4$ |
| 96 | $2[42,43]+[71,72]$ | $2(2)+2=6$ | $[64,67]$ | $4$ |

Each doubled interval is the same reading used twice in the arithmetic. Count entries after the first credit through the last. On each side at 69 the issues to 44, 96 and 98 number 2, 1 and 1. Receipts from those partners number 2, 2 and 1. At 96 the issues to 69, 71 and 131 number 1, 2 and 1. Receipts number 1, 2 and 0.

## What a timer can use

Charge a fixed amount per issue by recipient. For a receipt, allow **any** function of its payer and the vector of peer gains on that receipt, nondecreasing in each gain. Sum the charges over an interval. Each function may depend on the observer and the purchase. The comparison allows the full vector even though direct registrations are read on separate repeats. A clock using absolute credit, a changing rate or earlier history has additional information.

A gain is the increase of a partner's highest delivered lifetime credit since this observer's previous receipt. The registered partners of 69 are even, those of 96 odd. Follow every matching payment back through opening A, keeping local order. A receipt inherits the earlier information at that observer and everything reached by its payer at issue. Taking the largest credit reached at each partner therefore reconstructs the vector by induction. The replay checks each directly registered mark up to the last tested stop.

For each receipt on the left there is a receipt on the right with the same payer and at least the same gain **at every partner**. The table gives every positive component on the left and its corresponding value on the right. Unlisted components on the left are zero.

| Observer | Left → right credits | Payer | Partners with positive left gain | Left gains | Right gains |
|---|---|---:|---|---|---|
| 69 | 47 → 71 and 47 → 83 | 44 | 12, 44, 46 | 3, 2, 3 | 3, 3, 3 each |
| 69 | 48 → 72 and 48 → 84 | 96 | 96 | 3 | 3 each |
| 69 | 85 → 73 | 98 | 98 | 2 | 3 |
| 96 | 43 → 66 and 43 → 67 | 71 | 71 | 2 | 4 and 3 |
| 96 | 72 → 65 | 69 | 5, 23, 25, 27, 65, 67, 69 | 2, 2, 4, 3, 3, 4, 2 | 5, 2, 5, 5, 4, 6, 2 |

We registered eight partners per observer on F base, one pair per run, in both traversal orders. Registration reads the mark at the observer. A report can reach it through intermediaries. The signed records match the earlier archive exactly. Every partner with positive gain on the left was registered directly, as were three more for the control below. The predicted sums for those with positive gain on the left were 6, 4, 6, 6, 2 at 69 and 2, 2, 4, 3, 3, 4, 2, 4 at 96 in ascending partner order. Every sum was confirmed. Coverage of the other partners follows from the reconstruction.

## Error and sharpness

The fixed issue counts cancel. Each receipt on the left costs at most as much as its matched receipt on the right. The timer therefore gives $L\le R$ while the equations require 6 and 4. If every individual interval is within a relative error $\epsilon$ in any common scale at this observer,

$$
6(1-\epsilon)\le L\le R\le4(1+\epsilon)
\quad\Longrightarrow\quad \epsilon\ge1/5.
$$

This bound is **sharp for the intervals in the first table**. At 69 take a tick of $2/5$ local units. Charge two ticks for an issue to 44 or a receipt from 98 and one tick otherwise. In table order the four intervals take 4, 4, 6 and 6 ticks. At 96 charge four such ticks per receipt, giving 4, 4 and 12 ticks. These prices attain the bound. The test permits a free overall scale at each observer. It does not require a timer to fit any other interval when assessing sharpness.

## Two controls

**One bit of memory.** Reset a flag at the purchase. Charge one extra local unit on the first issue only and clear the flag. Use the following prices in sixths of a unit on all entries.

| Observer | Price by entry |
|---|---|
| 69 | 2 for either sign with 44 or a receipt from 96, 3 for an issue to 98 or 96, 6 for a receipt from 98 |
| 96 | 3 for either sign with 71, 4 otherwise |

These fitted rules give exactly 2, 2, 2 and 2 at 69, and 2, 2 and 4 at 96. At 69 the same rule gives 2 for both 73–75 and 82–84. The equations require 4 and 2. One bit can thus repair the small comparison while failing a further test on the same purchase.

**Four registered partners.** Use the [independent four-interval control](FIFTY.md). At 69 price the gains from 100, 12, 178 and 182 by 20, 87, 10 and 17 respectively. For 59–62, 62–84, 73–75 and 82–84 this gives 576, 3744, 576 and 288, exactly 144 times the required durations. On 84–85 all four gains vanish. Thus a successful prediction on those four intervals still fails the new comparison.

[Counting closes](COUNTING.md) gives a different timer with memory. It fits both sets at 69 through credit 85 and predicts a new report from 96. The assignment it reproduces is one possible choice of durations.

## Where the same proof transfers

Apply the same stops and fixed receipt matching to the [126 eligible purchases](ROUTE.md#second-forecast-without-timing-the-forward-payments), including F base. Here the additional gain vectors are reconstructed. The mutual 69 and 96 registrations independently check that component through the last stop.

| Observer | Missing an intake close | Some required durations unforced | Durations forced but this comparison fails | Sharp bound verified |
|---:|---:|---:|---:|---:|
| 69 | 3 | 14 | 16 with different payment totals | 93 |
| 96 | 11 | 2 | 28 with a gain inequality reversed | 85 |

Both bounds hold on the same 80 purchases. Failure of this certificate on a purchase leaves the timer question open there. The exclusion on the successful trials uses repeatable delays on other contacts. A discriminating physical measurement would compare the indicated sums at one observer against a clock calibrated independently of those contacts. Changing the putative elapsed time per receipt or allowing the delays to vary can change the verdict.

Run `python3 -IBS increments.py` for the exact checks. With the native dependencies, `python3 -B increments.py --repeat` repeats the 16 registrations in both orders and compares the archive.
