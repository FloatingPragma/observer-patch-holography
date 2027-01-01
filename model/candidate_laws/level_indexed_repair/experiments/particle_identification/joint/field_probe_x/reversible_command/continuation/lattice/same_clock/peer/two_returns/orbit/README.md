# A phase that two payees can read together

[P measures relative phase on its own clock and H dates a return](source/README.md) · [Where the quantum interpretation fails](source/DETECTOR.md)

[What one payee can recover from early payments](exterior/README.md) · [Which payment clocks fail on matched histories?](PREFIX.md)

**2a and 2b · Relative phase on a receipt clock.** F pays P and D. After a one-unit intervention, the two payees agree that each still sees the same distribution of entire 80-contact payment sequences. But when they compare P's answer with D's two contacts later, the fraction of disagreements switches between **zero and one half**. This is an observable change in relative timing. A classical pair of repeating payment streams explains it exactly.

The same apparatus also reproduces the five sharp preparations of the [eleven-pair experiment](../../choice/trine/quarter/turns/README.md) with one local feedback decision. Here the two paid turns undo each other. We find a direct test of where the quantum description stops working.

[Initial test, timing correction and later predictions](PLAN.md) · [Phase and clock calculation](PROOF.md) · [Observer records and replay](#replay)

## What F and the two payees compare

Use both [width-five Level 202 placements](../PLAN.md). At the first, F is 663005, P is 662994 and D is 663006. At the second they are 1727667, 1728332 and 1727676. Start P, H and D at 321 units, the four branch stations at one each, and all other stocks and hands at zero. Add q units to F and either zero or three to its leaf Y. Use each of the sixteen openings once per placement, q from zero to seven.

Every incoming group at F in the measured window has one P and one D payment. F counts its own P receipts. Let $p_j,d_j$ record whether F then paid P and D in group $j$. Both payees independently recover these bits between their own successive triples of issues. All 104 groups match on every release. No elapsed duration is assigned to a payment.

For example, here are the first four positions from group 25 with no extra opening units on the first placement. Both words continue periodically.

| Grant after group 16 | To P | To D | To D read two later | Disagreements |
|---|---|---|---|---|
| None | 1110 | 1011 | 1110 | 0000 |
| One at F | 1011 | 1101 | 0111 | 1100 |

For each fixed Y opening and parity of q, count all four q choices equally. In groups 25–104 **each payee sees precisely the same four words once each** with and without the grant. For each of the 78 available comparisons across the two payees, either zero or two of those four openings disagree. The grant exchanges the two results. This passes in all eight cohorts across both placements. The statement concerns the late F-payment sequences separately. Conditioning on the exact opening or also seeing earlier payments provides additional information.

## One feedback decision prepares a turning signal

F uses the first intake as a reference. Set $Z=+1$ if Y was silent and $-1$ if it paid F. Set $L_j=Z$ for a disagreement of $p_j$ and $d_{j+2}$, and $-Z$ for agreement. Read $M,R,N$ by taking L one, two and three groups earlier. F has all the answers by $j+2$.

1. In groups 18–21 each payee misses one payment. Report $L_{18}$ using just groups 18 and 20 and the original Z. This divides the openings into two sets of eight.
2. If the omission to D comes exactly two places after the omission to P **inside these four groups**, inject one unit at F after group 21. Otherwise do nothing. This fires on four openings at each placement. All sixteen take part. The apparatus has no preparation table.
3. After groups 37, 53, 69 and 85 give two units to F, F, Y and Y respectively. Test the announced sign at each stop. Read again one, two and three contacts later.

| Reading index j | 30 | 46 | 62 | 78 | 94 |
|---|---:|---:|---:|---:|---:|
| Question that returns the announced sign | L | M | R | M | L |
| Matches per placement | 16 | 16 | 16 | 16 | 16 |
| Positive M among eight positive announcements | 5 | 8 | 5 | 8 | 5 |

At each stop a further ordinary contact moves the sharp reading one place around L, M, R, N, L. The recorded distributions of **all eight** signed answers agree with the [earlier preparations](../../choice/trine/quarter/README.md) on each sign. The free releases supply the two Z poles. At j = 30 with positive announcement, the positive R count falls from **4/8 without feedback to 2/8 with it**. The early sign stays fixed on every copy. The timed grants, counting convention and detector comparison are supplied. The special extra source T still needs its own weights.

## Can F see this on just one release?

Yes. Compare the eight groups 14–21 with 26–33 on the **same** feedback run. For example on F = 663005 with q = 2 and Y starting at one, the actual words are

| Payee | Before | After | Advance in contacts |
|---|---|---|---:|
| P | 10111011 | 11101110 | 2 |
| D | 11101110 | 01110111 | 3 |

Each word contains four overlapping windows of length five, with no wrap. Each payee sees the very same four windows once each before and after. Compare the first P bit of each window to the third D bit. The disagreement count rises from **0/4 to 2/4**. The two advances differ, so no common change of starting position fits.

This retrospective comparison holds on **all eight** triggered histories across the two placements. The advances exchange roles at the second placement. On all 24 that do not trigger, the words agree position by position. The result needs no distribution over openings. It counts every possible window once. Keeping the start label distinguishes the before and after words even on a single door. No claim about sampling at equal intervals of proper time follows.

The [three-gap test](TIMING.md) uses different spans on the same two-payee apparatus. Even allowing a separate duration for each kind of payment, a context-independent operation clock and fixed delivery cannot both describe the records.

## Where the interpretations separate

* **Payment phase.** A [separate purchase experiment](../susceptibility/README.md) leaves a choice of two phase conversions if only ordinary fast steps are used. Its active probe selects one. The two payees jointly identify all eight phases in three groups. Their live records confirm the same conversion in 32 of 32 one-unit comparisons. The other conversion misses by half a cycle every time.
* **Quantum state.** Pool the two signs equally. Every individual question gives a fair answer both with and without feedback. F can still ask whether L and R agree on the same page. They agree **4/16 with feedback and 8/16 without**. The [minimum discrepancy](PROOF.md#why-the-mixtures-must-differ) is already forced by joint access. Treating the two pools as one state loses a measured distinction.
* **Clock.** Averaging over the four positions gives opposite Z biases on the two signs. Using each average as its own modular reference would turn them in opposite directions. Both actually advance in the same direction. The [squared disagreement](PROOF.md#testing-a-correlation-clock) also fails reflection positivity. Neither prescription yields a physical energy here.

On [392 pairs of round trips](durations/README.md), both payees repeat their local words while F reverses reply order. These records bound how well all three clocks and both transit times can repeat.

## Replay

Run `python3 -IBS read.py` here. The [reader](read.py) checks the [free and repeated turns](books.json.gz), [one-unit grants](odd.json.gz) and [feedback releases](feedback.json.gz), plus the earlier signed products and independent job bills. The [independent replay](verify.py) reconstructs every payment through settlement. The result is `((2, 5152, 16), (3, 5152, 16))` for early misses, later eight-answer checks on ordinary and prescribed releases, and rejections of the rival shift per placement. The feedback checks run separately in the same replay.

In the [native environment](../README.md#replay), run `python3 -IBu acquire.py`. The [acquisition](acquire.py) checks all 192 releases in both frontier orders and compares the decompressed archives. Service limits locate completed receipt groups and are checked against F's book. They play no part in the observer's time measurement.
