# A stationary clock test using outgoing payments alone

**2b and a conditional 2a test · OW-26/27 · bounded Level 202 opening 1486.** Observer 19 can trigger on its own payments to 8 and observer 40 on its own payments to 23. Neither needs an incoming count or mark to choose a stop. Observers 8 and 23 can run the same comparison on arrival. **Every one of the four possible pairings rules out a fixed price per receipt at both clocks, even allowing 20% errors on all four durations.** This test needs no common start, clearance dates, phase windows or equal signal delays.

[Signed books](crossed.json.gz) · [Exact replay](outgoing.py) · [Comparison with two interior stops](TEN_TURNS.md) · [Earlier receipt comparison](TICK_SPREAD.md)

## Which stops can the observers identify?

Use trial 3 of the [seven purchases](SIX_FRINGES.md#three-equalities-at-21). Command, route and shift zero, thresholds 113 and 118. Grant 240, 240, 150, 410 at 3, 10, 8, 23 after first clearance. On A count payments from 19 to 8 and on B from 40 to 23. Number each stream from one on its own book. The comparison uses the opening to identify the payments, with no requirement on its physical date. The following intervals were selected from the signed paths.

| Stream | Early interval | Late interval |
|---|---|---|
| A | 2 to 44 | 57 to 60 |
| B | 1 to 46 | 77 to 97 |

At both priorities, each arrow in the following list runs from the **receipt** of the first payment to the **issue** of the second.

```math
B_1\to A_2,\qquad A_{44}\to B_{46},\qquad A_{57}\to B_{77},\qquad B_{97}\to A_{60}.
```

The replay matches each directed payment by occurrence and follows local posting order. An issue precedes its own receipt. Thus the early B interval strictly contains the early A interval, while late A strictly contains late B. Choose either sender or receiver as the timer of each stream, keeping that choice for both intervals. This is why withholding the incoming trigger at the two senders does not erase the test. An issue can still depend on an earlier receipt for funding.

## What a second clock must show

At each observer i let $r_i$ be late duration divided by early duration on that observer's own clock. Suppose observers compare dates by positive affine conversions over the indicated intervals, preserving all four paths. This holds for ideal supported clocks with constant relative rates in a stationary description. The containments and cancellation of gains force

```math
\min(r_{19},r_8)>\max(r_{40},r_{23}).
```

For a single pairing only the corresponding inequality is required. With a common calibration of the four stations all four must hold. This also tests the predicted rates for independently timed pulses where changes in propagation delay can be controlled.

**What the native receipt counters say.** Subtract cumulative receipt counts at the selected stops on each book. At a receiving stop include the receipt itself. The two priorities are separate controls.

| Observer | Early, ordinary | Late, ordinary | Early, reversed | Late, reversed |
|---|---:|---:|---:|---:|
| 19 | 126 | 9 | 126 | 9 |
| 8 | 234 | 27 | 233 | 27 |
| 40 | 135 | 60 | 135 | 60 |
| 23 | 247 | 67 | 247 | 66 |

Call the corresponding late to early count ratios $c_i$. In either priority $\min(c_{40},c_{23})/\max(c_{19},c_8)\gt 9/4$. If each interval lasts its receipt increment times a fixed price at its station, independently perturbed by at most 20%, the largest correction factor on a ratio of ratios is $(1.2/0.8)^2=9/4$. No pairing survives.

**One prediction for a local scan.** Let $b_i$ be the change in mean duration per receipt, late divided by early, so $r_i=c_i b_i$. For the senders alone we obtain

```math
b_{19}/b_{40}>56/9 .
```

Thus either the mean period at 19 grows by a factor greater than 2.494 or the mean period at 40 shrinks by a factor greater than 2.494. The same statement holds per payment gap on the two outgoing links. On repeated copies a [random strength scan](TURN_SCAN.md#measure-two-averages-from-the-same-stops) over each interval would return squared angles X. A fixed full transition strength at each station gives $r_i^2=X_{i,\mathrm{late}}/X_{i,\mathrm{early}}$. Propagate simultaneous measurement errors through these ratios.

The posting counts and paths are measured. The scan and the stability of any physical clock remain to be established. A time-dependent conversion between the two local rates and strongly nonuniform local periods remain different explanations. The [order control](TURN_SCAN.md#what-is-missing-from-the-books) permits arbitrary positive whole exposures without an independent timing measurement.
