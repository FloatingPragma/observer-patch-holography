# One elapsed time, three different sector readings

**2a and 2b · OW-03, OW-26 and OW-27.** On three releases observer **5170** receives the same first packet. Prepare the same probe there at credit 216. Under the two timing assumptions below, each chosen stop comes exactly 108 comparison units later. One stop shows sector 0, one shows 1 and one shows 2.

**No response depending only on elapsed time can reproduce those readings.** Even a clock with arbitrarily many internal levels must have error probability at least **2/3** on one of them. This tests using the installed dial as a freely running clock. A detector that processes the intervening arrivals can distinguish the three stops.

[Exact replay](equal_stops.py) · [Three stations and one parameter](THREE_STATIONS.md) · [Choosing time by sector pairs](SECTOR_PAIRS.md) · [Proposed binary measurement](SPLIT_SCAN.md)

## The two assumptions

Use the [520 single releases](COMMON_RATES.md) at opening 1477, bounded Level 202, stock one, placement zero. Clear 8192 each at 732 and 2124 together. Admit one grant on a fresh copy. Each chain is ordered by the actual payments. The first node is a launcher. Its grant adds no receipt. Compare A = 5170, B = 4720 and W = 4300, adding F = 4097 as a fourth observer.

1. **Local exchange.** A step from a receipt at v to the resulting receipt at w takes a positive duration depending only on the preceding payer u, v and w. Include any wait. Use the same prices on all releases. Add them along the chain.
2. **Clock comparison.** At a station a gap between new receipts takes the same duration as a nonzero nonnegative linear combination of [contact ball counts](COMMON_RATES.md#what-the-books-supply). The radius r count includes all original receipts within r working contacts of that station, counting the closing event and omitting the opening one. Take different coefficients at different stations if desired. Include any fixed conversion of units in them. No common zero is needed.

**Consequence.** For **all 3,414 consecutive gaps at A, B and W** the elapsed reading in comparison units must equal a common positive constant times the number of payments. The same holds by addition for longer intervals between these new receipts. Choose that constant as one. The fit exists, by taking every step at unit cost and a ball covering all arrivals at each station. The theorem fixes the indicated readings. It does not fix the individual step prices, assign a universal time, or prove the two assumptions. In particular the fourth station need only meet the comparisons used in the proof.

The [echo comparison](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/README.md) gives the same counts up to units by an independent route if groups have one effective date and directed durations transfer. Under that calibration the three stops below each take 54 round trips. The arguments can be tested separately.

## Cancellation on thirteen releases

At each station number new receipts from one. For a gap g let $M_g$ count triples $(u,v,w)$ with multiplicities and $N_{gr}$ be its count at radius r. At station x write its coefficients as $a_{xr}$. Apply the [40 signed integer multipliers](equal_stops.py) to the equations
$$
 \sum_r a_{xr}N_{gr}=\sum_{uvw}M_g(u,v,w)t_{uvw}.
$$
All triples cancel. The remaining coefficients of the $a_{xr}$ are nonnegative. The reader finds the following minima on the indicated radii.

| Observer | Radii | Minimum | First radius including every arrival over all gaps |
|---|---|---:|---:|
| 5170 | 0–20 | 9 | 21 |
| 4720 | 0–18 | 6 | 19 |
| 4300 | 0–16 | 6 | 17 |
| 4097 | 0–16 | 1 | 19 |

All higher coefficients in the cancellation vanish. All clock weights in the second column must vanish too. Only full counts can contribute at the first three stations. On release 4724 the blocks from new receipt three to six at A and B and one to four at W each contain **the same multiset of 100 triples**. Thus their three scales agree. This proves the claim. The payment counts here come from matching observers' books, without using service visits as time.

The price cancellation uses just thirteen releases, including only 3506 and 4724 from the matched 21 at W. We chose the intervals after inspecting the archive. No equation from the particular releases used in the following comparisons enters that cancellation. The earlier [three-station calculation](THREE_STATIONS.md) allows a subtraction d on 27 gaps. Its attainable d describes what can change if F is omitted.

## A check on a clock of any dimension

At A the first new receipt on each trial comes from 5401. The [signed posting and all 14 entries of the arriving packet](relay_pair.json.gz) agree within each priority. A had no new posting before this receipt. From this identical local information use the same initial preparation, the same exposure response and the same measurement. Keep the grant address, the stop ordinal and all timing side channels out of the readout. The trigger for the external stop may use the local receipt number. No earlier readout or intervention occurs.

| Release | Start credit | Stop credit | Elapsed | Registered sector |
|---:|---:|---:|---:|---:|
| 3892 | 216 | 219 | 108 | 0 |
| 4513 | 216 | 220 | 108 | 1 |
| 4947 | 216 | 221 | 108 | 2 |

The same output distribution must serve all three rows. The three success probabilities sum to at most one. The error floor is therefore 2/3, attained on these three trials by uniform guessing. This argument uses no speed bound, pure preparation, Hamiltonian or dimension restriction. If a hidden initial record distinguishes the releases, or if the system is driven by the payments, it need not have a common response. The [registered detector](../../../RULE.md) advances at receipts and gives the table exactly.

**Finite errors.** Suppose each equality in the cancellation has absolute discrepancy at most e and use the ball readings as elapsed estimates. The absolute multipliers sum to 826. If $c_{xr}$ denotes the resulting coefficient, then $\sum c_{xr}a_{xr}\le826e$. The [reader](equal_stops.py) checks $|\Delta N_r|/c_{Ar}\le10/31$ on all three pairs above wherever the coefficient is positive. At full radius the difference vanishes. Their time spread is at most $8260e/31$. For a response whose total variation distance changes by at most L per time unit, the three success probabilities sum to at most $1+2L(8260e/31)$ by comparing with the first distribution. Use the same argument for preparation or detector errors. Without a bound on response speed, an arbitrarily short time change can matter.

The [single purchase on 3508](PRICE_LIMIT.md) gives a separate timing test on 4947 using only observer 4720. It also separates the two readings at 4300 on 4093 and 3892 taken together.

## Before interpreting a third mean at 4300

Use the [21 matched releases](FIRST_RESPONSE.md#two-controls-without-feedback) whose **entire** local postings and delivered packets at W agree with 3892 on both priorities. For a candidate binary probe with one common response g to total exposure, these are controls with which to challenge the response model. Compare yes probabilities on fresh copies at each stop. The controls assume the same preparation at the start of the indicated interval. Prefixes agree when resetting at credit 373 too.

| Release and interval | Strength | Other release and interval | Strength | Common exposure |
|---|---:|---|---:|---:|
| 4085, 371–375 | 1 | 4501, 371–374 | 1 | 338 |
| 3142, 371–373 | 1 | 4093, 371–374 | 1/2 | 50 |
| 4093, 373–374 | 1 | 3142, 373–374 | 8/11 | 96 |

The first test needs no modulation. Both times become $338-d$ even with just the three original stations. Across the 21, use the same probe with no intervention between start and stop. Reading the installed sector already fails this control since $375\bmod3\ne374\bmod3$. The error floor for a common response on the pair is 1/2. If the cancellation has per-equation error e, the time difference in the four-station fit is at most $826e/7$ by the same count test as at A.

The next two tests require real strength control. The second equality also survives arbitrary d, since 3142's first two gaps are ordinary and so are 4093's first three. In the third equality the ratio $96/(132-d)$ replaces $8/11$ if the fourth comparison is dropped. Each equality predicts agreement even after multiplying both strengths by the same factor, including a common random choice. Agreement alone cannot establish the exposure law. A flat response passes every equality and gives no timing information.

**Reserve the third mean.** After the controls, use the [three binary averages](SPLIT_SCAN.md#predict-a-third-probability) at 371, 373 and 374. Keep the ordinary prefix on the second exposure. Take $U$ from 371 to 373 and $T$ from 373 to 374. For nonzero contrast the predicted interpolation $T/(T+U)$ is

| Release | U | T | Fraction |
|---|---:|---:|---:|
| 3142 | 50 | 132 | 66/91 |
| 4093 | 4 | 96 | 24/25 |
| 3892 | 4 | 106 | 53/55 |
| 3894 | 50 | 14 | 7/32 |

The [order comparison](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/RELAY.md) needs weaker hypotheses to place the fractions on opposite sides of 17/22. At 4720 on 3142 the same cancellation gives 10, 30, 142, 22 and 52 from credits 330 through 335. At marks 332,333,335 it predicts $74/216$. The [two-dial counter](SECTOR_PAIRS.md#a-counter-and-a-clock-hypothesis) also gets the order of P and Q right but gives $146/(292+146)=1/3$. The two predicted fractions differ by $1/108$. The extra exposure instrument and timing assumptions have yet to be established by the law.

Run **python3 -IBS equal_stops.py**. Every comparison is on the specified finite releases.
