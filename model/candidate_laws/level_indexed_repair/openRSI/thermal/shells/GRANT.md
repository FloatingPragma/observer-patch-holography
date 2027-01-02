# Could the source be receiving fresh funding all along?

**2a and 2b · OW-26 source calibration · bounded Level 202 opening 1486.** On the [192 shell exposures](README.md) all grants have arrived before the first enclosed reading of the larger donor. At least **1,242 different local answers** then lie between two receipts at a leaf. If one passive instrument can distinguish them on a closed autonomous evolution, the leaf can bound the required mean excitation. A driven control reproduces every signed contact with just eight different answers at that donor.

[Native acquisition](acquire.py) · [Archive](records.json.gz) · [Independent control and rational checks](grant.py)

## The funding check

Observers 8 and 23 [recover the four purchases](README.md#what-the-observers-actually-measured). Choose the donor with the larger purchase F by this report, before inspecting its balances. For 3 or 21 use the path from 19 through 8 to that donor. For 10 or 38 use 40 through 23. Start each window at a leaf receipt immediately followed by payment to the relay. End at the next such receipt, or the final receipt. Match transfers by directed ordinal. At the donor include the first receipt reachable from the start through the relay and the last payment returning through it by the end.

In 96 runs all units enter together. In the other 96 the second half enters after two half-services. Each donor can issue at most three times and receive at most twice in those first two half-services. The first enclosed entry is at least the seventh. Thus **neither program adds grants during the enclosed readings**. Corresponding programs have identical signed books and final doors.

The donor begins at balance one. At the first enclosed posting count local receipts R and issues I from the opening of the exposure, including that posting. If the current balance b satisfies
$$
b-1-R+I=F ,
$$
then no later grant can reach this donor, since grants are nonnegative. The two actual programs give $F-9\le b\le F-1$. These balances follow from the recorded contacts and admission protocol. A donor reporting b independently would check that protocol locally. The test by itself says nothing about later funding elsewhere.

## What the leaf could infer

At every donor posting take **balance after posting and signed peer** together. Throughout the interval from the first enclosed entry to the last, even between windows, all these answers differ. Each row covers 32 joint and 32 interrupted runs.

| F | Disjoint windows | Answers inside windows | Answers across whole interval | Separate cost | Whole cost | Whole with error |
|---:|---:|---:|---:|---:|---:|---:|
| 936 | 68 | 1,252–1,464 | 1,686–1,776 | 928 | 1,666 | 1,495 |
| 728 | 60 | 997–1,350 | 1,390–1,636 | 735 | 1,371 | 1,230 |
| 624 | 56 | 866–1,297 | 1,242–1,566 | 635 | 1,223 | 1,097 |

The last three columns give **strict lower bounds** in units of $\pi\hbar$ on mean excitation E times duration. Use one fixed passive measurement on separately stopped copies of the same undisturbed autonomous evolution, at reproducible physical dates in posting order. Supply no index to the detector. Count all memory, power, controls, incoming signals and timing resources in the lower-bounded generator. Use the same stationary conversion to the chosen leaf's own units throughout. The two exact columns require certain answers. The last allows error probability at most $10^{-4}$ per answer.

* For the separate cost, sum the [unequal-gap lower bounds](../../phase_marks/FALL.md#the-time-used-inside-the-source) over individual windows. If the leaf measures duration T across the cuts and each path into or out of the source takes at least X, then $E(T-2kX)/(\pi\hbar)$ exceeds this column for k windows.
* For the whole cost, take the minimum answer count n in the row. Apply the [finite weight test](../../phase_marks/MANY.md#a-finite-rational-test) with $L=n$, $w_j=(n-j)(1+0.9/j)$ for $1\le j\le n$, extending the first segment through 0 and $-1$. The reader checks convexity and both endpoints with rational arithmetic. For the [error test](../../phase_marks/MANY.md#a-fixed-measurement-with-errors) use $\rho=1/50$. Only the first trip in and the last trip out are outside this whole interval. Thus $E(T-2X)/(\pi\hbar)$ exceeds the corresponding whole cost.

Set X to zero if only causal order and a containing duration are known. Take the stronger applicable bound. Adding them would reuse the same readings.

## Why ask for a balance?

In a separate control keep each purchase in reserve. Before each active visit give the donor only enough to bring its spare units up to three, or the remaining reserve if smaller. A worker receives at most three units between visits. Its current spare plus the remaining reserve equals the spare in the joint program. The two programs therefore issue the same payments on the visit, preserving the identity by induction.

The [replay](grant.py) generates this control from the door rules. It matches all eight archived tapes byte for byte and the terminal doors on each pair of runs. Yet the larger donor has only eight different balance and peer answers over the whole exposure, at most six in any window, and $b\le4$ at the first enclosed entry. This control is a calculation on the service rule. The archive contains the two earlier programs.

**Scope for [OW-26](../../../SCORECARD.md).** The check removes late grants on the tested source intervals. Ordinary payments can still carry energy and instructions. The archive alone supplies no passive instrument, physical separation between postings, measured T or proof that the [weighed source covers the excitation](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs). No pilot, radius ordering or acceleration transfers from a different preparation.

Run `python3 -IBS grant.py` here.
