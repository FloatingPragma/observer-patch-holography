# Which of two consecutive gaps at 1360 lasts longer?

**2a and 2b · OW-26 and OW-27.** On pulse 16 at observer 1360 compare the gap L from receipt 283 to 939 with J from 939 to 1207. Use the receipt positions in the [two-pulse comparison](TWENTY_SIGNS.md). Two ways of pricing the work recorded by nearby observers predict **opposite signs**.

* Give each credit a nonnegative weight that can only decrease or stay constant with the number of contacts from the station. Every such clock reaching at most eight contacts that fits the two stations' receipt order on 16 requires $J/L>7951/7920$.
* Count each credit within nine contacts once. This gives $J/L=87/91$. This clock permits a common relative rate for all 250 pulses, allowing a fresh offset on each.

Two independently timed advances at 1360 with the same local calibration could separate these predictions. The work counts are measured. The rule identifying a duration with a weighted sum of them is a hypothesis.

[First 23 probes](receiver_843.json.gz) · [Probes 24–250](credit_balls.json.gz) · [Contact and donor records](two_wells.json.gz) · [Exact comparisons and bounded source calculation](credit_balls.py) · [Native acquisition](acquire_credit_balls.py)

## Whose readings enter?

Use [bounded Level 202, opening 1477](RADIAL.md#preparation-and-units), placement zero, one unit per worker. Grant 8,192 at 2124 alone and clear. Add one at 843 and clear, 250 times. This extends [preparation Y](RECEIVER_843.md) without changing any of its 23 paths. We selected pulse 250 retrospectively in a search through continuations. It has 3,741 payments. All 178,520 probe payments agree under both intake priorities and both traversals.

A is 381 and B is 1360. Every pulse has just one live surplus. Match each issue to its credit by directed contact and ordinal. The archive lists the issuers starting at index zero with the funded launcher. At index i greater than zero the issuer has just received payment i. The last issue goes to collection. The positions order the originals without assigning time to the indices.

For each station the **ball of radius d** includes all workers reachable in at most d reciprocal contacts, excluding the collector. Every worker through radius nine actually used all three contacts in the initial purchase. There are $3d$ workers at each positive distance d through nine. Between two marked receipts of the station, pool the increments of the members' own credit counters, excluding the first receipt and including the second. Count each original once in each comparison. The two groups may overlap. A later comparison of their books with the signed chain identifies which credits belong to the interval. The method requires no simultaneous reading of distant clocks. It does require access to those other books. We do not assume that their contents reach the station by the closing receipt.

Let $N_d$ be this count. Allow the two stations to choose their weights independently. At either station choose a fixed list $w_0\ge w_1\ge\cdots\ge w_R\ge w_{R+1}=0$ with $w_0>0$. A credit at distance d through R costs $w_d$. Use the same list across the probes. Then the proposed local duration is

$$
T=\sum_{d=0}^{R}(w_d-w_{d+1})N_d.
$$

Every denominator interval contains at least its last local receipt. Thus the ratio of any two durations at one station lies between the extreme ratios for the uniform balls through R. This follows by multiplying each ball's ratio by its denominator and its nonnegative coefficient before adding. The same reasoning transfers linear inequalities in several readings at one station.

On pulse j express a date $t_B$ in A's units as $b_j+r_j t_B$, with $r_j>0$. Require the comparison to preserve the strict ordering of every receipt of A and B on that pulse. The offset is free. Between pulses no duration is priced. We first allow different rates on different pulses.

## Five pairs of intervals

The labels in a row identify the two readings to compare. For example $P_A$ is A's interval on pulse 1. U includes the short interval after J.

| Pulse | At 381 | At 1360 | Enclosing interval |
|---:|---|---|---|
| 1 | $P_A$ 444–692 | $P_B$ 87–765 | $P_B$ |
| 16 | X 318–574 | L 283–939 | L |
| 16 | I 574–1244 | U 939–1209 | I |
| 250 | $Q_A$ 860–1646 | $Q_B$ 1055–1481 | $Q_A$ |
| 250 | $V_A$ 1646–3450 | $V_B$ 1481–3645 | $V_B$ |

These are the uniform counts on those intervals and on J.

| Radius | $P_A$ | $P_B$ | X | L | I | U | $Q_A$ | $Q_B$ | $V_A$ | $V_B$ | J |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 1 | 2 | 1 | 1 | 2 | 1 | 2 | 2 | 1 | 1 |
| 1 | 7 | 4 | 8 | 4 | 4 | 8 | 4 | 8 | 8 | 4 | 6 |
| 2 | 16 | 10 | 19 | 11 | 11 | 19 | 8 | 18 | 22 | 12 | 17 |
| 3 | 29 | 19 | 34 | 24 | 23 | 33 | 14 | 31 | 43 | 26 | 31 |
| 4 | 46 | 33 | 49 | 41 | 42 | 52 | 26 | 46 | 67 | 47 | 50 |
| 5 | 66 | 52 | 64 | 61 | 68 | 74 | 44 | 62 | 93 | 76 | 72 |
| 6 | 87 | 73 | 80 | 86 | 99 | 97 | 69 | 80 | 118 | 112 | 95 |
| 7 | 108 | 97 | 94 | 115 | 129 | 123 | 98 | 101 | 143 | 154 | 121 |
| 8 | 128 | 123 | 110 | 147 | 158 | 150 | 130 | 125 | 170 | 202 | 148 |
| 9 | 146 | 148 | 132 | 182 | 190 | 176 | 164 | 155 | 202 | 253 | 174 |

**The comparison at B alone.** On 16 the two enclosures force $X<r_{16}L$ and $I>r_{16}U$. Thus $U/L<I/X$. Through radius eight the table bounds $I/X\le79/55$. At B each of the first nine rows satisfies

$$
7920(J-L)\ge31L+(79L-55U).
$$

The inequality transfers to every allowed weighting at B. The parenthesis is strictly positive by the enclosures, giving $J/L>7951/7920$. The last row gives $174/182=87/91$. Relative errors below $31/15871$ on each measured advance preserve both signs even with opposite endpoint errors. This follows by comparing $7951(1-e)$ with $7920(1+e)$ and $87(1+e)$ with $91(1-e)$. If the error bars leave the sign undecided, retain both possibilities.

## How many neighbours are needed?

With at most five contacts the same two enclosures on 16 are impossible. The table gives $I/X\le68/64<74/61\le U/L$. Uniform radius six fits every one of the first 249 pulses separately. On 16 and 23 its complete rate intervals are $(40/43,99/97)$ and $(1/28,27/10)$.

Pulse 250 excludes every weighting through six contacts. It requires $Q_A/V_A>Q_B/V_B$, while the counts give $Q_A/V_A\le69/118<80/112\le Q_B/V_B$. Uniform radius seven works on all 250 pulses separately. Thus the minimum radius allowing separate rates increases from six to seven.

**A rate change forced by two probes.** On 1 and 250 we have $P_A<r_1P_B$ and $Q_A>r_{250}Q_B$. Through eight contacts,

$$
\frac{r_{250}}{r_1}<\frac{Q_A}{P_A}\frac{P_B}{Q_B}
\le\frac{130}{128}\frac{123}{125}
=\frac{1599}{1600}.
$$

The two maxima are taken independently. This bound is sharp as a supremum. With the uniform eight-contact rule a common rate for the first 249 pulses can lie anywhere in $(128/123,79/75)$. On 250 the rate can approach $26/25$ from below. Approaching the first lower endpoint from above gives the claimed supremum. A fixed rate has become impossible. For uniform radius nine the common interval across all 250 is $(73/74,164/155)$, including one.

**Can one group stay smaller?** If both groups reach at most nine contacts and a common rate must work, A needs at least nine and B at least seven. For A through eight, allowing B to reach nine leaves the maximum $P_B/Q_B=123/125$ unchanged. For B through six and A through nine, the enclosures on 1 and 16 give

$$
\frac{r_{16}}{r_1}<\frac{I}{P_A}\frac{P_B}{U}\le\frac{190}{146}\frac{73}{97}=\frac{95}{97}.
$$

These two separate minima can be attained together. Uniform radius nine at A and uniform seven at B give the common interval $(146/97,190/123)$. This provides a control for the sign prediction. For these two groups, $J/L=121/115>1$, while uniform nine at both stations gives $87/91<1$. Multiplying every B weight in the seven-contact rule by $38/25$ puts one inside its common rate interval without changing the sign. Thus even fixing the relative rate at one would leave two different predictions at B.

**How to check sufficiency.** For each pulse accumulate both sets of dates from the credits. For an A date x preceding a B date y, the offset must exceed $x-r_j y$. The reverse order supplies an upper bound. Every lower bound must be strictly below every upper bound. Intersect these linear restrictions on the rate with positivity. This gives the exact open interval for that pulse. Internal dates increase already. With only one side of the offset bounded, there is always room. The [reader](credit_balls.py) checks all pairs of receipts on all 250 probes for each uniform radius from six to nine, including pulses with no restriction. It also constructs an offset at rate one for each pulse under both final controls and checks the full merged order directly.

## What does the source predict?

Apply the [weak stationary proposal](TWENTY_SIGNS.md#predict-the-sign-from-the-interventions) separately to the probes. It uses the [harmonic continuation](HARMONIC.md) $\Psi$ of the issue counts divided by three. Up to fixed positive gains the rate is $1+\eta(\Psi_B-\Psi_A)+O(\eta^2)$. By linearity the starting purchase cancels in the change from 1 to 250. Freezing immediately before the probes uses issues on 1 through 249. Freezing just after clearance uses 2 through 250. Applying the [bounded calculation](HARMONIC.md#reproduce-the-square-root-with-integers) to each measured increment gives

| Comparison | Change of $\Psi_B-\Psi_A$ |
|---|---:|
| Before | $(3.13841,3.13843)$ |
| After | $(4.19388,4.19390)$ |

The numerical error per value of $\Psi$ is below $10^{-6}$ before display rounding. Either convention predicts an increase for sufficiently small positive coupling. **That rules out the combination of this source response, affine comparison and any of the fixed weightings through eight contacts.** In units giving rate one at zero coupling, both the uniform nine-contact rule and the rescaled control permit sufficiently small changes of either sign. One lies inside both common intervals and the pulse family is finite. We chose the multiplier for the control to show this freedom. No independent calibration fixes it. A successful fit establishes compatibility. It does not select the nine-contact rule, calibrate the source energy or measure a gravitational shift.

## What the phase detector would still have to supply

On the [eight original gaps](TWENTY_SIGNS.md#what-the-observers-compare) the station alone receives exactly once per gap. The [three-phase dial](../../../RULE.md) therefore advances one sector every time. Treating the full single-credit increments as durations makes both strict cross-product tests ties. For a uniform ball, adding the reported sector advances modulo three gives the credit count modulo three by [the supplied modular clock theorem](../../../../../../Lean/ObserverPatchHolography/PayRule/Clock.lean#L165). On I of pulse 16 the balls of radii six, eight and nine give counts 99, 158 and 190, hence different summed indices 0, 2 and 1. This is a comparison of several observers' reports. A coherent two-level evolution does not follow from that sum.

One way to time L and J independently is to use the [transition scan](TURN_SCAN.md#measure-two-averages-from-the-same-stops) on fresh matched copies. Keep one frequency standard at 1360 through both intervals. Test whether changing only its calibrated strength changes the binary return against a stored reference while leaving the probe path and exposure intact. Recover the two positive unwrapped angles and compare them. No setting at 381 enters this sign test.

The [two-shot detector](../../../DETECTOR.md) uses a different opening and supplied controls. Even with a finite hidden appointment drawn with fixed setting-independent weights, deterministic binary answers at each setting give only finitely many possible return probabilities, one per subset of appointments. For any positive angle x this cannot give the ideal $(1+\cos(sx))/2$ for almost every continuously uniform s. This observation leaves finite-precision approximations and different instruments open. An [ideal count fit](../../../../../../Lean/EventAlgebra/OperationalPhaseInstrument.lean#L10-L36) cannot certify the required operations. The acquisitions here supply the paths and credit comparison only.

Run **python3 -IBS credit_balls.py** for the offline replay, or **python3 -IB acquire_credit_balls.py** in the model environment to verify the signed chains again. The native run checks the first 23 paths and compares the remaining 227 with the compressed extension. Its optional `--record` mode creates only a missing extension.
