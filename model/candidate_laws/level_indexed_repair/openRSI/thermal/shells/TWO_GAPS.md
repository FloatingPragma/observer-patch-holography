# The ninth payment tests a clock with one exceptional gap

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Suppose observer 40 dates its receipts by one rule on its own records. Allow any one gap to differ from all the others. Suppose the intervals transfer to observer 23 up to an unknown constant factor in each trial. Can an autonomous quantum detector using at most six occupied energies give the recorded payout sizes at 23?

**Eight payments allow this. Nine exclude it. Two exceptional gaps allow all the payments.** The experiment still needs an independent timing and spectral calibration. The record fixes the answers and the matches.

[The local readings](LAUNCH_CLOCK.md) · [Native purchases](extra_ten.json.gz) · [Replay](two_gaps.py) · [A different detector without a gap rule](FIRST_GAP.md)

## Why the same timing rule matters

At first clearance of command one, zero shift and route, thresholds 113 and 118, give $N=20r$ units to each of 21 and 38, $r\ge2$. In X add one unit to 10 at the same cut. O omits it. Compare O and X within each priority. Neither observer 19 nor 40 gets a grant. Both have identical complete signed books and exchanged marks between preparations. At 23, on completing each payout that includes a payment to 40, report the size of that payout. The first nine answers are

| Trial | First nine at 23 | Repeating continuation by index from position 3 onward |
|---|---|---|
| O | `112111222` | `222111` |
| X | `112131112` | `112131` |

The right column names slots 1 through 6 in order. For instance the answer at position 3 is slot 3, and position 7 uses slot 1 again. O differs from this extrapolation at its first two positions.

* **Timing.** Take the same sequence of normalized gaps on 40's two receipt records, with at most one exceptional gap, at the same position and with the same ratio to the regular gap. A deterministic rule on the identical books and marks with identical initialization has this property if it allows at most one exception. Independent timing information can break the premise. Require the gaps at 23's corresponding payout completions to be proportional to the gaps at 40 within each trial. Stationary clock conversion with fixed delay from **completion** to receipt suffices. Constant travel time from an earlier issue alone need not suffice. Test the delay, including handling, independently.
* **Microscopic measurement.** Use identical independently stopped copies in each trial. Require one fixed passive detector to answer with certainty at reproducible dates. Include all memory, signals, timing and power in the time-independent generator. No date, launch count or later input tells the detector how to answer. Count distinct energies with positive weight on this preparation. Even the generator, detector and regular proper interval $\Delta>0$ may differ between O and X. The exclusion needs only a common normalized timing pattern.

The six energies are a testable restriction. Six different *sampled phases* could hide many more energies. The proof permits arbitrary frequencies within the energy count.

## Proof with nine readings

Let $U$ evolve for one regular interval. Purify if necessary with an idle reference. The entire orbit lies in the span of the occupied energy projections of the initial vector, of dimension at most six. Distinct certain answers make the corresponding vectors orthogonal. Their overlap is a function only of the interval between them.

Put the exceptional gap after reading $h$, with length $\lambda\Delta$, $\lambda>0$. Use $h=9$ for no change in the first nine. The [reader](two_gaps.py) checks the following finite comparisons. A lag counts **positions**, with the exceptional length accounted for separately.

| $h$ | Trial | Pairs with different answers |
|---|---|---|
| 1, 8, 9 | O | Every lag 1 through 6 occurs without crossing the exception |
| 4 through 7 | O | Every lag 2 through 7 occurs crossing it |
| 2, 3 | Both separately | Every lag 1 through 5 occurs without crossing it |

The first row would give seven orthogonal regular translates. For the second row let $z$ range over distinct eigenvalues of $U$ on the orbit. Group together the contributions at equal $z$. The six crossing zeros say

```math
 \sum_z c_z z^{d-1}=0,\qquad d=2,\ldots,7 ,
```

where $c_z$ sums the spectral probabilities in that group multiplied by their phases over the exceptional interval. The nonzero distinct $z$ give an invertible Vandermonde system on taking as many consecutive rows as groups. Hence all $c_z=0$. In particular **every group needs at least two energies**. Yet for each such $h$, lags 1 through 3 occur without crossing in O. Thus four regular translates are orthogonal, requiring at least four groups. This would take at least eight energies.

For the last row, the first six regular translates of any orbit vector form an orthonormal basis. Unitarity makes $U$ cycle these slots up to phase. Extend the last regular stretch back to its nominal first slot. This is a definition of the grid, independent of whether the apparatus actually visited the earlier slots. The stretch has at least six samples, so all slot labels are known from the right column above.

In either trial the first **two actual answers** are 1, separated by one regular step. The first vector must lie in the span of slots that give 1 and whose successor gives 1. Indeed the effect for answer 1 acts as identity on its certain slots and vanishes on the others. These possible starts are slots 4 and 5 in O, slots 6 and 1 in X. In each case the slots are adjacent. A superposition with both coefficients nonzero has nonzero overlap with its one-step translate, since there is just one shared slot. The first vector therefore occupies **one** slot.

To advance the actual first date to the nominal first date requires $(\lambda-1)\Delta$. In units of the regular step this acts, up to phase, as an integer shift $s$ with

```math
 s_{\rm O}\in\lbrace 2,3\rbrace,\qquad
 s_{\rm X}\in\lbrace 0,1\rbrace\pmod 6 .
```

The six eigenphases of a cyclic shift are equally spaced. Choose two occupied energies whose relative phase over one step is $1/6$ turn modulo one. Comparing their phases for the two ways to advance gives an integer $m$ in each trial with

```math
 (1+6m)(\lambda-1)\equiv s\pmod 6 .
```

Multiply each relation by the other trial's integer factor. The left sides now agree, while the right sides still have disjoint residues. This rules out even fractional exceptional lengths and arbitrarily high whole turns hidden between samples.

## Controls and the price of equal intervals

A cycle of length $p$ is realized by equal amplitudes at energies $j h_{\rm P}/(p\Delta)$, $0\le j<p$. The regular translates give an orthonormal basis. Group the projections by their labels. These are possible detectors for the payout question only.

* **Eight payments.** Start both at slot 1. Cycle `1121` in O and `11213` in X. Use six regular gaps and then a gap of four steps. The last sample visits position 11 on each cycle, giving exactly the recorded eighth answers. Both cycles would answer 1 at the next regular step, while both records give 2. The proof rules out all the other fits at nine too.
* **Two exceptional gaps.** Use the six-slot words in the table. Start both in slot 4. Allow two steps to sample 2, then three to sample 3, then one for every subsequent sample. The first three slots visited are 4, 6 and 3. Both entire words fit. For $r\ge4$ six energies are also necessary with at most two changes. The last $6r-2$ readings leave a regular run of at least eight samples after two cuts. Every eight consecutive slots of either repeated word have least finite shift six.
* **Different locations.** Even the same exceptional length of three works if the position may depend on the preparation. Start O in slot 5 and change the gap after sample 2. Start X in slot 1 and change only the final gap. This control uses information unavailable to a deterministic clock restricted to 40's identical inputs.

All the positive schedules respect the payment order. In the service, 23 finishes the payout before 40 registers the matching payment, which happens before the next such payout. A linear extension exists with these completions and receipts interleaved. Choose a constant positive delay below the shortest launch interval and interpolate the remaining events in that order. The replay checks this order on all 20 native O and X purchases. This feasibility check gives no propagation law or elapsed time from service order.

**Equal intervals give a different spectral prediction.** On the full $6r$ samples the [finite shifts](LAUNCH_CLOCK.md#why-the-words-continue) are $p=6r-2$ in O and $p=6$ in X. By the [finite word argument](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) these are the exact minima for the number of occupied energies, separately. For each lag below $p$ there is a mismatch, and the cycle construction attains the bound. At $N=120$ this gives 34 versus 6, even though 40's own records agree. The two exceptional gaps reduce both minima to six.

There is a test even with read error $e\le1/2$ at each sample, still assuming exactly equal intervals. For any fixed eigenphase of $U$, add the probabilities at **all** energies giving this phase. Their total is at most

```math
 \frac{1+(p-1)2\sqrt{e(1-e)}}p .
```

Indeed any two of the first $p$ regular translates have overlap bounded by $2\sqrt{e(1-e)}$ from a [mismatch at their lag](FOUR_CYCLES.md#why-the-unknown-spacings-are-constrained). The maximum absolute row sum bounds the Gram matrix norm. Project the sum of the $p$ rank-one sample projectors onto the normalized component of the initial vector at the chosen phase. Its expectation is $p$ times the phase probability, and the nonzero eigenvalues are those of the Gram matrix. At $N=120$ and $e=10^{-4}$, O thus permits **less than 4.9%** at any one phase. Timing error requires a separate bound on phase error. A small date error alone gives no such bound when hidden frequencies are unrestricted.

Run `python3 -IBS two_gaps.py` here. For the physical comparison, measure the receipt intervals and transfer delays before testing the detector. These bounds on a particular measurement supply neither the source density nor the [same-source gravity implication](SOURCE_LINE.md#a-local-inventory-in-units-of-the-same-line) on their own.
