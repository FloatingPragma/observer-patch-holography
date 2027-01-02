# What one station can bound without knowing the rate at 23

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observer 19 times just the interval from receipt 5 to receipt 10. Observer 23 completes at least thirteen changes between them. If a single autonomous detector can give the answers below, **its excitation action exceeds $(137/12+10^{-4})\pi\hbar$**. Observer 40 has a separate test with nineteen changes. No comparison of clock rates with 23 enters the action bounds. Using one of them to weigh the source needs an independent physical check of what the source covers.

[Records and matching](COMMON_WINDOW.md) · [Exact replay](interval_action.py) · [Fewer samples with a deadline](LINEAR_WAIT.md) · [Two releases](TWO_FALLS.md)

## Four tests with one interval each

Use the [28 trials](COMMON_WINDOW.md#one-question-in-every-preparation). At the first clearance of command one, zero shift and route, thresholds 113 and 118, give 21 and 38 equal grants of 40 or 60. For each amount and priority use O, the five cuts adding one later unit at 40, and X adding one simultaneous unit at 10. Count from the purchase cut. Use either endpoint's own receipt clock.

At every indicated completed update at 23 ask for the previous and current signed entries and the parity of receipts from 40. The stops in each row include **every update** from the first end to the last. Split them into blocks meeting at the displayed ends.

| Observer | Receipts | Block boundaries at 23 | Changes $k$ | Sum $C$ |
|---|---|---|---:|---:|
| 19 | 5 to 10 | 25, 36, 38 | 13 | $137/12$ |
| 19 | 5 to 11 | 25, 36, 37, 43 | 18 | $1321/84$ |
| 40 | 4 to 9 | 17, 21, 25, 36 | 19 | $989/60$ |
| 40 | 4 to 10 | 17, 21, 25, 36, 39, 40 | 23 | $577/30$ |

The [reader](interval_action.py) uses the same signed payment matches as the [twelve-reading comparison](COMMON_WINDOW.md#two-intervals-on-either-clock). Each starting receipt is in the past of the first end, and each last end in the past of the finishing receipt. Within **each block** all answers differ. Every three consecutive answers differ even across a boundary. Signs alone alternate throughout. These are retrospective statements about the recorded books. The [same prefix proof](COMMON_WINDOW.md#one-question-in-every-preparation) works above 40 at each donor.

## The action paid by the detector

Use identical copies with reproducible stops at strictly increasing dates on 23's own calibrated clock. The whole instrument, including memory, power, timing and control, evolves with one lower-bounded time-independent generator and finite mean excitation $E$ above its lower bound. One passive detector gives the correct label with certainty, receiving no time, index or other side information. Physical access to completion of a local update is a premise.

For any row let $T$ be the elapsed time at 23 from first to last end. Then

```math
 \frac{ET}{\pi\hbar}>C+10^{-4}.
```

A block of $d$ gaps costs at least $d^2/(d+1)$ by the [small cases](../../phase_marks/SIX_READINGS.md), [seven readings](../../phase_marks/EIGHT.md) and [twelve readings](../../phase_marks/TWELVE.md). For one or two equal gaps use the [finite Fourier bound](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima). Two unequal gaps with three distinct answers already cost more than two by the [unequal split bound](../../phase_marks/SIX_GAPS.md#three-zeros-from-an-unequal-split). The adjacent intervals add, counting no gap twice. For example the first row costs at least $121/12+4/3=137/12$.

**Why a strict margin remains.** Measure each gap in units of $\pi\hbar/E$. Suppose the total is at most $C+10^{-4}$. Every block is then within $10^{-4}$ of its minimum. The eleven gaps from 25 to 36 must all equal $l$ by the [unequal-spacing exclusion](../../phase_marks/TWELVE.md), with $11/12\le l<1$. In any triple, two different adjacent gaps sum to more than two by the [three-zero lemma](../../phase_marks/SIX_GAPS.md#three-zeros-from-an-unequal-split). Thus the neighbouring gap just outside this block is at least $11/12$.

* For the two rows at 19 use the adjoining block on the right. One gap costs at least $11/12$. Two cost at least $11/6$ if equal and more than two otherwise. Both exceed the corresponding minima plus the margin.
* At 40 use the four gaps immediately to the left, reading outwards. If they all agree their total is at least $11/3$. If the first unequal pair begins at position one, two or three, the total exceeds $2+4/3$, $11/12+2+1/2$ or $11/6+2$ respectively. Each exceeds $16/5+10^{-4}$.

This proves all four bounds. We have not optimized their constants. They ask more of the detector than sampling only twelve ends and a single later answer.

## From a local reading to a source bound

Let $V_i$ be the measured duration at station $i$ for its chosen row. A sufficient bridge is an independently established upper bound $ET\le\pi\hbar Z_i V_i$ for that **same** operation. This gives $Z_i>(C+10^{-4})/V_i$. It does not require the readings at 23 to advance by a fixed amount per receipt.

Here is a physical way to establish the bridge within the [static spherical hypothesis](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs). Let $F_i$ be the exterior radial factor at station $i$ and normalize the lapse $N$ there to one. Identify the source region containing the entire operation inside the smaller sphere. Require its active spacetime region $D$ to lie between the stationary slices at the two receipts of $i$. Include every necessary controller and incoming resource. Require the local excitation action to be covered by the integrated energy density $\rho$ in that region. With the interior balances, regular centre, positive lapse and radial factor, $\rho\ge0$ and $\rho+p_r\ge0$ including supports, one obtains

```math
 ET\le\int_D \rho\,d\mathrm{Vol}_4
 \le V_i\int N\rho\,dV
 \le V_i\frac{M}{G F_i}.
```

The middle step uses $d\mathrm{Vol}_4=N dt_i dV$ with light speed one. The last uses the interior balances to give $N/F\le1/F_i$ through the interior for an empty band out to the station. Thus one can take $Z_i=M/(G\pi\hbar F_i)$. This comparison uses the station's reconstructed static geometry on the trial.

**An independent sufficient check for the first inequality.** For a stationary detector with proper lapse $N_{23}$, locate a stationary supporting region whose density integral on each local slice covers $E$ and whose lapse is at least $N_{23}$. Check the density budget by independent local measurements and the lapse ordering by signal comparisons. The active stationary duration is $T/N_{23}$, so the integrated source on that region covers $ET$ without a numerical value for $N_{23}$. The lapse ordering and energy accounting are extra hypotheses. An outside drive, a source in the vacuum band or a support extending beyond the timed slices can invalidate the inference. The payment matches give none of these geometric placements.

Use the [two-station survey](TWO_FALLS.md#before-either-release) and its measured period ratio $g=F_{40}/F_{19}$ if comparing both bounds. For the [release prediction](TWO_FALLS.md#the-prediction), each row supplies a lower bound for $Mh_1/F_{19}$,

```math
 L_i=G\pi\hbar h_1\frac{C+10^{-4}}{V_i}
 \begin{cases}
 1 & i=19,\\[2pt]
 g & i=40 .
 \end{cases}
```

Use the largest independently covered bound on a **single** preparation. Keep both releases out of the calibration. The operation at 23 is timed internally for the local theorem. The physical bound can eliminate that duration from the prediction. No elapsed time, source coverage, field equation or gravity reading is derived from the ledger alone.

Run `python3 -IBS interval_action.py` here. The [variable-drive control](DRIVEN_SIGN.md) shows why an arbitrary programmed detector changes this inference.
