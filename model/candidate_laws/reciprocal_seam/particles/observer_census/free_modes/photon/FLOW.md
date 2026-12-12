# Which way does the radiation travel?

Observers 1557806862 and 1557806863 share the only crossing into a group of 59 loops. **Over comparison 13 to 14 the simulated counters resolve a gain on that side for the original pulse and a loss for the timed pulse.** Both pulses come from observer 1557806150's circuit on face 67. The one-quantum frequency weights agree. The times at which energy crosses the bridge differ.

Over a longer interval the model predicts a net gain for every superposition of these two one-quantum patterns. The amount depends on which superposition the sender prepares. The short count experiment and the longer numerical prediction answer different questions.

[Design and prior exploration](FLOW_DESIGN.md) · [Simulation](flow.py) · [Counts](flow.json) · [Independent calculation](verify_flow.py) · [Launch timing](TIMING.md)

## What the observers compare

Use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Use the [rank-49 preparation](QUANTUM.md) and the coherent 512-appointment alternative. Match comparison numbers on the participants' declared schedules from the last appointment. No observer has measured a physical duration here. A timed pulse can already have reached the far bank at that appointment.

The table bounds the contribution of exactly one quantum to the change in the parked-reference field budget per selected trial. Positive means transfer along the arrow. Each interval covers both assignments of the shared seam's stored energy and every fixed fraction between them. The second station pair, 1557806169 and 1557806886, has another route around its seam. There the entry describes only that contact.

| Faces | Comparisons | Original | Timed |
|---|---|---:|---:|
| 143 → 140 | 13 → 14 | [0.6068, 0.6984] | [−0.0631, −0.0309] |
| 75 → 72 | 13 → 14 | [0.2803, 0.3952] | [0.1397, 0.1453] |
| 75 → 72 | 24 → 25 | [0.9705, 0.9953] | [−0.3573, −0.3487] |

These are simulated detector records under the declared free step, quantization with κ = 18 and parked vacuum. The apparatus supplies source coherence, phase calibration, ideal passive mode sorting and lossless threshold detection. It must check the other modes for vacuum across the aperture. The station addresses locate the comparison. Two isolated local counters could not implement the whole instrument. The archive supplies the geometry and source history.

## From clicks to a regional energy change

Write C with seams as rows and faces as columns, h = 1/3 and sym(a,b) = (ab+ba)/2. Use the [finite field budget](../../../../openwave/row_26/field_budget/FieldBudget.lean) with its incidence transposed. The scalar identities extend to symmetrized products by bilinearity. With B′ = B − h CᵀE and E′ = E + h CB′, the change of E²/2 equals sym(E′−E,(E+E′)/2). The change of sym(B,B′)/2 equals sym(B′,B″−B)/2 with B″−B = −h Cᵀ(E+E′). Every internal term cancels.

For seam e from f to g put x = Cₑf(Eₑ+E′ₑ)/2, y₀ = B′f and y₁ = −Cₑf Cₑg B′g. The transfer is h sym(x,y₀) when the far bank includes the seam and h sym(x,y₁) when it excludes it. In the parked vacuum the excess is zero. In the one-quantum block, write x and y for the annihilation rows of the two quadratures. Subtracting the vacuum contraction leaves h(x†y+y†x). Thus for any input density, including higher occupations, the contribution from its one-quantum block alone is

    [q(x+y) − q(x−y)] / 6,
    q(w) = ‖w‖² Pr(exactly one in mode w/‖w‖ and vacuum elsewhere).

Use fresh selected trials for each sign. Split the sorted mode equally with vacuum. Count one output firing (s) or both firing (d) only when all other modes are empty. Keep every trial in the denominator. With n positive quanta in the mode, one output alone fires with probability 2^(1−n). For n ≥ 2 this is at most half. Hence max(0,s−d) ≤ q/‖w‖² ≤ s for the underlying rates. The inference needs no assumption about the source's occupation probabilities.

The simulation uses the odd coherent arms of the timing experiment. For normalized row u the probability for odd n and vacuum elsewhere is |Σ cᵢ(u zᵢ)ⁿ|²/(n! D) with D from the launch calculation. The omitted tail above 31 is bounded by 200 × 34/(33 × 33!) since |u zᵢ| < 1 and (Σ|cᵢ|)²/D < 200. Draw 2²⁶ trials per setting, seed 1557806862. Use exact binomial limits with tail probability 0.01/96 across 24 settings, two rates and two tails. The simultaneous 99% coverage concerns sampling under this instrument. Exploratory sign predictions preceded the draws.

Run `python3 -B flow.py` and `python3 -B verify_flow.py` here with the [archive mounted](../../../../RUNS.md). The second calculation uses coherent overlaps, face coordinates and successive electric and magnetic kicks. It reproduces the counts and limits, reverses the current with the arrow, checks total conservation and sums storage over all 59 far faces and their seams. Regional changes agree with both bridge transfers within 10⁻⁸ in field units.

## Why one crossing cannot settle polarization

For a single comparison the Hermitian transfer form h(x†y+y†x) has at most one strictly positive eigenvalue. Every complex plane of inputs contains a nonzero combination annihilated by the single row x. Its transfer vanishes for every assignment of the seam. The same argument bounds the negative index. Two individual positive readings, as at 75 → 72, cannot ensure positive transfer for every combination. This is a restriction on the instrument at one comparison.

As a control, summing two consecutive bridge comparisons on the full 103-mode space gives a second positive eigenvalue above 0.021 for each endpoint assignment separately. For the actual pair the verifier scans windows in comparisons 0 through 65, restricting each summed form to the orthonormal one-quantum patterns. It also subtracts the regional ledgers directly. With a numerical positivity threshold of 10⁻⁷ at both endpoints the shortest passing length in this scan is 33, attained from 0 to 33. Starting at 13 the first pass ends at 62.

| 13 → 62, normalized one-quantum inputs | Original | Timed | Smallest eigenvalue | Largest |
|---|---:|---:|---:|---:|
| Far bank includes seam | 3.754 | 2.530 | 0.705 | 5.578 |
| Far bank excludes seam | 4.526 | 2.161 | 0.1165 | 6.571 |

By linearity every fixed allocation gives positive net transfer for every unit combination. The original exceeds the timed diagonal by more than 1.22 throughout, so this interval also distinguishes the preparations. These are exploratory floating-point predictions, separate from the sampled bounds. They concern a finite cut and window. They do not measure an asymptotic direction, establish equal transmission or rule out polarization-dependent passage.

The [transverse mode argument](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L2050-L2065) and [Maxwell composition](../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) require an independently calibrated propagation comparison. A change of temporal envelope can account for these readings. To distinguish polarization, recover a common physical momentum and speed from matched receiver records and test two transverse responses with a sensitive longitudinal control on that same signal. Photon 3/5 and OW-29 Partial remain unchanged.
