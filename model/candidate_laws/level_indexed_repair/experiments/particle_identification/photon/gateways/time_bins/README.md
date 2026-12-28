# Can the timed flight reveal a carrier frequency?

**W can tell an early from a late arrival on the same physical link.** On the six silent prompt launches, Y paid W on W’s second credit. Delaying each launch put the same ticket on W’s third credit. The six blanks had no science receipt. These standards resolve two arrival windows. A frequency measurement requires a comparison between their phases. [Plan](PLAN.md) · [Native books](../isolated_receiver/books.json.gz)

## 2a and 2b · The measured clock and a source control

Observer 32670746 (W) received the opening payment from 32670741. In the early standard Y (32670751) paid next and the shutter payer 32670731 paid last. In the late standard those last two payments exchanged places. All twelve science arrivals have ordinal 1 on Y→W and zero payload. Each has the selected neighbour’s issue to X and X’s ensuing issue to the first relay in its ticket history. The two windows are defined by W’s records. The science burst was externally funded with three units and made one Y→W payment. W’s prefix at its second credit is `04 03` for early and `04 05` for late or blank. A later positive Y ticket distinguishes late from blank. Their separation in proper time needs an independent calibration. [Acquisition on two collars](../isolated_receiver/acquire.py)

A source check matters here. Six deliberately substituted launches reproduce the original marked page and W’s timing with no issue at X. On each original the first relay paid the page writer on its own credit 1 after receiving from X. On each substitute it paid on credit 0. In a new measurement retain an independent admission check that treats the two temporal alternatives identically. A record that also reveals their timing can destroy the contrast being sought. [Delivered clock and substitute controls](../continuation/page/README.md)

## What a resolved bin alone can predict

Give a single excitation exactly two orthogonal temporal modes, early E and late L. A frequency offset acts as a phase on each, \(U_\delta|j\rangle=e^{i\delta t_j}|j\rangle\). For either sharp standard, and for **any classical mixture** with probabilities \(p,1-p\), the density matrix is diagonal. Multiplying its rows and columns by conjugate phases leaves the matrix exactly unchanged. Thus every fixed downstream measurement has the same probabilities for every offset, even with arbitrary detection losses. This proof concerns the resolved-bin model. Unresolved modes within a bin, including polarization, need their own measurement.

There is a second exact zero. Suppose a putative coherent source leaves a perfectly readable E or L entry in a retained record before the two amplitudes recombine. On ignoring that record the cross term contains the inner product of the two orthogonal record states, which is zero. The same holds for an effect that preserves the two record blocks. The timed standards at W provide a perfect classical bin discriminator. They do not establish which records a new coherent preparation would leave. Use the timing standards on calibration runs and recombine upstream of any permanent bin-disclosing entry. [Finite pinching result](../../../../../../../../Lean/EventAlgebra/PartitionPinching.lean#L397)

## A held comparison for one emission

Keep the incident port, single-emission count, work standard and bin populations fixed. An independent clock must establish equal bin spacing and analyzer delay. In the proposed balanced interferometer the short copy of L overlaps the delayed copy of E. Count both output ports in the early, middle and late windows with the number of enrolled emissions as denominator. Use dark shots, the two single-bin standards and a dephased mixture. Independently calibrate the coherent joins, phase reversal and phase reference on known standards. Single-bin counts alone cannot fix the joins’ relative phase or distinguish a dephasing device.

For a two-mode input let \(c=\rho_{EL}\) and let \(p=\rho_{EE}\). The two early cells each have probability \(p/4\), the two late cells \((1-p)/4\). The unconditional middle probabilities are
\[
 P_{M\pm}(\theta)=\frac{1\pm 2\operatorname{Re}(e^{i\theta}c)}4 .
\]
The checker constructs a six-output isometry and verifies its normalization. These are predictions of the proposed analyzer. No coherent emission or such analyzer was used in the native shots.

| Equal E and L populations | Middle +, − at reference 0 | Middle +, − at a quarter-turn |
|---|---|---|
| Incoherent timing mixture | ¼, ¼ | ¼, ¼ |
| Coherent E+L | ½, 0 | ¼, ¼ |
| Coherent E−L, held reversal | 0, ½ | ¼, ¼ |
| Relative phase giving \(c=+i/2\) | ¼, ¼ | 0, ½ |

Every side cell in the table has probability ⅛. A dark middle port is discriminating when its complementary port brightens and the side-window totals are accounted for. A phase-dependent contrast at fixed timing marginals would measure temporal coherence. Classical coherent light also permits such a fringe. A one-quantum claim needs an independent calibration of emission number and splitting or coincidences. To infer a frequency difference, measure the phase advance at independently timed separations on the same source and resolve whole-turn ambiguities with an independent bandwidth or additional delays. Comparing the energy of that emission to its frequency further requires an independent work calibration. [Measured work and inter-emission spacing](../../angular_aperture/work/README.md)

## Loss accounting

At each analyzer phase take two equally normalized runs with opposite source phases. Let \(d_s\) be the observed unconditional middle-plus rate minus the middle-minus rate for source setting \(s\). Put \(\hat c_\theta=(d_+-d_-)/2\). With ideal assignments and only missing outcomes, each missing event can change its signed score by at most one. Measured loss fractions \(\ell_+,\ell_-\) therefore give
\[
 \left|\hat c_\theta-\operatorname{Re}(e^{i\theta}c)\right|
 \leq (\ell_++\ell_-)/2 .
\]
This bound allows losses to depend on the source setting and output. Include uncertainties in the measured rates separately. Each independently bounded fraction of misassigned events can add twice that fraction to the corresponding run’s signed-score error. The two quadratures bound the real and imaginary parts. For equal populations the ideal middle-port fringe visibility is \(2|c|\). An imbalance or a loss conditioned away by keeping only middle clicks cannot certify it.

Run `python3 -I -S -B check.py` in this directory. The [stdlib checker](check.py) pairs the archived bilateral receipts, checks the source control, and evaluates the six output probabilities and the loss bound using exact rational arithmetic.
