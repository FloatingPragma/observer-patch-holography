# The outer holders can weigh the source from three local records

The six owners prepare the same two stationary chambers as in the [joint-holder comparison](README.md). Their original energy difference is 0.004631015910 contact units. The four outer holders agree on every instantaneous joint comparison. On each fresh copy one of them now reads its own stock, measures exchange parity on its inward contact, keeps both outcomes, and reads its stock again. The two preparations give different probabilities of that stock changing. From these records the holders recover **0.0042750 contact units, with a 99% interval of [0.0032757, 0.0052743]** in the count simulation. They can make the comparison without a common clock, a stock measurement on the central pair or a reading of the preparation label. [Native operators and replay](holder_history.py) · [Every simulated count](holder-history.json)

## Why the weighing works

The central owners are 52 and 40. Rows 55, 20, 228 and 43 each have one live spoke to the centre during this booking. Select the four holders equally often on independent copies. Write \(D_e\) for the sharp indicator that the two stocks on contact \(e\) differ and \(S_e\) for its dressed exchange. Keeping both outcomes of the native even/odd parity measurement sends the ensemble to \((\rho+S_e\rho S_e)/2\). On the exchanged branch the holder's two stocks differ exactly when the initial endpoints differ. Thus the effect of the three-record test on one spoke is \(D_e/2\), including all initial coherences.

For any pair in the matched family, the total sharp-word exchange cost changes by \(-\Delta\langle F_c^2\rangle/8\), as proved by the thirty-word [sharp-read identity](README.md#a-signed-check-on-measurement-disturbance). That cost is \(\sum_e D_e/2\). The two weak stocks each occur once and the four other stocks have the same colour. Consequently the central endpoints agree exactly when both weak stocks are among the leaves. This makes the central indicator a joint holder reading whose contrast vanishes. With \(\Delta E=\Delta\langle F_c^2\rangle/18\) the uniformly chosen holder therefore records
\[
  \Delta p_{\rm change}=\tfrac18\sum_{e\ \rm spoke}\Delta\langle D_e\rangle
       =-\tfrac9{16}\Delta E .
\]
This weighs the **difference** in energy before measurement in the calibrated contact units, for pairs with the stated equalities. Different stationary sources need their own matching test.

The first stock measurement dephases the chosen spoke's exchange energy. Its original odd-parity expectation matches between arms. After dephasing, the exchange energy on that spoke is \(D_e/2\), while all other contact energies commute with the stock measurement. Averaging over the four choices leaves **\(7\Delta E/16\)** in the chamber before the middle parity measurement. The earlier sharp read of all six stocks left \(-5\Delta E/4\). Each energy statement refers to a specified preparation and readout history.

## Let the five contacts act between reads

There is also a test with the chamber still running. Start and finish with one holder's stock read, with the unaltered five-contact Hamiltonian \(H\) acting between the two. Its calibrated common contact exposure is \(t\). For a first stock projector \(P\), the leading effect for a change is \(t^2 P H(1-P)H P\). Only the chosen spoke can change that holder's stock. Its amplitude is \(-1/2\) in these units, so summing over all first stocks gives \(t^2D_e/4\). The real stationary preparations make the probability even in exposure. On a uniformly chosen holder the coefficient of \(t^2\) in the arm difference is therefore \(-9\Delta E/32\). Matching the complete two-read histories at all sufficiently small actions would force the energy contrast to vanish for this class.

| Middle operation | Predicted difference in probability | Simulated difference | 99% interval |
| --- | ---: | ---: | ---: |
| Inward parity | −0.002604946449 | −0.002404689789 | [−0.002966770, −0.001842609] |
| All five contacts, one calibrated contact action | −0.001504861102 | −0.001272499561 | [−0.001834580, −0.000710419] |
| Hold the stocks | 0 | 0 | [−0.000562080, +0.000562080] |

Each row uses four strata of \(2^{22}\) simulated copies per arm. The bounds are separate two-arm Hoeffding intervals, including the earlier dephasing and selector discretization allowance. The finite live prediction uses the full five-contact evolution. The quadratic coefficient alone is a small-exposure result. The source, calibration and holder choices use previous results, and several exposures were inspected before recording this research comparison.

## Which holder work cancels under a small strain?

Suppose a prescribed finite-duration actuator acts only through the joint holder algebra and a common, initially independent support. In its unperturbed dynamics the source is stationary and the support remains independent. For a differentiable bounded interaction \(H_\lambda(t)=H_0(t)+\lambda V(t)\), define the work of changing the interaction as \(W_\lambda=\lambda\int_0^T\langle\dot V(t)\rangle_\lambda\,dt\), with the same exposure and schedule on both arms. The unperturbed expectation of \(\dot V\) matches throughout by the joint holder equality. Unitary variation of constants bounds the trace-norm change of each density by \(2|\lambda|\int_0^t\|V(u)\|du\). Integration gives
\[
  |\Delta W_\lambda|\le4\lambda^2\int_0^T\|\dot V(t)\|
                                    \int_0^t\|V(u)\|du\,dt .
\]
This controls the first-order support contribution even for a time-varying prescribed schedule. A finite invasive measurement can distinguish the sources, as the native three-record test demonstrates. A controller initially correlated with the source, feedback that changes the schedule across arms, or an unmeasured central actuator requires its own accounting. The bound covers work on the varied interaction. Translating the central energy response to a change of independently measured proper length, and deriving the exterior free-release response at ordinary coupling, remain open. OW-26 stays Open on Reciprocal Seam.

From the repository root run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response.strain_identification.holder_history --verify
~~~

Add `--run-directory PATH` for the mounted Level 202 radius-7,904 run. The source comparison was reacquired from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The replay authenticates the source and preparation snapshots, checks the identities on all 30 words and their coherences, replays every measurement outcome, and recalculates the intervals.
