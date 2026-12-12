# Signed impulse of one charged contact

The same negative stock gives opposite impulse responses when owners 10 and 13 interchange its starting end. With one blank contact dwell of π, the calculated signed mass is **+2.5879482862** from 10 and **−2.5879482862** from 13, in units of \(\hbar_*^2/(E_*a^2)\). Here \(E_*\) is the supplied contact-energy scale and \(a\) is one enrolled receiver spacing. The sign measures how the prepared stock responds to a small phase impulse. It changes with the energy of the initial electric dressing. The shared records also give an exact prediction for opposite finite impulses. [Decoder and calculated readings](response.json)

## Preparation and readout

The Level 1 replica uses release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Owners 10 and 11 supply the strict birth at slot 1. Its neutral partner stays at 11. The source bank places the negative lower at 10 with a vacancy at 13 and balances its charge by three coloured stocks. In the reciprocal bank the same lower has crossed to 13. After a booked exchange dwell, owner 10 can infer the fraction of stocks that crossed from its three signed incident counters. On the first unmarked short dwell, receiver 74 can infer the count from port 50 and its parked and full-transfer comparisons. All four remote ports must agree with the two calibrated branches. Subsequent marked pulses and later clock bookings play no part in this decoder. [Full contact preparation](../../../row_26/charged_area_survey/README.md) · [Short-dwell source and calibrations](../../../row_27/charged_wave_ranging/live_current.py)

On separate copies, park the field drives and prepare the sharp initial orientation \(|0\rangle\). Let \(P=|1\rangle\langle1|\) indicate transfer to the other owner, and let \(S\) interchange the two complete stock and electric words. In contact units the isolated coherent dwell uses \(H=C I - JS/2 + \Delta P\). The native full swap fixes the word permutation. Its unit exchange gain, the coherent dwell and the electric calibration are supplied. On the oriented seam the initial signed count is \(f\) and a transfer writes \(j=+3\) or \(-3\). The calibrated energy difference is \(\Delta=((f+j)^2-f^2)/18\). In the blank banks the two readings are \((f,j)=(0,3)\) and \((3,-3)\). Thus \(\Delta\) changes from \(+1/2\) to \(-1/2\). The full and half dwells are booked actions of π and π/2. Neither a laboratory ruler nor a proper-time calibration between remote owners enters this calculation. [Source field and exchange conventions](../../../row_26/charged_area_survey/measure.py)

## Finite implication from a stock reading

With the initial orientation sharp, the mean energy is \(C\). The uninterrupted contact preserves it. If the probability of transfer at the end of the dwell is \(b=\langle P\rangle\), then \(J\langle S\rangle/2=\Delta b\). This step holds for every real exchange gain and every dwell duration. For the declared unit gain the calculated transfer is

\[
b=\frac{\sin^2(t\sqrt{1+\Delta^2}/2)}{1+\Delta^2}.
\]

On distinct coherent copies apply phase plates \(U_{\pm q}=\exp(\pm iqP)\) immediately before the final comparison. Let \(W_\pm\) denote the change in mean contact energy relative to an unpulsed copy and \(v_\pm\) the mean signed material velocity toward the other owner. The address operator is \(aP\) and its velocity is \(i E_*[H,aP]/\hbar_*\). Conjugating the two off-diagonal entries by the plates and averaging yields

\[
\frac{W_++W_-}{2}=E_*\Delta b(1-\cos q),\qquad
\frac{v_+-v_-}{2}=\frac{a E_*}{\hbar_*}\Delta b\sin q.
\]

The scale assigns impulse \(\hbar_* q/a\) to the plate setting. Dividing this by the odd velocity response as \(q\to0\) gives \(\hbar_*^2/(a^2 E_* \Delta b)\) when \(\Delta b\ne0\). Both quarter-turn comparisons have finite predicted signal. Using one common oriented coordinate reverses both the impulse and the velocity at the second end, preserving the opposite signs of their ratios. An independent mechanical momentum transfer to the plate would require a recoil reading. Adding any scalar to \(H\) preserves every displayed reading. The contact gives the signed inertia of the preparation. An electron rest energy requires a reading sensitive to that scalar, or an independent physical identification of a positive rest mass from dynamics. [Independent matrix checks](test_signed_contact_impulse.py)

## Counter tapes and controls

The two source programs sample the computed transition probabilities by pseudorandom trials. The table gives the calculated masses beside simultaneous 99% intervals from those **generated tapes**. The cut count includes every copy. The three rounded reports bound the total error by 1.5 counter divisions per copy, which leaves one admissible integer count. At short dwell each remote branch has a repeatable rounded calibration. Across all twelve banks the per-bank probability allowance is \(\sqrt{\log(2400)/(2N)}\), by Hoeffding and a union bound. It needs independent trials within each bank and permits dependence between banks. The intervals test the decoder on the simulated tapes. No source file contains the work or velocity readouts after the phase plates. [Counter inference](measure.py) · [Seeded source acquisition](../../../row_26/charged_area_survey/measure.py)

| Start and exposure | Calculated signed impulse mass | Tape interval |
|---|---:|---:|
| 10, π/2 blank | +4.221736 | +3.623964 to +4.666498 |
| 13, π/2 blank | −4.221736 | −4.593236 to −3.579625 |
| 10, π blank | +2.587948 | +2.567592 to +2.604025 |
| 13, π blank | −2.587948 | −2.608144 to −2.571597 |

With the same unit gain, reversing the marked loop gives a transfer probability of 0.972516, and doubling its strength gives 0.187475 at both starting ends. The separate material banks report 127,420 and 127,596 reversed-loop transfers, and 24,351 and 24,602 double-loop transfers, each out of 131,072. They agree with the intervals inferred at 10. The partition reuses published records. Half exchange gain with the same alphabet, routing and field gives a reversed-loop probability below both held intervals. The frozen optical decoder also rejects the uniform changed-field arm at a port quiet under the original calibration.

A sharp stock read inserted immediately before the plates preserves the transfer probability and erases exchange coherence. On those copies the quarter-turn work and odd velocity are both zero. The conservation premise uses uninterrupted unitary evolution up to the impulse. The ordinary impulse and velocity comparison therefore uses distinct copies from the stock reader. This control distinguishes the proposed impulse response from a rule assigning inertia to final occupation alone.

From the repository root run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.receiver_scale.measure --verify` and `python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/receiver_scale`.
