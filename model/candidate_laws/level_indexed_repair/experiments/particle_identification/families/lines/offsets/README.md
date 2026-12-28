# Can a second detector count the chamber’s energy levels?

**Observer 2603’s old records predict a signed reading between −1,013,413 and −1,013,409 on a different instrument. Ada and Bea both read −1,013,412.** The prediction holds for any fixed positive distribution of energies in the same mounted radial mode, including a continuum. Four distinct populated energies can give precisely this same reading. A half-unit dwell distinguishes one such four-branch preparation from the original. [Plan and order of comparisons](PLAN.md) · [New paid books](books.json)

### 2a and 2b · A prediction across detectors

Station 2603 read both quadratures of a normalized phase response at chamber dwells four and five. Its clock dates the arrival of the payments encoding each bit. The dwell is calibrated inside the instrument. Write the complex signal as \(A(t)=\langle e^{itE}\rangle\), with one common positive spectral population and the same phase and gain calibration on both instruments. The receiver’s cosine and sine words were (7,423,474, −3,906,502) and (6,897,167, −4,774,706), at gain 8,388,607. [Independent receiver and flight controls](../../../energy/flight/README.md#a-bound-from-both-phase-quadratures)

Apply Cauchy–Schwarz to the centered variables \(e^{5iE}\) and \(e^{4iE}\). Their covariance satisfies

\[
|A(1)-A(5)\overline{A(4)}|
\leq\sqrt{(1-|A(5)|^2)(1-|A(4)|^2)}.
\]

Allow half a code of rounding on every coordinate. The right side is below 0.00000016359. Bisect each of the four rounding intervals. Twelve of the sixteen resulting boxes intersect the two unit disks. The resulting outer enclosure gives the five-code interval above. At most **0.0000332%** of the detected spectral weight can have a one-unit phase a quarter-turn or more from the direction of the true product. Each such component contributes at least one to the mean loss \(1-\cos(\Delta\phi)\). This bounds phase modulo a full turn. Ada and Bea read their one-unit words on credits 5,077 and 11,154. The comparison to 2603 was retrospective. [Exact rational bounds and endpoint decoder](read.py)

### Which energy splittings were visible?

Four acquired settings have one, two, three or four populated branches, each carrying at least 12.5%. For each, the scalar shift in each energy sector preserves every internal transition and spatial population. The calculated predictions reproduce **all 28 old recoil words**, all 26 work and aperture words on each of three settings, and the signed four-unit word −3,906,502. The apertures are independent spatial operations; Ada and Bea receive the same encoded signal. [Original recoil and dwell](../../../energy/dwell/README.md) · [Two radial apertures and controls](../../../../energy_closure/README.md)

| Mounted sectors | Signed word at one unit |
|---|---:|
| One | −1,013,412 |
| Two | −1,099,262 |
| Three | −608,047 |
| Four | −824,447 |
| Disconnected | 0 |

The missing cosine at four units matters: the two-branch setting reverses it while preserving the sine. Among these four settings, only the original agrees with 2603 at both dwells.

**A four-branch control survives all three integer dwells.** Give offsets −2π, 0, +2π and +4π populations 1.2%, 98%, 0.4% and 0.4%. Both quadratures at four and five and the signed word at one are identical to the original. All short recoil, work and aperture words also agree within rounding. At a half-unit dwell the odd full-turn offsets reverse phase. The predicted factor is 0.968. Ada and Bea read **−507,636** on the original and **−491,392** on the four-branch control. [Source propagation and native transmission](measure.py)

The experiment installs the radial wave, phase reference, dwell and sector preparations. The native Level 202 circuit supplies the reporting payments. Its free excitation has yet to supply this rest spectrum. For two independently coupled rest detectors, train a common cubic on their pooled positive moments. Zero held squared residual at both detectors and a positive-definite quadratic moment matrix at *each* force the same three visible roots on both. A pooled rank of three alone allows the detectors to see different subsets. Interpreting the roots as masses requires that the same charged target couples to both detectors, that the frequency-to-energy calibration resolves aliases and that the domain for additional species is covered. [Seven-reading moment test](../MOMENTS.md)

If a sharp line at each of the three empirical lepton masses contributes at least 1% of the detected signal, these two quadrature settings already exclude a broad interval of common mass-to-phase conversions, even with an unknown energy zero. [Conditional lepton-gap comparison](GAPS.md)

Run `python3 -IBS read.py` to decode the books. Run `python3 -IB measure.py` with NumPy, SciPy and the candidate's native requirements to reproduce all source calculations and transmissions.
