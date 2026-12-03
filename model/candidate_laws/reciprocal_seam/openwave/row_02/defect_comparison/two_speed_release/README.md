# Two station clocks on Level 202 footprint 4293383343

We tried to infer the rest energy of the original lower weak stock from two releases, then challenged the estimate with a third. A 24-port collider circuit gave an apparent rest energy of **0.178–0.609** in inverse exchange exposures from the first two density-pattern speeds. The third release demanded the opposite sign for the energy change from the one the independent clock recorded. Actual same-stock start and stop clicks on a second apparatus also gave timing and energy readings that failed a common free-mass test. The original native archive yields no rest-energy measurement for this tag. [Two-station time and energy records](two-station.json) · [Joint start and stop records](flight.json) · [Native release history](native-release.json)

## Timing a signal without using its current

The original strict pair forms between stations 1431127786 and 1431127797 on facing ports 0 and 3. Re-prepare the pair with otherwise weak-upper stocks on the registered 24-port cycle. A partner-upper herald selects the lower stock at the source. A reversible series of adjacent stock splitters and local phases prepares two equal-weight neighbouring translation modes. Release the stock into homogeneous exchange without subsequent drives. The three launches use modes (1,2), (2,3) and (10,11), in that order. The preparation fixes clock settings and packet shape without fitting a particle mass. This is a commissioned exchange circuit, mounted on the native wiring.

Station 1431127805 at port 8 and station 1431127802 at port 3 are four material port-links apart along the monitored direction. Each station times the first upward crossing of a local occupation threshold of 1/24. Fresh heralded releases supply each terminal read so that an upstream click cannot alter a downstream packet. This reconstructs the motion of a density pattern across two actual observers. The headings below refer to material-port distance and exchange exposure time. Measuring the speed of one particle in the effective continuum needs a flight observable on that particle and an independently ranged physical separation.

| Launch | A crossing window | B crossing window | Speed in material links per exposure | Mean energy from the independent clock |
| --- | ---: | ---: | ---: | ---: |
| Modes 1, 2 | 5.0625–5.4375 | 15.5625–15.875 | 0.36994–0.39507 | 0.07969–0.08714 |
| Modes 2, 3 | 3.1875–3.4375 | 9.75–10 | 0.58715–0.63367 | 0.20947–0.21694 |
| Modes 10, 11, withheld | 5.0625–5.4375 | 15.5625–15.875 | 0.36994–0.39507 | 1.91187–1.91932 |

Two short Ramsey delays on separate releases read the phase of the packet's overlap with its initial preparation. For these equal-weight two-mode packets the phase measures the mean of the two energies and the real contrast stays positive. The two delays check the reading. An independent massless Dirac comparator on the same circuit measures 0.76190–0.84211 links per exposure, enclosing its apparatus speed of 0.8. Across the complete experiment we used 213 simulated counting banks, each with $2^{21}$ conditional preparations, with a simultaneous 99% error allowance. The deposited data retain the clock quadratures and every local timing count. [Acquisition and calibrated timing bounds](two_station.py)

Assume for the test that the reference speed supplies the invariant speed $c$, the pattern speed is the free tag velocity, and the clock increment is its energy change. The inferred rest energy is then $(E_2-E_1)/(\gamma_2-\gamma_1)$, with $\gamma_i=(1-v_i^2/c^2)^{-1/2}$. The first two readings gave **0.177870–0.608538**. At the reserved third speed this interval predicted an energy change relative to the second of **−0.418565 to −0.040115**. Its clock measured **+1.694941 to +1.709841**. A positive free rest energy makes energy increase with speed, so the reversal also excludes every other common positive calibration of these speeds and every constant energy offset. [Held-out prediction and observations](two-station.json)

There is an exact explanation for the identical timing of the first and third patterns. On this cycle $H=I-(T+T^{-1})/2$, where $T$ shifts by one port. Give alternate ports signs $+1$ and $-1$ to form the diagonal matrix $S$. The integer wiring obeys $SHS=2I-H$. The third launch equals $S$ times the complex conjugate of the first. At every time their amplitudes therefore differ only by conjugation, the alternating signs and a common phase. Every joint sequence of real diagonal position queries has identical outcome probabilities on the two launches because each query commutes with the signs and conjugation. Their mean energies sum to 2 and the clocks resolve their difference. The deposit also checks all eight outcome sequences of three separately propagated local interrogations. [Reflection identity and finite control](two-station.json)

The same two station timers also weighed a separately prepared massive Dirac reference. We hid its assigned rest energy of 1.3 from the inversion. The first two speeds gave **0.845–2.045**. On its withheld third release the predicted energy increment was **0.113–2.438** and the independent clock read **0.632–0.647**. This positive control uses a separate simultaneous 99% register budget. The broad interval illustrates the uncertainty of inferring a mass from these finite clocks and the independent signal-speed reference. [Reference launches and reserved clock reading](two-station.json)

## Recording two clicks on the same stock

We ran a separate 19-observer, 228-port cut on the same native forming mouths. Release the intact pair after a partner phase of 0, $\pi/2$ or $\pi$. At exposure four, start observer 1431127787 checks whether the lower stock reached its cell. In the accepted arm a second station monitors the same conserved stock until it clicks or the 16-exposure window closes. With a precise one-port start detector, all three accepted preparations reduce to the same initial stock at that port. A whole-cell start preserves differences between launch preparations. The experiment registers arrivals in individual simulated trials. All probabilities are computed under the declared open exchange and sampled in aggregate. [Complete joint records, missed arrivals, two distances and two cadences](flight.json)

For whole-cell starts, the mean delays of the successful one-link stops were **6.699, 6.763 and 6.864 exposures** for phases $0,\pi/2,\pi$ respectively. Independent clock banks on all accepted starts read mean-energy intervals **[3.3520, 3.3599]**, **[3.2677, 3.2757]** and **[2.9601, 2.9680]**, shown approximately. Their spectral variances were nonzero. Across the three arms the middle energy lies at least 76.48% of the way between its endpoints, while the middle one-link speed estimate lies at most 69.25% of the way between its endpoints. The free curve $E=C+E_0\gamma(v)$ for positive rest energy is convex, and predicts the opposite inequality. The joint error allowance is 99%. [Energy and speed comparison](clock-comparison.json) · [Post-start energy clocks](energy.json)

The comparison tests these particular ensemble readouts. The clock covers all accepted starts, while the delay covers successful monitored stops. In the zero-phase arm an intervening energy measurement whose outcome was discarded changed the probability of stopping by the deadline from **4.26% to 7.49%**. Disturbance, finite acceptance and packet width prevent those averages from weighing one unperturbed particle in a velocity class. [Stop-probability control](flight.json)

## What happened to the 4.05728 line?

On the original four-observer apparatus, conditioning on this exact exchange line makes every accepted preparation evolve by a common phase. The probability of presence at the third observer stays **9.743% at every delay**. The independently clocked value is about 4.05728 for all three partner phases. On the 19-observer timing apparatus, exact modular rank excludes the original spectral factor entirely. The nearest line is **4.06397242**. Thus the original tag-dependent line is sensitive to the chamber wiring and supplies no moving sharp line at two speeds. [Line clocks, stationarity and exact chart comparison](energy.json) · [Original line and receiving detector](../blind_spectroscopy/tagged-lines.json)

The unmodified native history records the forming contact at rank 1 and three subsequent services at ranks 2, 3 and 4. At the first and third of these later services a neighbour can detect the heralded tag midway through the write. If the operation is allowed to complete undisturbed, each full quiet return restores the tag to its previous owner. The middle neighbour already has a lower stock and gives identical results on both partner heralds. The final third-observer journal byte, 18, arrives by booked transfer. Its comparator preparations supply neither two timed free crossings nor a matching energy difference. [Original six-arm tag and contact test](native-release.json)

## Reproduction

From the research checkout with the sibling collider checkout and the Level 202 material cache available, run

```sh
experiment=model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.two_speed_release
python3 -B -m "$experiment.native_release" --verify
python3 -B -m "$experiment.two_station" --verify
python3 -B -m "$experiment.flight" --verify
python3 -B -m "$experiment.energy" --verify
python3 -B -m "$experiment.compare_clocks" --verify
```
