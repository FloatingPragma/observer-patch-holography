# Can distributed comparisons supply the entropy of a horizon?

On the 81,920-cell Mamenas–Visser formation, the two observers at each gateway could read whether their protected sector tags agreed from the eight public comparison signs with **74.81% balanced accuracy**. The reader was fixed on 630 interfaces from the three smaller boards. Across all 122,880 held interfaces, cyclically reassigning the true tags reduced accuracy to 49.97%. Repeating just the first mark gave 64.23%. Every enrolled interface is included. This is an observable distributed over the screen. The [single-receiver bound](../receiver_capacity/README.md) applies to a different experiment with a private polarization message. [Protocol](DESIGN.md) · [Record reduction](results.json)

Observers can sometimes disprove a proposed global description from six local comparisons. On the held board the loop through opaque cells 2211, 38928, 1688, 52849, 2098 and 64202 returned to 2211 with five changes of tag relation. One binary value assigned to each cell must change an even number of times on a closed loop. There were **20,400 odd loops among 40,961 independent loop tests** on this board. A control using one tag per cell gave zero. The native records remain mutually consistent at every gateway. The contradiction concerns assigning a single tag to all three different ports of a cell. [Finite implication and population law](PROOF.md) · [Formal loop theorem](Distributed.lean)

## How much persistent information do the parties recover?

There is a calibrated way to extract one conserved relation per interface. Both parties prepare fresh, isotropic reporter stocks in their previously recorded sector. The probability of a negative SWAP comparison is 1/3 for matching sector labels and 1/2 for opposite labels. Each party receives the same signs, without exchanging its privately recorded label. The two simulated laboratories acquired 32,768 independent trials of each relation at each of six durations. All 48 registered conditional cumulative distributions fell inside the simultaneous 99% bound of 0.01183. At 64 comparisons, laboratory B recovered 0.48893 nats per gateway. Replaying the first sign on every visit recovered 0.01526. The original formation used polarized stocks. Its measured eight-sign accuracy belongs to that preparation. [Native acquisition](acquire_records.py) · [Both laboratories and original file hashes](measurements.json)

For independent fair tags at distinct physical ports, a sphere of \(n\) triangles has \(3n/2\) independent gateway parities. The table gives equal-prior mutual information about those persistent parities per triangle, in nats. It excludes entropy contributed by fresh detector noise. The paper's conditional area price is \(P_\star/4=0.40774206\) nats per triangle. [Screen area and price](../README.md)

| Fresh comparisons per interface | Information per triangle | Optimal error on a single parity |
| ---: | ---: | ---: |
| 8 | 0.156837 | 31.10% |
| 23 | 0.379212 | 20.44% |
| 24 | 0.391528 | 20.38% |
| 64 | 0.724621 | 8.57% |
| 128 | 0.933242 | 2.70% |
| Unlimited | 1.039721 | tends to zero |

**Both 23 and 24 comparisons place this measure of distributed information inside the central 95% sky interval on all three cosmological branches below.** The preparation, sphere and source law are the same at every duration. The published formation made eight comparisons, and the native instrument can keep comparing after 24. Choosing the duration from the sky would supply the cosmological amplitude. A different definition of completion gives a different answer. If a joint reader has only the shared sign words and needs every one of the independent level-202 parities correct with at least 99% probability, the exact minimum uniform duration on this protocol is **19,573**. The probability is 0.98999026 at 19,572 and 0.99022091 at 19,573. This is an analytic extrapolation to the specified level and preparation. Thermodynamic horizon entropy need not require recovery of every parity. [Exact rational certification](reliability.py) · [Proof and channel assumptions](PROOF.md)

The law also provides a time the observers can recognize without choosing a number of visits. Both stop on their **first negative shared comparison** and keep the elapsed local bookings. On isotropic stocks the full waiting record carries **0.0490195 nats per triangle** about parity. Extending the 128-booking measurement indefinitely can add at most \(1.51\times10^{-23}\) nats per triangle. In two fresh simulated laboratories all 524,288 native trials reached the mark by the deadline. Copying the opening sign left 305,995 trials without a negative. On the original polarized formation the eight-booking waiting record carries 0.14155 nats per gateway at equal prior. This stopping event occurs in the actual comparator and gives a different entropy price from 23 or 24 arbitrarily scheduled readings. [Clock protocol](CLOCK_DESIGN.md) · [Waiting-time measurements](waiting.json) · [Elapsed-time calculation](waiting.py)

## Can the neutrino mass treatment or acoustic ruler explain the sky comparison?

The three DESI DR2 analyses use the same acoustic distances, microwave spectra and lensing data, flat geometry and a constant vacuum. The original chain weights, Hubble rate, vacuum fraction, drag ruler and neutrino mass remain paired. The inferred entropy price uses \(3\pi/(\Lambda\ell_P^2)\) divided by the number of triangles at level 202. [DESI likelihood and neutrino analysis](https://arxiv.org/html/2503.14738#S7) · [Official configurations and original chain fingerprints](sky-source.json)

| Treatment of total neutrino mass | Released rows | Required nats per triangle, central 95% | Level minus mean, posterior SD | Mean drag ruler / ruler required at fixed distance shape |
| --- | ---: | --- | ---: | --- |
| Fixed 0.060 eV | 59,891 | 0.37454–0.39467 | −4.284 | 147.75 / 152.19 Mpc |
| Free, lower bound 0 eV | 88,675 | 0.37124–0.39177 | −4.727 | 147.69 / 152.75 Mpc |
| Free, lower bound 0.059 eV | 75,801 | 0.37514–0.39553 | −4.100 | 147.78 / 152.07 Mpc |

With the density fractions and the BAO distance shape held fixed, lowering the vacuum rate to the screen rate of 55.26745 km/s/Mpc would require increasing the sound horizon by about **3.00%, 3.43%, or 2.91%**, respectively. This equality comes from the product of the vacuum rate and acoustic ruler inferred from the distances. A physical revision of recombination, the distance relation or the clock calibration needs its own predictions for the microwave spectra and acoustic measurements. Freeing the neutrino mass does not recover the level in these joint posteriors. All three first-quarter exclusions leave offsets of at least four posterior standard deviations. The precise residual has no established observational error or independently derived Mamenas–Visser correction. [Posteriors and sensitivities](results.json) · [Distance and duration alternatives already tested](../observer_comparisons/README.md)

**OW-28 remains open.** A distributed record can carry an extensive, countable amount of information. The law still needs to select the physical horizon, its integration rule and the calibrated relation between those accessible comparisons and proper area. The DESI-selected durations are an explicit test of how a chosen readout can give agreement. [Official criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#simplest-test-per-criterion)

Run `python3 -I -B check.py` here for the standard-library reduction. For full regeneration, the RER scientific Python environment runs `python -B acquire_records.py` with the formation USB mounted, `python -B acquire_waiting.py` for the two comparison clocks and `python3 -B acquire_rulers.py --cache /tmp/oph-desi-rulers` with access to the official release. The first command accepts the `MV_ARCHIVE` environment variable. In the RER Lean directory run `lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/distributed_records/Distributed.lean`. [Compiled statements](Distributed.lean) · [Numerical calculations](check.py)

