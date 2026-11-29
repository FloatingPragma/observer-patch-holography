# Row 29 · Polarization across a single booked source contact

**A receiver three seams away still distinguishes the sign of a polarized launch. Only one independent component crosses the source contact in this experiment.** A second transverse input changes the amplitude of the same outgoing response. Exchanging the delivered registers after their booked turns lets the same receiver resolve both transverse inputs. **OW-29 is open.** A Maxwell identification needs a propagating transverse pair, electric and magnetic field records, and an independently measured limiting speed. [Full receiver counts](results.json) · [Design and source choices](DESIGN.md)

| Distance along 0,1,8,3 | Native transverse singular values | Native longitudinal column norm | Exchange transverse singular values |
| --- | ---: | ---: | ---: |
| One seam | 0.25362, 0 | 0.34027 | 2.00013, 1.82771 |
| Two seams | 0.04163, 0 | 0.05586 | 1.98332, 1.66439 |
| Three seams | 0.00665, 0 | 0.00893 | 1.84169, 1.65056 |

Each number is computed from complete local spin probabilities. Each column is the difference between positive and negative source launches on one axis. Its three components are signed spin means at the receiver. The singular values measure the number and strength of independent responses to the two transverse inputs. They are dimensionless response coefficients. The transverse and longitudinal axes are defined at launch by the first contact's geometry. [Executable release and analyzer](./__main__.py)

## Do those same materials carry the homogeneous Maxwell mode?

The two live-contact pentagons also have independent winding and phase records. Their native uniform-phase field has a temporal second difference of 0.52722–0.82804, where the OPH zero-mode wave equation requires zero. Referencing each site to its own measured clock restores the homogeneous response but leaves the signal flat across distinct windings. The coherent-shift control satisfies the zero-mode condition and resolves their propagation. [Matched-pentagon field test, full raw-count reduction and finite implication](maxwell_modes/README.md)

## Why the second transverse response vanishes

A second experiment gave the source two live comparison contacts on a branching five-seam ring. On prepared level-12 and level-13 material, both distant receivers then resolved two independent changes of the source polarization. Public booking histories predicted the click rates, and the distant receivers could not recover a relative phase that was visible at emission. The single-contact and two-contact experiments test different preparations. The electromagnetic current and transverse wave dynamics on that same travelling excitation remain open. [Two-contact photon measurements and finite implication](../observer_metrology/field/README.md)

The source is addressed once. It shares a pure first-sector comparison with a fixed waiting stock. Both like-stock SWAPs give plus. Let \(p(s)\) be the probability of a negative unlike-stock sign for source preparation \(s\). Conditional on that sign \(b\), the waiting register receives either its own original preparation or its own rotated preparation. Every subsequent update on the receiving side uses that register, its own other stocks and fresh local records. Across this cut the only source input is \(b\).

For any subsequent outcome record \(Y\), write \(B_0(Y)\) and \(B_1(Y)\) for the two conditional laws. At any finite downstream history length its probability is
\[
P(Y\mid s)=(1-p(s))B_0(Y)+p(s)B_1(Y).
\]
Subtracting two source preparations gives a scalar multiple of \(B_1-B_0\). Thus every signed source contrast on any complete downstream reader has rank at most one. The result also applies when the receiver retains this first public bit. A second independent contact with the source, an initial shared quantum resource or a coherent transfer across the cut changes the hypotheses. The bound concerns this polarization instrument and this source exposure. [Finite proof for every two-by-two minor](../BookingRecords.lean) · [Equal-overlap and full-channel checks](test_polarization.py)

Two simulated laboratories, using \(2^{26}\) draws per launch and analyzer, resolve the first transverse response at all three distances. At three seams they read 0.006644 and 0.006706. Their second readings are 0.000112 and 0.000077. The simultaneous 99% singular-value radius is 0.003121, rounded up. For an \(m\)-column matrix each difference of signed means has radius \(2\epsilon\), giving an operator-norm allowance \(2\sqrt{3m}\,\epsilon\). The confidence calculation includes all three-output reads in both laboratories. A maximally mixed waiting triplet is invariant under both bookings and gives zero blind response. The complete micro-outcome law for all three SWAP signs is retained for that control. [Per-hop records and receiver-only estimates](results.json)

A second-material hand at each receiver measures its own booking. At the first seam the active booking gives 0.3352–0.3372 radians across both laboratories, rounded outwards. An inactive booking gives exactly zero turn. These readings distinguish local events. The preparation supplies the port directions and frames. Extending the result to electromagnetic propagation needs a field readout on that same material and a common calibration between the signal and clock. [Native two-hop communication](../../../../experiments/mamenas_visser_family_measurements/family_discriminators/gauge_bosons/README.md) · [Gateway clock comparison](../row_21/README.md)

From the repository root, reproduce the stored records with

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_29 --check
~~~
