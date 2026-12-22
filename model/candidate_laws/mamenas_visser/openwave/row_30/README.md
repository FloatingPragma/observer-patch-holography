# Row 30 · Measuring the matter-wave dispersion with the material clock

**OW-30 is Partial.** A sharp sector mark crosses between owners on the independent formation calendar. Its public owner record carries a phase. The matched material receiver excludes an undamped standing–moving beat in all 36 windows. The coherent translation control passes all 36. [Source, full observation record and finite theorem](sector_fringe/README.md)

Ordinary material returns on the formation schedule are independent of the enrolled winding. A separate unscripted polarized medium carries a native booking notice from an actual decay. Its directly accessible material and shared signs have measurable, different ranges. [Autonomous modes](autonomous_modes/README.md) · [Polarization front](polarized_front/README.md) · [Shared boundary signs](record_boundary/README.md)

Two laboratories tested three rings built from retained native comparisons. All 22 moving comparisons satisfy the finite shell with independent clock and rod calibrations. The two directional filters and the service schedule remain supplied. [Native port circuit, controls and continuum domain](native_record/README.md)

**On the supplied translating guide, all 30 nonzero-winding comparisons agree with the predicted finite dispersion. Removing the guide gives the same rest frequency at every measured wavelength and misses all 30 forecasts.** The parabolic alternative, with the same independently measured rest and speed standards, also misses all 30. The count covers five windings on each of three rings in each of two simulated laboratories. Four windings per ring test fixed long-wave orders. The fifth tests a wavelength of eight sites. **OW-30 is partial.** The seam supplies the measured rest turn. The conditional spatial translations are supplied by the apparatus. [Full spatial, temporal, speed and clock records](results.json) · [Design and source choices](DESIGN.md)

| Sites | Measured frequency, one positive winding | Same launch with on-site service only | Certified upper magnitude of the squared-frequency correction |
| ---: | ---: | ---: | ---: |
| 32 | 8.5977–8.6215 | 2.6141–2.6224 | 0.366 |
| 64 | 8.6113–8.6350 | 2.6133–2.6216 | 0.090 |
| 128 | 8.6231–8.6469 | 2.6139–2.6222 | 0.023 |

The table gives laboratory A's simultaneous 99% intervals, rounded outwards. Frequency is in radians per radian of the second triplet's clock. One supplied chart circumference sets the length unit. At 32 sites, A independently reads the wave number in [6.2721, 6.3010], the rest frequency in [2.6136, 2.6219], and the speed in [1.3073, 1.3104] circumferences per clock radian. Those standards predict [8.5855, 8.6423] for the finite lattice and [15.4659, 15.6331] for the parabolic alternative. No moving-frequency read enters either prediction. [Count decoder and interval arithmetic](__main__.py)

## What the observers measure

A source launches a spatial phase ramp on each of two orthogonal circular modes in triplet 0. A one-link interferometer reads both signs of the spatial phase \(q=kh\) by comparing neighboring amplitudes. Here \(h=1/N\). A temporal interferometer compares the released packet with an unserviced copy on a coherent reference arm. An equal mixture of the two launch modes gives the real part of half the axial propagator's trace. Fresh banks at 2, 4, …, \(N/2\) local visits read that cosine at several durations. The reader intersects every compatible cosine branch on the principal two-visit band \(0\le E\le\pi/2\). The two opposite temporal signs describe the same trace. The zero winding measures the rest phase \(g\). For every held winding, both interferometers use the same preparation, spacing, booking and chart.

Triplet 1 independently measures the duration \(\tau\) of a common visit in its own radians. Its X and Y counts at one and \(N/2\) visits resolve the winding. An independent localized zero-turn pulse in each guide direction measures the translation in sites per visit from position counts. These measurements give \(\omega=E/\tau\), \(m=g/\tau\) as an angular rest frequency, and \(c=h/\tau\) for the calibrated one-site shift. The rolling time coordinate needs no separate Interval Echo ticks. The chart, coherent reference, booking stocks, spatial shifts and relative ordering of field and clock service are apparatus inputs. The measured \(g/\tau\) stays close to 2.618 by the registered two-triplet gap ratio. [Native same-seam clock](../../SPEC.md#time-read-from-local-seam-completions) · [Earlier field and encoding](../../../../experiments/mamenas_visser/CLOCK_FIELD.md)

## Finite implication and its continuum domain

At a fixed public contrast the actual Kraus branch on the two circular modes is \(C=\operatorname{diag}(e^{-ig},e^{ig})\). The axial vacuum is fixed. On the axial section of the earlier cubic route, a conditional translation has Fourier factor \(\exp(-iqX)\), where \(X\) interchanges these modes. The two-visit word is \(C\exp(-2iqX)C\). Its determinant is one and its half trace is \(\cos(2g)\cos(2q)\). Therefore its principal phase satisfies
\[
\cos(2E)=\cos(2g)\cos(2q).
\]
The experiment evolves actual position arrays with the cubic implementation. Only the forecast uses this trace formula. With the guide removed the entire word reduces to \(C^2\) at every site, giving \(E=g\) at all windings. A changed law on the moving guide applies a fair choice of the rotation or its inverse at each visit. Its reference-arm coherence then has the temporal mean \((\cos g)^n\cos(nq)\) at the even stops. All 36 of its measured time series reject a single undamped frequency on the declared band. [Two-visit trace identity](../BookingRecords.lean) · [Real-space and folded-winding checks](test_dispersion.py) · [Prior recoil measurement](../../../../experiments/mamenas_visser_family_measurements/repair_inertia/README.md)

There is a signed finite-spacing correction. Write \(a=2g\), \(b=2|q|\), \(r=\sqrt{a^2+b^2}\) and \(\eta=2E\). For \(a+b<\pi\),
\[
0\le g^2+q^2-E^2\le \frac{a^2b^2}{12}\frac{r}{\sin r},
\]
with the continuous value at zero. To see this, put \(F(x)=\cos\sqrt{x}\). For \(0\le\sqrt{x}\le\pi\), \(0\le F''(x)\le1/12\), since \(\sin t-t\cos t=\int_0^t u\sin u\,du\) lies between zero and \(t^3/3\). The cosine product is the midpoint average of \(F(r^2+2ab)\) and \(F(r^2-2ab)\). Convexity and Taylor's bound put that average between \(F(r^2)\) and \(F(r^2)+a^2b^2/6\). On \([0,r^2]\), \(-F'(x)\ge\sin r/(2r)\). Combining these inequalities gives the stated correction. Dividing by the squared clock duration carries it into squared-frequency units. The receipt also propagates the separate speed and phase uncertainties.

For the nominal family \(g=2h\), both hand angles scale with \(h\). At fixed physical wave number, the bound on \(|\omega^2-m^2-c^2 k^2|\) is \(O(h^2)\). More generally this conclusion about the finite correction requires \(g=O(h)\), \(\tau\) comparable to \(h\), and bounded \(k\). A single limiting Klein–Gordon shell additionally requires \(g/\tau\) and \(h/\tau\) to converge in common units. The finite SWAP stocks book an actual setting at each mesh, and the receivers measure those rates. Three finite runs establish their quoted intervals. Maintaining the calibration through unlimited refinement is a separate hypothesis. The eight-site control keeps \(q\) fixed and lies outside the fixed-\(k\) limit. Independent native spatial transfer, physical rods and a mass dictionary on the same released material remain open. [Independent Interval Echo limit and its obstruction](../../../interval_echo/openwave/submission_preparation/review_09_30_local/ROW30_LIMIT.md)

The interference banks contain \(2^{28}\) simulated draws per setting. Within this experiment, the stated 99% intervals jointly cover the phase and position comparisons in both labs, conditional on the two sets of published bookings. The pure-stock SWAP records are retained separately. The \(\omega\) intervals can be wider than the finite correction, particularly on the finest mesh. The correction bound comes from the measured-premise implication above.

## Does the dispersion survive a free choice of rest gap?

Across five nonzero windings, two laboratories independently constrain the unguided kinetic coefficient to at most 0.00001270 and the guided coefficient to at least 0.990279 in squared-sine phase units. The independent standing calibration predicts each guided slope. The measured two-visit trace closes the precise hypothesis of OPH's finite phase-shell theorem on this guide. At 32 sites both labs resolve the ordinary finite-spacing correction even after permitting an arbitrary common intercept. [Free-gap inference, finite proof and independent count check](phase_shell/README.md)

## Can fresh bookings carry the direction of a matter wave?

Two different sources release \((|e,v\rangle\pm i|v,e\rangle)/\sqrt2\) on one native seam. Here \(e\) and \(v\) are its first-triplet circular excitation and axial vacuum. The sources have opposite spatial phase and agree on every individual port preparation. With fresh bookings, a local observer at either end reads the excitation with probability one half for both launches. The exact directional difference is zero. The two simulated 99% intervals for the left observer are [−0.0051, 0.0052] and [−0.0058, 0.0044]. [Full live-contact tapes](results.json) · [Two-port instruments](live_contact.py)

This conclusion about local arrival has a finite extension. Suppose two preparations give the same one-port marginals. The three SWAP probabilities at the first booked seam depend only on those marginals because the comparison stocks are independent. Conditional on any shared booking, the delivered service is a product of trace-preserving local channels. Thus the marginals still agree. Induction gives the same joint law of the public tape and any **single terminal port** reading on every finite schedule chosen from that tape. This includes feedback that books a fresh contrast at each step. The hypotheses admit spatial phase information in joint measurements of the delivered material. They exclude publishing an in-flight joint measurement on that material or injecting source labels into the controller. This is why changing a public comparison can send the row 29 polarization signal while the two spatial phases here give identical local arrivals. [Seam and stock specification](../../SPEC.md#a-booked-seam) · [Polarization experiment](../row_29/README.md)

As a moving control, apply \((I-i\,\mathrm{SWAP})/\sqrt2\) to the delivered pair after each active booking. On the first visit all three independent comparisons give plus with probability \(3/4\) each. The booking is active when \(ab\) gives minus and at least one like-stock pair gives plus, with probability \(15/64\). On that branch the two phase launches localize at opposite endpoints. The unconditional difference in arrival probability is therefore \(15/64=0.234375\). Both lab intervals resolve it, [0.2285, 0.2388] and [0.2301, 0.2404]. This is an additional two-port interaction. It tests the receiver's ability to distinguish a spatial phase through actual motion.

From the repository root, reproduce the stored records with

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_30 --check
~~~
