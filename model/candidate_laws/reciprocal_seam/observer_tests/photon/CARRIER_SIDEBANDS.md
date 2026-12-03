# A fast electric response on a moving stock

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

On surveyed Level 13 and Level 202 collider circuits, a local electric phase turn changed a distant observer’s stock readings while conserving total charge. The quickest long-wave response travels at one material port edge per exchange exposure in the homogeneous circuit model. Its frequency, direction and existence depend on a pre-existing mobile stock. This identifies a collective material signal that a speed-only photon search would select. The empty-carrier test excludes that signal as independently propagating vacuum radiation in this instrument. [Source-specific counts and spectra](carrier-sidebands.json)

## Source and instruments

The collider supplies 18 surveyed port circuits on six native footprints. We built six further circuits on the two independently recorded Level 13 births in footprint 3006006. Each passes through the actual forming seam. The route was fixed by the lowest-address return circuit of five gateways. Simple internal port paths of three, four and five ports per observer give 18-, 24- and 30-port loops on the same six cells. We used every carrier momentum and every nonzero Fourier sideband on every loop, yielding **576 carrier settings and 13,824 signed sideband comparisons**. Changing circuit length is an apparatus refinement. Both boards implement the same homogeneous ring and therefore share its spectrum by construction. [Native birth and port survey](../../openwave/row_19/level13-collider.json) · [Collider's archived circuits](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/data/colour-routes.json)

Each port initially holds one weak stock, with all upper except for one delocalized lower reading. A plane-wave preparation supplies its incoming momentum \(k\). In matched replicas we applied a quarter-turn electric phase, its reverse, or idle on one named source port. Under the calibrated weak code charges 0 and −1, the active source multiplies the lower amplitude relative to the upper by \(e^{\pm i\pi/2}\). The absolute charge reference and the pulse are supplied. On a fixed weak doublet, a \(T_3\) turn differs from a \(Q\) turn only by a common phase, so this source alone cannot identify the unbroken generator. Every other port and every exchange link is held fixed. The board’s deposited aggregate journal and archived sharp events do not include these newly commissioned exposures. [Code charge calibration](../../openwave/row_01/README.md) · [Collider exchange construction](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/MATERIAL_EXCHANGE.md)

Two readers interrogated the same driven preparation. One counted the lower stock at each material port. The other compared driven and parked branches coherently in a two-arm apparatus and recorded the binary Ramsey sign jointly with the detected port. The complex spatial Fourier score summed those measured signs with the known circular port addresses. Each sampled distribution used 134,217,728 simulated replicas. The receipt retains the two source births, named receiver ports, selected count streams, digests over every carrier's readout and simultaneous 99% frequency bounds. The release's WebAssembly propagator and a separate analytic Fourier evolution agreed on 1,944 complete waveforms across signed, reversed and parked sources. [Acquisition and bounds](carrier_sidebands.py) · [WebAssembly reader](carrier_sideband_kernel.mjs)

## What a distant observer measured

The rank-8 source applied its phase to the original forming mouth of 1002002. On the 24-port circuit, receiver 1014051's port 1 was eight port edges away. At exposure eight it registered **5,592,080 parked, 3,649,690 positive and 3,651,165 negative** lower-stock clicks out of 134,217,728 in each setting. The local source gate caused the remote response. The equal-load vacuum control has every weak stock upper. Each exchange annihilates that preparation and the local electric turn leaves it invariant. Its induced down-stock and coherent sideband responses are exactly zero at every receiver for every exposure. This is the empty-carrier sector of this collider background. [Rank-8 and rank-10 source responses and exact vacuum control](carrier-sidebands.json)

| 24-port rank-8 carrier | First sideband | Second sideband | Third sideband |
|---|---:|---:|---:|
| At rest in the uniform mode | 0.03384 | 0.13416 | 0.29325 |
| Maximum positive current | 0.25935 | 0.50034 | 0.70691 |
| Maximum negative current | −0.25871 | −0.50020 | −0.70669 |

These are signed radians per collider exposure relative to the parked carrier. The simultaneous 99% half-width is 0.00915 for every table entry. Negative frequency here records the opposite phase progression. It assigns no negative absolute energy to a detected photon.

## Why it can resemble light

The one-lower-stock exchange has \(E(k)=1-\cos k\). A turn at a single port populates every Fourier mode. Its interference with the parked carrier produces a signed sideband frequency

\[
\omega_k(q)=E(k+q)-E(k)=\cos k-\cos(k+q).
\]

The long-wave slope is \(\sin k\). At \(k=0\) the lowest branch is quadratic. At \(k=\pm\pi/2\) it is exactly \(\pm\sin q\), with unit limiting speed. Finite wavelengths discriminate it from a strictly linear branch. Fixing the slope from the first positive-current reading predicts 0.77805 for the third, while the measured value was 0.70691. Even adding both simultaneous error bounds gives a discrepancy exceeding 0.034 radians per exposure. The result allows ordinary lattice dispersion in a long-wavelength effective field. The carrier reversal and empty-source controls identify the matter origin independently of finite lattice errors. [All modes and held-frequency comparisons](carrier-sidebands.json)

At maximum current the bare stock-density reader is exactly insensitive to reversing the signed local phase at every time. In the moving carrier's phase convention the translated impulse is real because the Fourier coefficients \(e^{-it\sin q}\) obey conjugate pairing between \(q\) and \(-q\). The two phase kicks therefore give equal squared magnitudes. At each receiver the comparison to idle can remain large, as the eight-edge measurement shows. The coherent reference recovers the signed sidebands that the bare charge reader loses. The causal journal's hop count and the homogeneous material exchange exposure are independent clocks. A finite-intensity arrival selected by a threshold does not calibrate their rate or a common physical light cone.

This experiment establishes release of a local source setting, a remote response at fixed wiring, exact zero net transferred charge over the entire circuit, and a gapless, nearly nondispersive long-wave signal for a particular moving carrier. The Standard Model photon comparison still requires a vacuum-supported electromagnetic branch, two transverse helicities, and a physical clock and ruler on that branch. This material signal fails the vacuum test and its propagation speed follows the initial stock current. The separate native-v3 terminal pulse search found only booked one-link electromagnetic responses on the registered sharp interface. [Native flight evidence](IDENTIFICATION.md) · [Action-level electromagnetic mode theorem](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex)

From the RER checkout with the collider checkout alongside it, run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.carrier_sidebands --verify
```
