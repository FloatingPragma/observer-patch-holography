# Four standing levels from a measured finite three-dimensional source

**The Mamenas–Visser radial instrument meets the local hydrogen-like standing-level test.** Two simulated stations resolve four stationary waves with zero, one, two and three interior nodes. At the registered longest source range and quarter admission, the second, third and fourth binding energies all agree with $1/n^2$ to within the registered 5% relative tolerance, including simultaneous 99% counting uncertainty. The free energy zero is fixed independently. The result supports **⚠️ Partial for upstream OpenWave** because the construction supplies a radial encoding, a three-coordinate source and a charge selection chosen for this criterion. Finite implication · What fixed the instrument · [Published test](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L137)

| Radial wave | Mean radius in guide contacts | Binding relative to ground, both stations with uncertainties | Hydrogenic target |
| ---: | ---: | ---: | ---: |
| 1 | 16.63 | 1, common denominator | 1 |
| 2 | 67.67 | 0.245017–0.245967 | 0.250000 |
| 3 | 153.13–153.17 | 0.108024–0.108877 | 0.111111 |
| 4 | 259.32–259.38 | 0.059598–0.060410 | 0.062500 |

The free finite rail's first level is $+0.000013971$ rad per period. The four source-on levels are approximately $-0.002555,-0.000627,-0.000277,-0.000153$ against the material vacuum's zero. A source-off or repulsive-hand rail has positive low eigenphases. Parking the third source coordinate while making the same radial measurements gives relative bindings near 0.92710, 0.88714 and 0.85955. The low levels each have fixed spatial probability on every completed coherent period. Complete sizes, settings and both stations · Source flags, signed native readouts and original starts

## A held prediction in hydrogen units

One measured neutral-hydrogen transition, $1s\to2s=82{,}258.9544$ cm⁻¹, supplies the unit. The model then predicts **97,200.1 cm⁻¹** for $1s\to3s$ and **102,481.9 cm⁻¹** for $1s\to4s$. NIST tabulates 97,492.2217 and 102,823.8530 cm⁻¹. The respective differences are −0.30% and −0.33%. The two-station counting envelopes are 97,019.0–97,381.6 and 102,295.3–102,668.5 cm⁻¹. The measured discrepancies from physical hydrogen exceed the counting uncertainty. This is a finite approximation to the principal-level series with a single anchor. Fine structure, Lamb shifts and a physical electron/proton identification require additional observations. [NIST neutral-hydrogen level table](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable5.htm)

## What the observers measure

Three independent material tags take retained signed SWAP steps on disjoint tracks of the physical 320-cell carrier. The coordinates count actual transferred contacts. At a track end the orientation register records whether the request continued in the positive or negative logical direction, even when both requests address the same real neighbor. The separately registered source terminates at $|x_i|=2^{20}$ in any coordinate. A coincidence receiver estimates first hit $h_j$ and a separate release at that address measures escape $e_j$. Expected visits per injection are $h_j/e_j$. On the principal arm, two independent fair retained transfers admit one quarter of the hit flags. Independent AA, BB and AB banks post the ordinary native signed source contrast. At every radial station the mark receives the measured native circular/axial phase from this source. The experiment supplies the phase hold, the coherent spatial frame and the interpretation of a single 478-port rail as the three-dimensional reduced radial channel. Source and accounting · Source-range calibration · Independent far-collector test

One station counted 44,357,244,344,316 first hits at radius 16 in $2^{51}$ simulated source releases. At radius 256 it counted 2,769,048,172,910. The finite visit density multiplied by $4\pi D r$ is 1.08152 at one contact, 1.00097 at 16 and 0.99979 at 256, with $D=1/12$ fixed by local transfers. Under weak admission the first three standing waves span many contacts. The independently measured field is close to Coulomb over their support. With the original common source and matter wall at 119 contacts, the unattenuated probe instead gives binding fractions 0.20558 and 0.06775. With a source wall at 2,048 and a 479-contact rail, quarter admission gives 0.23831, 0.09996 and 0.05105. At $2^{15}$ the fourth central estimate passes 5% but the lower confidence endpoint crosses the tolerance. Only the $2^{20}$ quarter-admission arm includes all three full intervals within the registered windows. Source measurement and complete control menu

The optical time unit is one completed symmetric sweep of the physically distinct radial ports. Each native edge splitter keeps its three sharp signs and colour flags and has state-independent grant probability $1/64$. All 716 splitters on the largest rail grant with probability $64^{-716}=10^{-1293.225}$. Neither $2^{36}$-start full-rail cohort contained a survivor. A localized release at address four has exactly six relevant grants in its complete causal neighborhood. On $2^{50}$ originals the two detectors counted **16,403** and **16,088** completed local periods. Each station also measured the released spatial distribution of each mode on $2^{30}$ starts and the adjacent odd projections on fresh copies. The finite composition theorem connects the measured gates and posted source on the same material to the stationary spacings. A physical implementation with uncharacterized loss, decoherence or timing drift would need bounds on those effects. Operational proof and calibration propagation · Count-only reader

## Replay

A separate trajectory experiment recorded 131,072 individual original releases to completion on short folded collectors. On the 15-contact three-coordinate source, 753 and 722 of 8,192 central releases hit radius three at the two stations, against a finite forecast of 0.09238. A matched control relaunches the original bounded-age one-tag source at the central native port of each of the three initial radial rails. Its lowest phase is positive on every one of those rails. Complete control trajectories, charge profiles and spectra · Acquisition

From the repository root, the first command uses the standard library. The author command rebuilds the two original-start archives including both source ranges. Adding `--mutate` in place of `--check` physically closes the source latch and rejects the free sweep.

~~~sh
python3 -B model/candidate_laws/mamenas_visser/openwave/row_31/coulomb_spectrum/headline.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_31.coulomb_spectrum --check
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_31.coulomb_spectrum.controls --check
~~~


[Source tree and original referenced paths](../source.tar.gz)
