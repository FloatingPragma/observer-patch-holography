# How to count charged leptons whose mass peaks coincide

**Two inclusive pair yields can determine how many unit-charge lepton species lie below a chosen mass.** They count orthogonal production channels, so two copies with exactly the same mass still contribute twice. On the prepared complete Level 202 sphere, observer 7 and 130 paid stations distinguish three histories of an already funded pair. All **24/24** paired preparations leave exactly two extra deposits. This calibrates recovery of the injected units. The books contain no independently normalized rate for creating pairs from the incident current. [Existing flight and work records](../pairs/work/README.md) · [Replay on their native books](count.py)

A [six-setting extension](angular_scan/README.md) measures the masses as well as their count when one species enters at a time. It includes finite-error forecasts and a test on the Level 202 opposed-source detector.

A [two-photon angular measurement](two_photons/README.md) can distinguish unequal rest masses from one energy setting. Its common-source control on the native ring finds 71 of 88 opposite-catcher coincidences on disjoint paid routes.

On a [two-sided release with independent central pricing](guide_collision/README.md), receivers 551 and 431 resolved one job per intercepted grant as source spacing changed. On a [free two-feeder comparison](current_scan/README.md), putting all three inputs on either feeder funded two catchers, while either split funded one. This rules out a deterministic invariant-threshold reading with a common target and fixed input four-momenta.

### Two energies, one mass cutoff

Compare the inclusive rate into the independently identified charged-lepton sector at centre-of-mass energies \(E\) and \(2E\). Use a timelike electromagnetic vector current and divide each rate by the calibrated strength for one massless, pointlike, unit-charge Dirac pair at that energy. In natural units and the Born approximation a species of mass \(m\) contributes

\[
 f(z)=(1+z/2)\sqrt{1-z},\quad z=4m^2/E^2<1,
\]

and contributes zero at or above \(z=1\). Call the sum \(Y(E)\). Orthogonal final channels add even when the readout is insensitive to their species. In a degenerate block the electromagnetic vertex is the identity on family indices, whose squared matrix elements sum to the dimension in any orthonormal family basis. One particle and its antiparticle are counted as one species. [Massive pair cross section](https://geant4.web.cern.ch/documentation/dev/prm_html/PhysicsReferenceManual/electromagnetic/electron_incident/AnnihiToMuPair.html) · [Unit-pair normalization](https://www.hep.phy.cam.ac.uk/~thomson/partIIIparticles/handouts/Handout_4_2011.pdf)

Let \(N\) count species with \(m<E/2\). At the first energy each contributes at most one. At the second energy every one of these species has \(z<1/4\), so each contributes at least \(f(1/4)=9\sqrt3/16\). This follows since \(f(z)^2=1-3z^2/4-z^3/4\) decreases on \([0,1]\). Heavier species can only increase the second inclusive yield. For simultaneous lower and upper measurement limits,

\[
 \left\lceil Y(E)_{\rm lo}\right\rceil\le N\le
 \left\lfloor\frac{16Y(2E)_{\rm hi}}{9\sqrt3}\right\rfloor .
\]

Thus \(Y(E)_{\rm lo}>2\) and \(Y(2E)_{\rm hi}<9\sqrt3/4\simeq3.8971\) force exactly three species below \(E/2\), provided both intervals are consistent with the model. A single energy leaves a loophole: an additional channel just above its production threshold contributes arbitrarily little in the Born law. The doubled-energy measurement gives every species below the first cutoff a uniform minimum contribution. Species beyond that cutoff remain possible.

**A numerical target.** The three empirical charged-lepton masses predict **2.639976–2.640184 at 4 GeV** and **2.984308–2.984316 at 8 GeV** for this Born observable, propagating only the quoted mass intervals. Measuring those bands would select three species below **2 GeV**. Distinct masses would still require a mass-sensitive observation. Even the wider limits \(Y(4\,\mathrm{GeV})\ge2.1\) and \(Y(8\,\mathrm{GeV})\le3.8\) would decide the count. [Mass intervals and line-width assumptions](../lines/offsets/GAPS.md) · [PDG charged-lepton inputs](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf)

### What observers must calibrate

Both settings require an independently measured timelike invariant mass, incident luminosity, sector and spin assignment, absolute unit-charge current strength and inclusive efficiency, including losses and decay products. Subtract hadronic and other final channels. The vector-current formula requires isolating annihilation from competing amplitudes, including elastic exchange if the initial and final species coincide. Bound radiative corrections, thresholds, finite widths and phase-space acceptance before applying the integer test. Near threshold the Born law requires particular care. A single real photon in vacuum cannot supply the positive invariant mass for this measurement. Heavy species can influence a spacelike coupling through virtual loops even when their real pairs are kinematically inaccessible. The [running-coupling experiment](../../../../openwave/running/README.md) requires a separate spectral and momentum calibration. A charge hidden from the admitted current or an undetected decay outside the calibrated acceptance cannot be counted by this test.

The exterior anomaly sieve fixes the contents of one chiral generation on its roster. Duplicating the whole generation leaves each vanishing anomaly trace zero and gives four weak doublets per copy. The gauge paper obtains the window **3 to 5** given physical quark CP mixing and a positive one-loop weak coefficient with the stated field content. Selecting **3** also uses a single faithful minimum-cost family band. The physical attachment of this band, the mixing comparison and the running coupling on these probes remain open. The prepared three-way timing reading supplies none of the inclusive production rates. [Anomaly sieve](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1506) · [Generation window and band choice](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1662) · [Checked band premise](../../../../../../../Lean/Screen/SMStructureAdequacySurface.lean#L491) · [Level 202 flavour comparison](../../../../openwave/flavour_survival/README.md)

A chiral index also needs a physical dictionary to count charged species. A difference of left and right zero-mode counts is unchanged by adding an equal number of each. The exterior trace calculation explicitly leaves physical four-dimensional instanton sectors open. [Scope of the exterior index and anomaly calculations](../../../../../../../Lean/Screen/ExteriorSelection.lean#L19)

Run `python3 -IBS count.py` for the native comparison, the integer criterion at its decision boundaries and the mass forecasts with outward rational enclosures.
