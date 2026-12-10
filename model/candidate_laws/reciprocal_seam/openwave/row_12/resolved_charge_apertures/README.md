# Can three electric charges account for one neutral candidate?

On a prepared Level 202 path, three neighbouring regions usually read the charge of a neutron’s three valence quarks. The left, central and right regions simultaneously read −⅓, +⅔ and −⅓ of the reference charge in **80.6310–80.7757%** of trials. But **19.2243–19.3690%** gave charge patterns outside every placement of those three point charges. A second detector weighted alternate owners with opposite signs. In **43.4706–43.6153%** of trials its signal exceeded the total absolute charge of the proposed triplet. These are simulated comparisons with simultaneous 99% sampling intervals. [Counts and forecasts](readings.json) · [Reproduce the detectors](measure.py)

## Preparing and resolving the same source

The source is the [lowest neutral singlet on eight enrolled owners](../../row_14/neutral_singlet_profile/README.md). It contains six colour stocks and two lower weak stocks on the dressed open path. The multi-owner exchange, electric dwell, selected singlet source, ground-line filter, repeatable copies and terminal counters are supplied. The registered electric dictionary and spectrally calibrated work enter this test. The Level 202 radius-7,904 release manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The deposited enrollment identifies all seven oriented gates. The preparations run on that wiring.

Divide the path into consecutive regions of three, two and three owners. Both exterior ends carry zero field. On one copy the two interior boundary owners compare signed seam fields L and R with the path orientation fixed. Their regions read (L, R−L, −R), in charge thirds. The simultaneous reading matters because one detector’s mean profile can hide incompatible joint outcomes. Only the occupation of the whole neutral preparation is filtered. The charged readings are terminal outcomes.

A source made solely of a +2, −1 and −1 carrier in charge thirds can place each carrier in any of the three regions, including the same region. The replay enumerates all 27 assignments before decoding. The largest signal at one exterior region is +2 thirds. The same upper limit holds for a positive aperture with weights between zero and one. For signed weights between −1 and +1 the maximum absolute signal is four thirds. Both restrictions hold for any mixture, and for a coherent superposition when these charge coordinates are measured by the same diagonal detector. [Finite bounds](Aperture.lean)

Place one lower in each outer region on matched copies and occupy the other six sites with the colour singlet reference. With this preparation **every** recorded trial gave the triplet pattern. The alternating mask gave zero. The same electronics and total material inventory were used on both sources.

## Predicting a separate joint reading

On this inventory an exterior group contains three colours, whenever it contains neither lower, and then reads +3 thirds. If both exterior groups read +3, both lowers are in the middle, which reads −6 thirds. Scanning all weak placements gives a complete classification on the three chosen apertures. At least one +3 exterior signal occurs exactly on the forbidden patterns. Frequencies from three independent single-region banks give the joint-event probability by adding the two exterior event rates and subtracting the middle double-lower rate. The resulting forecast for the fraction on a fresh bank was **19.0103–19.5886%**. The independent joint bank above fell inside. Each bank contains 8,388,608 simulated preparations.

A second bank read all seven seams on one copy. Gauss gives each site’s charge as the difference of its two oriented boundary fluxes. With zero exterior fields, the alternating-site signal is twice the alternating sum of the seven seam readings. It takes values −8, 0 and +8 thirds on this inventory. A separately sampled material detector read whether both lowers were at sites of the same parity. It returned **43.4644–43.6090%**, agreeing with the electric detector’s above-bound fraction. An independent construction of the colour singlet as the joint kernel of the colour raising operators on 2,520 words gave probability 0.807190217 for the three-region pattern and 0.435403936 above the signed bound.

This test identifies a reproducible coarse charge arrangement and shows how resolving it changes the identification. It excludes a description of the entire signal by only those three charges with the calibrated bounded local responses on this preparation. Additional charged constituents, polarization charge or a different probe response can change that conclusion. Real-neutron identification requires an independent material and spatial calibration. The experiment supplies no physical momentum transfer, quark flavour or baryon rest energy.

Run from the RER root. The optional archive argument rechecks the participants against the released arrays.

```sh
python3 -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_12.resolved_charge_apertures.measure
cd Lean
lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_12/resolved_charge_apertures/Aperture.lean
```
