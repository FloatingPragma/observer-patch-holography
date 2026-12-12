# Independent check of the four-hub and light comparison

**The four-hub calculation predicts motion for a specified, electrically polarized probe. It does not establish attraction between independently weighed masses.** The observers obtain a genuine change in released position under the stated filter and calibration. It is possible to reverse that reading by changing only the member of the spectral doublet. The upper, unresolved and energy-matched controls decide the interpretation.

[Source preparation and receipts](../../../experiments/star_source/) · [Independent numerical checks](audit.py) · [Result](audit.json) · [Position counts on a separate balanced source](counts.json)

## What was independently reconstructed

Use the Level 4 sphere at seed 2026120113 in release `20261203-electric-seams-v1`. Its manifest has SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The verifier reads the archived bilateral offer masks and checks them against primary service records. It uses the two published result files as comparison targets. It imports neither the four-hub solver nor its position or light readers.

* **Addresses and chart.** Complex unit bearings turn by one third of a revolution at the three slots of a home. Transporting them across the reciprocal slots gives the same developed chart up to a common rotation. The hub rule returns 253, 231, 3579 and 3348. The independent test recovers every eligible tree, 76 for actual enrollment and 282 with every gateway turned on.
* **Source fields.** For each of the six placements, solve the underdetermined incidence equation directly from zero by minimum-norm least squares. This uses signed seam readings as unknowns. It reproduces the stored electric energies and the independent sharp-stock parity contribution. The charge demands all sum to zero.
* **Probe response.** A sparse spectral calculation picks the isolated line near the reported energy. For each source the measured phase-energy curvature is evaluated as \(2Y^T(H_0-E)Y\), where the columns of \(Y\) are the coordinate, dipole and work functions multiplying the prepared vector. This route recovers the inward, transverse, raw, inferred force and work contrasts at every site within \(10^{-9}\). It shares the 840-word release generator with the main experiment. The [5,040-word replay](independent.py) checks the underlying generator and motion separately at one site of the two-hub experiment.
* **Regular screen.** Direct quadrature over the two-dimensional triangular-lattice Green function reproduces each projected work difference at radii 2, 4, 8, 16 and 32 within \(10^{-11}\). That check concerns the isolated internal line. The [moving-probe calculation](README.md) measures the response of a different spectral line on the entire free tree.
* **Light.** A separate graph of oriented dart orbits merges the faces across missing contacts. Eliminating the magnetic variables gives the electric recurrence \(E_{n+1}=2E_n-E_{n-1}-C A^{-1} C^T E_n/9\). The resolved count is 2,373 receiver-steps, using the largest absolute signal over the receiver's nine taps and the three launch faces at each step. Of the 76 receivers, **13 already have a signal at launch** because a launch face touches a tap. The other 63 first resolve the mark later. The sign arms share a transfer law because the added fields are stationary gradients and the evolution is linear. A marked pulse responds strongly, yet its transfer has no measured change under the source switch. This test alone measures neither a gravitational light delay nor a proper speed.

The [coincident-wave challenge](COINCIDENCE.md) adds coherent c1 receivers on these sources. The same sign fluctuations measurably change the joint interference contrast at equal mean electric work. The wave-induced phase and the recorded phase increments retain their calibration.

## What the sign decoder predicts

For equal weights on the six possible placements, agreeing near signs determine the first far sign. Disagreeing near signs leave two equiprobable completions. For other balanced mixtures the same **frozen decoder** guesses fairly on an unlike pair. Its error is \((1-x)/2\), where \(x\) denotes near agreement. If the two crossed complementary pairs have total weights \(y,z\) and \(y\ne z\), a decoder trained on that changed mixture could instead attain total error \(\min(y,z)\). The frozen comparison keeps its meaning across mixtures. It does not assert optimality on every mixture.

For a fixed detector, write \(A,B,C\) for the means within the three complementary sign pairs. A shift into the agreeing bank raises the reading for any mixture of the two unlike banks exactly when both \(A-B\) and \(A-C\) are positive. The calibrated lower response passes this test at **55 of 76** enrolled sites and **276 of 282** fully enrolled sites. Matching the mean pre-insertion electric plus parity ledger still permits a difference of \(2.28989\times10^{-5}\) at 167 and \(6.2596\times10^{-6}\) at 212 respectively. These are the largest absolute differences chosen from the tested sites. Their pulse reconstructions check the arithmetic at selected sites, without constituting a blind prediction at new sites.

## Why this cannot supply Newton's constant

At every fixed launch the source adds \(2b_{\rm el} f\cdot F\) plus a scalar common to all placements. Reversing \(F\) changes the sign of the contribution to initial acceleration for every position coordinate held fixed. [Finite proof](Response.lean) This holds even if an added electric self-energy changes. The lower member selected from the projected interaction is a **different initial preparation** when the polarity reverses. Its calibrated centroid can therefore move inward in both cases. Holding the launch distribution fixed removes the entire even contribution. Selecting the opposite member reverses it.

An interpretation as ordinary gravity would require a separate prediction tied to a source's measured active mass, the same acceleration under independent changes of probe, and an operational proper range and clock. The different responses at equal mean electric plus parity energy exclude that particular scalar as a sufficient predictor in this chamber. Neither the equality of that ledger nor the threefold symmetry of the probe proves equality of the complete gravitational source, including its supports. The chart and the field are declared. The measured direction is a projection on the developed screen.

## Replay

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_attraction.dipole.audit --verify
~~~
