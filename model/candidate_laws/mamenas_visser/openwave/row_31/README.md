# What do the two orbital clocks see?

**OW-31 is locally Partial.** Two distinguishable mobile colours form a spatially bound standing wave on the monitored cycle. Its clock resolves attenuation with zero phase advance. On the separate central-source preparation the second and third proposed hydrogen-like binding energies both lie in a measured spectral gap. A hydrogenic energy series is unestablished. [Bound-pair records](../row_17/results.json) · [Central-source counts and booking tapes](results.json) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L137)

[Two material references and the passive all-sign clock](material_reference/README.md) · [Earlier local review](../../../../../openwave/mamenas_visser/row_31/README.md)

A central source now produces a damped resonance on the same moving mark. A separate calibrated exposure also couples that mark to diffusing electric tags. [Moving clock and central-source spectroscopy](central_probe/README.md) · [Current local packet](../../../../../openwave/mamenas_visser/row_31_premises/README.md)

## Clock on a moving bound pair

The two colours are spatially resolved on arrival. A simultaneous one-dimer translation gives a negative spatial fringe on every surviving alternating wave. The same material has an independent temporal read. One arm contains the pair and the other contains blanks. The first negative sign identifies the pair arm and contributes zero to its interference with the blank arm, including if the electronics continues after that sign. After \(n\) complete cycles the two signed quadratures read the real and imaginary parts of \(\langle v,(DOD)^n v\rangle\). Here \(D\) and \(O\) are the two native matching projections. For a dimer-symmetric launch the spectral weights are nonnegative and every transfer eigenvalue belongs to \([0,1]\). Thus the imaginary reading vanishes at every complete cycle, in every relative mode. Surviving eigenmodes have zero principal phase per cycle. A dark mode has no phase reading. Whole-cycle timing cannot resolve an integer number of additional turns per cycle. [Mobile preparation and transfer](../row_17/README.md) · [Observer banks](../row_17/results.json)

For the adjacent-dimer wave the first two real contrasts are \(5/16\) and \(25/256\). An unresolved equal mixture of opposite *single* frequencies would instead require \(C_2=2C_1^2-1\), which misses by \(231/256\). The specified changed comparison gives an imaginary reading of \(7/16\) on the separated input after one cycle, where the native contrast is zero. The same instrument resolves that difference. Even assigning energies proportional to \(-\log\lambda\) gives only one distinct below-fragment value at the alternating winding on each of the 12- and 24-port rings. A first energy anchor therefore supplies neither a second level at one quarter of the binding nor a third at one ninth. A calibrated spacetime energy measurement on different native matter would constitute a separate test. [Exact site-word spectra](../row_17/verify.py) · [Two-period cosine theorem](../row_30/retained_cycle/RetainedCycle.lean)

The same test covers **every total spatial winding**, including zero total winding. For each winding, compare the entire two-colour spectrum with the largest product of independently timed fragment amplitudes at that winding. At winding zero and the two neighbouring windings there is no level above the fragmentation band. At every other winding there is exactly one distinct level above it. At the alternating winding its multiplicity is two on each ring. The independent check counts eigenvalues above the exact fragment threshold by the signs of a real symmetric form over the rational numbers extended by √3. This rules out three distinct hydrogenic levels on either ring even under the proposed attenuation-to-energy dictionary. [Every winding and threshold](../row_17/results.json) · [Exact threshold count](../row_17/verify.py)

## Central material on three boards

A central change of material creates discrete temporal lines. Two spatial waves with opposite relative signs give exactly the same temporal spectrum and stay at their launch addresses on this preparation. [Central-source protocol](DESIGN.md)

Two independent simulated laboratories tested complete one-, 20- and 320-cell boards. On each board a central port occupied the second triplet. The other ports occupied the first. A blank and a mark are pairs of co-booked material triplets. Each observer can compare their coherent superposition across two adjacent sites. Both release signs give the same address weights and SWAP booking distribution. Separate local blank/mark sign detectors distinguished the two launches on **all 262,144 trials per setting** at release. There were zero departures from the two release addresses at waits 0, 1, 8 and 32 in all native arms. The 256-wait Fourier instrument, added coherent wait register and terminal material clock are specified in the protocol. The counting intervals below are conditional on the public SWAP tape. [Detector implementation](experiment.py) · [Independent full-tensor comparisons](test_orbitals.py)

| Reading | Lab 31021 | Lab 31079 |
| --- | --- | --- |
| Most populated temporal bin and next populated bin near the source, 320 cells, radians/period | +0.44179, −0.90812 | +0.44179, −0.90812 |
| Empirical total variation between the two sign spectra on 320 cells, with simultaneous 99% interval for their laws | 0.00320 [0, 0.02376] | 0.00265 [0, 0.02321] |
| Conservative open interval with no native pole, 320 cells, radians/period (rounded inward) | (−0.44731, −0.01673) | (−0.44782, −0.01829) |
| Even/odd separation after adding coherent site exchange, one cell, empirical total variation | 0.41064 [0.39007, 0.43120] | 0.41167 [0.39111, 0.43223] |
| Escaped launches after one period with exchange, even / odd, out of 262,144 each | 229,446 / 229,429 | 229,247 / 229,462 |

With the central material replaced by the original host, the most populated bin returned to zero in both labs. A separate remote mark at distance 64 also had its largest count at zero. On the same one-cell contact tape an added coherent exchange produced a spatial departure and an even/odd spectral difference in both laboratories. This independently checks the sensitivity of both instruments. [Bin and address counts](results.json)

## From the signs to the spectral exclusion

Write a local paired-triplet amplitude as a \(3\times3\) matrix \(T\). The booked rotation \(R\) takes it to \(RTR^{T}\). The normalized identity is invariant and traceless matrices stay traceless. With a single mark, the pieces at distinct addresses therefore remain orthogonal at every wait. Each Fourier-bin law is a sum of squared norms over these addresses. Changing the relative release sign leaves every one of the 256 probabilities exactly fixed. This is an all-wait statement for the specified sources, real native rotations and co-booked copies. The direct 81-dimensional circuit verifies the reduction on its tested release. [Checked finite identities](OrbitClock.lean) · [Fourier contraction](experiment.py) · [Tensor tests](test_orbitals.py)

For a port with net single-triplet angle \(g\), two co-rotating triplets have only \(0,\pm g,\pm2g\) as their principal frequencies. Three independent spin-return counts bound the rotation at each of the five neighbours. At all other possible mark addresses the sum of the booked turn angles bounds every frequency. Treat any remote frequency in its entire enclosure as a possible dissociation reference. Calibrate the bottom line once. Multiplying its binding by the held fractions \(1/4\) and \(1/9\) puts **both** targets strictly in the open gap on all three boards in both labs. Small nonzero counts in these bins are expected from the finite Fourier window. For example, the 320-cell even arms recorded 171 / 221 counts in the bins touching the second target and 354 / 392 in those touching the third, per 1,048,576 spectra. The exclusion treats true poles and finite-bin counts separately. [Full intervals, material-hand records and spectra](results.json)

The conclusion covers one first-sector mark moving against the paired blank on the fixed public schedule with the specified central material. Changing the interacting matter sector, releasing a moving centre, or adding a field changes the hypotheses. Interval Echo has its own native discrete radial bound wave in the two-load experiment and its full tested bound band also misses the next two hydrogenic shells. Its local Partial grade recognizes the spatial binding that experiment measured. [Interval Echo’s separate orbital records](../../../interval_echo/openwave/row_31_orbitals/README.md)

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_31 --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_31
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_31/OrbitClock.lean)
~~~

