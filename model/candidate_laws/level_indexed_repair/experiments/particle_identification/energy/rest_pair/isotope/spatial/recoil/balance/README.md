# A ratio of two masses from a stopped pair

**Yes, two solo calibrations and one pair reading can determine a direct mass ratio** if the same instrument measures an affine projection of the pair’s centre of mass. On the prepared Level 202 ring we obtained all three solo readings, all three direct pairs and all three exchanged pairs. The existing work detector returns **1:1** for each pair. It measures the one spendable task that each catch contributes. [Paid observations](books.json.gz) · [Source assignments](../README.md)

**2a, 2b · The measurement.** A, B and C are donors 2027, 1835 and 1875. Their solo catches are 2002, 1898 and 1962. On a cleared copy, grant one unit at each catcher and offer each its next job. Each occupied catcher pays on its own receipt credit 1, confirmed at credit 1 by its neighbour. The blank gives no payments. Record the mean of the responding catchers’ fixed readout settings 0, 1 and 3. The solo responses are respectively 0, 1 and 3. The A–B, B–C and A–C pair readings are ½, 2 and 1½. The settings define this detector’s scale. [Native acquisition](acquire.py)

The bilateral books identify one funding path per enrolled unit. Releasing the pair serially puts each origin at its solo catcher. Releasing them together exchanges their destinations. All three earlier omission exposures used this exchanged assignment. The three fresh joint exposures reproduce them. For each pair the direct and exchanged work probes have identical local books. [Independent reader](read.py)

**Which masses would a mass-sensitive reading determine?** Let $y_A,y_B$ be the solo readings at the two occupied positions and $Z$ the reading for their direct pair. With unchanged positive masses following the identified tracks, a common affine readout and controlled support and background contributions,

$$\frac{m_B}{m_A}=\frac{Z-y_A}{y_B-Z}.$$

This determines a ratio of masses themselves. Measure A–B and B–C first. Their product predicts the A–C ratio. Each exchanged setting must give $y_A+y_B-Z$ for its own two endpoints. Both held comparisons pass for task work. An independent coupling to inertial mass is still needed on these captures.

At the terrestrial central masses, the direct reading lies **0.481305%** of the baseline from the heavier endpoint for electron–muon, **5.61240%** for muon–tau and **0.0287491%** for electron–tau. With precisely known endpoints, an absolute uncertainty below **0.014%** of the baseline separates even the closest prediction from a heavy-endpoint-only response with the same uncertainty. With uncertain endpoints, propagate all three readings together and bound the denominator away from zero. A common clock conversion and an absolute mass unit both cancel. [Terrestrial inputs and intervals](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

Run `python3 -IBS read.py` and `python -IB acquire.py` in the reference-law environment.
