# Can beta decay connect mass, entropy and gravity?

**OW-25 is open on Reciprocal Seam.** An identified free neutron must produce a proton, electron and electron antineutrino with parity violation. The same event would let observers compare the energy released by a rest-mass difference, the information in regional readings, and a gravitational response to the distribution of energy and momentum. The two tests below establish what particular meters distinguish. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#simplest-test-per-criterion)

## What the Level 202 control distinguishes

At two archived strict formations, a double and a vacancy produce a pair with opposite weak charge readings. Park a separately prepared three-colour stock of charge +1 beside them before formation. It stays there throughout. The outgoing charge measurements can then read +1, −1 and 0 even though the positive stock was supplied at the start. Neither arm of this experiment identifies a neutron. [Formation and charge reference](../row_02/NEUTRAL_PAIR_THRESHOLD.md)

On fresh simulated copies, apply either an idle operation or a sign reversal to one member of the formed pair with equal probability. Compare two observers reading the same transverse weak axis. Before randomization the observers always read opposite signs. After ignoring the randomizer record, all four ordered pairs are equally likely. Keeping the command and reversing it restores the original comparison. Reading the charge first would erase the transverse distinction, so the instruments use separate copies.

| Exact prediction on both Level 202 contact histories | Formed pair | Random sign reversal, command unread |
|---|---:|---:|
| Opposite charge-axis signs | 1 | 1 |
| Opposite transverse signs | 1 | ½ |
| Joint transverse record entropy | 1 bit | 2 bits |
| Probability the local work meter spends one gap | ¼ | ¼ |

The last row uses an added inverse-repair apparatus. Its weight holds or spends a single gap. The entire local work distribution agrees across the two arms. The extra bit belongs to a specified detector record. The energy of the phase controller, the complete stress tensor and gravity were unmeasured. The transverse weak axis also has no established identification with neutron spin. [Exact probabilities and control](entropy-control.json) · [Circuit](entropy_control.py)

## A prediction for a physical decay

For a free neutron initially at rest, an independent energy balance compares $(m_n-m_p-m_e)c^2$ with proton recoil energy, electron kinetic energy and the **total** antineutrino energy, adding the separately measured energy of any radiation. In an experiment with a source or detector exchanging work, include that transfer. This measures a mass difference. An equal energy offset assigned per conserved baryon cancels between parent and products. If missing energy is used to infer the neutral daughter, reserve an independent momentum, weak-response or regional measurement to test that inference. [Neutron decay kinematics](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=902353)

Consider two snapshots in a common centre-of-momentum frame as the daughters spread. For each of three matched, concentric proper balls, let $D_R$ be the after-minus-before change of the **dimensionless modular reading** against the same physical reference for that ball. Suppose observers have established the normalized stress-energy kernel on these preparations, with boundary and field contributions accounted for. Integrating the kernel over both energy distributions gives

$$
R D_R = \frac{\pi}{\hbar c}\left(R^2\Delta E-\Delta I_2\right),\qquad
I_2=\int r^2 u(\mathbf{x})\,d^3x .
$$

Here $u$ is the complete energy density on the measured rest slice. If all changing energy is inside the smallest ball and the system exchanges none with its environment, $\Delta E=0$. **All three products $R D_R$ must agree**, even as the daughters move outward and each individual modular reading changes. Use the first two radii to estimate the energy difference and hold the third out. At fixed radii, errors bounded by $\epsilon_i,\epsilon_j$ in the two $D$ readings contribute at most $R_i\epsilon_i+R_j\epsilon_j$ to their product difference. Include ruler, reference, kernel and boundary errors in a physical test. For finite preparations a Shannon entropy difference alone cannot supply $D_R$. The finite modular identity includes the relative-entropy correction. [Ball kernel and its assumptions](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2240) · [Finite entropy identity](../../../../../Lean/Thermodynamics/CapFirstLaw.lean)

In an exact calibration with seven units of energy redistributed inside all three radii, the normalized products $R D_R/\pi$ in a common length unit were all −17/4. Moving one unit outside the first two radii while keeping it inside the third made the inner estimate fall by one. The held-out third reading then differed from its prediction by 9/5 in units of $D_R/\pi$. These numbers test the analysis on specified deposits. There are no physical ball readings for the tagged decay. A common systematic shift can pass a radius test, so independent energy and boundary calibrations matter. [Calibration and control](enclosure.json) · [Exact replay](enclosure.py) · [Boundary-shift ambiguity](../row_02/cap-energy.json)

For gravity, compare **proper boundary areas at fixed proper volume** on the same small regions and rest slices. Where the geometric and stationarity premises hold, an independently calibrated matter-entropy surplus predicts an area deficit, with the theorem's error bounds. The finite Einstein inference further requires that the same material stress sources that geometry at the calibrated coupling. Energy conservation for the whole decay allows its local energy flux, stress and geometry to change. An independent area or clock survey tests that attachment. A theorem establishing it on the measured construction also suffices. The physical neutron and daughter identifications and a parity-odd emission comparison belong to OW-25 even if this energy balance closes. [Finite area implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L250) · [Regional Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L316) · [Existing boundary survey](../row_26/BOUNDARY_SURVEY.md)

On the 80-station sphere, the same-source experiment now weighs 31 isolated formations and compares their regional entropy with surrounding return times. The collector resolves the repair work. Every proposed closed timing surface fails an exact small-ball distance check. This identifies which source and geometry readings still need a physical calibration before the enclosing-decay test can use them. [Same-source work and surface survey](../row_26/WEIGHED_SOURCE.md)

## Replay

From the RER checkout, run the following. The Atlas download overlays the row and its additional charge-reference receipt on [the pinned source](https://github.com/FloatingPragma/observer-patch-holography/tree/1bfa1e8363f9a6066860cedea7c6b7b777059691).

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_25.entropy_control --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_25.enclosure --verify
```
