# Optical recoil on the measured cyclic phase shell

Both simulated stations closed the signed optical and material winding ledger at two transferred magnitudes on the **same circular branch of the booked countershift**. Independent material clocks resolve the free phase increment after the grating is switched off. The finite cyclic recoil inverse agrees with independent standing clocks at both magnitudes and both illumination directions. The exact continuum formula gives disjoint inferred masses for the two momenta on this five-site chart. [Design](DESIGN.md) · [All detector records](records.json.gz) · [Independent decoder](verify.py)

The acquisition keeps both original level-12 and level-13 gateway releases, both launch phases, all 46 early histories and the prior ten-port paths. The logical step is the prior two-layer countershift with the same rung-dependent coin. The retry cap rises from six to 16 so a 1,024-period optical exposure has a measurable completion rate. Photon and material clocks are read in that padded period. The optical bench supplies a 5,120-rod loop. Independently timed pulse stops register one rod per padded period in either direction. The folded grating selects a commensurate change in the photon modes at each material cell. [Native countershift and its source](../gateway_cyclic_clock/README.md) · [Matched full-cycle calculation](scatter.py)

| Material winding magnitude | Signed reader results for positive illumination $(a,-b,m)$ | Measured photon energy loss | Independent material phase increment |
| --- | --- | --- | --- |
| 1 | $(894,-130,1)$ | [0.93709, 0.93799] | [0.93796, 0.93900] |
| 2 | $(1881,-167,2)$ | [2.10290, 2.10387] | [2.10297, 2.10410] |

The last two columns enclose all station, donor, launch and illumination intervals in energy units of the padded chart period, before adding the pulse allowance. Reversing incidence reverses all three windings and retains the positive energy increment. The two signed reversals obey the ordinary integer identity $a+b=1024|m|$ on the selected range. The off-range grating transfers a literal optical winding of $3K$ while the five-site material reader reports $-2$. That control locates the actual wrap boundary. The cut gives zero reflections. With translation parked the measured impulse persists at $|m|=2$ and both measured energy changes include zero. [Signed wavelength and clock acquisition](measure.py) · [Guarded ledger identity](CyclicRecoil.lean)

## The finite comparison and its range

On the positive circular branch, the actual accepted period has $\cos(g+T)=\cos g\cos q$, for standing phase $g$, increment $T$ and cyclic phase $q=2\pi m/5$. The measured opposite standing line is separated from the outgoing bright band. Bounding that input's possible amplitude first, the independent decoder uses the bright count to bound the remaining detuning by **0.00651** padded-period energy units. The smallest 99% conditional bound on the selected reflection rate exceeds 0.22675 among completed attempts. The decoder includes both the independently measured photon uncertainty and the detuning before inverting the finite trace identity. [Finite pulse theorem](../../observer_metrology/mass/OpticalRecoil.lean) · [Cyclic recoil identity](CyclicRecoil.lean)

At level 12 the common optical-only finite rest-phase interval is **[0.32165, 0.35039]**, and the held standing clock gives **[0.33611, 0.33649]**. At level 13 the respective intervals are **[0.32160, 0.35026]** and **[0.33609, 0.33648]**. Both measured momenta give a common finite standing phase on each release. On the same rods and clocks, the exact continuum relation would require **[0.33719, 0.40692]** at winding magnitude one and **[0.41553, 0.48370]** at winding magnitude two, even when taking the union over all banks. The two intervals are disjoint. [Independent interval inversion](verify.py)

These measurements discharge the recoil and clock premises of the finite phase-shell implication on this source-matched, supplied cyclic apparatus. The optical route uses a supplied folded grating and the material propagation uses accepted native matchings with a supplied coin. The records fix signed chart momentum and principal quasienergy in a padded period. A common isolated mass requires a same-line comparison across independently calibrated finer rods and periods, with the physical momentum and energy attachment established. **OW-02 remains Partial.** [Common-shell mass implication](../charged_recoil/ChargedRecoil.lean)

Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.cyclic_optical_recoil.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.cyclic_optical_recoil.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/cyclic_optical_recoil/CyclicRecoil.lean)
~~~
