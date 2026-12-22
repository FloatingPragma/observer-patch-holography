# Does reversing the weighed source reverse a magnetic field?

On daughter-selected tag 1, a handed neighbour conveys a source-dependent booking signal across two or three seams. Reversing the neighbour reverses the remote response. All 960 comparisons conditioned on equal booking histories include zero. [Handed relays on the charged source](handed_relay/README.md)

**OW-05 remains open.** Reversing the circular polarization changes a contacting circular receiver at all 20 tested source–neighbour pairs in both laboratories. A receiver two seams away behind an unpolarized relay gives the same signed reading for both emitter polarizations. The local result establishes a polarization-sensitive contact. The registered experiment supplies neither an electromagnetic identification for that contact nor a measured long-range dipole moment of a stationary electron. [OpenWave criterion](../../../../evaluation/EVIDENCE.md#ow-05) · [Source, controls and denominator](DESIGN.md) · [Raw observer records](results.json)

## What the neighbours record

Take level-13, cell-0 ports 1, 2, 4 and 10 on mesh 64, the exact preparations with the independent optical recoil records. Enroll either circular outcome of the same deposited material. Every refusal counts. On fresh same-sector probe and emitter copies, draw one SWAP sign from each of the two equal-stock comparisons and the cross-stock comparison, then publish the clipped contrast. Both ends undergo the original repair. The terminal probe reports whether it returns to its starting polarization. Two independent simulated laboratories each used \(2^{26}\) original launches per setting. [Optically weighed source](../row_03/weighed_return/README.md) · [Registered law](../../SPEC.md) · [Executable instrument](instrument.py)

| Measured contrast between the emitter signs | Both laboratories, including simultaneous counting uncertainty |
| --- | --- |
| Probability of deflection of the fixed real probe | All 40 differences cover zero and lie within ±0.178 percentage points |
| Circular probe, opposite relative to matched handedness | Every one of 80 differences is positive. The smallest lower bound is 0.03498 percentage points |
| Signed remote probe after two native contacts | All eight differences cover zero and lie within ±0.00373 |
| Same remote probe with an explicitly sign-driven phase | All eight intervals contain \(2\sin(\pi/12)=0.51764\) and lie within [0.51358, 0.52110] |

For pure sources and probes, both equal-stock SWAP signs are positive. The repair is active with probability \((1-|\langle s,h\rangle|^2)/2\). Its contribution to the deflection is this probability times \(1-|\langle h,U_e h\rangle|^2\). Against a real probe, the two conjugate sources have equal overlap magnitude. Against a matched circular probe, the cross comparison never books. Reversing either polarization instead gives an orthogonal pair with booking probability \(1/2\). Every comparison uses the same ordered seam and receiver basis for its two source signs. [Machine-checked contact and conjugation identities](CirculationRecords.lean) · [Paired-count regression](test_circulation.py)

The four two-contact routes end at nonadjacent receivers. A tracial intermediate in the same triplet stays tracial under either first booking. At both contacts the cross-SWAP minus probability is \(1/3\), independently of the source sign. The terminal reader compares signed circular components of a coherently prepared real probe in the frame of its own published turn. Summing over both bookings preserves identical full native receiver distributions. In the sensitivity control an external driver receives the emitter sign and writes a relative phase of \(\pm\pi/12\) at the receiver. Each external drive advances the same readout, with opposite signs. The null applies to these relays and this source contrast. [Raw counts including both bookings and refusals](results.json)

## What would give the gyromagnetic factor

OPH proves the Pauli square on a specified charged spatial doublet. If measured covariant momenta on that carrier obey \([\Pi_i,\Pi_j]=i q\epsilon_{ijk}B_k\), the spin term in \((\boldsymbol\sigma\cdot\boldsymbol\Pi)^2\) is exactly \(-q\boldsymbol\sigma\cdot\mathbf B\). With \(H=(\boldsymbol\sigma\cdot\boldsymbol\Pi)^2/(2m)\) and orbital weight \(q/(2m)\), the coupling per unit spin is \(q/m\), giving \(g=2\). A source/field measurement discharging those premises would count without a second direct measurement of \(g\). The native four-source charge assay, rotation test and present relay provide no such charged spatial doublet or measured field commutator. Internal contact deflections alone also leave a Larmor rate in an independently calibrated field undetermined. [Pauli minimal-coupling theorem](../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean) · [Independent charge and spatial assays](../../../../experiments/mamenas_visser_family_measurements/electron_prediction/identity/README.md) · [Angular momentum](../row_06/README.md) · [Spatial rotation sign](../row_07/README.md)

The new counting family has simultaneous 99% coverage conditional on the specified sources and instruments. The original spatial family has separate 99% coverage, giving at least 98% joint coverage by a union bound. Run from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_05 --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/candidate_laws/mamenas_visser/openwave/row_05
~~~

From the research repository's Lean directory run `lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_05/CirculationRecords.lean`.
