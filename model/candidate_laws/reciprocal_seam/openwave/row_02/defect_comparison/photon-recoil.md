# Weigh a tagged defect with the frequency of scattered light

Elastic scattering gives a second way to weigh one free excitation. An observer in the initial target rest frame measures the incident and outgoing photon frequencies in coincidence with the *same* charge tag. Let the corresponding energies be \(x=h\nu_{\rm in}\) and \(y=h\nu_{\rm out}\), and let \(u=\cos\theta\) be the measured cosine between the incoming and outgoing directions. For one incoming and one outgoing future-null quantum, the squared momentum transferred to the target, multiplied by \(c^2\), is \(x^2+y^2-2xyu\). Conservation of four-momentum and the target’s unchanged mass shell give

\[
 (E_0+x-y)^2=E_0^2 + x^2+y^2-2xyu,\qquad
 E_0=\frac{xy(1-u)}{x-y}.
\]

For \(x>y\), the inverse measures \(E_0/x=(\nu_{\rm out}/\nu_{\rm in})(1-u)/(1-\nu_{\rm out}/\nu_{\rm in})\) in units of the incident quantum. This ratio uses one common frequency reference. Expressing it in work-storage gaps requires an independent measurement of \(h\nu_{\rm in}/g\). The OPH mass-shell theorems give the timelike and future-null identities for carriers satisfying their hypotheses. The new finite inverse checks how those readings combine. [OPH timelike and null shells](../../../../../../Lean/Geometry/MassShellKinematics.lean#L177) · [Elastic inverse](photon_recoil.lean) · [Compton’s primary account of the angular-frequency shift](https://doi.org/10.1103/PhysRev.21.483)

| Incident energy in gaps | Predicted outgoing frequency / incoming frequency for \(E_0=g\) | Prediction for \(E_0=2g\) |
| --- | ---: | ---: |
| 1, backscatter | 1/3 | 1/2 |
| 2, backscatter, held out | 1/5 | 1/3 |

The executable calibration propagates a simultaneous error of 0.005 gap on each photon-energy reading and a maximum angular miss of 0.1 radians from backscatter. At the first drive the two predicted rest-energy intervals are disjoint, about \([0.973,1.026]\) and \([1.946,2.051]\) gaps. In a forward-scattering control the outgoing frequency equals the incoming frequency for both masses. In a second control the target is excited from one gap of rest energy to \(3/2\) gaps. Fitting that control with the elastic inverse returns \(2/7\) and \(44/69\) gap at the two drives. A held-out frequency can expose this excitation. Identifying and bounding all open inelastic and unobserved channels remains an independent part of a physical test. [Exact calculations and intervals](photon-recoil.json) · [Executable](photon_recoil.py)

For a native acquisition, compare an empty target, a stationary mass standard, and the same freely recoiling charged stock prepared nearly at rest. Measure a source-sensitive incident quantum, the returned quantum’s energy and direction, and the target tag before and after recoil. Resolve the photon branch and verify its energy–momentum relation on the same readout. Transfer the clocks to one rest frame, reverse the apparatus to test systematic shifts, account for confinement/binding and free any prepared trap before scattering. Select the first incident frequency for the fit and reserve the second to test it. If the verified energy–momentum balance leaves a residual of at most \(\epsilon\) in the squared-shell equation above, add \(\epsilon/[2(x-y)]\) to the rest-energy error bound using the smallest admitted loss.

On the registered Level 202 slice, all 2,438,101 material copies received by reporting observers travelled one enrolled link. No reporting receiver timed copies from two distinct enrolled ranges. At central receiver 1597151118 the separate two-path emission trial recorded zero booked copy writes from the tested source interventions and has no photon-speed value. At the two named charged candidates 1597149965 and 1597173462 the existing drive and readout resolve an internal sign. They supply no incident/scattered quantum pair. Applying the inverse to either candidate requires a calibrated elastic event. The catalogue identifies where to place that test. [Native flight census](../../../observer_tests/photon/slice-flight-census.json) · [Emission measurement](../../../observer_tests/photon/two-path-emission.json) · [Tagged targets](../recoil.json)

## An independent incoming field signal at the rank-20 aperture

On the final-law radius-3,000 Level 202 slice, observers **1597173417**
and **1597173422** supply the authenticated birth. The two stock
alternatives let 1597173417 serve as either the charged or the neutral
target while the partner holds the other stock. Prepare two faces
sharing seam **1597173419–1597173416**. After the birth, set the
circulation on the adjacent launch face to $-1$, $0$ or $+1$ in
oriented charge-third units. This changes the field while preserving
all enclosed charges. Use the same ordinary service and field step
sequence on each preparation. Read the pulse response by subtracting
each target's own zero-circulation records. The chart and birth are
archived. The launch and service schedule are controlled replays.

Both signed pulses reach the target at step **1**. The target seam
**1597173417→1597173419** reads a change of $\pm1/9$ and the target
face reads $\pm1/3$. For both coins, both pulse signs and all 12 steps,
the charged and neutral targets give exactly the same pulse response
on all 15 seams and both faces. All **2,160** ordinary contacts retain
their stocks and carry zero current. A separately booked exchange
moves the charged tag to the prepared vacant aperture at 1597173419
with an outward change of +3 thirds, and its inverse restores the
records. This checks that the stock and cut detectors could resolve
the transfer they were looking for. [Compiled incoming-pulse replay](incoming_pulse.mjs)

The field step on a common face chart is additive. With zero material
current, its iterates act separately on the prepared pulse and the
background field. The four-way comparison therefore cancels the
background at every lag, even when the two static charge fields
differ. The Lean theorem proves this equality using only the field
update and the quiet-contact premise. The apparatus measures a
transmitted field disturbance in field-step units. A physical
Compton measurement still requires a calibrated wave quantum and a
coincident recoil of the same tag. This exact equality rules out
extracting it from the tested sharp field comparisons. [Pulse subtraction theorem](IncomingPulse.lean) · [Settled-contact proof](../../row_30/SettledMatter.lean)

From the reverse-engineering-reality checkout, run the Python verification. From its Lean directory, run the proof check.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.photon_recoil --verify
node model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/incoming_pulse.mjs
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/photon_recoil.lean
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/IncomingPulse.lean
~~~
