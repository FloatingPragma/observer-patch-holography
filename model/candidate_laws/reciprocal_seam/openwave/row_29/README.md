# Row 29 · A released electric pulse in Reciprocal Seam

A released pulse reaches 103 faces on the Level 202 camera after the charge returns and all bookings stop. At a threshold of 1/9, three fixed seam observers identify the sending circuit and its direction even with an error of 1/1000 per measured contrast and eight wrong reports in 140 updates. Any two fixed seams miss a freely evolving field. All 46 tested sets of four faces rule out using their first-arrival delays as Euclidean distances with a common scale. This earns **Partial** internal credit for recoverable source-free electromagnetic propagation. Identifying two transverse modes at one physical momentum and measuring the independently calibrated limiting speed are separate conditions. [Camera receivers and held distance test](WAVE_RECEIVERS.md) · [Electric seam rule](../../SPEC.md#electric-seams) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

## What the receiving observers compare

Start with the actual strict birth receipts in the Level 1 sphere and the Level 202 compact chart. Prepare three exterior colour thirds to balance the negative unit. The donor's upper weak sign selects the lower weak charge at the launch station. Book full exchanges around one intact six-seam face incident to that station, ending with the original charge back at the launch station. Compare four preparations: parked from birth, the booked loop, the reversed loop and the booked loop with face updates disabled. At release the matter readings match on all four preparations. The loop minus parked flux is the signed circulation around the launch face. Its divergence is zero at every station. [Source addresses, compensated preparation and signed receipts](finite-pulse.json)

For each chart, choose the first receiving seam in address order at face distance one and two from the loop. Exclude the birth, route and compensator stations. Those selections depend only on the chart. Stop all material commands at field step zero. At each receiver compare its signed electric reading with its reading on the parked preparation. Reversing the loop reverses the differences at every seam and step. Holding the face update off gives zero at both remote seams throughout.

| Chart | Receiver orientation | First nonzero step | Loop minus parked, in units of (e) |
| --- | --- | ---: | ---: |
| Level 1 | 5 → 21 | 1 | −1/9 |
| Level 1 | 2 → 5 | 2 | +1/81 |
| Level 202 | 1597173408 → 1597173411 | 1 | −1/9 |
| Level 202 | 1597173328 → 1597173456 | 2 | +1/81 |

The replay checks all signed seams through six free field steps, preserves each actual charge budget in both arms and verifies the second-order recurrence independently of the field update. With (E_n) standing for the difference of signed readings, eliminating the same face variable from the opposite-sign kicks yields

\[
E_{n+1}-2E_n+E_{n-1}=-h^2 CC^\mathsf{T}E_n,
\qquad DE_n=0.
\]

The recurrence expands the cumulative support by at most one face adjacency per step. The observed first differences at distances one and two attain that discrete bound. These are ideal signed readings on the simulated preparations. The appointments specify a scalar face step of (h=1/3). A radius in gateway hops and a count of face steps leave the reconstructed proper range and time undetermined. [Exact propagation and curl-off replay](finite_pulse.py) · [Observer clock and ruler scope](../../observer_tests/photon/IDENTIFICATION.md)

## How many wave readings can one momentum carry?

On the comparison chart of a regular hexagonal dual mesh, the unit cell has two owner sites, three oriented seams and one face. Write (z,w) for the translation phases of a fixed signed momentum and (x_j) for its three outward seam amplitudes. The two vertex Gauss constraints have rows ((1,1,1)) and ((-1,-z^{-1},-w^{-1})). For $(z,w) \ne (1,1)$ these are independent. The face sends its one amplitude to

\[
C(z,w)=(w/z-1,\;1-w,\;w-w/z)^\mathsf{T}.
\]

The column is nonzero at every such momentum, has zero divergence, and spans the entire remaining electric channel. One field oscillator has two time quadratures. Two launch signs or two opposite momenta do not give two independent transverse modes at one signed momentum. The Lean theorem verifies the spanning assertion for arbitrary unequal phases. The numerical replay uses exact complex arithmetic on all sixteen quarter-turn phase combinations as a separate coefficient check. [Lean kernel theorem](TangentMode.lean) · [Exact mode records](finite-pulse.json)

The time advance also gives \(\cos(\omega h)=1-h^2\lVert C(z,w)\rVert^2/2\). Along one chart direction the computed transition phase at the first quarter-turn has cosine \(7/9\). At twice its momentum the computed cosine is \(5/9\), while a linear frequency law fixed by the first mode gives \(17/81\). This distinguishes the finite dispersion from exact linear dispersion at those two momenta. The low-momentum limit and the physical clock calibration remain separate. The rank-one result concerns the direct tangent-chart field. An effective reconstruction could supply additional observables only by identifying a second independent field response on the same histories. The finite modal Maxwell theorem begins with a two-dimensional transverse space and a calibrated frequency. The present comparison does not discharge those hypotheses. [Conditional OPH Maxwell implication](../../../../../Lean/Screen/LightSignalMaxwellComposition.lean#L365)

## Can the existing OPH theorems finish the row on this law?

The finite seam continuity theorem supplies an implication already. With the measured current in the booked exchanges and the independently balanced preparation, the closed charge budgets agree with the field divergence. After release, the difference between the loop and parked readings is source-free and follows the measured opposite-sign curl recurrence. This establishes the finite sourced and free comparisons on these charts. [Seam continuity theorem](../../../../../Lean/Screen/SeamChargeContinuity.lean)

The modal Maxwell theorem gives two transverse modes and a normalized speed bound after three inputs. Equal weighting of the sixty directed primitive cell seams fixes the theorem's spatial symbol. A separate lift acts on vectors orthogonal to a three-dimensional physical momentum. The square of an independently calibrated frequency must equal that symbol at the chosen physical scale. The measured face evolution uses the dual-chart curl symbol and induces an oscillator on the one observed channel. Equal weighting of primitive seams and the rank-three cell response give no equality between that channel and the theorem's three-dimensional mode. The face clock count also gives no frequency in proper-time units. [Modal Maxwell theorem](../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) · [Light-signal premise bundle](../../../../../Lean/Screen/LightSignalAdequacySurface.lean#L128)

The continuum estimate bounds the small-seam error of the full thirty-direction symbol on an independently specified Euclidean chart. Its proof can carry the physical wave limit once there is a matching embedding and an evolution on both modes. The gauge paper's action-level theorem derives both polarizations at the common characteristic speed from the Lorentzian Maxwell action. Charge calibration and Gauss preservation establish neither that action on the reconstructed field nor the missing mode. The finite spatial metric theorem also consumes event placements. The existing native clock and range audit records what observers can compare before supplying those placements. [Continuum estimate](../../../../../Lean/Screen/SeamMaxwellContinuum.lean) · [Action-level theorem](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1597) · [Finite spatial metric theorem](../../../../../Lean/Geometry/SourceDerivedSpacetimeCarrier.lean#L245) · [Clock and range audit](../../spacetime/README.md#depth-from-a-settled-observer-history)

The earlier OPH open-cube model implements a real magnetic divergence constraint and a quantum field on a declared three-dimensional complex. Its cube, current provider and bounded photon-number carrier differ from the two tested charts. It gives a comparison construction. Transferring its result would require an explicit equivalence on the measured histories. The weak-field selection theorem separately fixes the form of a local magnetic Hessian from gauge invariance, face locality and rotations. It leaves the kinetic coefficients and time calibration as premises. [Archived open-cube field](https://github.com/FloatingPragma/observer-patch-holography/blob/3c4e1e23fc32dd241e8c2bfba75de123fe5c6984/model/native_wilson_maxwell/FIELD_PROOF.md) · [Weak-field selection](../../../../../code/maxwell_weak_field/PROOF.md)

These theorems leave a fixed-law route. An independently established reconstruction would have to tie the measured pulse events to physical ranges and clock phases while producing a second distinguishable transverse response on the same source. The theorem could then supply the limiting consequence even when a local instrument cannot resolve the asymptotic speed directly. Increasing the chart size with the current scalar face reader leaves the rank of a fixed-momentum direct tangent channel unchanged.

From RER, run `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_29.finite_pulse --verify`. Add `--material /path/to/material` to check the compact Level 202 chart against the archived material tables. From `Lean/`, run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_29/TangentMode.lean`.
