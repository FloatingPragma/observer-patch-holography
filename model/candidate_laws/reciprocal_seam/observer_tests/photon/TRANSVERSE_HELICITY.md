# Does the Level 202 electric lead carry two transverse helicities?

The original material booking and the 24-port guide on LDC footprint **4290827250** distinguish, respectively, joint weak-spin orientations and scalar phase. Neither establishes helicity in the reconstructed volume. The same candidate's guide has only **one independent complex channel at each signed lattice momentum**. Both circulating directions exist, but opposite directions do not give two helicities at the same direction. [Full receipt](transverse-helicity.json) · [Executable replay](transverse_helicity.py)

## What changes when the observers switch analyzer settings?

The source `1430275750`, original partner `1430275929` and booked receiving cell `1430275751` reproduced their archived joint bytes and receiving copy. We then crossed every allowed terminal word with all three registered weak axes at the source and at the original partner. The actual table has **2,826 word × axis pair × arm conditions**. Under the native fair-draw model, each sign stays at probability 1/2 at either endpoint for every condition. The booked receiving byte copies the two active bits, which are independent of the word and analyzer axes. Repeated independent native detector draws would give the same four copy-byte probabilities for every setting. [Original native booking and exact timing replay](NATIVE_FLIGHT_TIMING.md) · [Paired readout in the native kernel](../../coupled/coupled_run.cpp#L249)

There is genuine orientation sensitivity in the joined records. The (3\times3) joint weak-spin correlation matrix has rank three in all 314 word/arm pairs. Word 51 at the two axis-1 analyzers changes the signed joint correlation by 0.839405704 from idle on the raw arm. The (3\times3) matrices compare two weak-spin measurements. They do not assign three spatial directions to an arriving field. The word-and-axis sweep uses the authenticated response probabilities for this native instrument, not new clocked field arrivals. [Separate weak-axis prediction test](../../spacetime/weak-axis-prediction.json)

## Why opposite electric turns do not make opposite helicities

We replayed the registered guide with the released WebAssembly engine and checked all 15,552 complex amplitudes against an independent Fourier solution. The guide retains one amplitude for each possible port of one lower weak stock. The directed translation is one 24-cycle, whose eigenvalues are the 24 distinct roots of unity. Consequently each signed lattice momentum has multiplicity one. Two opposite (k) values can have the same energy without creating a second state at either (k). This is a finite obstruction on the one-stock homogeneous guide, not on other v3 preparations. [Original guide and vacuum control](CARRIER_SIDEBANDS.md)

At the unchanged quarter-turn carrier (k=\pi/2), reversing the source turn (+\pi/2\to-\pi/2) leaves the occupancy at every port and epoch unchanged. The real Ramsey reading is unchanged, while the imaginary Ramsey reading switches sign. The 216 matched port/epoch comparisons agree with the exact identity

\[
\psi_-(t)=e^{-2it}D\,\overline{\psi_+(t)},\qquad D_{jj}=(-1)^j.
\]

Here (D) conjugates the guide Hamiltonian (H=I-(T+T^\dagger)/2) to (2I-H) and restores the original quarter-mode after complex conjugation. The common phase cancels when each turn is compared with the same parked carrier. This scalar guide predicts a measurable phase-sign switch without supplying a second transverse degree of freedom. A phase sign on one detector, even at unchanged momentum, does not diagnose helicity.

## What observers would have to measure on a native pulse

Identify the propagation direction from independent observations of a carrier-free pulse before rotating its detector. In an oriented reconstruction frame, use two nonparallel calibrated transverse analyzers and a longitudinal analyzer that is known to respond to a longitudinal calibration input. Compare the two transverse readouts against the same phase reference on the same arrival. Opposite circular preparations should give opposite signs of (2\operatorname{Im}(E_1^*E_2)) at the **same** propagation direction. Linear analyzer power alone cannot tell the two signs apart. At a held-out rotation by angle (\theta) about the measured direction, the two circular projections should acquire opposite phases of magnitude (\theta), while the calibrated longitudinal channel stays null. Repeat after a blind analyzer swap and at a second aperture tied to the same tag.

The supplied three-component analyzer control distinguishes both circular signs and predicts the opposite phase shifts at a withheld 60° rotation. Its longitudinal channel gives zero for both hands and a unit response to a supplied longitudinal input. This checks the proposed discriminant and its controls, rather than adding a vector field to the Level 202 result. The finite theorem gives a two-dimensional orthogonal plane from nonzero spatial (k) and the declared transverse state space. The two rotation characters then follow on that **physical oriented plane**. Gauge forcing constrains the internal generator but does not supply these event, axis, and field identifications. The experiment must attach that implication to the tagged v3 field. Quantizing those measured modes remains a separate premise. [Finite transverse-rank theorem](../../../../../Lean/Screen/LightSignalAdequacySurface.lean#L367) · [Action-level gauge conditions](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1469)

From the RER root, set `MATERIAL` to the published Level 202 material directory, `TABLES` to the native response table and `LDC` to the collider checkout, then run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.transverse_helicity "$MATERIAL" "$TABLES" "$LDC/docs/LSS/engine/material-wave.wasm" --verify
```
