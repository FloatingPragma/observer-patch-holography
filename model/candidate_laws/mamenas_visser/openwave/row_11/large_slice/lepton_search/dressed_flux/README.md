# Can the X donor's ordinary records identify its electric dressing?

Three candidate seam fields have the same calibrated X load and give identical ordinary records through all 1,000 sweeps of the enrolled two-owner replay. One field has no transverse source current. The other two carry opposite oriented current impulses on a face through the donor. A separate phase-reference reader distinguishes those fields. The source tag and shared sign tape therefore leave the circulating electromagnetic current of this candidate coupling undetermined. [Receipt](receipt.json) · [Executable](__main__.py)

## Measure the load and replay the original readers

The source is row 6,396,870 port 8. Its active peer is row 6,396,871 port 10. The finite Coulomb clock reads one source unit above the clear reference. The source has fixed marked occupation. The experiment uses the same material preparations and independently addressed draws for all three candidate field arms. Its local seam records and two copies of the active shared bank match every captured byte at sweeps 1, 2 and 1,000. Both terminal readers match all 240 captured detector bits at sweeps 1, 2, 213, 245 and 1,000. The intervening events are reconstructed. The other four gateways perform identity material turns, so their external counterparties are outside this replay of the two owners' material and active records. [Source unit calibration](../electron_spin_charge.md) · [Archive capture and topology](../SHARED_SPECTATORS.md)

For each arm, the rebooking compares **488,000 sign bits** once per distinct active comparison and **48,000 terminal bits**. The complete bits agree across arms. The added candidate gauge coupling applies only a scalar phase to each marked endpoint's ordinary turn, with opposite signs for the two seam orientations. At any booking, multiplying the two input orbitals by unit phases preserves their squared overlap. Given the same sign history the local updates then differ by unit phases again, and the two terminal intensity readings agree. This induction establishes equality of the exact record laws for the specified coupling, including adaptive rebooking. The archived bit replay checks its attachment to this actual donor and its partner.

## Same Coulomb load, different loop currents

The field construction uses the donor's twelve-port cell. The executable verifies the isomorphism from native ports to the committed Lean incidence and verifies the face boundary identities on the mapped graph. Closed-cell Gauss requires a neutral load, so the preparation supplies a uniform compensating background of −1/12 per port. Every candidate starts at the same Coulomb electric field with zero spatial potential at the initial date. One arm sets the current to zero. The other arms add equal and opposite first-step impulses around ports 1→8→9→1. This choice has zero incidence boundary, preserving the static calibrated load under the finite continuity equation. The source solver gives three compatible Gauss and Ampère histories with the same initial data. The code verifies both equations through the replay window. The field step is 1/4 in model units and the two current amplitudes are supplied. The phase coupling uses their potential difference from the zero-current history. No value is fitted to the sign tape. [Finite sourced field and Gauss implication](../../../../../../../../Lean/Screen/SeamChargeContinuity.lean) · [Cycle ambiguity at fixed Gauss boundary](../../../../../../../../Lean/Screen/DiscreteGauss.lean)

An independent charge-sensitive route reference compares the phase around the enrolled face with a matched zero-phase arm. The port chart cancels around a closed path, so the finite U(1) theorem distinguishes the loop phases as different gauge classes. The oriented X and Y quadratures give the following plus probabilities on a unit-charge probe. Reverse winding follows the inverse-path convention, and the clear-blank control carries zero calibrated load. The coherent route and phase reference are added controls. The ordinary archive has only overlap signs and local intensities. [Finite path comparison](../../../../../../../../Lean/Screen/HolonomyInterference.lean) · [Gauge classification](../../../../../../../../Lean/Screen/SeamU1HolonomyClassification.lean)

| Prepared field or reference | Face phase | X plus | Y plus |
| --- | ---: | ---: | ---: |
| No transverse current | 0 | 1 | 0.5 |
| Positive impulse | +π/3 | 0.75 | 0.933013 |
| Negative impulse | −π/3 | 0.75 | 0.066987 |
| Positive impulse, reverse winding | −π/3 | 0.75 | 0.066987 |
| Clear reference | 0 | 1 | 0.5 |

Fresh simulated counts at both stations distinguish the signed Y response from 0.5 at a simultaneous 99% probability half-width of 0.007955. These loop currents have zero net regional charge flux. They demonstrate ambiguity of the candidate transverse field even after imposing the finite sourced field equations on the measured load. Native electron release still requires an independent source-coupled gauge reader and a nonzero transport measurement of that same calibrated charge.

Replay from the repository root.

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.dressed_flux
```
