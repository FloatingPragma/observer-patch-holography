# One observer measures a particle's mass

The observer catches one tagged particle, records the recoil when it brakes the catcher, and measures the energy retained in the catcher and the brake's energy store. Those records reconstruct a mass of **1.29996** with interval **[1.29869, 1.30122]** on the commissioned relativistic bench. This is a worked measurement event with supplied calibration, not a measured v3 particle mass. [Observer records and reconstruction](mass-capture-event.json) · [Executable](mass_capture_event.py)

## The observer's journal

| Local commit | New record | First capture |
|---|---|---|
| 0 | Confirm the catcher is empty and at rest, and read its reference energy | Empty line about 4 |
| 1 | Register the one tagged capture with the collection channels closed | One hit with the booked tag |
| 2 | Stop the catcher and independently read the impulse transferred to the brake | +0.95006, interval [0.94833, 0.95179] |
| 3 | Read the loaded catcher after braking and compare the brake's energy store with its idle reference | Internal rise 1.52910 and braking energy 0.08102 |

The capture is closed in this control. The only incoming particle is the tagged one. Any captured binding or excitation energy remains in the catcher. The brake leaves the loaded internal line intact, and its energy meter covers the rest of the apparatus during stopping, including the impulse reference. Escaping energy and momentum would invalidate this reconstruction unless also measured. The recoil pointer is calibrated with independent signed impulses. The spectral comparisons use phase against an idle arm with booked exposures, not recoil-derived energies.

The journal commits order the experience. They are not used as a duration or as the phase-exposure denominator. The proper clock, recoil standard, and conservation during this closed capture are supplied premises of the benchmark. The counts are repeated simulated meter readings on the declared capture preparation, not exact continuous values from one binary click.

## What the clock and recoil records imply

Let $A$ and $B$ be the rest energies the catcher registers before and after, $W$ the gain logged by the brake, and $p$ the transferred momentum. In the observer's inertial bench frame, the incident energy is $E=(B-A)+W$. Its momentum is $p$ since the catcher started at rest and the brake receives all its momentum. With $c=\hbar=1$, the mass readout is
\[
m=\sqrt{E^2-p^2}.
\]
The energy calculation does not use the momentum reading. As a separate consistency test the recorded $W$ must overlap the prediction $\sqrt{B^2+p^2}-B$ for stopping the loaded catcher. The finite kinematic theorem supplies the shell identity under the calibrated timelike-history premises. [Finite mass-shell identity](../../../../../Lean/Geometry/MassShellKinematics.lean)

In the held second capture, reversing and changing the momentum gives a different energy, **2.02299**, within the first mass estimate's predicted interval **[2.02058, 2.02552]**. This repeat does not refit the first capture. The reconstructed second mass interval also contains 1.3. The program refuses to assign mass when the recoil is missing, when a channel is unaccounted for, or when the receipts refer to distinct tags. Reordering the copies and delivering a duplicate leave the inference unchanged. The original event order remains in the records.

The closest Level 13 guide event supplies an energy comparison and guide stopping impulse, but not a closed calorimetric capture with physical recoil on a calibrated inertial chart. Its mass field remains unresolved. The two records cannot be substituted into this benchmark's reconstruction without the missing physical identification. [Guide recoil and held-out rejection](IMPULSE_SHELL_BENCH.md)

Replay from RER:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.mass_capture_event --verify
~~~
