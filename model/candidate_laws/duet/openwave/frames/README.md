# What direction does a moving sign carry?

**Home 0 can calibrate the polarization of a traveller and predict
what another home reads at cancellation.** On 48 new releases
the total squared error for the sign from 0 is 9.13 using the
ordered local turns. Adding parallel transport along geodesics
of the fitted round chart raises the error to 17.93.

This tests an interpretation of polarization as a spatial direction.
A charge carrying an internal orientation fits the records. The free
detector test, the local angle measurement and the conditional
geometry argument have different scopes.

| Comparison | What the observers learn |
|---|---|
| [Three axes](AXES.md) | A signed excitation can turn without moving. Inserting one such hold before each move around a closed loop restores all polarizations. |
| [Relative sign](RELATIVE.md) | The detector distinguishes superpositions with identical launch intensities. A lower reference also reveals the order of the clock operations on the loop. |
| [Free pairs](FREE.md) | Use four tables from one home to predict the detector tag on both signs. The movement settings and their order matter. |
| [A shared frame](CHART.md) | The three local axes fit the rim of a round ball with $K=3/4$ in unit rim coordinates. It predicts a different transverse response on a single step and a rotation on the loop. |
| [Six ranges](STAR.md) | A separate clock uses the phases of two signs. Its readings are consistent with counts along selected routes. Assigning them to shortest distances fails even without choosing curvature. |

## What this supplies for the particle tests

* **OW-04.** The [earlier persistence result](../row_04/README.md)
  concerns a travelling sign and its readable sector. This test
  predicts which response it carries *within* the sector until
  meeting its opposite. It uses the recorded route. Neither a
  path-independent orientation nor survival after cancellation is
  assumed.
* **OW-05 and OW-06.** Three directions in a polarization experiment
  do not supply spatial angular momentum. The
  [Pauli square](../../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean#L140)
  needs the commutators of three momentum components and an
  independently identified magnetic field. No such calibration,
  magnetostatic moment, Larmor response or electron identification
  follows from these angles.
* **OW-07.** The [statistics proposition](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1055)
  separates a spin factor, the remaining rotation phases and the
  occupation assumptions. The [exterior algebra result](../../../../../Lean/Screen/ExteriorComponentBridge.lean#L13)
  states what is conditional on that module. The new data cannot
  distinguish a sign common to the whole history. The
  [reference on the loop](RELATIVE.md), [axial test](../ROTATION.md)
  and [word obstruction](../TURN_WORDS.md) still apply to their
  specified internal turns.
* **OW-03, 20, 21, 27 and 30.** The extra clock mark is measurable
  without movement. A physical length would require a separate
  calibration of what travels and of the time spent at the contacts.
  These records leave open an independent radius for electric work,
  proper time, boosted comparisons, light propagation and the
  frequency versus wavelength of a freely evolving massive mode.

The [finite proof](Frame.lean) concerns directions with stated
geometric identifications. Its conclusions do not exclude curvature
or other effective geometries of Duet. The initial hands, detector
conventions and L0 contact dictionary are supplied. All readings are
Duet calculations or simulations.

## Reproduce

From the repository root with Duet dependencies, run the tests
and optionally regenerate both free samples for comparison.

~~~sh
python -B -m pytest -q model/candidate_laws/duet -k test_frame_
python -B -m model.candidate_laws.duet.openwave.frames.launch
~~~

From the Lean directory with the imported modules built, run

~~~sh
lake env lean ../model/candidate_laws/duet/openwave/frames/Frame.lean
~~~
