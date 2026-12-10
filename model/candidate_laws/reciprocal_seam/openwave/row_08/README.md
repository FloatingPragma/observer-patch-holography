# Row 8 · Can a pair of conjugate charge defects disappear into an outgoing field?

In observer 0’s first 13 local versions on Level 202, all 194 first load reports carried the origin’s initial reading. At 19 origins, repair changed the reading on the material cut. The version orders first arrivals for observer 0. [What does the first load report date?](../experiments/native_record_provenance/README.md)

Observer 10 sent its negatively charged stock to 13 and received it back. The two exchanges restored the stock and its longitudinal field. Waiting four field records deposited 0.24305–0.24932 work units, and waiting seven deposited 0.10297–0.10924. The field calorimeter agreed with both local work readings. [Where does the energy go when the charge returns?](../row_02/closed_field_work/README.md)

The material contact drops by 32 exchange units on both sharp outcomes. Reversing the incoming circulation on the rank-10 face changes the clearing-branch field budget by −2/3, 1/3 or 4/3 field units. At two larger, equally energetic inputs, observers who retain every branch measure mean field changes of −7/3 and +8/3. Any single store that balances both experiments from the same initial reading must span at least five field units. Closing the joint balance requires an independent reading of the work that supplies this difference. [Same-contact measurements and derivation](../experiments/charge_turn_collision/README.md#row-8--what-supplies-the-field-work-at-contact) · [Finite capacity proof](../experiments/charge_turn_collision/MeterBounds.lean)

**Two separated weak-stock defects can meet, clear both signed charge readings and produce a field pulse that a distant observer can weigh.** On the Level 202 preparation below, the joint probability per launch is **0.499985433**. On the clearing branch, seven readings at one remote seam recover **35/408** in the field's squared-charge energy unit. This establishes the primary event on the specified weak particle–hole reference. The full Reciprocal Seam row is **partial**. A common calibration between incident rest energy and emitted field energy, physical species identification and the positronium multiplicity measurement are separate comparisons. [OpenWave primary and follow-on](https://github.com/openwave-labs/openwave/blob/4daf45964667ed6e8e0ebf7dd6001c7aa7581166/MODELS.md#simplest-test-per-criterion)

## What meets at the source?

At the former double site the reference is an upper weak single. Adding a lower weak occupation there produces excess charge $-e$. At the former vacancy site the reference is a lower single. Removing it produces $+e$. Either switch alone has a signed local reading, an equal one-contact energy spectrum and a quiet ordinary contact against its partner's reference. Complementing the two weak occupation bits on each site and exchanging the two site labels interchanges the switches on the same local reference. The signed-column test includes both strict collar outcomes and coherent preparations. Bernhard's independently transported positive four-stock and negative single-stock preparations on vacuum supply a separate comparison. Their joint five loads cannot disappear into the complete matter vacuum under these operations. [Conjugation, guard and vacancy controls](NATIVE_CHANNEL.md) · [Conjugate transport on vacuum](../../particles/standard_model/CONJUGATE_RELEASE.md)

## Approach, contact and remote reception

The moving double starts at offset 1557806194 on an enrolled three-position lead. The other defect stays at 1557806150. The lead spectrum predicts a high mouth occupancy after 74 beat periods. At that chosen exposure the apparatus stops the lead and services the rank-49 source seam once. On a curl-free preparation, the approach writes only along tree edges and supplies no incident wave on the measured faces. The experiment retains all three outcomes at the appointment. [Lead spectrum, exposure and position-read control](INCOMING_COLLISION.md)

| Outcome per outer launch at exposure 53.95893373 | Probability | Receiver on the three active faces |
| --- | ---: | --- |
| Both signed tags clear in the strict contact | 0.499985433 | Wave energy $35/408$ |
| Both deviations persist despite a strict contact | 0.499985433 | Dark |
| The mobile double misses the contact | 0.000029135 | Dark |

The receiving owner reads its seam 1557806886–1557806887 without measuring the incoming path. Its first difference from the held preparation is $+1/729\,e$ at the third field tick. Six successive differences of the seven readings reconstruct the energy of any wave on this three-face aperture. With equally energetic opposite incoming circulations, the same restored matter outputs give zero or $35/102$ in the outgoing wave. Thus the discharge of the two source tags does not fix a universal radiated energy. The field meter, the separate material energy meter and the timed service have distinct calibrations. [Remote calorimeter, absolute field work and dark control](RADIATIVE_READOUT.md)

## What can a charge coincidence establish?

- Across the four complete archived spheres, 161 of 302 strict contacts restore the two reference charges. On the 901-owner Level 202 camera the count is 20 of 37. On matched field replays of those 20, 17 have a signal away from both source owners. Fourteen reach a receiver selected from the geometry at a resolution of $2^{-24}e$ within 64 field ticks. The experiment separates outgoing waves, electrostatic energy and stationary circulation on all 1,148 enrolled seams. [Five contact censuses and every camera receiver](CONTACT_SURVEY.md)
- On Bernhard's balanced eight-stock reference, loss of the original local readings can instead accompany transport of the two excitations. At exposure four, 72,031 of 81,531 open-guide launches cleared both original odd-pair markers. Exact total-spin and energy tests exclude complete return to the reference at every exposure. On another set of 82,234 launches at exposure sixteen, one specified station recorded both odd pairs 7,731 times. [Collision, retained failures and independent orbital control](BALANCED_COLLISION.md)
- A booked exchange of two opposite single stocks can reproduce the strict clearing branch's final matter and entire field history. The incoming load readings and the strict collar identify the ordinary source. The calibrated weak particle–hole operation also has a limited domain. An affine charge reflection of all seven local levels would need a missing charge eigenvalue. [Source and collar tests](NATIVE_CHANNEL.md) · [Matched booking control](test_contact_survey.py)

## Reproduction

Run the following from the OPH repository root. Tests include all five published receipts. The live acquisition takes the path to the Collider checkout and compares the public archive against the small deposited projection.

```sh
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_08
node model/candidate_laws/reciprocal_seam/openwave/row_08/acquire_contacts.mjs ../large-defect-collider --verify
```
