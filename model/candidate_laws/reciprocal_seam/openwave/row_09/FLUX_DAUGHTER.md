# A charge-zero daughter in the electric repair

**Observers can distinguish the production and delivery of an occupied neutral component from an empty receiver.** One ordinary strict comparison converts a charged double beside a vacancy into two singly occupied endpoints. The paired readings assign charge zero to one and −e to its partner. A closed, undriven continuation of this primary operation leaves the neutral upper component at its birth endpoint. A booked full exchange can deliver it to a third observer. The independently readable rest energy of this component remains open. [Official Row 9 test](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion) · [Native rule](../../SPEC.md#electric-seams)

## Fresh whole-sphere comparison

We generated the complete Level 2 electric preparation for 320 observers, seed 2026120113, sharp electric shot zero. The raw hashes agree with the independently stored local electric settlement on this geometry. The occupancy and primary guard history identify each source. The sharp electric cohort reads one charge assignment shared by the two endpoints. The 48-byte terminal Pauli read belongs to a separate preparation. We use its reservation addresses only. [Four raw arrays](flux-sphere.npz) · [Hashes and result](flux-daughter.json) · [Native producer](../../coupled/native.py)

| Reading across all strict formations | Count |
| --- | ---: |
| Charged double and vacant neighbour become two singly occupied endpoints | 20 |
| Neutral upper at the site of the former double | 12 |
| Neutral upper at the site of the former vacancy | 8 |
| Later ordinary enrolled comparisons at the neutral endpoint | 19 |
| Later ordinary comparisons with a nonzero charge change there | 0 |
| Neutral source with an accepted booking to a distinct, settled vacant third site | 1 |

At the named formation the double at **122** and vacancy at **125** each ended with occupancy one. The sharp charges were **0 and −e** respectively. Observer **123** was a distinct settled vacancy on an accepted booking from 122. The exchange and its inverse each left the settled source–receiver gateway flux unchanged. The material exchange rule carries the occupied upper component across this gateway and then restores it on the return. Zero electric transfer is consistent with both delivery of the neutral and a vacant sham. The incoming occupancy, repair receipt and material reader distinguish these alternatives. [All births and receiver control](flux_daughter.py)

## Named Level 202 route

We reauthenticated the five historical Level 202 raw objects against the December 1 receipt. The source, birth partner and third receiver have native key offsets **1569394661, 1569394682 and 1569394663**. Two earlier observers witnessed the pre-birth loads at ranks 10 and 7. The strict formation took place at rank 11. These bookings identify the layout. For a fresh electric comparison we supplied a **vacant** third receiver, while the earlier archive has a singly occupied third receiver. We executed both successive contacts with the updated LDC native kernel, once for every signed strict term including both collar coins. The table gives exact simulated probabilities. No current electric Level 202 archive reading is needed for this calculation. [Earlier witness receipt](witnessed-pairs.json) · [LDC implementation](https://github.com/muellerberndt/large-defect-collider/blob/1977ca777991fccff478d9e83a9aac6924d8cf29/src/electric.rs) · [Replay](flux_daughter.py)

| Source and onward comparison | Third receiver's final material reading | Receiver's outward flux change |
| --- | --- | --- |
| Strict source followed by ordinary repair | Vacancy with probability 1 | 0 |
| Strict source followed by booked exchange | Occupied neutral with probability ½, occupied charge −e with probability ½ | 0 or −e on the corresponding outcome |
| Source withheld followed by booked exchange | Original double of charge −e with probability 1 | −e |

In all 13 ordered two-port inputs containing an upper component, the ordinary rule returns the same labels with unit amplitude, independent of incoming flux. Contacts elsewhere leave this occupied endpoint untouched. Source-free circulation changes only the field. Induction over these operations therefore excludes an ordinary second hop of this specific sharp primary daughter on any board. This conclusion allows a light daughter produced directly at its receiving site, a collective excitation with a different signature, or an energy–momentum inference from complete decay records. The demonstrated birth is a local double–vacancy conversion. Identifying an independently prepared physical parent and observing a freely released light product requires additional records. [Finite support proof](NeutralRelease.lean)

## How strongly do the same records constrain the daughter's rest energy?

Let U count an upper component as one and a double as one. Let D count a lower component as one and a double as one. Ordinary strict and quiet repairs preserve both global counts branch by branch. Booked full exchanges move the counts between observers and preserve their global sums. Face evolution also preserves them. These identities hold on all 49 input columns in the research kernel and the independent LDC binary. They hold on an entire history by addition and composition. [Two implementations and exact counts](flux_daughter.py) · [Additive identity](NeutralRelease.lean)

An energy dictionary can therefore differ on this measured domain by a linear combination of U and D. To see the freedom even after fixing a parent scale, assign the contribution εU + (1 − ε)D. The vacuum contribution is zero and the double contributes one for every ε. The neutral daughter contributes ε and the charged daughter contributes 1 − ε. The choices 1/1000 and 1/2 give identical total contributions on the source and daughter paths, including after any of the tested swaps. They assign very different relative daughter energies. At matched elapsed times in this fixed-population sector, an associated common dynamical phase cancels from the comparison. Any common field energy term may be retained in both candidate dictionaries. The two numbers illustrate unidentifiability and have no interpretation as fitted masses. An independently measured rest-energy or recoil record could distinguish the assignments. An external charged weak turn also falls outside these two population conservation identities and would need its own work and phase accounting. The wider fixed-load ambiguity is derived separately. [Native energy-identifiability theorem](../row_02/native_mass_identifiability/README.md)

The earlier finite weak-decay construction provides a three-body parent/recoil transition with specified free masses, box momenta and couplings. Its neutral modes are declared massless in one member and assigned a small mass scale in another. Those kinetic, reference and mass hypotheses have yet to be discharged for this electric daughter. Measuring a rest-energy bound from independent decay kinematics on this same source would also establish lightness without a second direct weighing. [Earlier weak transition proof](https://github.com/FloatingPragma/observer-patch-holography/blob/3c4e1e23fc32dd241e8c2bfba75de123fe5c6984/model/openwave_weak_decay/PROOF.md) · [Massive neutral control](https://github.com/FloatingPragma/observer-patch-holography/blob/3c4e1e23fc32dd241e8c2bfba75de123fe5c6984/model/openwave_dirac_neutral_current/PROOF.md)

## Reproduce

This prepared-vacancy run was retired from the Collider after an audit of the original Level 202 receiver and service order. Its signed calculations are archived at the original revision. The current player follows the two recorded daughters on the actual shard. [Archived prepared run](https://github.com/muellerberndt/large-defect-collider/blob/88410fa/docs/LSS/row-09-experiment.js) · [Corrected shard experiment](SHARD_RECEIVER.md) · [Play the corrected Row 9 experiment](https://ldc.floatingpragma.ai/?experiment=row-9)

Build the LDC native CLI with `cargo build --release` in its checkout. From RER run the commands below. The default reads the deposited full Level 2 arrays. On a checkout with the electric-settlement producer that accepts `electric_shot`, add `--regenerate` to reacquire them. Use `--level202 /path/to/historical/material` to reauthenticate the earlier witness, including reciprocal routes and core membership.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_09.flux_daughter --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_09/NeutralRelease.lean)
```
