# OPH OpenWave submission workspace

[Combined local filing materials for Rows 4, 9 and 30](ROWS_04_09_30.md)

**Row 4 is closest to filing. Rows 6 and 7 are the next electron-related preparations.** Row 2 tests the missing mass assignment. For row 8 there is already a separate annihilation experiment worth retaining. This workspace contains local preparations for all four requested rows and the four electron-related comparisons. The other row folders point to their strongest relevant research and the observation each row requires.

For the **28 November 2026** review, OpenWave main is `c9b5707ac03285eb4c885115245ac2cd5e90273d`, RER public main is `d1108910a827557d95858d0decd79e579af49b34`, and the adopted M10.4 candidate is Interval Echo at `09f062f77f7f540f2783f128ae6314c5d8b818ea`. The published mark for row 4 is Partial. The other 30 M10 rows are untested. There is no open M10 pull request at this check. [Official criteria and M10 cells](https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/MODELS.md#L426-L468) · [Adopted specification](https://github.com/openwave-labs/openwave/blob/c9b5707ac03285eb4c885115245ac2cd5e90273d/openwave/xperiments/m10_oph/research/m10_theory_canonical.md) · [Submission guidelines](../reverse-engineering-reality/docs/OPENWAVE_SUBMISSION_GUIDELINES.md)

## Requested rows

| Row | What survived replay | What still decides full-credit filing |
| --- | --- | --- |
| [4 · Stability](row_04/README.md) | All 32 spectroscopy preparations have a signed free-return floor above 0.9999994989. Late checks extend through 65,536 exposures, with a live reference control. | The complete donor menu and prior selection history answer the eleven-write objection on the proposed source. The official mark is Partial. [Audit](row_04/REVIEW.md) |
| [9 · Light neutral decay products](row_09/README.md) | All four clock labels together resolve a charge-balanced single-light excess in every one of the 16 exposed length, mouth, stock and time comparisons. A separate reservoir meter registers the light mode before the parent read on both guides. [Same-event reservoir read](row_09/reservoir_read/README.md) | The source is a prepared, powered guide. A weak-species assignment or free flight outside that material requires additional physical evidence. [Full clock](row_09/full_band/README.md) · [Receiver calibration](row_09/local_research/README.md) |
| [19 · Dark matter candidate](row_19/PARTICLE_ROUTE.md) | On prepared polar material, observers resolve a stable, mobile neutral material mode and positive rest cost and recoil. The gravity route separately measures source correlations and tests their proposed astronomical consequences. | For the literal particle route, attach the charge test and massive mode to the nominated source. For the particle-free route, establish that the native measured source entails extra attraction at ordinary coupling and predicts the astronomical source distribution. [Gravity evidence](row_19/README.md) |
| [30 · Matter-wave dispersion](row_30/README.md) | On 320- and 768-dimer prisms, twelve long waves meet the finite bound and reject the parabolic tangent. The reduced contact continues to move and misses ten native forecasts. | The mathematical limit follows on the specified coherently guarded family with one converging gap. A bounded alternating gap gives two limiting rest frequencies. [Measurements and finite corrections](row_30/local_research/README.md) |

## What the electron experiment adds

On the eight-site interacting contact material, one receiver reads an extra or missing unit at site 4 and a spin at a neighboring site in the same run. For either sign the joint admission is about 0.099872% per original start. The spin’s Bell overlap with the sender’s reference is approximately 0.73492, above the separability threshold of 0.5. The parked and energy-resolved controls fall below that threshold. This establishes a freely transported charged spin record on a finite interacting OPH source. The charge can occupy one seat while a neighbor carries the spin. Both a spatially extended excitation and a constituent with associated material are consistent with these records. On this source the electric calibration, independently checked mass and weak/family identification of the same excitation are still open. The public M10 pin uses another material. [Finite theorem and complete rates](../reverse-engineering-reality/model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/interacting_chain/README.md) · [Independent reconstruction and local counts](../reverse-engineering-reality/model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/interacting_chain/independent/README.md)

| Preparation priority | What can be submitted to *local review* now | Deciding observation for an OpenWave filing |
| --- | --- | --- |
| [6 · Field angular momentum](row_06/README.md) | A reference spin and signed charge arrive together on the interacting chain. The four-site local comparison also exceeds the CHSH bound. | Measure field-carried angular momentum of one half on the identified carrier or discharge that premise with an applicable finite theorem. |
| [7 · Full turn or exchange](row_07/README.md) | A matched six-hop Wilson interferometer gives opposite bright/dark results for fermionic and unsigned equal-spin exchange. | Recover the sign for the actual moving cores on one nominated source where it can emerge. The archived Wilson source supplies fermionic anticommutation. |
| [2 · Rest energy](row_02/README.md) | Independent momentum and formation readings for both material signs at two sizes. | After the allowed 511 keV anchor, predict and verify a second physical quantity on a dynamically selected localized excitation. The measured threshold shifts by 5.286% between the two rings. |
| [8 · Annihilation](row_08/README.md) | Opposite material defects disappear and two material wings can register energy in a separate Interval Echo experiment. | Enroll identified particle and antiparticle together and identify their outgoing radiation. Positronium photon multiplicities are a follow-on. |

Measuring a material unit does not yet settle [1 · topological electric charge](row_01/CRITERION.md). The orbital precession seen in [5 · magnetic moment](row_05/CRITERION.md) still needs its independently calibrated static dipole and Larmor measurement on the same resting spin carrier. An identified electron would also help tag the final state in [24 · muon decay](row_24/CRITERION.md) and [25 · beta decay](row_25/CRITERION.md). Each row requires its own parent and daughter records.

## Reproduce the requested packets

Run from the `oph-meta` workspace root. The row notes distinguish reductions of existing records, independent physical recomputations, and model-sampled counts. They also list each longer replay. The local source-linked packets use the adjacent research checkout with its archived Git objects.

~~~sh
reverse-engineering-reality/.venv/bin/python -B -W error openwave/row_04/replay.py --public-source --check-platform
python3 -B -W error openwave/row_09/replay.py --compare-source reverse-engineering-reality
python3 -B -W error openwave/row_19/replay.py
reverse-engineering-reality/.venv/bin/python -B -W error openwave/row_19/particle_replay.py
python3 -I -B openwave/row_30/replay.py
~~~

The cross-review reproduced the [row 4 staged platform control](row_04/REVIEW.md) and both [row 30 raw-array manifests](row_30/RECEIPT.json). Row 9’s offline replay checks every bound source copy and verifies the signed guard-opening and single-mode controls. Row 19's fast replay verified the sphere calibration and 2,176 galaxy-scenario certificates on 136 galaxies. Its [separate neutral-particle replay](row_19/particle_replay.py) counts all occupancy words on the five available polar rings with the [original meter records](row_19/data/polar_records.json) and [complete flight counts](row_19/data/polar_word_counts.npz). The electron packets include source bindings and offline checks for [mass](row_02/PROVENANCE.md), [spin](row_06/PROVENANCE.md), [exchange](row_07/PROVENANCE.md) and [annihilation](row_08/PROVENANCE.md). All eight preparations remain on HOLD for a full-credit filing.

## Other row folders

| Rows | Local evidence and open tests |
| --- | --- |
| 1–8 | [1 · Charge quantization](row_01/CRITERION.md) · [2 · Rest energy](row_02/README.md) · [3 · Electron clock](row_03/CRITERION.md) · [4 · Stability](row_04/README.md) · [5 · Magnetic moment](row_05/CRITERION.md) · [6 · Angular momentum](row_06/README.md) · [7 · Statistics](row_07/README.md) · [8 · Annihilation](row_08/README.md) |
| 9–16 | [9 · Neutrinos](row_09/README.md) · [10 · Neutrino oscillations](row_10/CRITERION.md) · [11 · Charged leptons](row_11/CRITERION.md) · [12 · Quarks](row_12/CRITERION.md) · [13 · Baryons](row_13/CRITERION.md) · [14 · Baryon profiles](row_14/CRITERION.md) · [15 · Baryon masses](row_15/CRITERION.md) · [16 · Deuteron](row_16/CRITERION.md) |
| 17–24 | [17 · Nuclei](row_17/CRITERION.md) · [18 · Mesons](row_18/CRITERION.md) · [19 · Dark matter](row_19/PARTICLE_ROUTE.md) · [20 · Coulomb force](row_20/CRITERION.md) · [21 · Lorentz covariance](row_21/CRITERION.md) · [22 · Confinement](row_22/CRITERION.md) · [23 · Running coupling](row_23/CRITERION.md) · [24 · Muon decay](row_24/CRITERION.md) |
| 25–31 | [25 · Beta decay](row_25/CRITERION.md) · [26 · Newton limit](row_26/README.md) · [27 · Local metric](row_27/README.md) · [28 · Cosmic acceleration](row_28/README.md) · [29 · Maxwell waves](row_29/CRITERION.md) · [30 · Matter waves](row_30/README.md) · [31 · Atomic orbitals](row_31/CRITERION.md) |
