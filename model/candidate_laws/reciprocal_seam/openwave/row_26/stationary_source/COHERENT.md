# Can matter read a stationary source through its phase?

On a complete Level 2 preparation, a closed tour stores **40.5 units** in the seams and restores the material. The stationary source on both Level 202 cuts stores **37.8805892858 units** in a matched signed preparation. The receivers can detect a deliberately changed phase of their material probe. They give the same phase-dependent results for either sign of the stationary source and for the reference with no added source. This is an exact limit of the native flux-shift operations and the tested accessible records.

## What the observers compare

Take the enrolled Level 2 aperture and the aperture certified on both Level 202 cuts of `20261203-electric-seams-v1`. Use the stationary divergence-free, curl-free flux difference (d) in the [source receipt](receipt.json). Keep the material, geometry of the enrolled seams, input commands, and initial magnetic records matched. Compare incoming seam records (E-d,E,E+d). The two signed preparations isolate the quadratic work without an unknown reference cross term. In Level 2 the closed tour writes those shifts from the same material start. Level 202 uses a supplied field preparation and makes no claim of a corresponding autonomous or sharp tour.

| Comparison | Level 2 seam | Level 202 seam |
| --- | --- | --- |
| Coherent birth outside the source support | `281–283` | `1597170321–1597170332` |
| Coherent birth on a source seam | `56–68` | `1597170305–1597170316` |

Both endpoints of each birth compare a double and a vacancy, with three ordinary compensating donors. The replay verifies Gauss balance, uses the four signed amplitudes from the Collider's registered repair, exchanges the second stock with an enrolled neighbour, and advances the registered face update five times. It retains all material, all exterior seam and magnetic readouts and their mutual interference. The coin/collar labels and the seam values on the support of (d) are unread. This computation is a finite prediction for the retained probes. It is not an additional native clock or a measured proper delay.

There are **56 exact matrix comparisons** against the zero-added-source reference, 14 at each of the four sites. The exterior-seam comparisons retain nonzero off-diagonal entries. Reversing the phase of just one output leaves every sharp probability unchanged and changes the coherent readout there. On the source seam the differing charge transfers leave distinct unread flux labels. On both apertures, withholding the birth changes the retained readout. The source switch itself leaves every retained entry unchanged. [Replay](coherent.mjs) · [Exact receipt and manifest digests](coherent.json)

## Why another phase-sensitive probe of this class cannot distinguish the arms

Each admitted matter-write term (j) records a material result and adds a definite charge transfer (q_j) to the seam. Its amplitude depends on the material input and operation. It does not depend on the incoming sharp seam value, so the two orders of applying the source shift and the write give the same output (E+q_j+d). The field kick also preserves this paired difference whenever the booked curl annihilates (d). This holds for the common steps and face choices whose curl vanishes on the difference, including the full incident face set checked in both cuts. Cutting a face out of that set also preserves the condition. An operator with coefficients that explicitly depend on a source-seam reading is outside this class.

After any finite admissible sequence, pair the corresponding amplitude paths on the two preparations. They have the same retained labels and amplitudes. Their unread seam labels are translated by the same (d). Two paths interfere in the retained comparison exactly when their unread records agree. A common translation preserves that equality, so every retained matrix entry agrees, including its off-diagonal phase. Any probe acting only on the retained records has the same conditional outcome weights, even if later probe choices depend on the entire earlier record. A direct source-seam read or a physical evolution that fails to commute with the shift can distinguish the preparations and is not covered by this implication. [Lean checks of the column, interference and feedback implications](CoherentExterior.lean) · [Lean field-kick identity](StationarySource.lean)

## What follows for the gravity rows

**OW-26 and OW-27.** A positive, complete gravitating mass in the same calibrated static weak-field exterior predicts a nonzero difference between two proper clock averages and a matching change in a free release. If those observers' readings were functions solely of the operations proved invariant here, their predicted records would instead coincide exactly. Therefore the interpretation needs either a non-invariant native comparison or a proof that the extra storage in this preparation is excluded from the complete active source. Improved sensitivity in the invariant apparatus cannot decide between those alternatives. The experiment neither calibrates a proper radius nor rules out a separate gravity mechanism on the model. [Static clock implication](StationarySource.lean) · [Same-source Einstein premises](../NEWTON_GEM_AUDIT.md)

**OW-19.** This source test controls ordinary stored electric energy. It does not change the birth-agreement ensemble. In the separate equal-marginal experiment, changing just the agreement gives no positive material-energy contrast at either scale. The measured material increment in the sign-reweighted ensemble cannot be used as a positive active mass of the controlled agreement-only change. The particle-free interpretation requires its own independently normalized overlap contribution and its late observer predictions. [Matched agreement and work controls](../guard_reconstruction/JOINT_EXTERIOR.md) · [Dark-sector theorem](../../row_19/GRAVITY_CHAIN.md)

**OW-28.** The three source preparations give a signed local code on the Level 2 loop if a reader can see the period. Under the proved exterior readout class they have one equivalence class, so those preparations contribute zero distinguishable information to these exterior readers. This illustrates why a sum of available writes cannot substitute for the recoverable capacity of a particular observer's horizon. It makes no capacity claim for the complete horizon. On both Level 202 cuts the separate isolated-owner proof excludes the whole-sheet census based on sharp journal reach. A collective horizon identification requires the actual recoverable code on the same observer interface. [Isolated owner on both cuts](../../row_28/simpler_route/isolated_owner/README.md) · [Capacity criterion](../../row_28/simpler_route/CRITERION.md)

## Replay

From the research checkout, with the registered release mounted and the Collider checkout alongside it:

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.stationary_source
python3 -B -m "$p.replay" --verify
node model/candidate_laws/reciprocal_seam/openwave/row_26/stationary_source/coherent.mjs --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/stationary_source/CoherentExterior.lean)
```
