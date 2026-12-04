# Recovering a released pair from electric and magnetic records

OpenWave asks whether the particle state persists in free evolution. The Reciprocal Seam preparation starts with a native double and vacancy. The birth leaves one negative weak stock, one neutral weak stock and a linking electric current. Either endpoint can carry the negative charge. Which endpoint carries it and whether the two assignments interfere are different observations. The tests below use the electric law of the Level 202 release. They distinguish formation records, outcomes on fresh sharp copies and phase measurements on a declared coherent extension. [Law](../../SPEC.md#electric-seams) · [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/4daf45964667ed6e8e0ebf7dd6001c7aa7581166/MODELS.md#simplest-test-per-criterion)

## Can an observer locate the object without a birth label?

The cohort contains every strict birth in the radius-24 camera centered on station 1557806886. On separate, individually charge-balanced preparations the field observer scans for the negative enclosed charge. In 24 copies per birth the electric readings identify both possible addresses at all 37 births. The detector receives no stock labels or birth addresses. The probability of missing either address anywhere in this cohort is at most $37/8388608$ for independent equiprobable arms. On a fresh coherent copy the boundary of the two addresses reads one negative unit with certainty. Recording that total retains interference between its two possible locations. Recording the two addresses separately erases it. A common circulation pulse excites a nearby face in both arms. [Preparation, pointer and null controls](persistence_source.py) · [Outcomes by birth](persistence-source.json)

Each observer forms a bit from its outward electric sum and forwards that classical pointer through the enrolled journal ports. Station 1557806886 receives 1,044 origins on its connected component. Ten owners lie outside it. The journal seals at version 33 after 32 forwarding rounds. These rounds collect the readings taken after one free field update. [Routed pointers and per-address counts](persistence-source.json)

The surrounding two rings obtained from the public archive change the answer for two sources. With all enrolled hexagons open, the endpoints and forming link suffice at eight births on the radius-24 chart and at six on the radius-26 chart. Every vertex of a six-cycle containing a birth edge is within two contacts of at least one endpoint. The extended acquisition includes every such cycle at all 37 births. At the six face-free seams the two initial fields differ only on that seam, and any sequence of the specified face updates preserves this difference. This local conclusion survives exterior continuation on the same enrollment. The field of either arm can evolve during the wait. The complete recovery costs for the radiating births below refer to the stated finite chart. [Published camera extractor](phase_aperture.mjs) · [Additional owners and paired contacts](persistence-halo.json)

The electric signal also has a quantitative lower bound. On the radius-24 chart, at every tick the two sharp alternatives differ by at least $1/\sqrt{2}$ charge units in the Euclidean norm of the readings on seams incident on the endpoints. Across the two Born arms the sum of those registers' variances is at least $1/8$ in squared units. At 29 births an observer on a seam touching neither endpoint can order the two alternatives by their mean on every window of at least ten reads, however late the window starts. The experiment compares identically prepared, heralded arms. The eight other births give zero contrast on disjoint seams on this chart. [Bounds, stationary modes and equal-charge control](persistence_proof.md)

## Which registers suffice at every free tick?

Write $C$ for the oriented boundary mapping faces to links and $G=C^T C$. In positive-charge units the initial electric difference $e_0$ between the weak alternatives follows the signed path from one terminal to the other. The magnetic difference starts at zero. With $h=1/3$, free evolution gives

$$
b_{t+1}=b_t-h C^T e_t,\qquad e_{t+1}=e_t+h C b_{t+1}.
$$

The all-time detector can be computed without choosing a time cutoff. Put $z=C^Te_0$. At tick $k+1$ the leading directions added to the magnetic and electric words are $G^kz$ and $CG^kz$ respectively. The coefficients are $-h(-h^2)^k$ and $(-h^2)^{k+1}$, with all other terms drawn from earlier powers or the initial word. Induction follows by substituting the two updates. If a coordinate first appears at power $k$, it therefore distinguishes the branches at tick $k+1$. The characteristic polynomial of $G$ expresses every power beyond the first $F$ in terms of its predecessors, where $F$ is the number of faces. Signed integer arithmetic retains exact cancellations between neighboring faces. [Construction and first-tick records](recovery_aperture.py) · [Both camera sizes and all catalogue routes](recovery-aperture.json)

The fixed instrument controls the two terminal signs, the links with any nonzero electric difference and the faces with any nonzero magnetic difference. At the chosen tick it compares the signs while translating those registers by the predicted differences. This follows the two alternatives into the same field word and preserves the Gauss constraint under the sign exchange. On the phase-free coherent lift, field evolution is a linear permutation of sharp words. Translating the incident field before that permutation has exactly the effect of translating the outgoing word by its evolved shift. Thus the comparison also works for a common mixed incident field or one entangled with an untouched reference, provided the reference contains no branch label. A different word-dependent phase requires a calibrated phase operation.

The set is minimal among detectors that control individual link and face registers at a single reading time and trace the rest, with one fixed set available for every tick. Withhold any member, use a common sharp incident field and wait until that register first distinguishes the alternatives. Its orthogonal unread records erase the relative sign from every remaining observable. This is a lower bound on register access in that apparatus class. A classical archive of the individual sharp readings cannot implement the joint phase effect.

On the larger camera the fixed instruments span **one to 493 links and zero to 115 faces**. In the largest distance result an instrument reaches 44 enrolled contacts from the nearer terminal. Some registers first distinguish the alternatives at tick 31. The corresponding maxima on the smaller chart are 442 links, 103 faces, 42 contacts and tick 30. Consequently, recovery of the encoded state on the finite chart does not establish a particle of chart-independent bounded radius.

## Can the six catalogue receivers recover the phase?

The three Level 202 settlements each nominate one upper-Z and one lower-Z delivery before the phase test. At each named contact the replay uses the recorded source orientation and a receiver compatible with its measured load and charge. The archive's sharp primary flux and terminal weak tag belong to separate copies. The phase experiment prepares a compensated copy, forms the native pair, books the full exchange and leaves it to evolve on its radius-12 field chart. The launch current and clock set the detector shift before detection. [Catalogue records and source checks](catalogue_phase.py) · [Joint detector and return](recovery_meter.py)

| Settlement | Catalogue tag | Booked links | Booked faces | Last first difference (ticks) |
| --- | --- | ---: | ---: | ---: |
| 2582 | Lower | 71 | 16 | 10 |
| 2582 | Upper | 148 | 36 | 7 |
| 3000 | Lower | 70 | 16 | 6 |
| 3000 | Upper | 114 | 25 | 7 |
| 7904 | Lower | 138 | 33 | 8 |
| 7904 | Upper | 17 | 3 | 3 |

At the listed ticks all six joint detectors give opposite-X probability one on the intact preparation, zero on phase reversal and one half on an unread copy of the charge location. Omitting one register whose first distinguishing tick is the listed one gives one half in each case. A separate intervention reverses the field updates on the selected faces, returns the booked stock and reads the original one-link detector. At all six original detectors the intact return gives probability one. Reversing the relative phase before the return gives zero. Copying the charge location into an unread register before the return gives one half. For the upper-Z delivery in settlement 7904, omitting one of the three inverse updates reduces the intact signal to one half. Only the waiting interval counts as free evolution. These are exact pointer probabilities on commissioned coherent copies. [Pointers, omissions and returns](recovery-meter.json)

## What survives a change of apparatus or service?

On the complete 320-owner sharp release, the experiment commissions 71 receiver challenges on fresh copies after settlement. It uses every enrolled port of a formed endpoint apart from the forming seam. In the archived primary schedule, 39 of those directed ports served after formation and 32 served before it. Comparing a full exchange against a sham gives 31 unambiguous charged arrivals, 25 dark in both arms, seven with indistinguishable charged residents and eight in which a neutral arrival displaces a charged resident. The counts agree at zero, one, four and sixteen field updates. Replacing the quiet return by complete-stock exchange preserves sharp loads and reduces the unambiguous arrivals to 19. [Receiver effects and challenges](persistence_apparatus.py) · [Complete outcomes](persistence-apparatus.json)

Three six-site controls share their incoming electric and magnetic fields, a vacant receiver and one free field update before booking. Three colour stocks supply the positive charge references. Each source reads one negative charge unit. For a vacant source, an external fixed charge supplies that reading, and the receiver reports load and charge $(0,0)$. A double held until booking gives $(2,-1)$ in load and charge units. An installed charged single reproduces the formed endpoint's $(1,-1)$ reading. The load and electric impulse distinguish the first two preparations. The third requires the strict birth record to establish its provenance. [Matched source cuts and receiver readings](persistence-apparatus.json)

The reciprocal law supports three separate statements here: the source produces a charge that an independent field apparatus can locate, six births protect a compact phase readout, and all six catalogue deliveries admit delayed phase recovery on the declared finite instrument. The experiment measures persistence of a configuration. An energy comparison with separated constituents would be needed for a binding claim. For full OpenWave credit, the particle nominated by the model and the decisive quiet service must have grounds independent of the persistence readout. A quiet device can copy which endpoint carries the charge, reproduce the simulated sharp charge and load records, and erase the phase even when every field register is accessible. The charged receiver cannot exclude that device. The design record specifies a coherent quiet return but also uses persistence in its design comparisons. These findings support a partial row assessment. [Addressed-reference choice test](address_reference/README.md) · [OpenWave's decision on the public pin](https://github.com/openwave-labs/openwave/pull/754)

Run the five offline checks from the repository root.

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_04
for experiment in persistence_source persistence_proof persistence_apparatus recovery_aperture recovery_meter; do
  python -B -O -W error -m "$row.$experiment" --verify
done
```

The independent test enumerates hexagons by matching paths at opposite corners and directly steps the native field on all 86 apertures. It checks every distinguishing register and its first tick through five ticks beyond the last predicted arrival. To verify the deposits against the public archive, pass the path to a Large Defect Collider checkout in place of the sibling path below.

```sh
python -B -m unittest "$row.test_recovery_aperture"
pkg=model/candidate_laws/reciprocal_seam/openwave/row_04
node "$pkg/phase_aperture.mjs" ../large-defect-collider --verify
node "$pkg/phase_aperture.mjs" ../large-defect-collider --verify --halo
node "$pkg/catalogue_phase.mjs" ../large-defect-collider --verify
```
