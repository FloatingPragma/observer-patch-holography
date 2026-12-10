# Two observers can recover three hidden colour pairs

Observers **48006002 and 48006004** can identify which of their six colour ports form three pairs, given fresh independent copies of the *same* unknown tagged preparation. Each observer reads three local colours. Together they can give an unambiguous answer on **99.318% of eleven-copy batches**. On the other batches the records leave several possibilities. The one-copy optimum of 1/3 concerns a forced guess from a single copy. Here the two observers can abstain, and can compare additional copies. None of the first three copies alone or together can give a unique answer with this reader. [Design](DESIGN.md) · [Terminal records and exact probabilities](grouping.json) · [One-copy theorem](../PAIRING.md)

## Which ports do the observers compare?

Use the charged or neutral preparation on the same complete three-cell chamber as the binding experiment. Choose any of the fifteen ways to group its six colour ports into three pairs. Prepare the colour determinant of those three antisymmetric pairs. Hide the grouping and hold it fixed across repeated preparations. The weak stocks and the booking schedule are identical across all fifteen choices within an arm. At the **22nd booked exchange** both transfer schedules first put three colour stocks on either side of the receiver gateway. The count orders the bookings on the controller's record. This is a static comparison.

| Preparation | Ports on 48006002 | Ports on 48006004 |
| --- | --- | --- |
| Charged | 1, 5, 9 | 0, 7, 10 |
| Neutral | 5, 7, 10 | 2, 10, 11 |

The run release is `20261203-electric-seams-v1`. The SHA-256 of the Level 202 radius-7,904 manifest, checked on the mounted archive and in RER, is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the chamber and the enrolled gateway. The hidden-pair preparations, stopping rule, booked schedules and local measurements are commissioned on those inputs. Replaying all 729 colour basis columns through the registered exchange gives the same electric history in each arm, and carries each label to its recorded port with unit amplitude. Thus the unread electric records permit the same colour comparisons at the split. [Source and transfer](../TRANSFER.md) · [Replay](grouping.py)

## Why eleven copies suffice

For this source, any allowed six-click word has two occurrences of each colour. Within each of the three true pairs the two readings always differ. Conversely, a balanced word in which each candidate pair has different readings belongs to the support of that candidate's singlet. Each of the 48 allowed words has probability 1/48. After each trial the observers discard candidates incompatible with their six clicks. Across the entire batch, they use only the ordered local outcomes and the public detector addresses. A permutation of the three common colour labels leaves the result unchanged.

A single word supplies one of eight equally likely equality patterns under any given source. Counting the intersections of their compatible matchings gives the following exact probabilities for a unique answer. The true grouping survives every trial. A second calculation counts subsets of observed equality patterns by inclusion-exclusion and reproduces the whole curve. [Independent calculation](check_grouping.py)

| Independent copies | Uniquely identified |
| --- | --- |
| 1–3 | 0 |
| 4 | 21/64 |
| 8 | 248031/262144 |
| 10 | 16548735/16777216 |
| 11 | 133302015/134217728 |

All 30 seeded eleven-copy batches, one per hidden grouping on each route, identified the original matching. These are simulated colour measurements on the commissioned source. If the source draws a fresh grouping on each copy, putting eleven observations together instead gives **98.515%** probability of no common answer and **1.479%** probability of one spurious answer. These probabilities use independent, equally likely groupings on every trial. The fixed-source guarantee requires a repeatable preparation.

**Coherence control.** A classical mixture of the same 48 words produces the same grouping record in the original basis. On reserved copies the two observers use the same Fourier colour basis and compare the six clicks to the inferred matching. For the coherent singlet the acceptance is exactly 1, since a common colour rotation contributes only an overall phase. Complete dephasing in the original basis gives 729 equiprobable words, of which only 48 pass. Its acceptance is **16/243**. The independent calculation checks all 729 coherent probabilities using integer arithmetic. The prior port calibration reports a maximum one-stock operator error of 0.000007704. For the six local rotations this changes either event probability by at most 12 times that error (below 0.000093) under the calibrated common chart. The held-basis probabilities are computed predictions. The archived contacts contain no six-click shots in that basis. [Port calibration](../../row_12/transported-colour-control.json)

**Row 13 remains Partial.** This identifies three repeatable colour pairs without a source diary and tests their coherence against full dephasing. The preparation still selects the singlet and repeats the same pairing. Identifying proton and neutron light flavours, and finding a law-selected grouping with colour-specific binding, remain open. Identical local click populations after three ports have crossed a gateway do not establish a long-range force. The separation-dependent work comparison must distinguish an interaction from a correlation carried by the preparation. [Criterion and remaining premises](../../solutions/row_13.md) · [Breakup-meter control](../COLOUR_SECTOR.md)

## What the same two observers can weigh

At the gateway split, the grouping identified from the six clicks predicts the mean on a separate contact-energy instrument. On each of the 92 seams that instrument reads the load contrast and the odd whole-stock exchange. All fifteen hidden groupings have the same stocks and electric charges. A contact between two colour stocks has odd probability 1 when it joins a true pair and 1/2 when it joins two different pairs. The remaining probabilities follow from the occupations. Thus a matching with one additional true pair at contact gains exactly half an exchange unit. Direct application of the electric swap to every signed colour word gives the same held means. [Energy comparison and controls](energy.json) · [Calculation](energy.py)

| Preparation at exchange 22 | Mean contact energy and number of groupings |
| --- | --- |
| Charged | 174 units for six groupings, 175 for nine |
| Neutral | 183 units for six groupings, 183½ for six, 184 for three |

A second comparison isolates the extra lower weak stock in the neutral preparation. Keep the six colours and the first weak stock at the home. Compare a second weak stock at home port 4 with the same stock at the empty port 0 of observer 48006007. Both preparations have exactly six colour and two weak stocks. Per-stock energy offsets therefore cancel. The isolated stock adds 42½ exchange units over the charged group. At home port 4 its two vacant neighbours add 17 units, its two colour neighbours save 16, and its identical weak neighbour saves 8½. Thus attaching it there changes the charged group's mean by −7½. The **separated preparation costs 50 exchange units more than the attached preparation**, for all fifteen hidden groupings. On the filed grouping the two means are 143½ and 93½. [Offset cancellation theorem](../../row_02/native_mass_identifiability/NativeMassIdentifiability.lean) · [Charge-tag preparations](../TAGGED_COMPOSITES.md)

This is an internal energy difference of identified preparations in the commissioned contact generator at its declared coupling. Comparing the bare charged and neutral means instead changes the weak inventory by one and exposes a free weak energy offset. Interpreting either mean as a rest mass needs a proper-time phase or independently calibrated momentum and energy increments for the same released composite. In the existing collision a weak singlet and separate colour probe give bound-channel recoil, but its held energy lines miss the mass shell even with both the conversion and the rest energy free. A measured electron mass, a nucleon mass ordering and a long-range colour force remain open. [Physical mass theorem](../../../../../../Lean/Geometry/MassShellKinematics.lean) · [Bound-pair recoil control](../../../particles/standard_model/BOUND_PAIR_COLLISION.md)

## Reproduce

Run from the RER root with its Python dependencies installed.

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_13.grouping_records
python -m "$p.grouping" --verify
python -m "$p.check_grouping"
python -m "$p.exterior" --verify
python -m "$p.energy" --verify
python -m "$p.symmetry" --verify
```

The separate [two- and three-owner comparison](EXTERIOR.md) tests which exterior components the charge theorem can use, and how their joint records respond to a seam phase.
