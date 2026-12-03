# Which formation work survives a held appointment?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../coupled/ELECTRIC_READERS.md)

An observer who knows that a strict appointment paid exactly one enrolled-bond half-gap can predict what withholding it does to both sharp-load work meters. The site meter loses one gap, the bond meter loses one half-gap, and exactly two homes change their final stock. This held on all 33,480 such Level 13 births and all 443,614 Level 202 births. The same prediction failed on 126,881 of the 133,384 Level 202 births with larger measured bond prices. The initial price and the two alternative energy assignments belong to the work apparatus. The primary material records give the changes of stock and the booked appointments. [Work apparatus](../../../thermal_probes/work/README.md) · [Collider campaign](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/COLLIDER_RUN_LOG.md)

## Why one half-gap fixes the answer

Each mutually enrolled gateway receives one appointment in the frozen primary schedule. An opposite pair of extreme loads, 0 and 2, becomes (1, 1). A single stays single. The bond meter counts one half-gap per enrolled edge with opposite extremes. At a strict repair both participants become singles, so its original bond payout counts every such edge incident on either participant at the repair cut, including their common edge. The site payout counts one gap per strict repair.

A price of one half-gap means that only the common edge was eligible at that cut. Hold its appointment. Its two extremes then remain available. No other neighbor can become a complementary extreme later because each stock either stays fixed or becomes single. The common edge has spent its only booking. All other strict decisions agree, and the final difference in complementary bonds is the one held edge. The [source index](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/archive_index.py) records zero added repairs and one removed repair in every qualifying single hold.

The argument also applies to any subset of these births on one closed schedule. Their endpoints are disjoint because each native stock can repair only once. If an enrolled edge joining two held births connected opposite extremes, it would have contributed to the earlier birth's original price. Both endpoints of the later strict birth had their extreme values at the earlier cut. Thus holding $k$ qualifying appointments removes exactly those $k$ repairs, leaving $2k$ different settled homes and one extra final complementary bond per birth. The net work changes are $-k$ site gaps and $-k$ bond half-gaps. Rebooking a held edge allows its repair to occur later and can erase both differences.

At 391 archived Level 13 meetings and 5,440 Level 202 meetings, both participating strict births satisfy the one-half-gap premise. Joining both birth addresses and formation ranks to the later meeting gives equal restored loads at both meeting ends in every case. The Level 202 set includes 2,686 meetings between different complete footprints. This is a joint check of the no-extra-repair premise at a booked gateway. The two-copy work conclusion follows from the sharp service rule. The released encounter summary groups four-arm work by footprint relation and joint contact outcome without a separate work total for this price-selected subset. [Joined observations](observations.json) · [Four-arm source measurement](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/encounter_interventions.py)

## Can another calibration give a source-independent cost?

Write $W=aS+bB$, where $S$ is the signed held-minus-original site work in gaps and $B$ is the bond work in half-gaps. Allow arbitrary real coefficients other than $(0,0)$. Allow a separate predicted value of $W$ for each coarse footprint shape, original orientation and original bond price. Shape describes the connected footprint of the completed baseline sweep. The baseline bond reading is an input to this lookup and to the held-minus-original comparison. For supplemental sources retain a separate class with the missing price. Both boards were public when this retrospective comparison was designed. Transfer scores use the coefficients and lookup values fitted on Level 13. The Level 13 calibration uses all 43,806 distinct births, including 266 supplemental sources. Transfer uses all 578,136 distinct Level 202 births, including 1,138 supplemental sources. These are one ordinal slice and one radius-3,000 patch. They supply no sampling distribution over other seeds or spheres.

For each fixed direction the most frequent scalar within a signature minimizes the number of discrepancies. Ties take the smaller scalar. A change of direction can merge two different work pairs only on the line perpendicular to their difference. Testing those integer normals therefore gives the exact maximum over real coefficients. Every generic direction keeps distinct pairs distinct. Giving each signature its own modal value also allows more freedom than assigning a common mass to all births.

| Coefficients $(a,b)$ | Correct on Level 13 | Correct on Level 202 with frozen predictions |
|---|---:|---:|
| $(0,1)$, Level 13 optimum | 43,287 | 571,353 |
| $(1,0)$ | 42,244 | 556,977 |
| $(1,-1)$ | 42,443 | 559,956 |
| $(2,1)$ | 41,975 | 553,627 |

The optimum misses 6,758 known-signature Level 202 sources and leaves 25 sources in six unseen signatures without predictions. Refitting on Level 202 can recover those 25. An explicit counterexample comes from three negative-orientation Level 13 single-seam dipoles with original bond price two. At source offsets 25,933, 1,666 and 553 the respective held work pairs are $(-1,-1),(-1,0),(0,0)$. Assigning them a common scalar forces $b=0$ and $a=0$. All strictly positive calibrations distinguish the four observed work pairs. [Counts and first addressed examples per class](observations.json) · [Transfer receipt](result.json)

## Additivity at actual meetings

The collider held A, B and then both on fresh replays of the same original schedule. For each of 1,117 Level 13 and 15,471 Level 202 meetings, form $W_{AB}-W_A-W_B+W_0$. An additive account predicts zero. The same integer-normal search finds the best scalar. Training selects $2S-B$, which cancels the common mixed reading $(1,2)$. Even this signed calibration fails at 123 Level 13 and 1,592 Level 202 meetings, including 814 of 7,814 Level 202 meetings between different complete footprints. Using $2S+B$ instead gives 7,130 failures on Level 202. The original classification of incomplete footprints is retained in both totals. These meetings test interacting bookings. They do not measure identically prepared, separated particles at rest.

A quiet joint meeting predicted zero mixed work on both meters in all 588 Level 13 cases. On Level 202, 8,281 of 8,283 quiet meetings agree. The two exceptions carry site residuals of opposite sign and zero bond residual. At offsets 1,607,130,834 and 1,607,130,835 the rank-23 service stays quiet. The source event records give (added, removed) strict counts of (1, 1), (2, 2) and (2, 3) in the A, B and joint holds. Later work can change even when the meeting is quiet. These results constrain work attributed to a withheld whole repair. They supply no vacuum-referenced rest energy for its charged single, momentum measurement or 511 keV calibration. [Addressed case and source pins](observations.json)

## Reproduction

Run from the OPH root. The optional source replay reads all 39 compressed index shards, checks transport and payload hashes, reconciles every registered meeting with both indexed births and recomputes the named quiet example from its changed service events. The default uses the pinned sufficient statistics and regenerates the receipt with integer arithmetic. The tests also enumerate each four-home enrolled graph with all sharp preparations in two opposite service orders and compare every qualifying hold subset against explicit stock evolution.

```sh
package=model.candidate_laws.reciprocal_seam.openwave.row_02.collider_energy
python -B -O -W error -m "$package.measure" --verify
python -B -O -W error -m unittest "$package.test_work_transfer"
python -B -O -W error -m "$package.measure" --verify --collider /path/to/collider-checkout
```
