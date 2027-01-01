# Which entropy predicts observer 33's second exit?

**2a and 2b · OPH-15 and OW-26 calibration.** Give one unit to 7, follow its payments through 0, 65, 0 and 33, and keep the cases in which 33 then pays the collector. How often does 33 use door 1? Two predictions differ even when all three tables of grants, work and exits agree.

| Proposed rule | Fraction through door 1 on this route |
|---|---:|
| Maximize the entropy of one numbered path per grant | 50% |
| Maximize the growth rate of the number of distinct four-observer histories | Strictly between 50.700% and 50.705% |

These are conditional predictions per occurrence of the route. The second line counts each possible set of four signed books once. It gives no extra weight to an unobserved ordering of disjoint purchases. The [proof and finite bound](PROOF.md) cover **all** cleared orders at the specified totals, extending the [comparison of two block programs](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/HISTORY.md).

We ran [level-indexed repair v0.1](../../SPEC.md). The final law has not been found. The runs below establish what the observers can distinguish. The grant programs and the equal weights used in one control are supplied. Neither entropy rule has been derived as the physical sampling law.

**Can the first history be assigned equal weight before and after a new comparison?** [Five repeated preparations](FIVE.md) let the readers recover every grant in order. Counting their joint books uniformly changes the original probabilities, with a ratio of 27/8 between histories that were equally likely under uniform first books. [Observer 0 alone](HUB.md) can recover the order in nine preparations. [One earlier payment](ADVANCE.md) per leaf already tests the balance of all 51 path frequencies through two count totals per changed start.

**Can the books certify separate grants?** [Seven units admitted together at 0](ADMISSION.md) can reproduce the same four books as a cleared program. Eight cannot. The grant-order results above assume the stated source protocol.

## What the observers compare

Use the [reversed Level 2 aperture](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/PATHS.md#which-readings-are-shared), seed 2026. Start with one resident at each working home. Clear one extra unit to 640 before granting another. Warm up at 7, 7, 33, 33, 65, 65. In the order 0, 7, 33, 65 the next doors are now 0000. At 0 the doors lead to 33, 7 and 65 in turn. At 33 and 7, doors 0 and 1 collect and door 2 pays 0. At 65 door 0 pays 0 and doors 1 and 2 collect.

Each home keeps issues in local order on its own receipt clock. The four readers match a payment by its sender, receiver and ordinal on their directed link. Follow each issue funded by a new grant through the paired receipts and onward issues to the numbered collector door. The [passive reader](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/PASSIVE.md) does this before consulting the laboratory cuts. Neither a common time nor 640's ordered list is available. One reference traversal has 216 grants, 108 receipts at 0 and 54 at each other working home.

Match three tables to the reference per grant. Count grants by buyer and numbered exit. Count issues by worker and buyer, then by worker and numbered exit. Include repeated issues. At reference each of the four buyers visits each of 54 recurrent openings once. Only the three measured tables need agree in a comparison. They fix the [work survey](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/VOLUME.md), including the six squared ranges and volume $1/18$ in that calibration. They do not establish a proper volume.

**A shorter reading.** In the matched sample, 0 marks sends to 33 funded directly at 0. Observer 33 pairs these by ordinal with receipts from 0 and keeps the ones followed immediately by collection. If $r$ is the fraction of these through door 1, the five-issue fraction above is $6r-5/2$ by the [four changed routes](PROOF.md#three-frequencies-left-free). Thus only 0 and 33 need to compare the extra reading once the three tables are checked. This frequency uses no conversion between the two clocks.

## Two controls on the reference law

**Change the exit.** In a traversal of all 216 opening and buyer pairs, [reserve both orders](exits.py) of two grants at 0 and 7 at four openings. In the plus arm exchange their order at 0200 and 2210 starting with 0, and at 0210 and 2200 starting with 7. In the minus arm exchange the other four pairs. Each exchange reaches the same next doors. Earlier issues and receipts remain in the books. Each traversal is repeated.

| Issuing homes up to collection | Reference doors 0, 1 | Plus | Minus |
|---|---:|---:|---:|
| 0, 33 | 6, 6 | 5, 7 | 7, 5 |
| 0, 65, 0, 33 | 2, 2 | 3, 1 | 1, 3 |
| 7, 0, 33 | 2, 2 | 3, 1 | 1, 3 |
| 7, 0, 65, 0, 33 | 1, 1 | 0, 2 | 2, 0 |

The [three runs](exits.json.gz) give these exact counts per traversal. The three leaves' entire local books stay fixed. All eleven [turn and path totals](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/FORWARD.md) agree.

**Hide the change from every group missing either partner.** The [second control](joint.py) uses 432 grants per traversal, repeated twice in each of [twelve runs](joint.json.gz). Start with twice the reference counts and reserve eight triples of grants at 0, 7 and 33. Two supplied fair independent bits choose their orders within each arm. All 51 paths occur. For sign $s=0,+1,-1$, the direct pair of counts becomes $(12-s,12+s)$ and the five-issue pair becomes $(2-s,2+s)$.

Pool the four bit choices equally within each arm. Omitting 0 gives exactly the same distribution of the three remaining complete books in every arm. Omitting 33 does too. This proves insufficiency for every smaller group missing either partner in this control. The paired books of 0 and 33 distinguish all twelve cases. The comparison assumes the reader does not receive the two bits or the ordered list of grants.

**An earlier test of how histories are weighted.** Restrict the source to the same four reference histories. Observer 0 has 105 receipts after 108 issues. Does a payment from 7 fund issue 109? The [exact count](PROOF.md#a-short-reading-with-a-restricted-menu) gives probability 1/2 under equal weights on these histories and 156/161 under equal weights on the compatible grant orders. With only the three tables fixed, [equal orders](PROOF.md#equal-weight-per-grant-order) also give a different limiting prediction from equal histories on the five-issue route.

## What remains for calibration

One conditional count per terminal leaf suffices once the denominators are fixed. Sampling the same exits from an independently specified source at the matched tables would test the proposals. A repeat of one programmed circuit supplies no evidence of a positive entropy rate. Changing the entropy while retaining those work readings can change a predicted joint frequency. A physical first law still needs a justified ensemble, its allowed variations and the relation between measured work, clock calibration and geometry.

Run these commands here with assertions enabled.

```sh
python3 -IBS exits.py
python3 -IBS joint.py
python3 -IBS count.py
```

To reacquire the two native archives byte for byte, use `python3 -IB exits.py --acquire` and `python3 -IB joint.py --acquire` in the reference environment.
