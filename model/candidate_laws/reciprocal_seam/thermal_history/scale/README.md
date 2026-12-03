# Does increasing sphere level change the relaxation that observers measure?

For each native observer that completed all three primary comparisons, recover its first, second and third measurements of its own load. Verify the value, the other endpoint's value, the enrollment, and the order against the two stations' shared records. Track the same observers throughout. A vacant or double reading has one unit of load imbalance relative to a single. The measured outcome is the fraction of those observers who read a vacant or a double on each successive contact. These are before-contact readings. The third comparison can still perform a repair. [Recomputed counts, trajectories and input digests](results.json)

| Domain | Observers with three accepted contacts | First nonunit read | Second | Third |
|---|---:|---:|---:|---:|
| Level 1, complete | 53 | 32.08% | 32.08% | 28.30% |
| Level 2, complete | 205 | 34.63% | 28.29% | 22.93% |
| Level 3, complete | 845 | 29.82% | 25.09% | 22.13% |
| Level 4, complete | 3,557 | 28.31% | 25.05% | 21.54% |
| Level 10, shared-seed radius-256 neighbourhood | 67,034 | 28.28% | 24.81% | 21.66% |
| Level 13, same neighbourhood on complete sphere | 67,034 | 28.28% | 24.81% | 21.66% |
| Level 202, radius-256 neighbourhood in certified slice | 67,149 | 28.62% | 25.11% | 21.86% |

The Level 10 and 13 gateway neighbourhoods are centred at native address 1,048,575 with the same seed. Each contains 98,689 stations. We independently decoded both sets of records. Every selected home reading, partner reading, first partner reading and strict decision matches in the same local order. The Level 202 neighbourhood is centred at its registered receiving observer and uses a different seed. All its selected stations, their partners and the witnesses to their partners' first measurements are inside the certified core. Radius counts hardware gateway links. Mutual enrollment is required for every compared measurement. No proper radius or elapsed time is assigned. The decline from the first to the third local contact also occurs in all three disjoint radial bands on each large sample. Cyclically moving each observer's three readings through all three possible orders preserves its precise outcomes and gives a mean first-minus-third difference of zero. [Matched Level 10 and 13 experimental domain](../../observer_tests/geometry/matched-material-disk.json)

## What changes during those three readings?

Whenever a joint comparison records a double and a vacancy, the strict repair converts both to singles. The next independent partner at that station can directly observe the change. A single can only have a quiet primary comparison. Consequently each station's observed imbalance can fall once. On Level 202, 4,540 observers read an initial imbalance followed by a single before the third contact. On Level 13 the number is 4,437. Preserving the order of the readings exposes a real consumption of local imbalance.

We also verified each contact partner's earliest joint reading against its own independent witness. On Level 202, there were 2,710, 2,783 and 2,794 comparisons per successive local stage whose two stations had **initially** measured complementary loads. Of these, respectively 2,356, 2,184 and 1,917 still presented the double–vacancy pair to their joint encounter. Observers' intervening receipts account for every missed opportunity. Among the 877 third-contact misses, 605 stations had already repaired their own load, 221 had a partner whose load alone had been repaired, and 51 had both. On Level 13 the analogous completion fractions were 2,324/2,594, 2,113/2,696 and 1,808/2,663. Counts are per observer contact and can include two perspectives on the same seam. All percentages describe the actual panels.

This supplies a mechanism for the reduction in local repair activity. It occurs in both preparations and has strong operational evidence on the same observers. These three readings have no calibrated temperature, carrier mobility, electrical susceptibility or extractable-work meter. Some stations retain a nonunit load at their third comparison and some still perform a strict repair then. Terminal primary quiescence also follows from the three-offer service rule. In the v3 journal a later acquisition carries a station's initial sharp reading. A growing number of journal versions cannot extend the three-contact material series. A subsequent primary encounter or an independently timed, repeatable material response would give additional measurements with which to search for a phase transition. A larger sphere provides more stations and can extend initial-report coverage; the matched Level 10/13 interior gives an exact instance where enlarging the sphere produces the identical local relaxation.

## Replay

From the public RER checkout with the experimental overlay and NumPy, supply private copies of the original Level 10 material, the v2 Level 13 manifest and records/00000.jlh, and the original Level 202 radius-3,000 material. [Earlier registered input digests](https://github.com/FloatingPragma/observer-patch-holography/tree/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/runs)

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.thermal_history.scale.material_history LEVEL10_MATERIAL LEVEL13_RELEASE LEVEL202_MATERIAL --verify
~~~
