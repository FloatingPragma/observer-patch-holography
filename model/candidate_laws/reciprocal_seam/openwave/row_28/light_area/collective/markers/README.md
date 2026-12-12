# Can observers follow four marks on one light front?

**Four disjoint chains of neighbouring receivers preserve four distinguishable marks through twelve groups.** At each group only four receiving loops are needed to read all four marks. At group five two marks that began on loops with equal response have incompatible coverage for uniform expansion. The test allows any positive footprint determined by local response.

[Records](record.json) · [Direct propagation and interval proof](read.py) · [Finite algebra in Lean](Marks.lean) · [Checks](test_markers.py) · [Three-section theorem](../../../vacuum_source/front/README.md)

## What the observers compare

Use [the same measured aperture](../README.md#what-the-observers-compare) around observer 0. The release supplies the wiring. The receipt gives both manifest hashes and the digest of the port reports. The numbers below refer to loops. Loop 0 and observer 0 are different labels. On matched copies, transfer one stock across a seam on loop 0, subtract the parked reading and choose the sign giving +1 at the selected neighbour. Repeat for each distinct neighbour. The four marks name these trials. Red and blue are labels independent of the stock's internal code.

| Mark | Source → partner | Sign for comparison | Multiplicity in winding |
|---|---|---:|---:|
| 1 | 1597150785 → 1597151106 | + | 1 |
| 3, red | 1597150784 → 1597150787 | + | 2 |
| 4, blue | 1597150784 → 1597151104 | − | 2 |
| 5 | 1597151106 → 1597151107 | + | 1 |

These are simulated follow-ups. Each receiver counts matched comparisons from release under the specified field step. The observers share signed sums around their loops. A separate winding around loop 0 gives the reference. Group d is at d seam crossings from loop 0 in the loop adjacency graph. Read at comparison d−1. Only loops at smaller distances have to send to this group. No assumed exterior response enters through group 12.

Write G for the Gram matrix of signed rim incidences and k for the [measured local coefficient](../single.py). For mark j let yᵢⱼ be the reading at i at this comparison. On group 1 it is the Kronecker delta. All earlier terms in the second difference vanish on a newly reached loop. For i in group d ≥ 2,

    yᵢⱼ = Σₕ (−Gᵢₕ) kₕ yₕⱼ,     h adjacent in group d−1.

The opposite contribution at loop 0 cannot yet reach i. Every multiplier is positive. A mark appears precisely when some shortest path starts through its neighbour. The replay checks all four columns against direct free evolution of both field variables. The winding reads Wᵢ = Σⱼ mⱼ yᵢⱼ with multiplicities m from the table. It is positive on every tested loop.

## Four readings recover four coefficients

Use rows Tᵢⱼ = mⱼ yᵢⱼ / Wᵢ. A common positive gain for the trials at a detector cancels. For each distance the receipt lists four rows in order 3, 5, 4, 1. Entries above the diagonal vanish. The rows sum to one. For example, the last group's detectors 905, 973, 920 and 829 have diagonal fractions 1, 1, 6660/8321 and 1334450/2596293.

There is a second choice with **continuous adjacency**. Start each mark with 100 times its multiplicity-weighted column minus 51 times the winding. Propagate this signed difference with intervals for every k from the [independent four-place readings](../cover.json), including one last-place unit either way. At each group retain a positive lower bound and a retained parent in the preceding group. Four chains reach group 12 ending at 806, 852, 894 and 829. Different marks cannot both exceed 51% at one receiver. Thus the chains are disjoint. No propagation speed or proper length is assumed.

Both choices have diagonal greater than 0.51. For a difference of inputs with maximum magnitude m the detector associated with a largest component reads at least (0.51−0.49)m in magnitude. Thus the inverse costs at most 50 times the **normalized** absolute reading error for a fixed true matrix. Four scalar readings are necessary for four arbitrary real coefficients in this linear comparison. The smallest positive single-mark mean in group 12 is about 9.58 × 10⁻¹⁷. Support follows from positivity and wiring. A noisy detector unable to resolve W could not use the normalized inverse directly.

## Equal-area test without an amplitude model

Suppose groups 1 and 5 each partition a complete section of one front. Give each loop a positive footprint determined by its local k within that group. Allow a different rule at each group. The marks partition the generators. A detector sees a mark exactly when a positive portion of its footprint carries it. Detectors may mix marks in any proportions. Only red, blue and the winding are needed. At a red-only detector W = 2yᵣ and at any possible blue detector yᵦ > 0.

| Group | Red only | Any blue | k = 1/9, red vs blue | k = 1/18, red vs blue |
|---|---|---|---|---|
| 1 | 3 | 4 | 0 vs 0 | 1 vs 1 |
| 5 | 95–106 | 107–116 | 8 vs 8 | 4 vs 2 |

At group 1 each mark has one pure receiver. Their areas agree. At group 5 let a and b be the footprints at 1/9 and 1/18. Red covers **at least 8a + 4b**. Blue covers **at most 8a + 2b**. The difference is at least 2b > 0. This excludes equal growth of the two regions, including stationarity of each bundle. It uses the equality classes of the exact simulated responses. Rounded data alone need a calibration identifying those classes, for example the registered integer corner rule.

A nonlocal rule passes this two-section comparison. Divide one area unit per mark equally among the receivers that see it and add the received shares at each loop. This preserves all four totals while giving different footprints to some equal-response loops. The tests check this alternative at group 5. Transport through intermediate sections would require separate evidence. A front can also expand differently along different directions. The [quadratic total-area theorem](../../../vacuum_source/front/README.md) allows that possibility.

## A smaller test of complete coverage

Choose a patch at the second section itself. The transfer from 1597151113 to observer 0 marks only loop 2 in group 2, with the opposite reading one group behind. After one comparison **all 25** loops in group 3 are silent for this mark. Loop 20 reads −7/486 after two. A transfer marking loop 6 instead gives 5/27 on loop 20 after one. Of 15 single-patch tests only loops 2 and 10 lack a next-group neighbour.

A transported mark on a positive-area patch cannot disappear from a complete next section before focusing if detection there is faithful. A delayed mark distinguishes the first-response census from that comparison. This excludes the specified detector and coverage assignment. A physical area measured on another observer comparison remains open.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective.markers
d=model/candidate_laws/reciprocal_seam/openwave/row_28/light_area/collective/markers
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Marks.lean")
~~~

Add `--mounted "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"` to the reader to check both mounted surveys.
