# The rim can count the jobs

**2a and 2b · OW-26 and OW-27.** Each of three disks counts the private jobs from payments crossing its rim. Four observers outside all three recover every distinction made by the full exterior at every tested cut. Conditioning the disk entropy on the exterior leaves the same answer in each disk. Using only crossings as the condition sometimes gives a nonzero contrast, but with the wrong sign for one displaced source.

Use [1477 low, 265 loads](THIRD_GRANT.md) and the [three radius-13 disks and programs A–D](JOINT_DISKS.md). The stations use the same unsegmented signed slot strings from the private additions to clearance, without packet clock marks. Hold intake priority fixed. Each group has 406 workers, 51 with a door to the exterior. Its first outside layer has 54 workers. The laboratory supplies the copies, programs, registration and end of each comparison. These are retrospective tests on the [five-grant survey](outside_work.json.gz) and [later challenges](job_count.json.gz).

## Count only crossings

For each disk keep only the postings at its inside boundary that cross the cut. Count outward issues minus inward receipts. **Subtract the blank result at the same cut to recover $Y+Z$**, where Y and Z are the jobs separately tested at 1350 and 1852. The following blank offsets work on all four routes and both priorities.

| Cut | 0 · 1338 | + · 1116 | − · 1580 |
|---|---:|---:|---:|
| After the five survey grants | −2 | −2 | −2 |
| Also give 9, 10, 11 or 3 then 7 at 1475 | −3 | −4 | −2 |

Internal postings cancel. Only the private additions enter as grants inside any disk. Relative to low, exactly 1350 and 1852 have gained one each inside all three by the first cut. The later grants add 1130 in 0 and + and 582 in +. The [reader](rim_jobs.py) checks the signed balance at every station. Thus the offset counts the additional filled seats with a minus sign. This **active** measurement changes the purchase. Net flow measures recoverable work here, with no energy conversion or elapsed time per posting.

## A minimal common set of outside books

At each cut the first outside layer, the whole exterior and the books of **720, 1354, 1854 and 2136** all identify exactly the two job bits and whether the route took detour D. This is the same eight-way partition in all three experiments. It holds also for observers restricted to the common exterior. The cut itself is supplied.

Four fixed stations in that common exterior are necessary. In each pair below the listed workers are the only ones there with different books. The sets are disjoint. Cases use the notation $YZ$.

| Extra grants | Route | Pair | Changed exterior books |
|---|---|---|---|
| None | A | 00 vs 01 | 720, 807, 809, 898, 900 |
| 9 | D | 00 vs 01 | 2136 |
| 9 | A | 01 vs 10 | 1354, 1475 |
| 10 | A | 10 vs 11 | 1854, 1995, 2138 |

For the first cut or nine alone, 720, 1354 and 2136 suffice. At the first cut comparing A to D on the blank changes only 1854 and 2136, and 00 vs 10 on A changes only 1354, 1475 and 1598. Thus three are necessary at either early cut. At ten, eleven or the split ten just 1854 and 2136 suffice. The second and fourth contrasts give the same disjoint sets at each of these later cuts.

## What uncertainty remains?

Write $X$ for the disk report and $E$ for its exterior or just the first outside layer. At every cut the pair $(X,E)$ identifies the eight classes above plus whether program B was used when $Z=1$. This gives the same ten classes everywhere. For any common enrollment, including correlated choices of source and route,

$$
H(X\mid E)=\sum_{y=0}^1 \Pr(Y=y,Z=1,\neg D)\;
h\big(\Pr(B\mid Y=y,Z=1,\neg D)\big)
$$

with binary entropy h and zero contribution from empty cases. The residual concerns the order of the outside grants. Both displaced contrasts vanish.

For another test take $C$ to be just the ordered crossings on each inside book. The central and minus disks still give the same eight classes at every cut. The plus disk gives four at the first cut, eight at nine extra grants, and seven at the other three cuts. Four identifies the jobs alone. Seven merges the two detour classes only on the blank.

At ten the [three disk entropies](JOINT_DISKS.md) agree. Since C is read from X, $H(X\mid C)=H(X)-H(C)$. In + this exceeds the other two by $\Pr(00)\,h(\Pr(D\mid 00))$. For any change in the enrollments the odd contrast is therefore **−2 times the even one**. The [quadratic source weight](THIRD_GRANT.md#a-prediction-that-distinguishes-location-from-amount) calls for **+4** when 1350 alone gains a job.

## A local rim correction at the first cut

Add Y at fixed Z and route. Only the books at 1350, 1471, 1354, 1475 and 1598 change. In both 0 and − the only affected inside rim book is 1350, the only affected outside rim book is 1471, and the only crossing edge touching either joins those two stations. Thus any additive correction priced by individual rim books or by the two books on each crossing edge changes equally in 0 and −. The pricing may depend on the station, edge and side but must transfer between those disks. The same conclusion holds for functions of each local report distribution when shifting probability between those matched cases.

The uncorrected disk entropies in 0 and − also agree there. So the corrected odd and even responses still obey the factor −2. This excludes those local corrections for a nonzero +4 test. It leaves open a dependence on the surveyed normal, correlations between edges and the physical field term on the rim in the [first law](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1832).

Run **python3 -IBS rim_jobs.py** here. It checks all 16 cases at each cut and priority and the original signed contacts.
