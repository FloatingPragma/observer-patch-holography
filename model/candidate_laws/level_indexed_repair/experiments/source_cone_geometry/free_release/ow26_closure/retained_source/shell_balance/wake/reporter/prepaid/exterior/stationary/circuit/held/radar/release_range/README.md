# A released job turns on an independently measured radial scale

On the retained B3 source, observer 20 releases one payable job. Its first two payments carry B’s original page from 20 to 23 and back without another grant or service gate. A separately funded ruler measures the job first farther from B, then closer. Launching the same budget at 23 reverses both signs. The B and C work prices remain **1 and 2** throughout both passages. [Source-authored page, job prices and free release](../carrier/README.md)

| Release on B3 | First three stations of the job | Distances to B in survey units, at release and after each payment |
|---|---|---|
| 20, no pilot | 20 → 23 → 20 | 1.097662 → 1.127312 → 1.097662 |
| 23, no pilot | 23 → 20 → 23 | 1.127312 → 1.092906 → 1.127312 |
| 20, one preliminary grant at 115 | 20 → 23 → 20 | 1.096079 → 1.127312 → 1.096079 |
| 20, one preliminary grant at 23 | 20 → 27 → 30 | 1.097662 → 0.996522 → 0.816497 |

### How the observers measured range

At each of the three actual cuts, take separate copies. Eleven enrolled stations, including B, C and both release stations, each purchase 96 grants on their own copy. Every payment endpoint sharing an enrolled door records its side of the ticket. Subtract a no-survey copy in which the released job finishes normally. Write $H_{ij}$ for observer $i$'s extra issues divided by $3N$ on the copy funded with $N$ grants at $j$. Use the particle team's reciprocal work ruler, whose squared range is $D_{ij}=H_{ii}+H_{jj}-H_{ij}-H_{ji}$. At this dose the squared 20–23 reference range is exactly $191/288$ on the ordinary launch from 20. Every entry of each surveyed matrix repeats at all three cuts of that flight. Changing the launch can change the matrix. Both bounded Level 202 collars, widths 14 and 18, reproduce the complete books. Repeating at 24 grants preserves both turning signs. [Earlier work-ruler calibration](../../../../../../../../../../../../../../particle_identification/propagation/ordinary_front/single_issue/unprepared/concurrent_clock/segment/range/README.md)

At 96 grants, the three squared ranges to B on the first release are $347/288,61/48,347/288$. On the reverse release they are $61/48,43/36,61/48$. The pulse at 23 and its equal-budget sham at 115 compare the same release station and retained B page. They give opposite first radial displacements. The source and blank controls also respond. For the release from 20 with the three-grant C source, the squared ranges to C are $67/48,53/36,47/32$. With the same empty C address on the blank they are $101/72,425/288,47/32$. Both flights pay 20 → 115 → 124.

### What the release clock establishes

On the first release, 20 issues while it has one receipt. The middle event is 23[2], followed by the return at 20[2]. The reverse launch gives the same ordering with 20 and 23 interchanged. Let $P$ denote the duration of **that caller's own interval from receipt 1 to receipt 2**. The release occurs inside that interval. No equality of different clock periods is required.

For any increasing dating of the three events, let $u,v>0$ be the two leg durations, with $u+v\leq P$. Write $r_0,r_1,r_0$ for the measured radii. The second divided difference, multiplied by two, is $-2(r_1-r_0)/(uv)$. Since $uv\leq P^2/4$, every twice differentiable interpolation of the first flight's measured radius has **$P_{20}^2 r''<-0.237206$ survey units** somewhere in the interval. The reversed release gives **$P_{23}^2 r''>+0.275248$** somewhere in its own interval. Even without a smooth interpolation, the signs of the changes between the two measured mean radial velocities hold for every such dating.

A [comparison against vacant C](vacant_landmark/README.md) measures how forming the source changes both leg displacements at two survey budgets.

### How far this goes toward the Newton reading

This is a direct radial reversal of transferred work on a ruler that resolves the guide control. Its geometric interpretation can be checked on the same records. Take B, 20, 23, 115 and 124. The four-by-four Gram matrix of their measured squared distances, anchored at B, has four positive pivots at **both** doses. Five fixed points in Euclidean three-space cannot realize those ten readings as straight chord lengths. Curved effective distances and other range procedures remain possible. The release dates also leave $P$ in seconds unmeasured.

An inward radial second difference alone cannot give the source's force. The guide changes which way the job leaves, the launch has no calibrated radial or tangential velocity, and the motion of a job passed between resting participants need not be material free fall. Establishing an independently calibrated spatial radius, a freely moving and initially characterized probe, and one gravitational coupling at multiple radii remains the Newton test. The existing [two-seal radar](../README.md) is an independent directional and timing comparison on these same stations.

Run `python3 -ISB read.py` to check the bilateral survey, the actual cuts of the marked free release, the source prices, the exact turning bounds and the five-point calibration. With the simulator environment, `python3 -IB acquire.py` reacquires all source and control books on both collars. [Recorded books](books.json.gz)
