# Can changes in tag strength measure the area of a ray bundle?

**The six transmissions around C, D and I fail a reciprocal optical test.** Changing the untouched GH source makes one ratio fall to .38780 of its former value. Static reciprocal propagation with separate gains at each station would keep the ratio unchanged. The same six readings recover the initial colour correlation if the exchange and calibration hold.

[Exact calculation](tag_triangle.py) · [Frequencies](tag_triangle.json) · [Independent three-colour replay](test_tag_triangle.py) · [Two live echoes](live_tags.md) · [Level 1 comparison](reciprocity.md)

## 2a · Three stations outside the source

Take the same [nine-holder release](live_tags.md) at the mark just before DG. This is a simulated follow-up, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. C is 1549354378, D is 1549354381 and I is 1549354418. None is G or H. On each trial only the sender replaces its uniform colour by a private random tag or an independent uniform blank. Keep the source intact. The receiver checks for that tag at the indicated stop on its own continuing records, counting waits since release. Use fresh copies for the other directions. Set Q equal to three halves of the difference in match probabilities, retaining misses. These are response coefficients. Waits and transmission order differ between paths.

| Direction | First receiver mark | Q at p=1/6 | Q at p=1/3 | Q at p=1/2 |
|---|---:|---:|---:|---:|
| C to D | 4 | 1/4 | 1/4 | 1/4 |
| D to C | 4 | 1/4 | 1/4 | 1/4 |
| D to I | 3 | 5/32 | 1/8 | 3/32 |
| I to D | 6 | 61/256 | 1/4 | 67/256 |
| C to I | 8 | 23/2048 | 1/64 | 41/2048 |
| I to C | 9 | 113/1024 | 1/8 | 143/1024 |

The control replaces each coherent turn by a fair choice between identity and whole swap. All settings then give the middle column. The timetable alone gives no change between settings. Reversing just the first DG phase makes the ratio **increase** by a factor 3.2563 instead. The timing of the first responses does not resolve that difference.

## 2b · What a static optical interpretation would require

Suppose the two directions on each pair use the same reversible ray in a static geometry, with stationary endpoints, negligible back reaction and no change of path during one measurement. For a beam from i to j let \(D_{ij}^2\) be proper receiving area per launch solid angle. [Etherington reciprocity](https://arxiv.org/pdf/0910.2611#page=15) compares the same pencil traced in opposite directions. Static reversal identifies the backward pencil with the return experiment. The area-distance ratio is then an endpoint redshift factor. In the static chart the redshift is a ratio of endpoint lapse values. This uses local clock comparisons. No shared clock origin is required. A symplectic derivation is given by [Uzun](https://arxiv.org/abs/1811.10917).

If each measured Q follows inverse area with separate station efficiencies, it must have the form
\(Q_{ij}(p)=b_{ij} L_i(p) R_j(p) W_{ij}(p)\)
where \(W_{ij}=W_{ji}>0\). This includes the lapse factors in L and R. Allow an additional positive directed calibration b for every pair, fixed across source settings. At fixed p each station factor must hold at all the relevant local marks or have drift independent of p covered by b. For example, a source-dependent change in I's relative gain between marks 3 and 8 can imitate the entire effect. Around the triangle the product
\[
 {\cal R}=\frac{Q_{CD}Q_{DI}Q_{IC}}{Q_{DC}Q_{ID}Q_{CI}}
\]
then depends **only** on the fixed b values. With one directed comparison missing, the ratios of changes between settings on the two complete pairs can always be fitted by assigning station ratios successively along the path. The remaining symmetric link factors absorb the other three changes. Thus six positive readings per setting are minimal within this calibration class.

With \(d=p-1/3\), the actual first transmissions give
\[
 {\cal R}(d)=4\,\frac{(1-3d/2)(1+45d/64)}
                         {(1+27d/16)(1+9d/32)} .
\]
The formula follows from linearity of every Q in the initial mixture. Both quotients obtained by pairing the first numerator factor with the last denominator factor and vice versa are positive and decreasing. The ratio calibrated at d=0 therefore identifies p on the tested interval. The [local source product](../row_26/action_flow.md) predicts \(d=-6T\) on the native turn, giving a separate check. Compare settings rather than interpreting the raw middle ratio of four as a geometric signal.

The high-to-low ratio is 601887/1552055. Even if each of the twelve Q readings differs from its tabulated value by six percent, the upper end is below .80 since the error factor is at most \((1.06/.94)^6\). This is a required precision. The test concerns the identification of these particular material responses as area readings. A changing medium, different paths, nonreciprocal instrument effects or a changing geometry could all violate the assumed factorization. Neither curvature nor its absence follows from that violation.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.tag_triangle` from the repository root.
