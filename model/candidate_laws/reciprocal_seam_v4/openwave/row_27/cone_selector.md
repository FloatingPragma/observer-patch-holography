# Which return beats H's two tags?

**Two selectors can agree on all four blank address frequencies and predict different changes in the early fraction with identical flight times.** One extra vacancy comparison separates them. It also predicts the selection contribution for every fixed routing of these direction reports.

[Receipt](cone_selector.json) · [Calculation](cone_selector.py) · [Independent spinors and field replay](test_cone_selector.py)

## 2a · A measured gate on the registered fork

Use Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The port registration comes from the archive. The preparations, collective detectors, routing, timing and pulses are simulated follow-ups.

On the [nine-holder singlets](../row_26/angular_caps.md), GHI and the other six separately report spin directions as below. Compare the blank and the G drive \((113,-75)/188\) on the binary and ternary settings, which keeps the *mean reported cap volume* fixed. On these copies use the [four-holder transfer](face_scale.md) at GHI with V vacant, uniformly permuting the three occupied slots before the nine visits. Hold all charges afterwards. At the sharp field handoff P0's first write [identifies vacancies](../row_26/outside_words.md) I,G,H,V by changes \((3,2,1,0)/9\). Resolve the differences to better than 1/18. Keep all outcomes.

The direction reports choose a mirror before the survey. No vacancy information enters the choice. On the [field clock](paired_returns.md) P8 sends independent unit signs just after writes 1 and 3. H8 sees them at 3 and 5. After 5 H8 sends its own sign. Starting with the next write the chosen mirror returns its electric reading with unit signed gain. Use fresh trials for all sixteen sign settings. Average H's readings against each tag sign for arrival, and against the product of H's sign and the mirror sign for return. This gives **response times per setting**. The early fraction counts how often the chosen address has an early response. Single raw records can contain backgrounds and overlapping pulses.

| Respondent | First one-way tap | Return after H sends | Echo coefficient |
|---|---:|---:|---:|
| P2 (1549354416) | −1/3 | 2 | 1/9 |
| V3 (1549354372) | 1/6 | 2 | 1/36 |
| P8 (1549354416) | 1/54 | 4 | 1/2916 |
| R10 (1549365868) | −1/324 | 6 | 1/104976 |

H is 1549354375. The [short routes](angular_triangle.md) and [far leg](aperture_clock.md) are reciprocal on the first taps. The first echo squares one tap. Fixed backgrounds cancel on every vacancy by linearity. The test replays the signs through the calibrated faces. Only the shortest legs require closure, since any extra mirror visit costs another write. An absolute error below \(4\times10^{-6}\) per unit-gain contrast permits a threshold of \(5\times10^{-6}\).

H asks whether the half return takes at most 3/4 of its received spacing of two writes. P2 and V3 pass. Errors below .4 write in each **full** interval preserve both classifications. Two uncorrected extra waits at V3 make it fail. Halving mirror gain keeps all onsets, given adequate resolution. The aperture change P2 to P8 alters timing at a single holder.

## Two finite panels and an independent blank check

Use the same spin-coherent effects as the [cap detector](../row_26/angular_caps.md), with weight \(d/N\) per point in an N-point panel. GHI uses the six signed Cartesian axes. Its complement uses the eight cube corners normalized to unit length. Both integrate cubics exactly by antipodal symmetry and isotropic second moment, sufficient for spin dimensions \(d=1,2,3,4\). Conditional on d each report pair \((u,v)\) has probability
\[
 \frac{d}{48}\left(\frac{1-u\cdot v}{2}\right)^{d-1}.
\]
Use measurement operators acting trivially on multiplicity. Vacancy amplitudes are sums of occupied-slot permutations and commute with these measurements. On averaging slot order, the vacancy effects are scalar within each permutation sector. Thus the joint law is obtained by mixing this formula with the [sector weights](../row_26/angular_caps.md#the-shortest-implication) and the [three vacancy columns](face_scale.json). Holding the other six colours coherent for the comparison and supplying a common spin frame matter here.

* **Balanced.** For each u assign the four antipodal pairs of v to the four ports in any fixed bijection. Since \(u\cdot v=\pm1/\sqrt3\), summing opposite reports integrates the cubic exactly. Every port gets 1/4 even given u, d and the vacancy. H's early fraction stays 1/2. Within antipodal coherent panels demanding this balance per axis for each d, seven axes total is minimal. Each side needs at least three by the second moment. With three, the axes must be orthogonal. Balance at d=3 requires every squared cross cosine to equal 1/3. Two such triads cannot exist since two sign triples cannot have zero dot product. With one triad the other axes must be cube diagonals and isotropy forces all four with equal weights.
* **Matched blank.** Write z for the chance of a negative dot product. Choose the quick pair with probability \(1/(2z_0)\) on negative reports and zero otherwise, then choose uniformly within the selected pair of ports. This routes every trial. Here \(z_0=1/2+181\sqrt3/972\), \(\Delta z=-281\sqrt3/40608000\). The blank again gives every port 1/4. The drive changes H's early fraction from .5 to .49999271428. Reversing the drive reverses that difference.

At fixed dot sign the 24 report pairs remain equiprobable **even conditional on vacancy**. Thus any fixed routing of those reports, including independent randomness, has early rate \(Y=c_0+c_1 z\) with the same constants in those bins, provided the gate at each port stays fixed. On the blank, \(z_I=.82253209\) and \(z_H=.82041378\). One conditional contrast predicts
\[
 \Delta Y=\frac{\Delta z}{z_H-z_I}(Y_H-Y_I)_{\rm blank}
       \simeq .0056580342\,(Y_H-Y_I)_{\rm blank}.
\]
The matched selector gives \(Y_H=.49871232\) against \(Y_I=.5\), resolvable below .00064 absolute error per conditional rate. With the coefficient calibrated, such errors cost at most .00000725 in the predicted change. These are probability targets. No sampled precision is claimed.

## 2b · What the null decides

The balanced distribution and the unchanged first taps exclude an early-fraction change on this stopped pilot with fixed service. A discrepancy after the blank correction tests the joint assumptions, including alignment, routing, gains and waits. This finite selector differs from the [continuous uniform-angle procedure](../row_26/shell_cone.md#a-minimal-control-for-changing-respondent-weights). Its four addresses cover three holders. Their times give a step function with no events below half a tag spacing. They cannot supply the small-deadline coefficient \(e+2b\) of a [uniform physical rim](../row_26/gate_ratio.md), nor identify the singlet drive with the weighed scalar pulse. Motion within one timing bin could go unseen.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.cone_selector` from the repository root.
