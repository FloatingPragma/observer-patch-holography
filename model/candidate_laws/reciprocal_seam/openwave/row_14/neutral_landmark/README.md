# What lies near the one neutral stock?

In the nine occupied sites of the neutral preparation, just one stock matches an independent neutral weak reference. Using it as a landmark, observers found **+28/81 and +32/81 of a unit charge** within one enrolled link on the two placements. The rest of each neutral target has the opposite charge. A neutral tag on a separate eleven-site circuit read the same profile in its momentum bins. The ordinary mean electric charge is zero at every fixed target site.

On the same preparations a separate transfer of a negative reference stock calibrated the work of the outside probe. Counting every origin once, the neutral field work exceeded the positive by **0.053619 and 0.066892**. Counting only distant returns reversed both signs. **OW-14 remains Open.** The signed profile is relative to an internal weak reading, and the work comparison depends on which returns set the reference. A common rest-mass standard for physical nucleons has yet to be established.

[Design and prior knowledge](DESIGN.md) · [Pulse paths, pointer counts and work](readings.json) · [Finite implications](Landmark.lean)

## One preparation for both comparisons

Use the [uniform source](../../row_13/uniform_source/README.md) on the complete 80-owner sphere. Two strict services, the cyclic weak comparison and three alternating local comparisons give the selected preparation. Delivery and the [field release](../../row_13/uniform_release/README.md) use booked exchanges. The calculation rebuilds all four collar blocks, then one representative with 3,888 equal-weight material words in each of two probe classes. The ten-owner support is the same in both placements. The outside probe at 7 or 9 holds an upper when the other nine have charge zero and a lower when they have charge +e. There are two lower and two upper weak stocks in all ten. The six colour stocks are the same in both classes.

The release detector recovers three groups. For the neutral class one group has the upper and two have lowers. At each fixed site a colour occurs with probability 2/3, an upper with probability 1/9 and a lower with probability 2/9. The [charged electrode](../../row_12/production_current/README.md) assigns respectively 1/3, 0 and −1 in units of e. The mean at each fixed site vanishes. Any ordinary elastic amplitude which is a linear combination of these means also vanishes. Capturing the relation on one copy requires a different measurement.

## How the observers locate the charge

Observers use two independent reference stocks. For each ordered pair of sites $i,j$ they compare an idle history with a full exchange of the first reference with $i$, then the second with $j$. A path swaps its endpoints and restores every intermediate stock. The outward and return moves are all booked in one terminal comparison with the face step held. If either reference fails to return, that arm is distinguishable from idle. When both return, all seam changes cancel. The replay checks the native columns, the restored labels and the complete path current symbolically for every pair. Even if $i=j$, both references must match that one label.

* The first reference is an upper, one of the two products of a strict service, with zero weak charge. Call its match $U_i$. The target is fully occupied, so a vacancy cannot trigger it.
* The second reference is one of three colours chosen uniformly, or a lower in a separate bank. The difference of the match readings is $Q_j$ in units of e. This follows from the [returned-stock calibration](../../row_12/exchange_meter/README.md). The replay compares the inferred signs with the transfer into a vacancy. The three colours and one lower in the reference apparatus balance each other. Unused stocks stay parked. The reference stocks are independent of the source.
* Every holder reconstructs first receipt of an origin in its successive enrolled neighbour unions. The intervening count $d_{ij}$ gives the shortest enrolled path, as checked by a second graph search. This is an ordinal range. No conversion to physical length or assignment of a scheduler step as time enters it.

The alternative to idle also moves one neutral upper by $d_{ij}$ forward exchanges on the disjoint ring

    14–17–29–31–30–69–71–68–34–35–32–14.

The other ring sites start vacant. The [Collider replay](detector.py) checks zero current around the entire circuit. The maximum required range is five. Eleven positions separate all signed shifts from −5 through +5. The detector reads the translation phase $k=2\pi n/11$ by comparing cyclic returns, as on the [charged grating](../../row_02/charged_recoil_grating/README.md). A stationary tag gives uniform momentum bins. For pointer sign $s=\pm1$ and arm phase $\theta$, the joint probability in bank $b$ is

$$
p_b(s,k;\theta)=\frac{1+s\sum_{r=0}^{10}h_b(r)\cos(kr-\theta)}{22},\qquad
h_b(r)=\frac1{81}\sum_{d_{ij}=r}\langle U_i M_{b,j}\rangle .
$$

Here $M_{b,j}$ is a match to the second reference. The formula follows by projecting the two arrival positions 0 and $d_{ij}$ onto the same translation mode and taking their material overlap. The settings 0 and $\pi/2$ give both quadratures. Retain every output. Inverting the signed bin differences gives $81(h_{\rm colour}-h_{\rm lower})/n_U$, where $n_U$ is the number of uppers in the nine. The first ring alone needs just one extra exchange of the first two tag stations in the travelled arm. Only a shift by one now returns the tag to idle. The [independent check](test_landmark.py) uses that native column and the sharp electrodes. Tag momentum is measured in phase per circuit step. Physical momentum transferred to a freely recoiling target has no calibration here.

| Probe | Target | Radius 0 | 1 | 2 | 3 | 4 | 5 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 7 | Neutral | 0 | 28 | −2 | −18 | −8 | 0 |
| 9 | Neutral | 0 | 32 | 4 | −22 | −12 | −2 |
| 7 | Positive | 0 | 40 | 28 | 9 | 4 | 0 |
| 9 | Positive | 0 | 38 | 25 | 11 | 6 | 1 |

Entries are in units of **e/81**. Both placements have a positive inner sum and negative exterior at cuts after either one or two links in the neutral class. At probe 9 the second ring alone remains positive. The positive class has two upper matches and the table averages them.

For the finite detector check each of the sixteen banks uses $2^{30}$ seeded multinomial trials of the calculated probabilities. The simulated first rings are 0.34172 and 0.39552 in units of e for the neutral class. Each of the eleven reconstructed radii uses a signed cosine or sine score in [−1,1] per event. The probability of any score mean missing by 0.00015 or more is at most $352\exp(-2^{30}0.00015^2/2)<0.002$ by Hoeffding and a union bound over the sixteen banks and eleven radii. Propagating all four errors gives 0.0486 per radius for a neutral target and half that for a positive one. The counts are simulated. The exact material expectation and the outward cuts agree before sampling.

### Why the first ring has this sign

A match to the upper at site $i$ has probability 1/9. In that group each other site is a colour with charge +1/3. Each site of a different group has conditional mean −1/9. Thus an unordered pair in the same group contributes +6/81 to the addressed sum and a pair across groups contributes −2/81. On the two layouts the nearest-neighbour counts are (6,4) and (6,2). More generally any nine sites of maximum degree three span at most thirteen edges. If each of the three recovered triples is connected, at least six edges are internal. Consequently the first ring has charge at least 22/81 and its exterior at most −22/81 under the same conditional readings. [Lean checks](Landmark.lean) cover the count bound and score arithmetic. The joint preparation and moment values are inputs.

An upper marked on an independent copy gives zero at every radius of the neutral target. Keeping a path record removes the pointer contrast. A lower as the landmark instead gives −e at its own site. The detected signal is a correlation between weak and electric readings on the same copy. The [guided exit](../../row_13/uniform_release/FEEDBACK.md) also shows that resolving individual labels can change the evidence for binding. The release witness is measured on separate copies.

**A centre chosen without seeing the charge.** Following independent review, locate all three weak holders by their weak label alone. Minimize the sum of squared link distances to them over the nine occupied sites, splitting ties equally. Now the neutral charge within one link, including the centre, is **−11/81 and −13/486** in units of e. This opposite sign is possible even when the centre rule sees neither upper nor lower. A physical profile requires evidence identifying which centre a freely recoiling target selects.

## How much work remains when the outside probe is removed?

Subtracting the mean field of the charged preparation would erase part of the target itself. Use instead a separate negative stock starting at the probe address. On independent preparations move it to each of the 80 owners, weighted equally as the origins of the complete catalogue. A compensating three-colour source can occupy any three other sites. The transfer interchanges only the endpoints and restores all intermediate stocks. A negative stock moving into a vacancy changes each traversed link by three raw units in the forward orientation. An upper writes zero. All these columns are checked on the same enrolled links. The reference is a comparison of records on separate copies. It requires no fractional stock to be placed at every site.

Average over spanning trees before squaring. There are 54,986,304,728,324,849,124 trees. The following finite evaluation avoids drawing them. Orient the incidence $D$ outward. With probe $p$ and destination $a$, the mean oriented current has divergence $3(e_p-e_a)$. To see why it is a gradient, delete a traversed edge from the tree. This leaves a two-component forest separating $p$ and $a$. Conversely every such forest contributes the signed cut between the two parts, one possible tree per added crossing. Each cut is the gradient of the indicator of the side containing $p$. Summing gives a gradient, unique at that divergence. The grounded Laplacian minor counts trees and its inverse gives the exact path averages. The [calibration](calibrate.py) verifies all 80 divergences and records the signed sums on all 105 links. A separate [small-graph check](test_landmark.py) enumerates the trees directly.

Write $J$ for the resulting mean correction, with divergence $3(e_p-\mathbf1/80)$. Add it to each positive-class field displacement. The neutral correction vanishes. For the full [released work](../paired_work/FULL.md) the change in mean positive work is

$$
\Delta W = \frac{\lVert J\rVert^2+2\langle E\rangle\cdot J}{18}.
$$

The magnetic cross term with $J$ vanishes because every face circulation has zero divergence. The same applies to every later free face step. The measured outward cuts therefore suffice for the cross term. All transverse work and the positive target's own steady field relative to the common return remain.

| Probe | Raw neutral minus positive | Probe correction $\lVert J\rVert^2/18$ | Cross term | Corrected neutral minus positive | Retained positive mean gradient work |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7 | −0.168886 | 0.455447 | −0.677952 | +0.053619 | 0.166223 |
| 9 | +0.008588 | 0.397285 | −0.455589 | +0.066892 | 0.155159 |

The corrected **gradient** result is independent of the probe's location on all 71 available sites for each layout. The complete released results include the small residual specific to each actual delivery. Equal destination weights implement a linear reference that vanishes on a uniform charge column. Any two linear meters agreeing on every balanced column and vanishing on constants agree everywhere by subtracting that column's mean. [Finite proof](Landmark.lean). Equal weighting is a choice of measurement.

An error of total variation $t$ in the weights changes the mean work by at most $t(\max V-\min V)/3+t^2\max R/2$, where $V$ is the corrected mean potential in raw thirds and $R$ is pair resistance. The linear bound follows by moving at most $t$ probability between extrema. The squared term follows by writing the change as a mixture of pair transfers of total weight $t$ and using convexity of squared norm. At $t=1/80$ both gaps remain positive by more than 0.0457. Restricting the reference to destinations at least two links from the target gives **−0.021476 and −0.017732**. A different experimental definition of the return still matters.

**A second choice of what to average.** An independent review proposed retaining each destination in the energy record. Still average over trees at fixed destination $a$, then square $E+J_a$ and pool the 80 work readings. This adds $\mathbb E_a\|J_a-J\|^2/18$ to the positive work. The centred destination indicators have covariance $(I-\mathbf{1}\mathbf{1}^T/80)/80$. With $L=DD^T$ this gives $\mathrm{tr}(L^+)/160=0.532072245208$ using the inverse on balanced columns. Direct evaluation at all destinations confirms neutral minus positive gaps of **−0.478453 and −0.465181**. The first procedure treats the ensemble mean as the calibrated background. The second includes the work of the destination-dependent field. Both are comparisons of the same records. A delivered single tree path can carry additional circulation.

Physical rest energy requires a comparison which selects the reference independently, includes the material and apparatus ledger, and identifies the same freely weighed light-flavour objects. The present comparison subtracts calibrated field readings. Neither a release of the whole system into identified decay products nor an inertia measurement follows from it.

## Replay

From the RER root with NumPy, SciPy, SymPy, NetworkX, Node, the sibling Collider and the project Lean environment, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.neutral_landmark
OPENBLAS_NUM_THREADS=1 python3 -B -m "$m.measure"
OPENBLAS_NUM_THREADS=1 python3 -B -m unittest "$m.test_landmark"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_14/neutral_landmark/Landmark.lean)
~~~

Use `--archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"` on the first command for the independent check of enrolment. The [reader](measure.py) verifies the local archive, manifest, source and released-work digests. Only `--create` can create a missing receipt. The two controls suggested at review were added after the original design. Their replay preserved every earlier count and reading.
