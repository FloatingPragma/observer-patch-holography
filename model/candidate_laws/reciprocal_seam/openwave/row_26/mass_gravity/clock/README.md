# Can two clocks weigh the three reservoir preparations?

The three reversible preparations have **one common final source**. In the first preparation the vacancy starts at a reservoir with one enrolled contact, in the second at a reservoir with two, and in the third at a reservoir with three. Each tour returns the vacancy to the same guard and restores the intermediate stocks and signed fields. The energy changes $+33/2,+8,-1/2$ refer to three distinct starting preparations. A distant observer therefore needs to compare each starting source with the common finish. Three measurements after the tours alone would discard the distinguishing information. [Original source preparation](../../guard_reconstruction/JOINT_EXTERIOR.md) · [New readings, controls and release manifest hashes](result.json)

## What the three source readings mean

On the complete Level 2 sphere the guard is 304. On the two Level 202 cuts it is 1597173357. We reconstructed each starting source on the archived enrolled contacts using the registered repair and neutral exchange terms. For each of four birth orientations, all three tours finish with exactly the same material, pointer, collar and amplitude records. This statement concerns the specified present source interface. The experimenter can still tell the operations apart by keeping their histories. On each cut the comparison covers $4\times3\times16=192$ branch entries. Each before/after comparison separately preserves the joint electric charge, seam and collar distribution. The existing fixed electric pulse reader consequently cannot distinguish these differences. [Reconstruction](readout.py) · [Finite electric-detector implication](../../guard_reconstruction/ExteriorBalance.lean)

## A material hand that can see the source

At each reservoir $U$, two neighbours $V,W$ make a clock on fresh replicas. The three Level 202 receiver pairs $(V,W)$ are (1597173332, 1597173364), (1597173355, 1597173353) and (1597173372, 1597173361). In this commissioned test only the bonds $U$–$V$ and $V$–$W$ are open. On the second bond put a neutral vacancy and a neutral upper single. Call their orientations $L$ and $R$. Prepare either $L$ or the equal in-phase superposition. The observer reads the signed quadrature $Y=2\operatorname{Im}(a_L^*a_R)$, summing over the unseen reservoir stock. The two quadrature outcomes can be read by a quarter-turn exchange on $V$–$W$ followed by a sharp orientation comparison after the source contact is parked. A pair with two equal stocks contributes zero. The calculation keeps that outcome.

The two registered material terms are $8(\Delta\mathrm{load})^2$ and the odd exchange projector $(1-S)/2$. All stocks used by the clock carry equal electric charge. At release the signed slopes from $i[H,Y]$ are

| Stock at $U$ | Clock prepared in $L$ | Clock prepared in phase | In-phase reading at exposure 1/64 |
| --- | ---: | ---: | ---: |
| Vacancy | 1 | $-17/2$ | $-0.132414064210$ |
| Upper single | 1 | $+17/2$ | $+0.132414064210$ |
| Park the source contact, either stock | 1 | 0 | 0 |

The slopes are exact predictions in exchange-exposure units. Direct twelfth-order unitary evolution bounds the displayed finite quadrature errors below $10^{-9}$. Selecting a different native clock gain would multiply both slopes by the same factor. Their ratio changes sign. This source changes the material transition itself. Comparing each starting source with the finish changes the in-phase slope by 17 at the corresponding reservoir and by zero at the other two. A paused contact removes the contrast while preserving the clock's ordinary response to the localized preparation.

The same reading **does weigh a material contribution**. The diagonal cost of one unlike, charge-matched contact on these preparations is half the 17-unit slope difference. Multiply its $17/2$ units by the number of enrolled contacts lost at the reservoir and subtract that loss from the independently measured 25-unit gain at the guard. This predicts the entire signed material work in all three arms and all four birth orientations, verified against the full material budget. The clock itself is a fresh measurement near the source. Its internal exposure and contact-dependent shift supply no exterior proper-time rate.

## One four-reading test for gravity

For a separately verified static spherical vacuum exterior take two supported observers at unchanged, distinct areal radii $a<b$. Use $c=1$ and let $\mu$ be the exterior mass length. For two copies of the same identified outgoing signal write $x=(\Delta\tau_B/\Delta\tau_A)^2=(1-2\mu/b)/(1-2\mu/a)$. Each interval is read locally. This formula requires transfers on a common stationary branch, qualified clocks and radii outside the support. Clocks sharing a programmed rate can give $x=1$ on every trial.

Write $W_F=0$ for the common finish and $W_1=33/2$, $W_2=8$, $W_3=-1/2$ for the *gains from each start*. If stationary preparations, including the supports, give complete active-energy differences at one positive gain $g$, their starting masses satisfy $\mu_i=\mu_F-gW_i$. Hence $x_i$ is a fractional-linear function of $W_i$. The four observed squared period ratios must obey

$$\frac{(x_F-x_2)(x_1-x_3)}{(x_F-x_3)(x_1-x_2)}
=\frac{(0-8)(33/2+1/2)}{(0+1/2)(33/2-8)}=-32.$$

With $a<b$ the required ordering is $x_1<x_2<x_F<x_3$. The comparison uses no fitted strength, absolute radius or initial mass. It still assumes the radii stay fixed between arms. If the denominator is unresolved, equal readings cannot be scored as a pass. Set $d=x_1-x_F$ and $e=x_2-x_F$. The first three comparisons predict the fourth as $x_F+de/[e-32(d-e)]$. A pass would test proportional mass differences and the stated geometry together. The absolute gain needs an independent ordinary calibration. Different propagation laws can also fit a finite set of clock readings. [Lean cross-product and shared-rate identities](ClockMass.lean)

A synthetic positive control used the existing [spherical-dust timing apparatus](../../radial_clock_ruler/README.md), radii 2 and 4, final mass length $1/6$ and a declared gain $1/132$. It independently integrated the clock and radial light records. Including two bins of error on each received and emitted interval gives a cross-ratio in **[−32.002378, −31.997677]**. Three timing comparisons predicted the fourth squared interval ratio in **[1.1027396014, 1.1027398595]**. The fourth clock reading gave **[1.1027396419, 1.1027398142]**. Reversing just the final energy difference in that arm gave **[1.0972849706, 1.0972851423]**, outside the prediction. These four-source timings are from the control construction.

On Reciprocal Seam the existing electric hands have unresolved differences, and the new material hands resolve changes of their own transition frequencies. Establishing a common supported clock comparison sensitive to the complete stationary source remains the physical premise. The six-site vacancy spreads on release. Stabilizing it with work-accounted supports, or bounding the time-averaged stresses and exterior changes, is essential to this static interpretation. A theorem closing that premise could supply the exterior reading without a direct local pull measurement.

A remote two-site vacancy counter now identifies the starting reservoir outside all three source contact sets. A separately calibrated exchange-phase reference times the comparison. Two other reporter preparations give different readings even when the first hand is matched. [Remote clock and sharp coincidence experiment](remote.md)
## Replay

From the research root with the release mounted, run

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.clock.readout
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_gravity/clock/ClockMass.lean)
~~~

The three run-manifest SHA-256 digests and the two source-receipt hashes are in [result.json](result.json). The Level 2 material arrays are checked against their archive hashes. The Level 202 reader checks the manifest and array extents and the local endpoints of each enrolled contact. The two cuts agree independently on the named arms. The two-link hand uses the native swap and material generator with controlled exposure. These computations reuse the original preparation code and are reproducible calculations on named observer interfaces.
