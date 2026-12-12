# Which part of the electric work is larger for the neutral target?

On the same nine sites with the same outside probe address, independently prepared neutral copies differ from one another more than positive copies do. This gives a **positive contribution to neutral minus positive electric work** on both tested layouts. The total work goes in opposite directions on the two layouts.

| Probe | Neutral fluctuation work | Positive fluctuation work | Difference | Difference in total work |
| --- | ---: | ---: | ---: | ---: |
| 7 | 0.580543253 | 0.360701094 | +0.219842159 | −0.168885967 |
| 9 | 0.601603569 | 0.379552791 | +0.222050778 | +0.008587923 |

These are calculated means in field work units at release on the complete Level 1 sphere. The two arrangements exchange owners 7 and 9 between the probe and the first group. One cannot assign the subtracted steady field entirely to the probe. It includes the positive target's own field. A mass comparison needs an independent energy reference and the matter contribution, or a calibrated recoil. **OW-14 is Open.**

[Design](DESIGN.md) · [Exact electric comparison](work.json) · [Finite implications](Connected.lean) · [Independent calculation of the released field](FULL.md) · [Two local repairs before redistribution](../partner_profile/README.md)

## One comparison on two copies

At the end of the [release programme](../../row_13/uniform_release/readings.json) the 80 owners compare their signed outward sums in thirds of a charge. Peers confirm opposite readings along every link. Use separate runs conditioned on the outside probe reading upper for a neutral core and lower for a positive core. Hold the layout, calendar and programme fixed within each comparison. The [source record](../../row_13/uniform_source/readings.json) gives a weight of 1/108 per selected port and probe class given the prepared tips and two services. The coherent source, delivered layouts, calibrations and fresh copies are supplied. No random sample of the natural abundances is involved.

On a pair of independent copies in one class subtract their outward sums. Compute the least squared electric field with those differences as divergences. Divide its squared length by 36 and average over pairs. This is half the mean work of the difference, equal to the mean work minus the work of the mean by independence. A fixed common offset cancels. All 6,561 ordered pairs per class and layout enter the [calculation](compare.py). They require only the 81 charge words and their probabilities. At fixed source positions Gauss conservation carries the cut comparison through free field updates.

## What the pair products force

The ten readings sum to zero. Three groups each have two colours of +1 and a weak reading of 0 or −3. In the neutral class one group has 0 at its weak site. In the positive class one has −3. The distinguished group is uniform and its identity is independent of the three uniform weak positions. Every core site has mean zero in the neutral class, +1/3 in the positive class, in raw thirds. The probe reads 0 or −3 respectively. The neutral **mean** profile therefore vanishes at every site in this preparation.

| Pair | Count | Neutral product | Positive product | Neutral covariance | Positive covariance |
| --- | ---: | ---: | ---: | ---: | ---: |
| Same group | 9 | −1 | −1/3 | −1 | −4/9 |
| Different groups | 27 | −1/9 | 0 | −1/9 | −1/9 |
| Includes probe | 9 | 0 | −1 | 0 | 0 |

Use the calibrated incidence matrix of the 105 links. For unit outward sums at i and −1 at j let Rᵢⱼ be the squared norm of the minimum field. It is positive because the divergences differ. Expanding the squared norm of a linear combination and using zero total charge gives gradient work equal to the negative sum of Rᵢⱼ times the charge products over unordered pairs, divided by 18. Subtracting the work of the mean replaces each product by its covariance. Write A, B and P for the three respective sums of Rᵢⱼ in the table. The neutral excess is therefore

* **5A/162** in fluctuations, strictly positive on every connected graph with distinct addresses and these records.
* **(2A/3 + B/9 − P)/18** in total gradient work. Moving the probe changes P. Among all 71 unused addresses this second difference is positive at none for the first footprint and one for the second.

With absolute errors up to 0.001 on each of the 45 covariances per class, the first difference can lose at most (A+B+P)/9000. The [release record](../../row_13/uniform_release/readings.json) bounds the extra work in the non-gradient field. Orthogonality of gradients to zero-divergence currents and positivity of the residual quadratic put its centered work between zero and the measured mean excess. Even subtracting the entire positive excess and the covariance error leaves a difference above 0.214 on both arrangements. This tolerance treats the enrolment and work calibration as exact.

[Lean](Connected.lean) checks the neutral pair formula, centering, both group sums, the edge square identity and the residual variance and sign bounds given the measured moments, linear response and energy decomposition. [The full calculation](FULL.md) uses the actual field pulses and both displacement components. It agrees inside those bounds.

## How much of this sign depends on preparation?

Let X mark the three weak positions. Allow any common joint distribution of those positions independent of the uniform choice of distinguished group. At a core site in group i the charge is 1 − DᵢX, where D is 1 on an upper and 4 on a lower. Relative to the positive class the neutral class has mean D of 3 instead of 2. Its mean DᵢDⱼ is larger by 5 both for equal indices (11 versus 6) and distinct indices (8 versus 3). Consequently the core covariance difference equals **five times the covariance of X**. The probe is fixed within each class. For any fixed linear field reader the excess is five times the work variance of the position indicators in that reader. The gradient reader detects every nonconstant change since the number of marked positions stays fixed and the divergence recovers their differences. This extension follows by expansion. The Lean group formula above uses the tabulated moments.

Fixing the three weak positions makes the difference zero while preserving every regional charge probability. A mixture of sharp charge words also gives the positive signal with the same probabilities. Even disconnected groups can give it. The comparison measures the effect of fluctuating charge positions. It cannot identify binding, phase coherence or particle masses by itself.

## Reproduction

Release `20261203-electric-seams-v1`, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Both scripts bind input receipts by SHA-256. From the RER root with Python, SymPy, NetworkX and NumPy run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_14/paired_work
python -B "$d/compare.py"
python -B "$d/full.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Connected.lean")
~~~
