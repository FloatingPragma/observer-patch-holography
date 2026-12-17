# Resolution of the two material surveys

[Predictions and domain](README.md) · [Error calculation](survey.py) · [Bounds](survey.json)

All quoted residuals of the forward calculation are numerical. This page asks a separate question. If each reported probability is uncertain by at most ε = 10⁻⁶, do the observations force a third signed direction within this instrument class? Treat the release, detector references, assignments of ports and matches of clock records as fixed. No independence of errors is used. These are precision requirements, with no assumption about the attainable number of copies.

## 2a · A signed report

For a measured arrival probability p and two joint pass probabilities r and s, put z = (r−s)/p. Since |r−s| ≤ p, a change of at most ε in each input changes z by at most

    δ(p) = 3ε / (p−ε),     p > ε.

Half the difference of two answers obeys the same bound using the smaller p. The smallest arrival used is .06249813585. Thus δ < .00004801 throughout. For the separate test on the extreme polarization of i[J₂,J₀], the prediction of a planar motion is zero on every step if the first two noncollinear steps determine the plane and the two nulls are exact. The measured magnitude on the third step is .262865556. The following rank check allows errors on the first two steps as well.

## 2b · Rank and ranges

For each observer stack the three signed readings of each of the first three displacements as a row of B. The perturbation of B has operator norm at most 3δ by its Frobenius norm. Subtract this from the smallest singular value. The two lower bounds exceed .078 and .090 respectively. Any planar model with fixed linear directional responses has rank at most two, even if its detectors use different coordinates or signs. The signed responses exclude such a model under the stated error allowance. The measured slow band gives the upper bound.

Let C be the symmetric calibration Gram matrix, using the mean of opposite entries. Put γ = λmin(C) and h = 3δ(1). After allowing errors its smallest eigenvalue is at least γ−h, above .55 for 152 and .105 for 153. For a column y of summed signed answers the range is √(yᵀC⁻¹y). The change in y on any route is bounded by 4√3 δ. The inverse of the changed Gram matrix lies between C⁻¹/(1+h/γ) and C⁻¹/(1−h/γ) in quadratic form order. By the triangle inequality, using the four-unit maximum range,

    |change of range| ≤ 4√3 δ / √(γ−h) + 4[(1−h/γ)^(−1/2) − 1].

The two bounds are below .00049 and .00120. The smallest separation of nonadjacent sites exceeds 1.31. The one-unit upper bound on each contact therefore recovers the same four links for every admitted fit, given connectedness.

## 2b · Coordinate and velocity agreement

Remove the arbitrary orthogonal conventions of the frames by using symmetric positive square roots U = √C. For the change F = U′−U the identity U′F+FU = C′−C gives

    ||F|| ≤ h/(√γ+√(γ−h)) = f.

Indeed integrating exp(−tU′)(C′−C)exp(−tU) from zero to infinity solves this identity. Put l = √(γ−h), u = √λmax(C). An actual one-step vector has norm at most one. Applying U′⁻¹ to the changed measurement equation gives a displacement error bounded by e = (√3 δ + f)/l.

Let the two frames carry subscripts A and B. For the exchange calibration write H = U_A R U_Bᵀ, with R orthogonal. Given the nine measured cross responses, ||H′−H|| ≤ 3δ. Expand the difference of the two products, using the nominal R on the terms that change either frame. This gives

    ||R′−R|| ≤ [3δ + f_A u_B + (u_A+f_A) f_B] / (l_A l_B) = r.

The bounds are e_A < .000120, e_B < .000299 and r < .000706. A one-step mismatch in the two coordinate assignments changes by at most e_A+e_B+r(1+e_A), below .00113. The bound for a displacement of up to four steps from a common address is below .00450. For a fixed single crossing per recorded interval the same step bound applies to the change of recorded velocity. For a sum of steps divide the sum of the error allowances by the matched interval. The numerical comparison of the two nominal frames has residual below 10⁻¹¹.

An error in clock correspondence, a missed event or a change in coherent transport is outside these estimates. The transfer tests use the same orientation and detector calibration throughout. The bounds do not calibrate proper time or distance against an external apparatus.


## All holders in a complete component

What would suffice to separate a nearly flat chart from an exactly flat one? Two checks use different assumptions. Both condition on correct contact identities, pilot matching and signs, matched copies, the same fixed point rule, and undisturbed readings of the face signals. No detector precision is inferred from the floating point residuals.

### Exact comparisons on the declared port alphabet

The calibrated signs on the twelve ports lie in {−1, −1/√5, 1/√5, 1}. Their minimum separation exceeds .55. The [test](test_motion.py) independently checks the value at every pair by the number of cell seams between the ports. The normalized hand response agrees on all pairs. An absolute error below .27 on a signed value identifies its class under this hypothesis. For a face with k corners the three possible first differences are 0 and ±2/k. An error less than 1/k on the difference distinguishes the classes.

The last three columns of [the positions file](sites.csv) store proposed signed readings in the relay pilot directions 5, 8, 9, translated to place observer 0 at the origin and multiplied by S = 10¹³. Each integer column g represents g/S. These three readings are projections onto unit directions, before solving for an orthonormal frame. The test uses the following integer inequalities.

* Enclose S/√5 between k and k+1 by squaring. Using k for the magnitude, form the integer approximation w of twice S times each raw edge response d. Its entrywise error is at most two.
* Let B have rows with −1 at the source and +1 at the target. The exact solution satisfies BᵀBx = Bᵀd. The sum of absolute residuals on the non-origin vertices of the rounded column is bounded by (‖Bᵀ(2Bg−w)‖₁ + 4m)/(2S), omitting the origin and allowing both endpoints for each of the m links.
* Put u = g/S−x. With u zero at the origin, summing along a shortest contact path and applying Cauchy–Schwarz gives ‖u‖∞² ≤ H ‖Bu‖₂², where H is the largest contact distance from the origin. The right side is at most H ‖u‖∞ ‖BᵀBu‖₁. This proves the error bound. The maximum over the four saved charts is below 2 × 10⁻⁷ per signed coordinate.
* Subtract twice this error from the closest pair separation in the maximum norm. Sort by the first coordinate and skip pairs only if their first-coordinate difference already rules out a smaller minimum. A separation in a unit projection is a lower bound on spatial distance.
* On the first three non-origin holders let M be the largest absolute entry and e the error, both in integer units. Subtract 6[(M+e)³−M³] from the absolute determinant of these three rows before dividing by S³. The bound expands the six triple products. The resulting lower bound exceeds .002 on each chart. In a plane this determinant would vanish in any three linear probes.

[Verifier](separation.py) · [Checks on the saved grid, the archived distances and a fresh solve](test_network.py)

### Continuous errors without assigning a reading to a discrete class

Fix the recovered set of closed currents. For an edge error at most δ in one signed direction, the error vector across edges has Euclidean norm at most √m δ. The orthogonal projection onto the stable readings cannot increase it. Summing along a path from observer 0 then bounds each recovered projection error by √(Hm) δ.

For example, allow ±10⁻⁷ on each raw colour probability and keep the pilot directions fixed. Then δ ≤ 2 × 10⁻⁷. The largest √(Hm) is below 804, so each translated projection changes by less than .000161. A pair separation can shrink by at most .000322. The matrix of the three non-origin holders can change by at most .000483 in spectral norm. Its least singular value exceeds .0038 on every chart. These margins preserve distinct positions and exclude a plane. A change in pilot directions, a missed contact, or an uncertain calibration of the face law needs a separate error calculation.

