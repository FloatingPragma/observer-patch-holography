# Does each material step have the same length?

**Yes for a ruler that agrees with the measured direction of mean current.** P, V and W can compare that direction with independent arrival counts. No length, common gain between homes or light speed enters the measurement. With PV chosen as one, two further comparisons at X and Y place all nine lengths between .99915 and 1.00085 before requiring a closed route. The finite current identity gives exact equality in this class of rulers. If independent gains per direction are allowed, the relative scales can change.

[Signed readings](arm_lengths_signs.json) · [Reconstruction](arm_lengths.json) · [Reader](arm_lengths.py) · [Finite identities](ArmLengths.lean) · [Independent checks](test_arm_lengths.py) · [Local arm comparisons](local_axes.md)

## What is supplied?

Use Reciprocal Seam v4, Level 202, release **20261203-electric-seams-v1**, run **level202-r3000**, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The [six-ring chart](phase_chart.json) has SHA-256 1915765265cbfa72a7f72335c40ed8d6e82d2fa953276f256d2bf4e62d9a2310. It supplies contacts, face supports and the calibration of a terminal quadrature. The signed and destination counts are simulated follow-ups, seed 20261216503.

Use the [split extension](../../openwave/joint_field/ACTION.md), balancing stocks and repeatable stops of the [joint passage](joint_passage.md). The material arms and the carrier inner products come from the separate [endpoint survey](local_axes.json). The normalized arm directions at a home are independent. The least eigenvalue of the trivalent Gram stays above .105 after the count error. The reader also recovers the arm pairing on the alternate YT contact from the [reciprocal response and arrival records](compass_signals.json), without using any distances from that construction.

The three launch centres are P (1549354416), V (1549354372), W (1549354392). Reserve X (1549365832) and Y (1549365860). A launch opens one incident contact selected privately on each copy. At P, V, W and X use the X tree. At Y use its alternate with YT opened and XT omitted. These acquisitions each use a single complete split pair on the calibrated local protocol. No time conversion enters the ratios. The longer trial starts at P and uses the first three native groups. A separate cohort stops after each complete group. The continuing copies undergo no read or marking on the way. The experiment concerns 2a and 2b below, with no claim about substrate persistence.

## 2a · A direction from the terminal readings

At an outward contact let \(E\) be the initial electric reading. Measure the final quadrature
\[
 Q=E_{\rm final}-h(CA^{-1}\Phi_{\rm final})_e,\qquad h=1/3 .
\]
The joint linear quadrature with its relative electric and magnetic gains is supplied apparatus. Its signed tests act after both factors. The observable uses the same local signed arm orientation throughout. Pulling Q back through the last shear gives the electric observable after the first factor. No measurement between the factors is required.

The first factor preserves \(E_e+N_{\rm far}\) when this contact is active. Its swap decreases the outgoing electric coordinate by one and increases far occupancy by one. On inactivity \(E_e\) stays fixed. Thus for an initially empty far site the unconditional loss \(J_e=\langle E_e\rangle-\langle Q_e\rangle\) equals the arrival probability \(p_e\), including the chance that this arm was selected. This is exact, regardless of detuning. Quiet and occupied alternatives both count. In a general visit use signed net gain in far occupancy. Detector signs and terminal site counts come from separate copies.

**Finite readout.** At \(s=1/32\) use three harmonic settings. Let \(d_k\) be the initial minus final sine mean at \(ks\), divided by \(2\sin(ks/2)\). For input \(e\), the transmitted component of this difference gives \(\cos(ks(e-1/2))\). With weights \(3/2,-3/5,1/10\), the response is
\[
 \widehat J=\mathbb E[p(e)F(s(e-1/2))],\qquad
 1-F(x)=\tfrac25(1-\cos x)^3.
\]
Here \(p(e)\) includes all the probabilities of launch and transfer conditional on that reading. At each step tested the far site is vacant initially, so a resolved electric value contributes either the unshifted coordinate or a shift by one. The identity holds even after an earlier exchange on the preparation. Different endpoints then contribute incoherently to this diagonal reading. The missing positive term lies between zero and the initial mean of \(1-F\), measured by three cosine tests. Its largest upper bound among the isolated trials is .00000448. Sine gains use rational alternating-series bounds.

## 2b · What fixes the scale?

Let \(u_i\) be the local unit bearings. Use the direction of the measured signed current \(\sum_i J_i u_i\) as the bearing of the ensemble's mean motion. This is the operational calibration premise. All arms share a charge scale at the station. Allow an unknown positive gain for each whole comparison. Then any proposed lengths \(l_i\) must satisfy
\[
 \sum_i p_i l_i u_i=\lambda\sum_i J_i u_i .
\]
Independence gives \(l_i/l_j=J_i p_j/(J_j p_i)\) when both arrival frequencies are positive. The current identity forces all lengths at the station to coincide. A missing arm leaves its length open. Under an arbitrary gain per arm an anisotropic stretch can be cancelled by rescaling the corresponding reading. The experiment fixes the material ruler in the stated class. It does not independently calibrate optical units or the metric response to gravity.

One mixture at each of P, V and W fixes seven lengths by sharing PV and PW on reversal. Call the PK, PV, PW bearings \(a,b,c\). The two routes from P to T have directions \(b,-a,c\) and \(c,-a,b\). Closing the routes requires \(l_{VX}=l_{WY}\), \(l_{YT}=l_{PV}\), \(l_{XT}=l_{PW}\). Use the reserved X and Y mixtures, each with two exposed arms, to measure the last two lengths before requiring closure.

| Contact | Predicted using closure and the first three launches | Independent relative length |
|---|---|---|
| XT | [.9996614, 1.0003647] | [.9995005, 1.0004932] |
| YT | [1, 1] | [.9991522, 1.0008481] |

The sum of the absolute residuals on the three components is below .00267 in units of PV. On each of five further mixtures use just the new currents and the first measured relative lengths. Normalize \(J_i/l_i\) to forecast the relative frequencies of destinations among arrivals. All five checks agree within .000411 including errors. Lengthening any single active arm by five percent separates the prediction and reading by more than .00752 on at least one bin. Using the first destination list on the second mixture misses by more than .299. The reader never uses the private mixture weights in the prediction.

### A separate test of addition

Release from P through PK, PV and then PW with VX, with the last two disjoint. The field changes between visits. Use the difference from the preceding stop's electric comparison to the next stop's Q comparison, each measured on fresh copies. The test includes the second leg VX. Conservation makes the final population change at any site the sum of signed incoming transfers. Multiply by any coordinate and sum over sites. Each link \(i\to j\) contributes the difference \(x_j-x_i\) times its signed current. The resulting change of centroid adds over successive releases without assigning a trajectory between stops.

In unit material steps the predicted coefficients of the change are \(J_{PK}-J_{VX},J_{PV},J_{PW}\). Terminal frequencies measured separately give \(p_K-p_X,p_V+p_X,p_W\). The largest discrepancy including error is .0000415 or less. The five site frequencies agree within .000063. Treating final E as Q in the same estimator misses one population by more than .481. Increasing just the second leg by five percent after calibration changes a centroid coefficient by over .00620 beyond the error.

### Why loops alone leave a freedom

The [chart](phase_chart.json) gives an independent structural check. Relative to the three registered arms at P, increment one signed integer coordinate along each live contact between recorded stations. A spanning tree fixes 772 distinct words. All 975 links agree with their differences, so all 204 independent cycles close separately in each family. Stretching the three families by any three positive factors preserves every closure and every individual bearing. The word rank is three, yet 386 sites have coefficient sum zero and 386 have sum one. This two-plane structure on the registration is compatible with a three-dimensional finite span. It gives no large-scale three-dimensional volume law.

## Accuracy and replay

Use \(2^{52}\) simulated attempts per setting. For 323 frequency entries the allowance \(8\,10^{-8}\) each includes \(3\,10^{-9}\) for integration and \(10^{-12}\) for probability rounding. The remaining sampling exception is below \(5\,10^{-21}\) by a binwise Hoeffding bound and a union bound. The resulting intervals are propagated with rational arithmetic.

For a single exposure the generator integrates the actual two-sector exponential over the incoming electric coordinate with mean zero or one and variance 18. It uses 36 Hermite nodes on \(e=\mu+6x\). Up to a scalar, the generator's linear slope has norm \(6/108\). Differentiating the unitary by ordered insertion bounds its derivative of order n by this norm to the power n. The product rule for the outgoing test and the two unitary factors then gives \((12/108+6ks)^n\). The normalized Hermite remainder is below \(4\,10^{-86}\) from the derivative of order 72 times \(36!/(2^{36}72!)\) in exact arithmetic.

The longer trial uses the [ordered coherent integral](joint_passage.md). The same six-node remainder with at most six variables is below \(9.23\,10^{-10}\) for a terminal characteristic. Summing at most five and converting to binary frequencies costs less than \(3\,10^{-9}\). The [tests](test_arm_lengths.py) check the norm limits, an independent adaptive integral, terminal occupancy and the separate forward calculation of all three final-arm sine settings before, after and with the shear removed. The [Lean identities](ArmLengths.lean) cover conservation, the spectral bracket, the bearing theorem, the scale ambiguity, closure and the sum over the incidence matrix. Numerical and apparatus premises remain separate.

Run from RER

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/arm_lengths_signs.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.arm_lengths
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_arm_lengths.py
```
