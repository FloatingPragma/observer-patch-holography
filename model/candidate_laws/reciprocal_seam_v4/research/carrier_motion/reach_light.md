# A late response explained by a measured cancellation

**2a · Reading.** Launch on Y2. At holder 5 compare its readings on 56, 54 and 5Z. The two nonzero contributions to 56 at the second stop have opposite signs. The third response is \(-1/162\). Both the missing response and the later one are predictable with 56 withheld as a detector and as a drive. Two signed comparisons calibrate any normalized linear receiver on these three contacts.

**2b · Range test.** In the [wide comparison](pace_light.md) an advance of .02 appointments fits all bins. Selecting one contact at each end exposes a failure that even arbitrary signed local advances cannot remove. Four ordered pairs and their reversals exclude a nondecreasing point travel law with one common location fraction for launch and another for detection along each oriented contact. The finite result explains the timing failure by a signed comparison. The experiment supplies neither physical travel time nor a point detector.

[Receipt](reach_light.json) · [Calculation](reach_light.py) · [Independent checks](reach_light_test.py) · [Lean](ReachLight.lean)

## One contact per setting

This is a simulated follow-up on entry 1235 of release 20261203-electric-seams-v1, campaign 20261213-v4-r13952-01, seed 2026120202. Manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. Use the [bounded extract](dial_window.json), ten holders and the matched appointments of the [earlier field comparison](dial_field.py). The campaign supplies the contacts. The fresh-copy preparations, readout, common normalization and stop protocol are supplied. A field update counts one comparison opportunity. It has no established conversion into elapsed proper time.

Orient contacts from 135YW to 246XZ. The same link is read at both ends with opposite signs. On fresh copies use the magnetic displacement \(A^{-1}C^\top f\) per unit drive on one oriented link \(f\), and read the electric change on one link after blank subtraction. Each of the ten drives has exactly two incident faces. Any linear combination of these ten magnetic drives has zero area-weighted sum. Two faces are therefore minimal among nonzero displacements in their span. More general preparations are outside this argument.

Write \(P=CA^{-1}C^\top/3\). The first signed response is \(H_1=P\), the initial one \(H_0=0\). The face update gives
\[
               H_{n+1}=2H_n-H_{n-1}-H_nP/3.
\]
In the measured aperture comparisons the smallest nonzero amplitude among the three stops is \(1/486\). An absolute error strictly below \(1/972\) per normalized entry preserves onset at threshold \(1/972\). Numerical values here are exact signal calculations. This bound classifies direct responses and does not cover arbitrary gain or noise in a reconstructed convolution.

## Forecast before opening 56

Both rows and columns of the transverse response sum to zero on the three outward links at 5. Mask the 56 row and column even in the calibration. Restore both by negating the sum of 54 and 5Z. On Y2 launch the prompt triple at 5 is \((0,-1/3,1/3)\). The only nonzero products in \((P^2)_{Y2,56}\) come through 54 and 5Z. They are \(1/9,-1/9\). At the second appointment the two paths cancel.

Now use the signed earlier readings on the ten other seams around 56's two faces. Their stop-two contraction with the restored 56 column of \(P\) is \(1/54\). Hence the third 56 reading is \(-1/162\). The receipt gives the ten indices, their enrolled endpoints and exact numerators. Its blind calculation obtains these earlier readings from the prompt row and the known one-step update. An independent first-order update checks the ten entries directly. Replacing *both* 56 records with arbitrary numbers leaves the forecast unchanged. Erasing the prompt 54 signal breaks the calibration.

For an independent preparation use the difference of two X-rooted tree placements at the ends of the launching contact. The initial difference is one oriented electric link. The successive increments of its electric response are \(-H_n/3\), by the same recursion and initial step. Thus the first nonzero change has the earlier onset and a further signed factor \(-1/3\). Four direct placement contrasts verify this prediction.

## Which angular aperture?

A signed linear receiver at 5 uses weights \(a,b,c\) on 56,54,5Z. Set \(a+b+c=1\) by convention. The stop-one Y2 and stop-two 3X responses of these arms are \((0,-1,1)/3\) and \((-3,1,2)/81\). Their receiver readings \(y,x\) give
\[
 b=(81x+3-15y)/9,\qquad c=b+3y,\qquad a=1-b-c.
\]
The receipt checks three individual arms, the equal average and a signed mask. Without normalization the weights remain ambiguous by an equal shift on every arm. That direction is invisible at all stops.

**A prediction without normalization.** Use only arms 54 and 5Z to calibrate the third Y2 response as a linear combination of these pilots. The two columns \((-1,1)/3,(1,2)/81\) are independent. Their measured combination at stop three is \((-35,38)/486\), so every fixed signed linear receiver at 5 has third Y2 response
\[
                   z=2y/9+x/6 .
\]
This follows on the remaining arm by zero divergence, then on all masks by linearity. The held 56 pilots \(y=0,x=-1/27\) predict \(-1/162\) again. For exact coefficients an absolute error at most \(\epsilon\) in each pilot contributes at most \(7\epsilon/18\) to this prediction. The separate inversion of the normalized weights can amplify those errors by up to \(55/3\) on an individual coefficient. The same signed receiver must be used throughout.

Suppose the effective sampling location lies at the same fraction \(v\) along each arm from 5. For the [calibrated unit axes](pace_band.json) with pairwise inner product \(-g\), the squared first moment of the signed mask about 5 is
\[
 v^2\left[H+(1+g)\sum_{i=1}^3(w_i-1/3)^2\right],
 \qquad H=(1-2g)/3.
\]
Here \(w=(a,b,c)\). The equal mask is dark. Preserving \(y=-1/3\) requires the sum of squares to be at least \(1/2\), attained by \((1/3,5/6,-1/6)\). This constrains a spatial model for the measured angular aperture. The field measurements alone leave \(v\) unspecified.

## A four-pair test independent of local advances

| Launch | 56 first stop | 54 first stop |
| --- | ---: | ---: |
| Y2 | 3 | 1 |
| 3X | 2 | 2 |

Reversal transposes the table. Let \(u,v\) be unknown common launch and readout fractions from the first named end in the orientation above. Use the transposed reverse experiment if necessary to have \(0\le u\le v\le1\). The [private turns](pace_turns.json) at X and 1 separately recover the same material coordinates. For squared ranges in the displayed order \((a,b;c,d)\), substitution gives \(c-a=2(1+g)u,\ b-d=2(1+g)(v-u)\). The replay checks each coefficient of these quadratics on a three-by-three interpolation grid. A private relabelling of each entire turn menu preserves the comparison. Reversing a single contact polarity fails it.

For any nondecreasing function of squared range plus any launch and receiver offsets, the diagonal sum cannot exceed the other sum. In matched bins \((k-1,k]\), it exceeds three while the other sum is at most three. Four directed comparisons are minimal for this offset test on a rectangular table. A forest of three or fewer entries can always be fitted by assigning offsets successively from a chosen root in each component. Unrestricted path effects, independently varying fractional positions or unknown clock rates are outside the exclusion.

## Cross-check on the full panel

Connect two contacts when their prompt response is nonzero. For each distinct pair count the fewest such links needed to join them. On all 45 pairs this integer agrees with the largest wide onset between their two endpoint sets. Conversely, minimizing over contacts incident at each of two distinct holders reproduces all 45 wide onsets. A shared contact counts as one response. These identities on this registration supply a check on the aperture comparison. The intermediate paths have no assigned physical travel time.

Actual narrow onsets match these counts in 41 cases. The remaining four are one stop later through cancellation. Multiplication of the ten-contact prompt matrix alone misclassifies one second-stop response, 56 to YZ. Adding the single enrolled seam 331 fixes the onset classification. Five additional seams suffice for the exact second-stop amplitudes on all 19 prompt zeros. Here indices refer to the sorted link list of this extract alone.

## Replay from RER

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.reach_light
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib -p no:cacheprovider "$k/reach_light_test.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/ReachLight.lean")
~~~
