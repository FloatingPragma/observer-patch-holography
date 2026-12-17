# One early measurement predicts the irregular return

**2a · Observer measurements and effective fields.** At the Level 202 contact between 1549354128 and 1549486176, a regular continuation misses five third readings at each end. A single charge makes six signed laps before the field is released. On fresh copies the observers compare the first change on the same 41 contacts used by the earlier survey. These measurements predict all twenty third readings within \(9.35\,10^{-7}\) at tolerance \(2.15\,10^{-5}\). The decoder has no list of surrounding areas.

**2b · Consensus.** The two homes use their own passive bridge readings, with one paired passive advance per free step as in the [material calibration](seam_ruler.md). Their predictions agree after reversing the shared contact to within \(1.80\,10^{-8}\). The full conclusion concerns a signed change at a matched stop. Speed on a long flight, the normal direction of a material trajectory and gravitational backreaction require further comparisons.

[Proof, N.148](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=355) · [First signs](seam_return_signs.json) · [Reader](seam_return.py) · [Predictions and third readings](seam_return.json) · [Independent propagation](test_seam_return.py) · [Finite identities](SeamReturn.lean)

## What the observers get to use

Use release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202. The run manifest has SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [contact registration](outer_chart.json) has SHA-256 `8d413b97cb24d774d0cdda00883ffb0134475c03c71730f48b72cb15ca95d0b3`. The archive supplies the contact support. Both the [earlier measurements](seam_ruler_signs.json) and this follow-up are simulated. The late discrepancy was known when the follow-up was designed. No coefficient was fitted to the late readings. The code separates those readings before the new inversion.

Use the same ten enrolled face tours, their shared edges and their orientations. The two faces of the receiving seam and all their neighbours must be represented. The free split action and the registration of these tours as faces are premises. The law assigns area by a positive integer count of six-port groups. The observers need this rule but no area values. They compare stopped copies with the charges held after booking. The one-step pilot uses a positive single from 1549354209. It retraces every approach and returns to its owner. Reversing the six circuits gives the opposite electric shift. Every outcome enters the comparison.

## A short derivation

Let \(V\) have the ten signed contact shifts as columns. Write \(K=V^\top V\) and \(u=V^\top\delta\) for the outward contact selected by \(\delta\). These are integer data. In the proof let \(S=CA^{-1}C^\top/9\) where \(C\) is full incidence and \(A\) is the positive area diagonal. A circuit starts with zero change of the magnetic reading. The free step transfers it by symmetric polynomials \(P_j(S)\), with \(P_{-1}=P_0=I\) and \(P_{j+1}-2P_j+P_{j-1}=-SP_j\). The ten home responses are \(y_j=V^\top P_j\delta\) by symmetry.

**Use the original stops through two.** Form \(g=u-y_1\) and \(h=y_2-3y_1+2u\). These equal \(V^\top S\delta\) and \(V^\top S^2\delta\). The first two vectors \(S\delta,S^2\delta\) are supported by the enrolled columns. With \(W\) the diagonal of their ten weights \(1/(9A_i)\),

\[
 K^{-1}g=Wu,\qquad K^{-1}h=WKWu.
\]

The first and second estimates lie within \(\epsilon,4\epsilon\) of \(Ku/9,K^2u/81\) at \(\epsilon=2\,10^{-5}\). The reader rounds \(10^7 K^{-1}\) to an integer matrix \(L\) and checks \(\|L\|_\infty/(10^7-\|LK-10^7I\|_\infty)<.678\) by integer products. A nonunit area on a component of \(u\) would move the first inverse reading by at least \(1/18\). Once those two coefficients are fixed, any nonunit area on a nonzero component of \(Ku\) would move the second by at least \(1/162\). Both gaps exceed twice the corresponding propagated errors. Thus the indicated coefficients are exact. Nothing about the unused area entries follows.

**Make one extra launch.** In the order of the original tour names the first home obtains \(q=Ku-7u=(1,1,-1,0,-1,0,1,-1,0,0)\). The opposite home obtains \(-q\). Subtracting \(7u\) cancels both central tours. The resulting six laps give

\[
 Vq=(81S^2-63S)\delta.
\]

**Sum the local readings.** For each directed contact in the union, calibrate its phase with one incident tour. Compare the two opposite preparations and the blank at the next paired stop. Sum with the signs of each tour to get \(z_1=V^\top P_1 Vq\). Then

\[
 y_3=u-6g+(5-7/9)h-(Kq-z_1)/81.
\]

In general \(z_j=81\Delta^2 y_j+63\Delta y_j\) for the centred second difference \(\Delta\). This follows by commuting \(P_j\) through \(S\). Thus one new reading of the composite at mark \(j\) and the original readings through \(j+1\) predict the one at \(j+2\) for as long as the same free action applies. The continuation needs new records. [Lean](SeamReturn.lean) checks the difference equation, inversion, first prediction and integer gap implication. The identification of the columns and the free transfer use the stated action.

## Error and falsification

Use \(2^{48}\) simulated trials per frequency and absolute probability tolerance \(2.5\,10^{-7}\) with the [same phase budget](seam_ruler.md#uncertainty-and-controls). Fewer than 22,000 bins across the two experiments give a simultaneous sampling failure bound below \(2.31\,10^{-11}\). Visibility above .8 and gain above .105 keep each normalized reading within \(\epsilon\) on the supplied phase branch. The six signed contributions to each tour cost \(6\epsilon/81\) in the third prediction. Add \(\epsilon\) for the measurement being predicted.

The [independent test](test_seam_return.py) propagates all ten releases and the extra one through the two original free factors. Replacing exterior areas by one gives the same first two stops and changes five third readings per home. The extra measurement differs by more than .1 in a summed response. Arbitrary positive exterior weights are allowed in the identity. The numerical checks use the registered values, unit exterior and a separate shuffled exterior through eight advances. Erasing the passive interval or exchanging the signed launch labels breaks the inference. Reversing only the late records changes no input to the prediction. No long flight or occupied matter motion after release was tested.
