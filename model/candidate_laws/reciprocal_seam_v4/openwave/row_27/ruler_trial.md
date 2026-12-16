# Can one rotation reverse the three field directions?

**A single crossing distinguishes the two calibrations if all three field slots must transport as opposite bearings in a common right-handed frame.** The full circular directions fail that test. Centring each triad passes. An orientation-reversing convention between the two kinds of holder rescues the full lengths. The choice of spatial transport is a separate premise.

[Calculation](ruler_trial.py) · [Registered paths and probabilities](ruler_trial.json) · [Independent tests](test_ruler_trial.py)

## 2a · A reversal test on crossing 23

Use the [six-holder registrations](guide_scale.md), Level 202 r13952, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. On separate stopped copies the signed one-write transfers, including the two zero slots in the block from 3 to 2, align all three axes across the crossing. Reveal the enrolled port labels only after that alignment. The outward pairs are (3,0), (1,2), (10,8) in every case, listing the holder with port 3 first. In particular 10 and 8 really face each other on link 23 of 1235 and 1544. On 21352 the shared link uses 3 and 0.

On fresh copies use [two charged visitors](colour_registration.md), now on the side branches of **2 and 3**. Prepare three neutral uppers and three vacancies on the line. Start every active link at zero. For charge balance follow the stored exterior path between visitors, avoiding the six holders. Starting with the first visitor, place charges \(+1,-3,+1,0,\ldots,0,+1\) in thirds. Give successive exterior links readings \(1,-2,-1,\ldots,-1\) along the path. Hold interior path sites and exterior links fixed and take other exterior readings zero. Only the original seven tree links evolve. This is a simulated preparation on registered contacts.

Count local continuing records including waits from matched starts. At first possible adjacency read miss, even or odd at 2 and 3. The unique meeting path and supplied odd analyser give the joint odd probability
\[
 o=m(1-\operatorname{tr}P_aP_b)/2
\]
for meeting probability \(m\) and pure input colour projectors. The tests replay the [free exchanges](../../SPEC.md) on all twenty neutral basis inputs and cross terms. Colour preparation changes no meeting probability.

For each paired direction compare the first ray with the **colour antipode** of the second, using the [booked service](../../CHARTS.md) in one calibrated colour frame. The triples compared are \(X=(3,1,10)\) and \(Y=(3,1,11)\). Both first comparisons give zero odd rate. The third gives \(o/m=(7-\sqrt5)/20\), since **the colour antipode of 8 is 11**.

| Entry | Stop | m | Third joint odd | Phase difference on X |
|---|---:|---:|---:|---:|
| 1235 | 1 | .24999627 | .05954826 | −.01004042 |
| 1544 | 2 | .24999627 | .05954826 | −.01004042 |
| 21352 | 3 | .12499907 | .02977435 | −.00502025 |

Even an unknown common relative unitary cannot match all three. To check this without inferring phases from pairwise angles, take either triple \((a,b,c)\). Launch ray \(a\) after the local pulse \(\exp(\pm i\pi P_b/2)\), with ray \(c\) on the other visitor. Expanding gives
\[
 o_- - o_+ = 2m\,\operatorname{Im}\operatorname{tr}(P_aP_bP_c).
\]
The imaginary part is −.02008114 on X and +.02008114 on Y. A simultaneous unitary preserves this trace. Each difference keeps its sign at absolute error .002 per joint probability with calibrated pulse sense, transport and analyser. These are ideal rates and resolution requirements. Conjugation reverses the phase and evades the unitary test. So can changing the mapping between settings. The pulse trials compare each triple internally in the [registered common frame](colour_registration.md).

## 2b · Sharp cost of a proper change of frame

Use X and Y also for the matrices of their three real unit directions as columns. Their Gram matrix has common off-diagonal \(t=-1/\sqrt5\), while their determinants have opposite signs. Thus \(Y=QX\) with \(Q\) a reflection fixing the first two directions. For every proper rotation \(R\), \(Q^\top R\) has eigenvalue −1. With \(u=(1+2t)/3\),
\[
 \|RX-Y\|_F^2\ \ge\ (1+2t)\|Q^\top R-I\|_F^2\ \ge\ 12u .
\]
At least one squared mismatch reaches \(4u\). The circular overlap \([(1+\cos\theta)/2]^2\) therefore forces at least one conditional odd probability of **.03457173 or more**. Reflect first across the plane perpendicular to the mean of X, then apply Q. This proper rotation reaches the bound on all three.

That same rotation matches the centred, normalized triads exactly. More generally rescale both means by the same real factor before normalization, keeping the centred parts. Every nonzero factor leaves opposite determinant signs. Zero is the unique proper match in this family. It gives cosine −1/2 and the [field squares 25](guide_scale.md) of 4, 7, 7 with additive unit steps. Permitting Q itself also fits the uncentred steps, giving \(3+2/\sqrt5,5+4/\sqrt5,5+4/\sqrt5\) after alternating the frames. The full directions in a single unchanged frame would even fail to undo an 8–10 out-and-back step.

The proper-match requirement concerns the whole transported frame. A rotation chosen independently to reverse only the one traversed vector always exists. The records also permit internal colour unrelated to displacement. They supply neither a physical orientation rule nor an absolute length or a source-dependent change of geometry.
