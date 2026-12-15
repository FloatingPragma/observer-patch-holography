# One observer can read the earlier exchange from two local names

**H keeps one name at its second record and checks for the same name at its seventh.** With one bystander reset, this comparison determines the earlier GH exchange action and the change of the unresolved entropy term for every two-colour input on the three-name register. A hidden correlation can defeat the experiment even when every pair check and tag calibration at the second record passes. One intervention at I removes it.

[Records](temporal_edge.json) · [Exact calculation](temporal_edge.py) · [Operator checks](test_temporal_edge.py) · [Lean proof](TemporalEdge.lean) · [Stored answers](held_answers.md) · [Four gravity routes](four_paths.md)

## 2a · The experiment

Use the [same nine holders and exterior](../row_27/live_tags.md), release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. D, G, H and I are 1549354381, 1549354373, 1549354375 and 1549354418. Each counts its own continuing records including waits. Align the local release marks before the first DG. Match events by the agreed contact sequence. No universal time coordinate or interpretation of a waiting record as flight time is needed.

1. On calibration copies let G and H read the odd rate s just before GH at mark 1. Their [same-basis comparison](colour_ruler.md) estimates s by one minus twice the proportion of identical names. A separate forward calibration replaces G at 2 with a random pure name or an independent blank and tests the launch at H at 7. The match difference is 1/12. Dividing by the local ideal contrast 2/3 fixes the transfer gain \(a=1/8\). No entropy response enters this calibration.
2. On the trial copies leave GH undisturbed until the visit ending at 2. H selects one of the [four common bases](relay_entropy.md) uniformly and reads a name. Replace its colour by an independent uniform one regardless of the answer. I replaces its colour independently by a uniform one before GI at 3. D does likewise before DG at 6. These supplied local operations keep the charge and all appointments unchanged.
3. After GH at 7, H reads in the same basis. Keep the frequency m of agreement among **all** trials. On the ordinary invariant lottery any single common basis also works. A second arm omits the I reset. Agreement of the two arms is a test of this effect of the bystander, with other correlations still possible.

| Initial GH odd p on ordinary copies | Active s | H's match m | Change of the edge term in units of ln 2 |
|---|---:|---:|---:|
| 1/6 | 1/4 | 65/192 | +1/12 |
| 1/3 | 1/3 | 64/192 | 0 |
| 1/2 | 5/12 | 63/192 | −1/12 |

### Why the measurement works on arbitrary inputs

Each fresh encounter uses the [registered turn](../../SPEC.md#the-local-comparison) \(U=(I+iS)/(1+i)\), where S swaps the two colours. The electric phase is common. With one fresh uniform input, the retained or transferred colour operator X becomes \(X/2+I\operatorname{tr}(X)/6\). This identity is linear and holds with any untouched memory. From G at 2 to H at 7 there are three halvings, at GI, DG and GH. Operations on the other holders drop out because D has a fresh input at 5. The I reset cuts the other possible incoming correlation.

The equal-name effect averaged over the four bases is \((I+S)/4\). Its mean on GH is \((1-s)/2\) and the first GH turn preserves it. After transfer the uncorrelated part has match 1/3. Thus

\[
 m=\tfrac13+a\big((1-s)/2-\tfrac13\big), \qquad
 s=\tfrac13-\frac{2}{a}(m-\tfrac13)=\tfrac{17}3-16m .
\]

The [tests](test_temporal_edge.py) check the effect identity, every matrix unit of the pair transfer and a rotated input. At known gain the absolute error in s is at most 16 times that in m. Errors below 1/384 in m separate the three settings. With errors ε on m and b on a, \(b<a\), the s error is at most \((2\epsilon+b|s-1/3|)/(a-b)\). Account for frame and reset errors separately.

**Four settings are minimal** for arbitrary pair inputs in the class of full local projective bases at these marks, without a joint operation. With at most three first bases their traceless diagonal spaces span at most six of eight real dimensions. Choose a nonzero traceless Hermitian A orthogonal to them. The inputs \(I/9\pm\epsilon A\otimes A\) are positive for small ε. They give identical complete histograms since every first diagonal of A vanishes. The turn preserves the perturbation and the transfer multiplies it by a. Their odd frequencies differ by \(\epsilon\operatorname{tr} A^2\). This argument even permits an answer-dependent second basis. A restricted preparation or a different instrument can need fewer settings.

## The finite entropy result

On the [parity register](relay_entropy.md) let \(h\) be binary entropy in nats and \(Z(s)=(1-s)\ln6+s\ln3\) the mean log dimension of the unresolved sectors. Score a match by \(-\ln(1/3)\) and a miss by \(-\ln(2/3)\), the two fixed blank surprises. Call their mean L(m). The independent transfer gain and the factor two in the basis identity give

\[
 \frac{2}{a}[L(m)-L(1/3)]
   =-(s-1/3)\ln2=Z(s)-Z(1/3).
\]

The slope of \(h(s)+(2/a)[L(m)-L(1/3)]\) is zero at \(s=1/3\). [Lean](TemporalEdge.lean) verifies this implication. For the registered exchange the action is \(\pi s/2\) up to the common electric term. Thus the same calibrated record gives an edge change of \(-2\ln(2)/\pi\) per radian. Both the action and the sector response can be checked against independent GH copies.

The gain of sixteen corrects signal loss and the basis convention. It counts no extra records. L is a cross-entropy against the blank. Using \(h(m)\) instead subtracts the relative entropy of m from that blank. The first derivative agrees and the second differs. On an arbitrary pair, Z is a sector capacity. It equals the mean conditional entropy in those sectors only when each occupied sector is uniform. The [actual two-answer entropy](joint_answers.md), [stored quantum entropy](held_answers.md) and [successive marginal entropies](continuing_entropy.md) are separate comparisons.

## Why the bystander is necessary

Use two additional classical mixtures of product launches. With probability 2/3 prepare GI by the original lottery with odd probability p*, leaving H uniform. Otherwise prepare HI with odd probability \(2/3-p^*\), leaving G uniform. D and all other bystanders are independent and uniform.

| p* | True s | H match without resetting I | Inferred s without the control | H match with reset |
|---|---:|---:|---:|---:|
| 5/24 | 1/3 | 65/192 | 1/4 | 1/3 |
| 11/24 | 1/3 | 63/192 | 5/12 | 1/3 |

At mark 2 **every pair among G, H and I is uniform**. Even a fresh G tag sent at 2 gives the same gain in both cases. To see the missing information write X, Y, W for swaps GH, GI, HI. After DG and tracing D the triple is \(I/27+(1-3p^*)(Y-W)/108\). GH turns \(Y-W\) into \(i[X,Y]\), which has zero trace over any one holder. GI turns that term into \(X-W\). Tracing I now leaves exactly the ordinary pair with odd probability \(1/3+(p^*-1/3)/3\).

This proves indistinguishability for more than the chosen match. H's instrument at 2 commutes with GI at 3. I has no further contact through 7, and D is independently replaced before it can return to G. Accordingly even a local H memory with an arbitrary two-stage measurement gives the same joint statistics as an ordinary launch at p=1/6 or 1/2. This comparison excludes access to other holders' private records and any earlier shared memory or feedback from H to the other operations. The I reset breaks the equivalence without a new law.

**A second response is measurable.** The [difference of the two arms](signed_reply.md), corrected by the HI odd rate, gives an exchange derivative of −1/24 or +1/24 on the hidden pair at exactly the same s. Three separate local answers predict the same signs. This distinguishes a response to the next contact from any function of s alone.

## 2b · Where the gravity inference stops

This gives an observer-accessible measurement of the unresolved **information** term and its exact stationary combination. It tests transmission, with a control that can fail. It neither measures a proper surface nor supplies an independent second determination of geometry. Inferring area directly by dividing this score by η would impose the missing correspondence. To use the [stationary-path theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53), establish the same region, fixed proper volume and area normalization on the same changes. On the ordinary lottery, if the two sectors have equal proper volume and the measured area is their affine mean, the necessary comparison is \(\eta(A_{\rm even}-A_{\rm odd})=\ln2\). Hence increasing s from 1/4 to 5/12 must give \(\eta\Delta A=-\ln2/6\) on the whole boundary. Without that mixing premise test the derivative at 1/3. On the existing [six-length colour survey](frame_average.md) every length stays fixed. Any area from those lengths alone leaves the entire \(\ln2\) residual per unit s for every η by [blind transfer](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L105-L106). Apply the two hidden trials as an additional equal-s control. A difference would exclude this sector-only area interpretation. For the [spherical comparison](section_rays.md) establish the separate identification of the field regions and the proper survey.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.temporal_edge` from the repository root.
