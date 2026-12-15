# Can the same four stations measure an exchange and a change of shape?

**They can read the exchange price remotely. Their six calibrated colour distances stay fixed while that price changes.** The [entropy comparison](relay_entropy.md) identifies a specific reference and an exactly stationary entropy there. The result distinguishes the information crossing a contact from the proper area required in the [Einstein argument](short_proof.md).

[Terminal frequencies](colour_ruler.json) · [Propagation](colour_ruler.py) · [Independent checks](test_colour_ruler.py) · [Finite implications in Lean](ColourRuler.lean) · [All input orientations](frame_average.md)

## 2a · Who records what

Use the [nine registered holders](nine_markers.md) of Level 202, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. G, D, H and I are 1549354373, 1549354381, 1549354375 and 1549354418. This is a simulated follow-up. The archive supplies the contacts. Preparations, aligned filters and comparison of matched launches are supplied. Every seat holds one of the three equal-charge colours. Keep the exterior fixed. The electric phase is common.

Give G and H any joint colour preparation independent of the bystanders. Everyone else starts independently uniform. On fresh copies start immediately before DG. Each holder counts continuing records from that local mark, including waits. The first three layers are DG, GH, then GI alongside BC. Replace only the sender at the start. G sends to D, H and I for readings at one, two and three respectively. D sends to H and I for readings at two and three. H sends to I for a reading at three. Use a fresh copy for each terminal question. No postselection.

Let p be the GH odd fraction at launch. On unprobed copies, just before GH, the odd fraction is

    s = (p + 1/3)/2,      exchange action = πs/2 radians.

Indeed the [v4 turn](../../SPEC.md#the-local-comparison) is (I+i Swap)/(1+i). Tracing out the uniform D leaves half the old GH preparation plus half its H marginal paired with uniform G. The latter has odd fraction 1/3. G and H can read s by testing the same ray locally. Select a uniform port, then with equal probability take its positive ray P or the third ray Z=I−P−P̄. If b is the frequency both pass, s=1−6b. Keep failures. The identity follows from the second moment below. This is one contact's action with the common electric term removed.

## 2a · Recover s from H and I without measuring the contact

Launch the positive ray P at a uniformly random one of the twelve [ports](../../charts.py). The receiver asks the matching three-outcome question P, P̄, Z. Compare the settings after reception. Call the first two frequencies A and B. From the **unturned** reports calculate

    g = (9 A + 6 B − 5)/4.

For the stated timing the four gains are

| Sender | H at two | I at three |
|---|---:|---:|
| D | 3s/4 | (2−3s)/8 |
| G | 1/4 | 1/8 |

One absolute DH contrast suffices. The G launches are calibration trials that replace the original GH correlation. The D launches leave that pair in place. Alternatively form a=g_DH g_GI and b=g_DI g_GH. Then **s=2a/[3(a+b)]**. Any positive factors multiplying g by one factor per sender and one per receiver cancel. For example, independently replacing a fraction of signals or answers with uniform colours works this way. Offsets, path-dependent losses or arbitrary sign errors need their own calibration. With one missing link and all signals positive the remaining graph is a tree. Choosing an initial factor and solving along its edges reproduces any three gains, so four suffice and are necessary in this unknown-factor class.

If each product error is at most ε and the true sum T exceeds 2ε, the s error is at most 2ε/[3(T−2ε)]. At unit efficiency T=1/16. With ε=.001 the bound is .0111, sufficient to distinguish s=1/4, 1/3 and 5/12. The deposited frequencies are calculated expectations. No sampling precision is presumed.

### Why this works on arbitrary GH inputs

The equally weighted P and Z lottery has first moment I/3 and second moment (I+Swap)/12. For a direct check write Z=nnᵀ for the [port axis](triangle_area.md), P=(I−Z−i[n]×)/2 up to orientation. Opposite axes cancel odd terms. Summing over the icosahedron gives ⟨nᵢnⱼ⟩=δᵢⱼ/3 and ⟨nᵢnⱼnₖnₗ⟩=(δᵢⱼδₖₗ+δᵢₖδⱼₗ+δᵢₗδⱼₖ)/15. Substitution gives the second moment. The tests also sum the actual booked projectors.

For any trace-preserving transmission L, launching Z and checking Z would give 2(A+B)−1 by expanding both Zs. Thus the average match F on this lottery is (3A+2B−1)/2 using the original records. Contracting the second moment gives

    g=(3F−1)/2=(J−1)/8,     J=Σᵢⱼ ⟨i|L(|i⟩⟨j|)|j⟩.

For DH contract the input D and output H of the two turns with the same name and sum. The resulting map from the original GH to the remaining DG is K=[Swap+(2i−3)I]/2. The four terms come from neither exchange, each single exchange and both. Thus J is the mean of K†K=2I+3P_odd on GH, giving (1+3p)/8 for g. This operator identity covers mixtures, coherence and biased singles. The [tests](test_colour_ruler.py) check the integer contraction and 81 independent preparations.

The sum of local pass projectors is conserved by exchange. For a D launch the first D retains gain 1/2, so after GH the G and H gains sum to 1/2. The fresh I takes half of G's remainder. For a G launch the original GH correlation is discarded. Each fresh transfer halves the gain, even for a biased H after averaging over the lottery. Equivalently the invariant average is linear in H and depends only on its trace. These give the table.

## 2b · What the calibrated survey reports

Use the signed port survey from the parallel spatial reconstruction, here with a common launch before DG on all six paths. At D, H, I take the ports to G, respectively 8, 0, 2. At a tip turn by exp[iθ(P_tip−P̄_tip)] and leave G unchanged. Turn before launch and undo the receiving station's turn before detection. Let r be the unturned A−B, and y the mean sign using 4/5 quarter turns and 1/5 half turns with the half-turn score reversed. Report a squared distance (9−15y/r)/4 only for resolved r.

For a preparation invariant under joint colour rotations, every exchange commutes with them. Thus [the channel](boundary_volume.md) has the form L(X)=gX+(1−g)tr(X)I/3, even at later stops under the same symmetry. The scalar part drops out of the sign. The remaining mean is g times tr(R_receiveᵀ R_send)/3 by the axis second moment. Hence r=g. For two tips with axis dot product x the quarter and half traces are x²+2x and 4x²−1. Their combination gives squared distance 2−2x. For a centre and a tip it gives 1. **All dependence on g cancels.**

The three tips have mutual dot products −1/√5. The smallest Gram eigenvalue 1−2/√5 is positive. Thus the shape is genuinely three-dimensional in this calibration. If p=1 the DI sign is zero and its ratio is undefined. The [reverse arm and common frame test](frame_average.md) recovers all six distances for any initial GH, including this case. Without that frame control the symmetric ray (|11⟩−|22⟩+|33⟩)/√3 has the same p=0 and uniform marginals as the invariant even preparation, yet changes the apparent DH squared distance from 2.89443 to 1.73666.

Every area and volume determined solely by these six invariant lengths is constant along this variation. A common rescaling of a Euclidean tetrahedron also leaves its area divided by volume to the power 2/3 fixed. This excludes that identification for a nonzero fixed-volume response. It says nothing about area from an independent optical survey, other contact schedules outside the symmetry argument, or the presence of gravity in v4.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.colour_ruler` from the repository root and compare with the receipt.
