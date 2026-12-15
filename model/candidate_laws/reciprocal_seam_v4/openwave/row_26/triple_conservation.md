# Can all the local colour reports together supply a conserved source?

**No first-order source can be both a function of the 84 triple marginals at one cut and conserved on a neighbourhood of the reference.** This includes nonlinear functions with a differential. A four-holder comparison shows where the lost information can enter. Conservation only on the [two steady drives](matched_sources.md) is too weak to determine a sign or scale.

[Exact checks](test_triple_conservation.py) · [Registered release and reference](nested_screen.md) · [Local action test](source_variation.md)

## 2a · A switch with indistinguishable initial triple reports

Use the continuing nine observers on Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups with supplied singlet preparations, permutations before launch and [odd detectors](price_noise.md). Hold the electric exterior fixed. At the mark before DG, grant the observers even the complete outcome laws of arbitrary measurements confined to **any** three holders on separate copies. Do not include joint outcomes spanning more sites.

Let G compare odd answers on GH and GI at records 2 and 3, or B compare BF and AB at 4 and 5, including waits. The frequency of different answers has effect
\[
 W=(2I-XY-YX)/4
\]
for the two swaps X,Y. This is 3/4 times the mixed-sector projector. It commutes with all internal turns. Its pullback to the start is \(Q=F^\dagger WF=T^\dagger WT\), where F is the unprobed sweep and T is the **single** boundary turn DG or BC respectively. Thus the required entrance observable uses four holders.

For either chosen end, prepare the singlet mixture Q/24 (trace Q=24). Permute a uniformly random **even** subset of the four disjoint exchanges GA, HB, IC, DF, or a uniformly random **odd** subset. These are choices of initial placements. Discard the subset label. Every initial triple misses both sites of at least one exchange, so toggling it pairs the two lotteries with identical triple readings. Write
\[
 R=\prod_{S\in\{GA,HB,IC,DF\}}(1-\mathrm{Ad}_S)Q,\qquad \mathrm{Ad}_S Q=SQS.
\]
The input difference is R/192. Integer traces give \(\operatorname{tr}(RQ)=5\) and zero against the opposite end's Q. Thus **even minus odd changes the chosen switch rate by 5/192 and leaves the opposite rate fixed**. Errors below .013 per arm resolve the predicted sign. No archive precision is assumed.

The same tangent works on the full-rank reference \(\rho_0\) of the steady experiment. Prepare \(\rho_0+tR/42\). Both signs through \(1/72\) are allowed since \(42\rho_0>I/6\), \(\|R\|\le16(3/4)=12\), and R is traceless. The high-minus-low switch change is 5/1512. On unprobed copies the three swaps summed within the final triple are unchanged in mean. Their sum commutes with all internal turns and each summand pulled back through T uses at most three holders. Hence the symmetric and alternating probabilities each change by \(-2\Delta w/3\). Reading three equal names at the terminal mark has effect 3/10 on the symmetric sector and zero elsewhere after common colour averaging. Its change is **−1/1512**. The [class entropy comparison](source_variation.md) therefore has \(dS_{\rm class}=-(3\ln3/10)\,dw\) at the reference. These perturbations need not be steady.

## Why changing the weights cannot repair conservation

Consider a fixed score at the cut before DG, repeated at the corresponding cut one sweep later. On singlets compressing any operator on up to three sites is equivalent to averaging it over common colour rotations. The resulting operators are spanned by I, swaps and both orientations of three-cycles. For their linear span on the 42 singlets, the commutator with F has rank **131**. This saturates the dimension bound modulo I.

* Each \(\sum_{j\ne i}S_{ij}=0\) on this sector, checked as integer matrices. These nine independent relations leave at most 27 swaps.
* Multiplying the relation at j by \(S_{ij}\) from the left and right gives sums over the remaining k of the cycles \((ijk)\) and their inverses, each equal to −I. Their sums give 36 independent constraints modulo I on 84 unoriented cycle sums. Indeed if edge weights sum to zero on every triangle, subtracting two triangles with a shared edge gives \((w_{ik}-w_{il})+(w_{jk}-w_{jl})=0\) for every distinct i,j outside k,l. All differences vanish, then the common weight vanishes. This leaves at most 48.
* Subtracting the two relations gives at least 28 independent constraints on the 84 oriented cycle differences. Take the edges avoiding A. Each equation contains a distinct triangle through A. This leaves at most 56.

The [test](test_triple_conservation.py) reduces the commutators with 16F over the field of 101 elements, sending i to 10. The rank of 131 proves a nonzero minor over the Gaussian integers, hence over the complex numbers. Only a scalar in this span can commute with F.

Now allow any differentiable function of the marginal data. If the same function is conserved for all nearby singlet preparations, differentiate at the steady reference. Its differential is the expectation variation of an operator H in that span. Since every small traceless Hermitian direction is allowed, \(F^\dagger HF-H\) must be scalar and its trace is zero. Thus H is scalar too. The differential vanishes even on the two measured steady drives.

## 2b · What this decides for gravity

If a time-independent energy is required on this closed colour sector with a nonzero entropy response, its first variation needs information beyond all instantaneous triples. The four-holder witness resolves the switch, with conservation of a completed energy still to be shown. Histories, additional fields, work through the boundary and restrictions on admissible preparations can change the test. With only steady inputs every fixed score repeats, including opposite signs and arbitrary rescalings. Neither this conservation test nor the switch alone fixes proper area, stress normalization or Newton's constant.

Replay from the repository root with `.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_triple_conservation`.
