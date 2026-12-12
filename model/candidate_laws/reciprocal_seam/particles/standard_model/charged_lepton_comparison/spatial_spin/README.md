# Does a charged line turn with the observer's sky?

**A common instrument can turn all three charged lines through the full set of 120 signed rotations.** On each, one fifth of a turn flips the same exchange detector with probability \((5-\sqrt5)/8\). Two fifths give \((5+\sqrt5)/8\). Five give the opposite interference fringe and ten restore the original. The field stays in the comparison. The angle calibration uses the Level 202 port frame and no lepton data.

The instrument chooses the pulses and associates them with bearings. A direct local comparison distinguishes this construction from a spatial spin already attached to the excitation. The physical third incident exchange loses **at least 11/36** of the input from its prepared pair, and the three real exchange detectors miss the half-angle probabilities of the actual three bearings. The experiment establishes controllable two-outcome records at constant charge. It leaves open which laboratory turn of the receiver would drive them and where an angular momentum unit goes when the reading flips. [Turn receipt](angles.json) · [Calculation](angles.py) · [Source and work receipt](../independent_energy/seven_relay.json)

## What the observers compare

The source at 1569391614 and the branch receiver at 1569391557 use the same seven weak sites, six upper relays, exterior references and strict repairs as the [independent energy test](../independent_energy/README.md). Indices 0 through 6 below are local to that preparation. The source reads the two odd flags on 04 and 56. The cut enclosing the seven sites and nine positive thirds reads \(-e\) throughout each completed comparison. The remaining three positive thirds are outside. A second arm runs the same connected 16-contact work and the same electric work, including the exterior, for the same calibrated exposures. A coherent sum of the two arms measures the real part of their overlap \(c\) as a bright probability \((1+\mathrm{Re}\,c)/2\).

Write \(S_{ij}\) for a booked transposition of the endpoints, restoring intermediates and keeping the electric writes. The receiver compares this with idle to measure the odd flag \(P_{ij}=(I-S_{ij})/2\). The two results of the aligned comparison are even and odd. The active electric work is the sum of link squares in thirds divided by 36, denoted c4 below. Free face steps are held. Exposures are exchange actions calibrated on a single isolated unequal pair where the transfer probability is \(\sin^2(t/2)\), with successive periods counted by the operator. An appointment rank orders events. It supplies no elapsed time. Probabilities here are calculated Born probabilities of fresh preparations on the archived contacts. The Collider checks the signed alternatives. It did not collect repeated physical detector shots.

### One detector, three distinct lines

The signed source column has three strict pairs. For the middle tag, first transpose 03. Select the two end flags, then optionally select odd 13 and even 12 to prepare the other direction. The table gives the acceptance of the first selection and the chance of leaving the pair if the observer uses the actual incident transposition 01. Ranges cover **every** normalized input in the pair. The work includes the measured exterior squares, \(118/36\).

| Flags 04,56 | First acceptance | Work in the connected comparison | Loss on 01 |
|---|---:|---:|---:|
| 0,0 | 3/4 | 91/9 | 3/4 |
| 0,1 | 3/16 | 82/9 | 11/36 to 3/4 |
| 1,1 | 1/4 | 73/9 | 3/4 |

The second selection succeeds with conditional probability 3/16 in every case. The two directions span the intersection of the flags, the zero of single weak lowering and a reading of 30 active electric squares. [The independent calculation](angles.py) reconstructs this rank from all 35 words, checks the active squares from each cut and tests the full generator on both directions. Each transposition on branch 123 commutes with the connected generator. Choose the sign of the even direction so that in the even, odd basis of 12 the three comparisons have matrices

\[
 A=S_{12}=Z,\qquad B=S_{13}=(-Z+\sqrt3 X)/2,\qquad
 C=S_{23}=(-Z-\sqrt3 X)/2.
\]

The symbols \(X,Y,Z\) are Pauli matrices in this measured pair. \(A+B+C=0\), and \((AB-BA)/(i\sqrt3)=Y\). The order comparison measures a third, imaginary quadrature. Independent lower counters on sites 3, 2, 1 read \(2I/3-S/3\) in the two outside lines and \(4I/9+S/9\) in the middle line, respectively for \(S=A,B,C\). This reversal matters if the observer uses a local charge counter as the orientation detector.

### The native bearings and the calibrated comparison

Receiver 1569391557 has ports 8, 2, 0 on the routes to 0, 2, 3. Its three unit bearings \(r_8,r_2,r_0\) in the [slow frame](../../../../../../experiments/joined_seam/current_epoch.py) have mutual dot product \(-1/\sqrt5\). The same-sign probability for two perfect spin analyzers on these bearings would be \((1-1/\sqrt5)/2=0.2763932\ldots\). The three odd flags give \(1/4\).

This difference is the **smallest possible worst error** for three sharp two-outcome axes real in one common basis. Their Bloch axes lie in a plane. Take a real dependence of the three unit vectors with coefficients \(x,y,z\), with \(|x|\) largest. Dot with the first direction. The result \(x+ay+bz=0\) forces \(\max(|a|,|b|)\ge 1/2\). Thus one same-sign probability misses by at least \((1-2/\sqrt5)/4\). The measured trine attains the bound. [Reading.lean](Reading.lean) proves the two inequalities. Allowing an independent imaginary quadrature escapes this argument.

The trine does agree exactly with **differences** of the bearings. Assign \(A,B,C\), in that order, to the unit directions of \(r_8-r_2,\ r_0-r_8,\ r_2-r_0\). The three directions have mutual dot product \(-1/2\). A proper half turn about one exchanges that pair of tips and reverses all three tips to their antipodes. The script computes those actions on all twelve bearings and finds their permutations in the [registered chart table](../../../../coupled/gauge/atomic-rechart.json). They generate six proper maps. This identifies the geometry of a possible instrument. It does not establish that a sequence of exchanges on sites 123 physically effects that reorientation. In particular site 1 is the branch receiver and the pulse for 23 traverses it. Site 0 is outside the trine.

A fourth axis, along \(r_5-r_8\), has a delay fixed by the port frame. Rotate the second axis around the first through \(\theta\) with \(\cos\theta=\sqrt5/3,\ \sin\theta=2/3\). The corresponding matrix is
\[
 D=\tfrac12\left(-Z+(\sqrt5 X+2Y)/\sqrt3\right).
\]
The four exact proper permutations generate all 60 registered maps. Port 5 provides calibration from the full frame beyond the three contacts of this receiver.

### A fifth turn without changing the physical flag detector

Use \(p=P_{12},q=P_{13},r=P_{23}\). A pulse means adding the stated gain to the common generator for the given exposure. All the following comparisons hold on the full invariant pairs.

* \(q+r=I+A/2\). At exposure \(\pi\) this gives \(iA\) relative to the reference. The other two pairs of pulses give \(iB,iC\). A double pulse gives \(-I\) and four give \(I\).
* Apply \(p\) for \(\theta\), then \(p+r\) for \(\pi\), then \(p\) for \(2\pi-\theta\). This conjugation gives \(iD\). Follow it with three \(\pi\) pulses of \(p+r\) to implement \((iB)^{-1}\). The whole operation is \(BD\).
* \(BD+DB=(1+\sqrt5)I/2\). Its eigenvalues are \(\exp(\pm i\pi/5)\), and the turn axis is perpendicular to \(B\). Select odd 13, apply the operation \(j\) times, then compare 13 again. The even probability is \(\sin^2(j\pi/5)\). No spatial projector constructed from the intended answer enters this detector. Five operations relative to the matched reference give \(-I\) and ten give \(I\).

Each half turn has determinant one and squares to \(-I\). The adjoint action of the generated matrices on the three Pauli components is exactly the proper rotation about the calibrated axis. The only determinant-one matrices acting trivially on all three components are \(\pm I\), and both are present. Thus each of the 60 proper maps has two lifts. The exact chart test is supplemented by numerical checks of 144 analyzer pairs and 720 transformed analyzers at tolerance \(2\cdot10^{-14}\). The latter use the supplied right-handed correspondence. Full 35-word propagation tests the actual pulses, both flip probabilities and both return signs to norm tolerance \(2\cdot10^{-12}\) without a final restriction to the retained directions.

A phase control is essential. Adding \(p+q+r=3I/2\) to a \(q+r\) pulse keeps its angular speed, sense and detector probabilities, yet reverses its \(2\pi\) fringe. A stronger test compares both orders of two perpendicular half turns. The arms use identical exposures in opposite order, so scalar offsets cancel. \(p\) at \(\pi\) and \(p+2r=3I/2+\sqrt3X/2\) at \(\pi/\sqrt3\) give zero bright probability by anticommutation. Replacing the latter by \(q\) at \(\pi\) gives \(1/4\). All 15 perpendicular pairs of registered half turns anticommute in the calibrated instrument. The [order cancellation lemma](Reading.lean) works for arbitrary scalar phases. This is a measurable distinction between a projective doublet and a phase on a single arm.

## What simpler operations can do

### Five weak sites

On the [five-site charged path](../independent_energy/five.json), conditioning on the weak doublet and on the two outer parities gives dimensions 1, 1, 1, 2 in the order odd–odd, odd–even, even–odd, even–even. Each of the three proposed charged tags is one-dimensional. Eight permutations preserve their span. The commutator of a first-end swap and reversal acts as \(\operatorname{diag}(-1,1,-1)\), which records a label dependence.

A common weak rotation on all five sites acts as the same weak matrix on every tag and its neutral companion. Of 120 signed chart words, four preserve the charge exactly throughout the complete map. The average probability of recovering three lower readings at the output is \(1/2\). The three charged tags all acquire the same return amplitude.

There is an angular control with high resolving power. On each of 20 oriented faces the single weak-ray overlap product has phase \(7\pi/10\). Cubing it gives principal phase \(\pi/10\). The top two-dimensional space of the resulting coherent adjacency matrix passes all 144 half-angle comparisons in the slow frame. Repeat the three-ray filter while restoring total charge after **each** port. The ungated sites then fix the number of lowers on the chosen three. Each block is a nonnegative multiple of an all-ones matrix, so these filters commute. Every nonzero triangle return has phase zero. The script checks all ten choices of three sites and all faces. [Five-site receipt](columns.json) · [Registered filters](columns.py)

### Two seven-site stars

The constructed star at 1569393544 extends the five-site path with a third strict pair and a prepared hub lower. In the second layout, 1569391614 is the unique hub among 10,189 participating owners on this camera with three distinct strict pairs on its neighbours. The contacts have ranks 7, 24 and 25. A fourth pair at rank 22 supplies a lower with probability \(1/2\), transported to the hub by eleven booked swaps. Twelve positive thirds balance the preparation, nine within the charged cut. On replicas with the other neighbours prepared upper, the [Collider reader](sky_native.mjs) checks all 14 and 20 incident appointments, 64 and 256 histories, and each of 735 endpoint swaps per layout. The cuts read \(-e\) on the retained histories.

For one odd arm \(a\), take \(b,c\) cyclically next. Exchange the hub with the inner endpoints of \(b,c\) in both orders and select even on those two arms. Each order succeeds with probability \(9/16\). The normalized overlap is \(-1/3\). The coherent sum and difference have joint acceptance \(3/16\) and \(3/8\). These two directions span the weak-doublet sector at that arm tag. The three choices give six orthogonal columns. Starting instead at the three strict pairs, opening the six local comparisons with c4 for one unit on the second layout gives probabilities \(0.00575403,0.00127800,0.00476084,0,0.00575403,0.00127800\) in the receipt order, conditional on the donor. None of the three tested reference layouts leaves a nonzero invariant subspace inside the six, at either electric gain. The script stacks the exact leakage maps until the kernel stops shrinking. [Seven-site receipt](seven.json) · [Launch and release](seven.py)

Coherent control can hold the pair when electric phases are parked and electric writes retained. Let \(D_i=P_{Hi_1}+P_{Hi_2}\). The two order directions give
\[
 H_Z=\sum_i D_i=2I-Z/2,\qquad
 H_X=2D_c+\sum_{j\in b,k\in c}P_{jk}=4I+\sqrt2 X .
\]
The second pulse uses the known odd arm. The hub lower counter reads \((2I+Z)/3\), the inner lower difference \(b-c\) reads \(\sqrt2 X/3\), and its initial derivative under the six nearest contacts reads \(\sqrt2 Y/3\). These three comparisons resolve the pair. The opposite-order half-turn test gives zero bright probability. Substituting only \(D_c\) gives \(1/9\). Adding half of each arm's odd flag reverses the \(2\pi\) fringe and leaves the order comparison unchanged.

The ordinary six nearest contacts compress to \(2I-Z/4\), yet a plus input loses its hub lower with probability \((5/24)t^2+O(t^4)\), independently of any extra real diagonal field. At the initial reading the odd arm has no directional contrast and the other two bright rays overlap by \(1/9\). Retaining c4 during the controlled pulses gives bright probability at least 0.1270 across all six choices of layout and tag. The released arm comparison at exposures \(1/3,1,2\) can acquire a third direction but fails to give the native half angles at these settings. [Turn and release controls](sky.json) · [Operators](sky.py)

### Which direct turns are excluded?

The [finite test](rigidity.py) uses the entire three-column or six-column space, so the constraint holds even if a putative turn mixes tags. It applies to a turn preserving that space, in either of the following classes.

1. A product of arbitrary local weak unitaries and a site permutation. The two-site Pauli correlation tensor of the uniform mixture of measured columns is \(c_{ij}I_3\). A preserving operation must satisfy \(c_{ij}R_iR_j^T=c_{\pi(i)\pi(j)}I_3\). On every nonzero link the determinant forces equal coefficients and equal rotations. The nonzero graph is connected. The total mean along the lower axis is nonzero, so the common rotation fixes that axis. At fixed weight it acts by a scalar. The remaining correlation-preserving permutations have group sizes 8, 48 and 24 for path, star and relay, respectively. None has order divisible by five.
2. An arbitrary permutation of sharp words with arbitrary word-dependent phases. It preserves the diagonal weights and absolute overlaps of the code projector. The support sizes are 8, 32 and 24. Group collinear projected words within each equal-weight block. On the path there are two or four rays. On the star, each six-ray block carries a unique matching. On the relay the largest off-diagonal magnitude singles out two triangles or three squares. These structures force the 24th power to fix every supported word. In detail, permutations of at most four rays have exponent dividing 12. A matched block permutes three pairs and flips their ends. Two triangles can exchange and permute internally, with a further possible swap of two words per ray. Three squares can permute and act by square symmetries internally, with one word per ray. In each case the final exponent divides 24. The remaining diagonal action commutes with a connected projector, hence is scalar on its support.

A nontrivial fifth turn would have projective order five. Being killed by the 24th power rules that out. [Reading.lean](Reading.lean) proves phase propagation and the order implication. Coherent exchange pulses lie outside these two classes. Their explicit fifth turn above is a positive control for this distinction.

## Which exchange receives a minus sign?

A charge-facing junction tests a different prerequisite. At receiver \(H=1557804866\), the three neighbours are \(A=1557804353,\ B=1557804867,\ C=1557804878\). A second junction at \(A\) has two further neighbours \(D=1557804355,\ E=1557804364\). The [native preparation](native.mjs) checks four recorded birth contacts with ranks 18, 39, 10 and 5 on fresh replicas. Two lower donors, two coherent routing comparisons and two negative hub clicks together succeed with probability \(1/64\). All 16 collar records yield the same relative signs. The two hubs can also be fed by simultaneously open contacts in each local comparison at exposure \(1/3\). Including the two donor selections, the joint probability in that instrument is \(0.000061418052\). [Native paths and controls](native.json)

On each fork prepare the displaced upper and vacancy with opposite signs for their two orders. Restrict routes to exchanging one lower and one non-lower at every step. Enumerating every reachable origin permutation gives 12 possibilities on the four-site tree, 20 with a spare, and 60 with both forks. On closed routes the overlap is \(-1\) exactly when the two negative origins exchange. One negative gives \(+1\) on every closed route. Preparing only the first of two junctions permits either sign. With symmetric neutral pairs the same routes always give \(+1\).

### A charge monitor prepares the alternating pair

On the four sites start from \((5,0,5,4)\) after moving the lower at A to H. Here 5 denotes lower, 4 upper and 0 vacancy. Read only whether the hub remains negative. The generator uses each incident \(P\), an additional 8 per vacant versus occupied pair, and an electric term on the active links. At hub-negative, the outward flux is 1 towards a lower and \(-2\) towards either neutral. The six ways of placing the three leaves have the same squared electric sum 9. Every outcome that loses the hub negative has two incoming contributions. Cancelling all six pairs of contributions forces the alternating ray by [hub_loss_zero](Reading.lean). Its active work is \(19/2\) with the auxiliary \(E^2/18\) comparison and \(37/4\) with the printed \(E^2/36\) comparison. These are local monitored readings with two lower charges.

[The monitor calculation](measure.py) bounds the finite preparation error. Let \(K\) denote evolution for one exchange action followed by retention of the hub-negative outcome. On the five-dimensional orthogonal complement of the alternating ray in that outcome, \(\|K\|^2\le199/200\) at the first gain and \(\le622/625\) at c4. It checks the complementary loss Gram matrix with an integer Taylor polynomial of order 64, a norm tail after subtracting \(17I\), and all ten positive leading minors of the real form. The initial squared projection is \(1/6\). The accepted infidelity after 4,096 repetitions is bounded by five times the respective contraction factor to that power, below \(10^{-8}\) and \(2\cdot10^{-8}\). The survival probability lies between \(1/6\) and one sixth times one plus that bound.

Now require a negative on B, with probability \(1/3\) in the ideal ray, and return H to A. The closed hop route gives a dark bright-port result. At the first gain the conditional wrong-port probability is below \(1/30000000\). A direct transposition of just the two negative stocks has sign \(+1\). Transposing just the two neutrals gives \(-1\). Recording their order separately removes the interference. A second circuit gives \(+1\). The apparatus can therefore locate the sign on the displaced neutral orders.

For the \(E^2/18\) comparison, recording all leaf origins changes the hub loss probability at unit exposure from zero to 0.21148037. Adding one closed third changes it to 0.00597923. Opening all contacts of the two-fork junction leaves no invariant alternating sector. A separate sharp-field test allows one face update before the competing contacts. The final field distinguishes the histories on ten or eleven seams and two faces. The coefficient of the leading \(t^2\) hub loss changes from zero to \(1/2\) in this preparation. [Computed probabilities and exact bounds](readings.json)

### Independent copies

On the five-site path a 25-swap circuit exchanges the two five-site weak blocks on 100 input word pairs, leaving their positive references parked. Each pair of identical tagged preparations gives \(+1\). On the two seven-site stars a 2,650-swap circuit exchanges both sets of seven weak and nine positive sites across a 126-owner tree. Intermediates return, every signed endpoint term has amplitude one, and tree flux changes are fixed by their divergence. Each of the six pairs of identical columns gives \(+1\). A deliberately antisymmetric preparation of two distinct directions gives \(-1\) on each instrument. [Path comparison](columns.json) · [Star comparison](sky.json)

The product bound in [ExchangeCoherence.lean](../../../../openwave/premises/spin_and_exchange/ExchangeCoherence.lean) applies when the measured kernel is an equal-charge unit-amplitude swap. A correlated neutral preparation or an already antisymmetric input falls outside the independent-copy test. The two star paths and the four-site junction are separate instruments from the stationary relay. Their signs cannot be transferred to that reader without a common preparation and exchange experiment.

## Which proof premises remain?

The [port-cover theorem](../../../../../../../Lean/Screen/SL2F5PortCover.lean) identifies the proper maps and central ambiguity. The [particle statistics proposition](../../../../../../../paper/tex_fragments/DEFECT_PARTICLE_CLASSES.tex#L114) uses a spin doublet, a central relation on the Gauss sector and antisymmetric occupation. The [spin and exchange audit](../../../../openwave/premises/spin_and_exchange/README.md) separates the weak central sign from spatial spin. The [receiver test](../../../../openwave/solutions/row_06.md) requires the angular comparison on the same identified excitation.

The finite result here is a **prepared** spinor comparison preserving three charged work readings. An independent receiver rotation or recoil comparison on that same cut must still fix the branch-to-port correspondence and the pulse response. A discriminating test would rotate the receiver against the separately read frame, keep the 13 comparator fixed to its contacts and withhold the coherent delay program. Compare the two flip probabilities, the fringe of the opposite half-turn orders and the response of the angular reference to a flip. A reader that merely renames contacts has no fifth turn on these codes. A reader that tracks the physical rotation would also have to account for the compensating angular response. The preparation and free-evolution hypotheses of the [release test](../release_energy/README.md) remain separate. Neither the measured cuts nor the equal work spacings supply physical lepton names or absolute masses.

## Reproduce

Run from the RER root with the normal Python environment, Node, the sibling Collider checkout and the [mounted observations](../../../../RUNS.md). The mounted checks compare all 10,210 camera rows on both radii. The relay command also replays its own independent controls. The other Python comparisons can use the committed receipts with the mounted checks omitted. [Local Lean implications](Reading.lean) were checked with the matching Mathlib environment.

```sh
base=model/candidate_laws/reciprocal_seam/particles/standard_model/charged_lepton_comparison
module=model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison
ldc=../large-defect-collider
obs="/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
node "$base/spatial_spin/native.mjs" "$ldc" "$obs/level202-r7904" | cmp - "$base/spatial_spin/native.json"
python3 -B -m "$module.spatial_spin.measure" --verify
python3 -B -m "$module.spatial_spin.columns" "$ldc" --archive "$obs" --verify
python3 -B -m "$module.spatial_spin.seven" "$ldc" --verify
python3 -B -m "$module.spatial_spin.sky" "$ldc" --verify
python3 -B -m "$module.independent_energy.relay" "$ldc" --archive "$obs" --verify
python3 -B -m "$module.spatial_spin.angles" "$ldc" --verify
proof="$PWD/$base/spatial_spin/Reading.lean"
(cd ../everything-settles/lean && lake env lean -DwarningAsError=true "$proof")
```

For release `20261203-electric-seams-v1` the manifest SHA-256 values are `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` at radius 3,000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` at radius 7,904. The receipts also retain the hashes of the camera, Collider Wasm, electric reader and port charts. The relay spin test hashes only the fields of its input receipt that it uses. Exact restrictions, integer ranks, finite permutations, symbolic signs and the monitor bounds are distinct from rounded propagation diagnostics. The Lean file covers the stated algebraic implications, with the finite premises tested by the scripts.
