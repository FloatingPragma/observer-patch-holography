# What can the two ends learn about the interior?

**Observers 288 and 480 can measure both central scores from three continuing records per trial.** This works on arbitrary three-colour inputs on the six-holder guide, including superpositions. A separate readout supplies an entropy whose first change cancels the central entropy change in every direction at the uniform reference. The gain depends on what the observers keep. This gives a test of an entropy identity and leaves open the identification of a physical area.

[Calculation](boundary_read.py) · [Receipt](boundary_read.json) · [Detector tests](test_boundary_read.py) · [All attempts](test_boundary_all.py) · [Direct inversion](test_boundary_bare.py) · [Scalar implications in Lean](BoundaryRead.lean) · [Short observations](short_sort.md)

## 2a · Two ends, three visits

Use the [balanced Level 4 guide](one_visit.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up. Index 288–291–290–481–483–480 by 0 through 5. A serves 12,34 and B serves 01,23,45. Keep the same exterior, equal charges and common electric phase. Each holder counts continuing release records including waits. Supply aligned apparatus windows, equivalent trials, local resets at the ends and common basis settings.

1. Draw one of the [four colour bases](../consensus/duration_source.md) uniformly on each trial. At each end independently replace the colour with a uniform tag x. Run B. Each end measures its own y in this basis. Mark whether y differs from x.
2. Run A. Before the next B each end supplies a new colour chosen uniformly from the two **other than its initial x**. Run B. Each end records its own z in the original basis. No intervention is made at 1 through 4.
3. Compare the logs. Record both success and failure. Among the trials with both mismatches, let u be the frequency of agreement between the two z answers. Let v and w be the frequencies of y=z at the left and right end respectively. Pool the private tags and blanks. This conditioning succeeds with probability 1/9 on every input.

Here c is the odd rate on 23 at release. The two other rates l,r refer to 12,34 after **just** the central turn on a separate input. At the B origin the [ordered score](holder_action.md) of 290 is c+2l and that of 481 is c+2r. The end records give

    c = 11−32u,    l = 3−8v,    r = 3−8w,
    Qpair = 2(c+l+r) = 34−96(4u+v+w)/6.

Each conditional frequency within ε costs at most 96ε on the sum. Using the joint frequencies with success instead costs nine times as much. In the [weak central comparison](central_record.md#the-same-small-change-on-the-full-reference) Qpair = 2+t/3. At t=1/128 the predicted change of u is only −1/24576. The [sample calculation](short_sort.md) shows why the choice of detector matters.

## 1 · Why this reads the interior

A contact acts on the equal-charge colours by T=(I+iS)/(1+i), with S the swap. On a mismatch the remaining neighbour operator is ⟨y|T|x⟩ = i|x⟩⟨y|/(1+i). Summing over the two possible x at weight 1/3 gives effect Pᵧ/3, where Pᵧ projects on y. Summing over y gives I/3. Thus, even on correlated inputs, the pair of successful end instruments reads the old colours at 1 and 4 in the chosen basis and leaves the two tags there. A particular fixed tag need not be unbiased.

After the first B the two central colours have undergone T₂₃. The diagonals after A and then the final B transmit either central letter to its end with visibility 1/4. Indeed the first transfer averages its probabilities with the point mass on x. The next averages again with the uniform complement of x. The contributions of x cancel, leaving (1+Pr(letter=z))/4. Commutators with a diagonal tag or blank have zero diagonal. The last 23 turn acts on discarded outputs. The two effects tensor on disjoint pairs, so the joint answers y left, z left, z right, y right are the four original inner letters after T₂₃, with independent noise on the two z letters.

The four-basis mean equality operator is (I+S)/4. Its mean is (1−p)/2 for odd rate p, and the two visibilities multiply the departure from 1/3. This proves the three affine laws. [Lean](BoundaryRead.lean) checks the inverse, sum, accuracy and the normalized lottery below given these laws. The detector calculation checks the local matrices on every pair of inputs.

**Three counts are necessary at the ends for arbitrary inputs in this schedule.** Use a single colour 2 among five 1s and write |j⟩ for its position. The two launches (|2⟩±|3⟩)/√2 have identical joint reductions on 0,1,4,5. Through the first B the ends access only those four inputs. A acts entirely on the unobserved interior. Adaptive end operations with independent memory and no side channel therefore have identical records through two counts. At three counts u is 11/32 or 5/16, v=w=11/32 and Qpair is 1 or 3. The computational basis alone misses the relative sign. The launches (|1⟩±i|3⟩)/√2 also separate, with Qpair 2 and 1 at the same c=1/4. The test checks linear independence of three variations of (l,c,r).

### An alternative retaining every trial

In the [all-attempt test](test_boundary_all.py) draw independent first bases at the ends. Use uniform final blanks on all three labels and a fresh common final basis. Give each side weight 13/5 on a mismatch or 1/5 on a match. Write W for their product. Averaged over first settings, the two unnormalized neighbour maps on X are (3I tr X−X)/24 and (13X+I tr X)/24, respectively, by the twelve-ray second moment. Their weighted sum is I tr X/3. Thus E[W]=1 and the weighted central equality has the same visibility as u above.

Let C denote equality of the final letters. For each side use the recorded rays to compute s=4|⟨y|z⟩|²−1. Multiplying the local effects gives E[s]=(19−9p)/48 for p=l or r. Hence

    Y = W(C−1/3) + (s_left+s_right−2/3)/6,
    Qpair = 2−64 E[Y].

The test checks the operator identity on the full 81-dimensional interior. Ignoring W gives 13/6 instead of 2 on the inner word 1221. A supplied binary lottery with probability 1/3+Y/9 has range within [68/2025,1889/2025]. Its mean has derivative −ΔQpair/576.

## Which entropies balance?

Use the [short local record](six_radii.md#three-regional-responses) at radius 1 on separate copies. Keep the setting, first local colour and change bit, including skips. There are 36 slots each for c,l,r counting both central holders. At the faithful reference I/729 the odds of repeat against change are 2 to 1. In nats for any normalized variation,

    H₁′ = (ln 2) (9/2) ΔQpair / 2400.

For the end instrument return to the common basis and complement blank. Retain the basis and joint success flag. On failure keep a constant symbol. On success independently replace each y by a uniform letter with probability 3/4. Keep just the three consecutive equality bits in the ordered list y,z,z,y. Discard the underlying letters, private tags, blank choices and random decisions. The four visibilities now all equal 1/4. At the reference the letters are independent uniform. Their three equalities are independent Bernoulli variables of mean 1/3, since each new letter has the same match probability given all earlier ones. Averaged over the four bases their first changes are −Δp/32 on the respective links. Including the success weight,

    E′ = −(ln 2) ΔQpair / 576,       H₁′ + (27/25) E′ = 0.

On the weak central input the derivatives per unit t divided by ln 2 are 1/1600 and −1/1728. The receipt includes a finite secant as a check. The full record distributions depend affinely on the preparation. Their cross entropies against the reference therefore have the same exact cancellation on **finite** differences. Subtracting the relative entropies gives

    ΔH₁ + (27/25) ΔE = −KL(local || local₀) − (27/25) KL(ends || ends₀) ≤ 0.

Here each difference is from the uniform reference. This is a maximum of this pair of record entropies. It requires no assumption that a volume is fixed.

**Retaining a different record changes the gain.** Without thinning the two y letters, draw just one equality with probabilities 4/6,1/6,1/6 for u,v,w, retaining the setting and success flag. Then E′ = (ln 2) Δ[(4u+v+w)/6]/9 and H₁′+(81/50)E′=0. The normalized weights and this gain are forced within that three-question lottery if it works in every direction. They differ from the three-bit gain on the very same guide.

### One visit for all three regions under stationarity

On the [separately stationary family](one_visit.md#how-far-the-comparison-reaches) first read the two original end colours a,b in a common random basis. Replace only 0 by a fresh uniform tag and use its first B reply y. Conditional on mismatch, (a,y), (y,b), (a,b) read the pairs 01,15,05. On the permutation list (0,1,3,5,4,2) these have separations 1,2,3, so their odd rates are o,m,i respectively. Their match rates are (1−p)/2. The [one-visit proof](one_visit.md) gives all three regional variations from those rates. The nonstationary core launches above agree on these end readings despite different central scores.

For each radius j use the same 2400 slots as the local entropy. For each active term ask its pair question. An idle term after an isolated active turn divides equally between the idle and across questions by the vanishing commutator in that proof. Equivalently use **4Mⱼ/j** slots for the three questions, with rows of M equal to (9,9,9), (87,66,45), (333,186,105). Fill unused settings with skips. Keep the setting and basis. On a used slot keep only failure, successful equality or successful inequality. The reference probabilities are (2/3,1/9,2/9) and the entropy change per used question averaged over the four bases is −(ln 2) Δp/6. The original local change was (ln 2) Δp/4. Hence

    Hⱼ′ + (3/2) Eⱼ′ = 0,     j=1,2,3.

This includes the held three-marker case. It uses the supplied regional weights. Independently identifying the proper regions is essential.

## How much information can the ends recover?

The fine records also admit a direct inversion. Read the original end colours before replacing them. Vary all six measurement bases independently, including those for the original colours. For a fixed first reply y, work in the first basis. Apply the [two-transfer calculation](test_boundary_bare.py) to the remaining inward block X. Average over the two possible tags. The output diagonal is (tr X+Xₖₖ)/4. Off-diagonal multipliers are (5+i)/16 on the y row, its conjugate on the y column and 3/8 otherwise. They are all nonzero. Reconstruct the output from the four final bases, invert these multipliers and the diagonal map, then reconstruct the first letter. Setting the two bases equal gives rank 33 instead of 81 for the two-input experiment.

Alternatively apply a final phase to the original tag ray with factors 1,−1,i drawn with probabilities .7,.1,.2. Before this correction, the tag row has multiplier (3−i)/8 off the diagonal. Multiplication by the mean (3+i)/5 gives 1/4. The resulting joint effect is Pᵧ ⊗ (I+P_z)/4. Sum the conditional frequencies over all settings against P−I/4 on ordinary letters and 4P−5I/4 on z letters. The [inverse test](test_boundary_read.py) recovers every local matrix unit. With the original end letters and the known first T₂₃ undone, the product rank is 9·81·81·9 = 729². This reconstructs expectations on equivalent copies. A single history has no such capacity guarantee.

## 2b · What this establishes about gravity

The observer records suffice to recover the colour source and exhibit an exact entropy balance on the guide. The same experiment admits more than one conversion from recorded entropy to source. An [independent survey](area_analyser.md) must identify which observable measures proper area at fixed proper volume, which stress drives the geometry and how its normalization is fixed. Neither a complete reconstruction on repeated copies nor the three balances supplies that identification. The [joint timing comparison](../row_27/score_clock_link.md) addresses a different premise.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.boundary_read"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_boundary_read" "$m.test_boundary_all" "$m.test_boundary_bare"
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/BoundaryRead.lean
~~~
