# Which first replies measure the conserved source?

**One lottery recovers the total from the first three launch ages.** Its six nonzero weights are forced among nonnegative combinations of these nine readings. Choosing the three paths uniformly and discarding the path labels can lose the source at every age.

[Exact tests](test_reply_design.py) · [First replies](first_replies.md) · [Conserved score Q](source_transport.md#1-and-2a--what-flows)

## 2a · Prepare and compare

Use the [Level 4 path](shared_relays.md) 291–290–481–483–480, with the same visits and exterior as in the [receipt](first_replies.json). The source evolves undisturbed for n continuing counts from release, starting with the leftmost link active. Use separate copies for each terminal trial. Select a consecutive triple, left, middle or right. The endpoint with the next active contact sends the tag. Compare the receiver's first two-contact answer to blank, averaging over the twelve calibrated tag choices. For match frequencies t and b define p = 4(t−b)−1/3. The [tag check](test_first_replies.py) identifies this with the odd probability on the receiving link after its other scheduled turn, if any.

Choose age and path with probabilities M/39. Rows are n = 0,1,2 and columns run left to right. The mean p is Q/13. The last answer uses count four.

    M = [8 0 0]       Z = [−2  6 −6]
        [6 6 6]           [ 3  6 −6]
        [0 4 9]           [ 0 −4  3]

For zero-based links write Pⱼ for the odd projector, Tⱼ = I−(1+i)Pⱼ and W = R T₀ T₂ with R reversing the path. At age zero the p effects in order are T₂†P₁T₂, T₀†P₁T₀ and P₃. Conjugate them by Wⁿ and reverse the list at odd ages. This tracks the alternating calendar since W² is the full sweep. The test checks M gives 3Q and Z gives zero on all 243 colour words, including off-diagonal entries.

It suffices for necessity to use the five ways of placing one colour 2 among four colour 1 stocks. The nine effects have exact real rank eight. The first six have rank six, rising to seven on adding Q. A constant cannot help since all effects and Q vanish on the uniform coherent marker. Thus every linear recovery of Q has coefficients (M+uZ)/3. The opposite signs at the two unused age-zero entries force u=0 for nonnegative weights. Even allowing signed weights, no five entries suffice. For any such fixed subset, a Hermitian perturbation orthogonal to its effects and the identity but visible to Q gives indistinguishable preparations on either side of I/5. Thus a nonlinear decoder of the same exact rates cannot rescue it. These minima concern fixed subsets of the nine scalar readings. The **one** pooled rate with the correct lottery suffices.

## Why keep the position or control its probability?

On the same marker support let J be the projector on the uniform coherent marker. Prepare either of the two mixtures

    D = (W−W†)/(2i) + I/6 − J/3,      ρ± = I/5 ± D/6.

These are supplied preparations. The trace of W is (1−i)/2 and W fixes J. Thus D has trace zero, commutes with W and has norm at most 7/6. Both mixtures have eigenvalues at least 1/180. Their age-zero p readings are

    (a,a,b′) = (1/5,1/5,1/5) ± (−1/72,−1/72,1/36).

The same list reverses at each age. With a fresh uniform path draw per attempt and no path or tag-choice label, the binary blank and tag match rates are 1/3 and 7/15 on both preparations forever. Yet Q = 8a+5b′ = 13/5 ± 1/36. Retaining just the right path at age zero separates the tag match rates by 1/72. The example concerns these pooled binary records on independent trials. It supplies no identification of Q with proper stress or the tag rate with spatial area.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reply_design"
~~~
